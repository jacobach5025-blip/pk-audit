# pk-audit — independent numerical verification of pharmacokinetic summary metrics (v0.2.1)

**업데이트: 2026-12-30 22:50 KST** · Version 0.2.1 · MIT License · Author: Gilboda (@gilboda1) · <https://github.com/jacobach5025-blip/pk-audit>

**v0.2.1 — Self-Audit Errata (PK-04 log-linear AUC).** The v0.2.0 log-linear segment `(c1 − c2)·Δt / ln(c1/c2)` lost precision when the endpoints were nearly equal (one float64 ulp apart: `ln(c1/c2)` quantised to `2^-52`, area off by up to ~50% — 33.33% for `1.5` vs `nextafter(1.5)`, where PK-04 PASSed reported AUC 1.0 and 2.0 against the true 1.5). v0.2.1 computes the logarithmic mean as `(c_hi − c_lo) / log1p((c_hi − c_lo) / c_lo)` (see [Self-Audit Errata](#self-audit-errata--v021-pk-04-log-linear-auc)).

`pk-audit` is a small, local, deterministic checker that recomputes pharmacokinetic summary metrics from raw observations — **Cmax/Tmax, Cmin/Tmin, Ctrough, AUC (linear and log-linear), BLQ substitution, tau boundaries and unit dimensions** — and compares them with the numbers a case supplies (the output of the software under audit and/or golden expected values). It ships **6 rules (PK-01 … PK-06)** and a **reusable golden boundary suite** (`golden_cases/cmin_tmin.json`, 6 cases from pharmpy/pharmpy#5122, including the `Cmin` vs `Ctrough` distinction).

**New in v0.2.0 — ICRA 4-pillar numeric verifier (`pk_audit/icra.py`).** An ICRA (Independent Computational Reproducibility Audit) verifier for the one-compartment oral Bateman model: a domain-validated, cancellation/overflow-safe float64 implementation (`bateman_stable`), two independent high-precision references (`bateman_ref_mp` mpmath closed form, `bateman_ref_quad` convolution integral), a finite-guarded comparator (`check_value_against_ref`), and the **R14 10-check bidirectional verifier mutation suite** (`run_verifier_mutation_suite`). The ICRA tests use four pillars — **Hypothesis** property tests, **mpmath** high-precision cross-checks, **SymPy** symbolic limits, and **pytest** + R14 mutation checks — and need the optional extra `pk-audit[icra]` (`pytest`, `hypothesis`, `mpmath`, `sympy`). v0.2.0 changed no PK rule code. **v0.2.1 changes PK-04** (the log-linear cancellation fix below) and sets both the package version and the rule-engine version (`rules.__version__`) to `0.2.1`.

It is **not** an NCA engine and **not** a proof of correctness: a `PASS` means "the independent recomputation reproduces every value this case supplied". It does not attack or name any project in its rules — the rules encode explicit definitions, and a difference between a software's output and those definitions is what the tool reports. `PKNCA` and other existing tools already perform non-compartmental analysis; pk-audit's contribution is the **explicit definition spec plus portable golden cases** that any pharmacometric library can be tested against.

---

## Why this exists

On 2026-12-29 a read-only reproducibility audit of `pharmpy/pharmpy` (#5122, `pharmpy-core 2.4.0`, `main@adadf551e3`) found that `get_concentration_parameters_from_data()` returned a wrong minimum concentration after Cmax. The function compared `idxmax()` **index labels** with `GroupBy.indices` **row positions**; because `add_time_after_dose()` sets `df.index = range(1, len(df) + 1)`, the observation right after Cmax was always dropped:

| DV after dose (TAD 1,2,3) | expected Cmin @ Tmin | pharmpy 2.4.0 |
| --- | --- | --- |
| `10 → 4 → 6` | 4 @ 2 | 6 @ 3 (the interval-end value) |
| `10 → 4` | 4 @ 2 | NaN |
| `10 → 6 → 4` | 4 @ 3 | 4 @ 3 (by coincidence) |
| `3 → 6 → 10` | null (no observation after Cmax) | NaN |
| `10 → 4 → 4` (tie) | 4 @ 2 (first reach) | Cmin 4 **but Tmin 3** — the Tmin trap |
| `2 → 10 → 6` | 6 @ 3 | NaN |

Those boundary cases — plus the difference between **Cmin** (minimum after Cmax) and **Ctrough** (the sample at the end of the dosing interval, TAD = tau; for `10 → 4 → 6` with tau = 3 h, Cmin = 4 while Ctrough = 6) — became the seed of the golden suite. The same definitions generalize into six deterministic rules.

| Rule | What it verifies | Boundary / failure it catches |
| --- | --- | --- |
| **PK-01** | `Cmin` / `Tmin` — minimum observed concentration strictly after the **first** Cmax, time-ordered **positions**, **first reach** on ties, `null` if no observation follows Cmax | index-label vs position confusion (#5122); tie broken to the last occurrence; NaN when a post-Cmax point exists; label invariance across 0/1/10-based row labels |
| **PK-02** | `Cmin` vs `Ctrough` — Ctrough is the concentration at `TAD == tau`, `null` when that time was not sampled; the two are separate fields | Ctrough filled from the last sample; Cmin copied from Ctrough; conflation when independent values differ |
| **PK-03** | `Cmax` / `Tmax` — maximum observation and its **first** sampling time; Tmax must be an observed time | tie → last occurrence; Tmax from an interpolated curve |
| **PK-04** | `AUC` — linear trapezoid vs log-linear trapezoid; strictly increasing times; conc ≥ 0; log formula only when both endpoints > 0 (linear fallback at zero endpoints → WARN) | log-linear value labelled linear; duplicate time; log formula across zero |
| **PK-05** | `BLQ` — explicit policy `zero` / `lloq_half` (LLOQ/2) / `drop`; recompute under the declared policy | BLQ present without a policy; LLOQ/2 declared but computed with 0 |
| **PK-06** | `tau` boundaries and unit dimensions — recognized units, `tau > 0`, `0 ≤ TAD ≤ tau`, `reported_units` conversion | sample beyond tau; mg/L numbers labelled ng/mL (1000×); tau missing |

Full definitions, boundary conditions and decision criteria (PASS/FAIL/WARN): [`docs/SPEC.md`](docs/SPEC.md).

---

## Self-Audit Errata — v0.2.1 (PK-04 log-linear AUC)

**Defect (v0.2.0 and earlier).** `pk_audit/rules.py::auc_loglinear` computed each log-linear segment as `(c1 − c2) * dt / math.log(c1 / c2)`. When the two endpoints are nearly equal (one float64 ulp apart), the ratio `c1 / c2` is rounded *before* the logarithm: its increment above 1 is quantised to a multiple of `2^-52`, so `math.log(c1 / c2)` is off by up to a factor of ~2 and the segment area is wrong by **up to ~50%**. For `c1 = 1.5`, `c2 = nextafter(1.5)` the true logarithmic mean is 1.5, but v0.2.0 returned **1.0000000000000002** (down) or **2.0** (up) — a **33.33%** error — and **PK-04 PASSed reported AUC values of 1.0 and 2.0** for that segment.

**Fix (v0.2.1).** The segment is now `_loglinear_mean(c1, c2) * dt`, with the logarithmic mean evaluated in cancellation-free form:

```text
c_hi, c_lo = max(c1, c2), min(c1, c2)                       (c_hi > c_lo > 0)
L = (c_hi - c_lo) / math.log1p((c_hi - c_lo) / c_lo)
L = (c_hi - c_lo) / (math.log(c_hi) - math.log(c_lo))       if (c_hi - c_lo) / c_lo overflows float64
AUC_seg = L * (t2 - t1)
```

`c_hi - c_lo` is exact by Sterbenz for ratios within 2, `math.log1p` evaluates `ln(1 + x)` without rounding `1 + x` first, and the result is symmetric in the endpoints. Worst relative error against an 80-digit mpmath reference over the normal float64 range is ~2.6e-16 (~1.2 ulp). `c1 == c2` keeps the rectangle `c1 * dt`; zero endpoints keep the linear fallback (`WARN`). No other `math.log(c1 / c2)` occurrence existed in `pk_audit/` (the remaining `math.log` calls are the ICRA log-space Bateman branch in `pk_audit/icra.py`).

**Before / after** (external `PK04_regression.py` attachment, run from the repository root — expected 2/5 failed on unmodified v0.2.0 → 0/5 after):

| fixture | c1, c2 | reference | v0.2.0 (BEFORE) | v0.2.1 (AFTER) |
| --- | --- | --- | --- | --- |
| near-down | nextafter(1.5), 1.5 | 1.5 | 1.0000000000000002 → PASS for 1.0 (**verdict regression**) | 1.5 → 1.5 PASS, 1.0 FAIL |
| near-up | 1.5, nextafter(1.5) | 1.5 | 2.0 → PASS for 2.0 (**verdict regression**) | 1.5 → 1.5 PASS, 2.0 FAIL |
| flat | 1.5, 1.5 | 1.5 | 1.5 OK | 1.5 OK |
| regular-down | 4.0, 2.0 | 2.8853900817779268 | OK | OK |
| regular-up | 2.0, 4.0 | 2.8853900817779268 | OK | OK |

BEFORE: `2/5 failed. Expected on unmodified v0.2.0: 2/5. Goal: 0/5.` (exit 1). AFTER: `0/5 failed.` (exit 0). The fix is locked by `tests/test_pk04_loglinear_precision.py` (20 tests): the 5 fixtures with PASS/FAIL verdicts, the one-ulp exact value, dt scaling and zero-endpoint fallback, extremes (`1e±300`, max float, subnormals, duplicate time), and Hypothesis fuzzing (±500 ulp near-equal pairs and wide-range pairs, 300 examples each) against an 80-digit mpmath reference.

---

## ICRA 4-pillar numeric verifier (v0.2.0, `pk_audit/icra.py`)

An **ICRA** (Independent Computational Reproducibility Audit) numeric verifier for the **Bateman one-compartment oral model** (dose = 1, V = 1, F = 1):

```text
C(t) = ka / (ka − ke) · (e^(−ke·t) − e^(−ka·t))        (ka ≠ ke)
C(t) = ka · t · e^(−ka·t)                              (ka = ke)
```

The plain formula loses accuracy twice: catastrophic cancellation when `ka ≈ ke`, and premature underflow when `e^(−ka·t)` or `e^(−ke·t)` is already 0 in float64 while the product is still representable. The module provides:

| Function (also exported from `pk_audit`) | What it does |
| --- | --- |
| `bateman_stable(ka, ke, t) -> float` | Domain-validated, cancellation- and overflow-safe float64 Bateman concentration. Accepts only finite, non-negative real scalars (`bool`, complex, negative, NaN/Inf and overflowing inputs raise `TypeError`/`ValueError`); `t == 0` or `ka == 0` returns `0.0` exactly. Factors the slower exponential `m = min(ka, ke)`: `C = pref · e^(−m·t)` with `z = |ka − ke|·t`; for `z ≤ 1` uses `−expm1(−z)/z` (no cancellation); for `m·t > 700` combines prefactors in log space (no premature underflow); when `isinf(m·t)` returns `0.0`. |
| `bateman_ref_mp(ka, ke, t, dps=80)` | Closed-form high-precision reference in `mpmath` at `dps` decimal digits, built from the **exact IEEE-754 float64 inputs** (`mp.mpf(float)`). Requires the `icra` extra. |
| `bateman_ref_quad(ka, ke, t, dps=80)` | Independent reference: the convolution integral `∫₀ᵗ ka·e^(−ka·s)·e^(−ke·(t−s)) ds` evaluated with `mp.quad`, with the slow exponential factored out so relative accuracy holds at large `t`. Requires the `icra` extra. |
| `check_value_against_ref(val, ref, abs_tol="1e-15", rel_tol="1e-12", dps=80) -> bool` | Finite-guarded comparator: `True` iff `val` is a finite real scalar (numpy scalars allowed; `bool`, complex, `None`, NaN, ±Inf and integers that overflow float64 are rejected) and `|val − ref| ≤ abs_tol + rel_tol·|ref|`. Non-finite references and bool/negative tolerances return `False`. Requires the `icra` extra (uses `mpmath` for the comparison). |
| `run_verifier_mutation_suite(checker, ref_value=0.36787944117144233) -> dict[str, bool]` | **R14** bidirectional self-test of a checker: 10 checks (2 "must accept" controls + 8 "must reject" sabotage mutants), returned as `case_name -> behaved_as_required`. |

### R14 — 10-check bidirectional verifier mutation suite

Default reference value `ref = 0.36787944117144233` (≈ e⁻¹). A checker must accept the correct value **and** reject every sabotage mutant:

| # | Check name | Input to checker | Required result | Catches |
| --- | --- | --- | --- | --- |
| 1 | `positive_ref` | `ref` | `True` | a checker that rejects the correct value (false alarm) |
| 2 | `inside_rel_tol` | `ref · (1 + 5e-13)` | `True` | tolerance tighter than the stated `rel_tol = 1e-12` |
| 3 | `nan` | `NaN` | `False` | NaN slipping through (`NaN <= tol` is `False`, but a careless `not (x > tol)` passes) |
| 4 | `pos_inf` | `+Inf` | `False` | +Inf accepted |
| 5 | `neg_inf` | `−Inf` | `False` | −Inf accepted |
| 6 | `constant_zero` | `0.0` | `False` | "always true" stub / error swallowed to 0 |
| 7 | `negated` | `−ref` | `False` | sign-blind checker |
| 8 | `near_miss_plus` | `ref · (1 + 1e-9)` | `False` | tolerance far too loose |
| 9 | `near_miss_minus` | `ref · (1 − 1e-9)` | `False` | tolerance far too loose |
| 10 | `outside_rel_tol` | `ref · (1 + 2e-12)` | `False` | `rel_tol` not enforced (default `rel_tol = 1e-12`, `abs_tol = 1e-15`) |

**10 checks = 2 accept controls + 8 reject mutants.** (`icra.py`'s docstring says "7 sabotage mutants", but the `mutants` dict holds the 8 keys above; `tests/test_icra_bateman.py::test_r14_verifier_mutation_suite` asserts all 10 pass and `len(results) == 10`.)

---

## Install and run

```bash
# From a checkout — no install needed: `python3 -m pk_audit` resolves the package from the repo root.
python3 -m pk_audit demo                   # golden suite + rule control/counterexample self-test
python3 -m pk_audit check case.json        # audit one case (or the golden suite file)
python3 -m pk_audit rules                  # print the rule catalogue

# Tests (from the repo root; pyproject sets pythonpath = ["."])
python3 -m pytest -v                       # 115 passed with the ICRA dependencies installed; without them 32 tests skip (83 pass)

# The optional ICRA extra (declared in pyproject.toml as pk-audit[icra]):
python3 -m pip install 'pytest>=7.0' 'hypothesis>=6.0' 'mpmath>=1.3' 'sympy>=1.12'
```

**Install-status note (honest).** The packaging metadata (`pyproject.toml`) declares an editable install (`pip install -e .`, build-system `setuptools>=77`), runtime deps `numpy>=1.24`, `pandas>=2.0`, and optional extras `test` (`pytest`) and `icra` (`pytest`, `hypothesis`, `mpmath`, `sympy`). The editable-install path and the `pk-audit` console script were **not verified** in the authoring environment because `setuptools` was not installed there; everything in this README was run from the repository root via `python3 -m ...`. `pip install 'pk-audit[icra]'` is likewise a metadata claim until the package is installed from this source.

### CLI

| Command | What it does | Exit code |
| --- | --- | --- |
| `pk-audit demo [--out md] [--json json] [--quiet]` | Golden boundary cases (6) under 4 row-label schemes + one control and counterexample(s) per rule + one convention WARN example | 0 when the self-test is green, 1 otherwise |
| `pk-audit check CASE.json [--out md] [--json json] [--quiet]` | Runs the applicable rules on a case object (`pk-audit.case/0.1`) or a golden suite file and prints a Markdown audit report | 0 = no FAIL, 1 = at least one FAIL, 2 = input error |
| `pk-audit rules` | Prints the rule catalogue | 0 |

The demo/check report payload reports the **rule-engine** version (`rules.__version__ = 0.2.1`), and headers read `pk-audit v0.2.1 — demo self-test`; the package version is `0.2.1` (`pk_audit.__version__`). v0.2.1 fixes PK-04; no CLI command changed.

### What the demo shows

`python -m pk_audit demo` is a **detector self-test**, not an audit of any external project:

* **6 / 6** golden cases PASS and are **label-invariant** (as-given / 0- / 1- / 10-based row labels give the same Cmin/Tmin);
* **6 / 6** rule controls PASS (a correctly reported value is not flagged);
* **12 / 12** injected counterexamples are flagged FAIL as expected — the PK-01 counterexample is the actual pharmpy-core 2.4.0 output for `10 → 4 → 6` (`Cmin 6.0, Tmin 3.0`);
* **1 / 1** convention example returns WARN (log-linear AUC on a zero endpoint with the linear-fallback convention).

The captured output is committed at [`examples/demo_output.md`](examples/demo_output.md) (plus `examples/demo_output.json`). A single `check` on the pharmpy-core 2.4.0 output for `10 → 4 → 6` is in [`examples/sample_case_pharmpy_5122.json`](examples/sample_case_pharmpy_5122.json) — `pk-audit check` returns a mixed result (PK-01 FAIL, PK-02/03/06 PASS, exit code 1).

## Repository layout

```text
pk-audit/
├── pyproject.toml                    # package metadata (name pk-audit, version 0.2.1, MIT; extra: icra)
├── LICENSE                           # MIT
├── README.md                         # this file (English + 한국어 한눈 요약)
├── golden_cases/
│   └── cmin_tmin.json                # 6 boundary cases (pharmpy #5122) + Cmin vs Ctrough — pk-audit.golden/0.1
├── pk_audit/
│   ├── __init__.py                   # public API (__version__ = "0.2.1"; re-exports the icra functions)
│   ├── __main__.py                   # python -m pk_audit
│   ├── rules.py                      # computations + PK-01 … PK-06 + case runner (rule engine v0.2.1)
│   ├── golden.py                     # golden-suite loader + label-invariance runner
│   ├── synth.py                      # rule controls + injected counterexamples + WARN example
│   ├── report.py                     # Markdown + JSON renderers
│   ├── icra.py                       # v0.2.0 ICRA 4-pillar numeric verifier (Bateman stable + refs + R14)
│   └── cli.py                        # demo / check / rules
├── tests/
│   ├── test_pk_audit.py              # PK-01 … PK-06 tests (computations, rules, golden, CLI, stamps) — 83 collected
│   ├── test_icra_bateman.py          # ICRA 4-pillar tests (Hypothesis, mpmath, SymPy, R14) — 12 collected
│   └── test_pk04_loglinear_precision.py  # v0.2.1 PK-04 errata: 5 fixtures + Hypothesis/mpmath extremes — 20 collected
├── examples/
│   ├── demo_output.md                # actual output of `pk-audit demo` (rule engine v0.2.1)
│   ├── demo_output.json              # machine-readable payload of the same run
│   └── sample_case_pharmpy_5122.json # `check` input: pharmpy 2.4.0 output for 10→4→6 (PK-01 FAIL)
└── docs/
    └── SPEC.md                       # definitions, boundary conditions, decision table, tolerances (PK-01 … PK-06)
```

## Case format (short)

```json
{
  "schema": "pk-audit.case/0.1",
  "case_id": "pharmpy-5122-01",
  "input": {
    "time": [1.0, 2.0, 3.0],
    "conc": [10.0, 4.0, 6.0],
    "index_labels": [2, 3, 4],
    "dose_time": 0.0, "tau": 3.0,
    "time_unit": "h", "conc_unit": "mg/L"
  },
  "expected": {"Cmax": 10.0, "Tmax": 1.0, "Cmin": 4.0, "Tmin": 2.0, "Ctrough": 6.0}
}
```

`reported` takes the same metric keys and is what a software under audit printed; `reported_units` (e.g. `{"conc_unit": "ng/mL"}`) are converted to the input units before comparison. BLQ observations are `null` in `conc` with `lloq` and `blq_policy` declared. The full schema is in [`docs/SPEC.md`](docs/SPEC.md) §2.

## How rules work

* **Deterministic only.** No sampling, no fitting, no interpolation, no network. Observations are stably sorted by time; every computation indexes sorted positions and never dataset row labels.
* **Tri-state and honest.** `PASS` = checked and reproduced; `FAIL` = numeric inconsistency or a missing mandatory declaration (e.g. BLQ without a policy); `WARN` = convention-dependent result (log-linear fallback at a zero endpoint) or a non-blocking observation (pre-dose sample).
* **Self-contained evidence.** Every result carries an `evidence` object (sorted series, computed values, tie counts, substitutions, alternative-policy values, converted units) so a FAIL can be reproduced by hand.
* **Conventions are explicit.** First reach on ties for Tmin/Tmax; log-linear AUC uses the log formula only when both endpoints are > 0 and falls back to linear otherwise; Ctrough is `null` unless a sample lies at `tau` (tolerance `1e-9 · max(1, tau)`); float comparisons use `rel = 1e-6`, `abs = 1e-9`.
* **No `first` claims.** PKNCA and similar tools already define NCA metrics; what pk-audit adds is a portable golden boundary suite and machine-checkable definitions.

## Test

```bash
python3 -m pytest -v          # 115 passed in ~5 s at v0.2.1 (Python 3.12.16, pytest 9.2.0; verified 2026-12-30 KST)
```

Verified environment: Python 3.12.16, pytest 9.2.0, hypothesis 6.179.0, mpmath 1.3.0, sympy 1.14.0, numpy 2.5.4, pandas 3.1.2.

* **PK-01 … PK-06 — 83 collected (`tests/test_pk_audit.py`)**: every core computation (Cmax/Tmax ties, the six Cmin/Tmin boundary sequences, label invariance, Ctrough at/off tau, AUC linear/log-linear and fallback), the golden suite, PASS/FAIL/WARN paths of all six rules (including the pharmpy #5122 counterexample and the Tmin tie trap), the CLI exit codes and the update stamps.
* **ICRA 4-pillar — 12 collected (`tests/test_icra_bateman.py`)**: the tests call `pytest.importorskip` for `mpmath`, `sympy`, `hypothesis`, so they are **skipped without the `icra` extra** (leaving 83 passed).
  * **R14 verifier mutation suite** — `run_verifier_mutation_suite(check_value_against_ref)` passes all **10/10** checks (2 accept controls + 8 mutants rejected).
  * **SymPy** — two-sided limit check: `lim_{ka→ke±} ka·(e^(−ke·t) − e^(−ka·t))/(ka − ke) = ke·t·e^(−ke·t)`, symbolic `simplify(...) == 0`.
  * **mpmath cross-check** — closed form `bateman_ref_mp` vs independent convolution integral `bateman_ref_quad` agree to `< 1e-60` at 5 stiff/near-equal parameter sets (including `math.nextafter` ulp neighbours and `ka = ke = 0.5`); at those points `bateman_stable` passes `check_value_against_ref` while the naive float formula fails where cancellation bites.
  * **Hypothesis** — two property tests, 300 examples each (`derandomize=True`, `deadline=None`): full domain `ka, ke ∈ [0.01, 10], t ∈ [0, 100]`, and near-equal stiffness `ke` within ±500 ulps of `ka`; `bateman_stable ≥ 0` and `check_value_against_ref(bateman_stable(...), bateman_ref_mp(...))` holds.
  * **Audit counterexample regressions** — extreme stiffness `bateman_ref_mp(1.0, 1e90, 200.0, dps=120)` matches the asymptotic `1/(1e90 − 1)·e^(−200)` to `< 1e-80` relative; `bateman_stable(1e308, 1e-308, 10.0) ≈ 1.0`; numpy `uint8` inputs no longer wrap around; non-finite refs, `bool` values, overflowing integers (`10**400`) and bool tolerances are rejected; negative/bool domain inputs raise; `bateman_ref_quad` matches the closed form at `(10, 5, 100)`; premature underflow at `(8, 8, 93.25)` stays `> 0`; `t = 0` → exactly `0.0`, `t = 42` → `> 0`.
  * **Subnormal note test** — `t = 5e-324` underflows to `0.0` and is accepted only because `abs_tol = 1e-15` dominates.
* **PK-04 precision — 20 collected (`tests/test_pk04_loglinear_precision.py`, v0.2.1)**: the 5 regression fixtures (near-down / near-up / flat / regular-down / regular-up) with PK-04 PASS/FAIL verdicts, the one-ulp pair exactly 1.5, dt scaling and zero-endpoint fallback, extreme endpoints (`1e±300`, max float, subnormals, duplicate time → ValueError), and Hypothesis fuzzing (±500 ulp near-equal and wide-range pairs, 300 examples each; segment scaling with dt) against an 80-digit mpmath reference — worst relative error ~2.6e-16 (bound asserted `1e-14`). These tests call `pytest.importorskip` for `mpmath` and `hypothesis`, so they are **skipped without the `icra` extra** (leaving 83 passed).

## Limitations (what a PASS does not mean)

* Only observed-data summary metrics are covered. Compartmental modelling, steady-state accumulation, partial AUC, interpolation and multi-dose (dose-ID) handling are out of scope for PK-01 … PK-06.
* The definitions encode one explicit convention each; software that uses another stated convention will receive a FAIL/WARN naming the convention.
* Unit parsing accepts only the listed spellings (see `docs/SPEC.md` §3.7).
* `FAIL` describes a numeric inconsistency, not intent or authorship. A `PASS` on a case says nothing about the software's other functions or datasets.
* **ICRA scope.** `pk_audit/icra.py` verifies one analytic model — the one-compartment oral Bateman profile with dose = V = F = 1 — in float64. It is a verification building block, not an ODE solver, and does not cover multi-compartment, infusion, or nonlinear models.
* **ICRA float64 domain.** `bateman_stable` is guaranteed over the standard float64 domain (finite, non-negative real scalars; bool, complex, negative, NaN/Inf and overflowing inputs are rejected). Where the slow exponent overflows (`isinf(m·t)`), it returns `0.0` — e.g. `(1e308, 1e308, 2.0)` and `(2.0, 2.0, 1e308)`. Subnormals are not preserved relatively: at `t = 5e-324` the result underflows to `0.0` and passes only because `abs_tol = 1e-15` dominates (`rel_tol = 1e-12`); it is not a relative-accuracy claim there.
* **ICRA tolerances and properties.** `check_value_against_ref` uses fixed default `abs_tol = 1e-15`, `rel_tol = 1e-12` (caller-supplied); non-finite references, NaN/±Inf values, bool, and integers that overflow float64 are rejected by design. The Hypothesis properties cover `ka, ke ∈ [0.01, 10]`, `t ∈ [0, 100]` with 300 deterministic examples each — evidence, not a proof over all float64 inputs.
* **ICRA tests are optional.** Without `mpmath`, `sympy`, `hypothesis` installed, the 12 ICRA tests and the 20 PK-04 precision tests are skipped and only the 83 PK tests run.

## License

MIT — see [`LICENSE`](LICENSE).

---

## 한국어 한눈 요약

**업데이트: 2026-12-30 22:50 KST**

* **무엇**: 약동학 요약 지표를 원시 관측값(시간·농도)에서 **독립 재계산**해, 소프트웨어가 보고한 값(`reported`)이나 골든 기대값(`expected`)과 비교하는 로컬 전용 결정론적 검증 도구(`v0.2.1`, 런타임 의존성 `numpy`·`pandas` + 표준 라이브러리, 선택 의존성 `pk-audit[icra]` = `pytest`·`hypothesis`·`mpmath`·`sympy`).
* **v0.2.1 정정(Self-Audit Errata) — PK-04 로그선형 AUC 소거오차**: v0.2.0의 `(c1−c2)·Δt/ln(c1/c2)`는 끝점이 1 ulp 차이일 때 `c1/c2` 비가 로그 전에 반올림되어(`2^-52` 양자화) 면적이 최대 ~50% 틀어졌다(`1.5` vs `nextafter(1.5)` → 1.0 또는 2.0, 정답 1.5 = **33.33% 오차**; PK-04가 틀린 값 1.0·2.0을 PASS). v0.2.1은 `L = (c_hi−c_lo)/log1p((c_hi−c_lo)/c_lo)`(비가 float64를 넘으면 `(c_hi−c_lo)/(ln c_hi−ln c_lo)`)로 계산하며, 80자리 mpmath 참조해 대비 정상 float64 범위 최대 상대오차 ~2.6e-16(~1.2 ulp). 외부 회귀 스크립트 `PK04_regression.py` **BEFORE 2/5 failed → AFTER 0/5 failed**. 고정 테스트 `tests/test_pk04_loglinear_precision.py` 20개(5픽스처 PASS/FAIL 판정, 1-ulp 정확값, dt 스케일·0 끝점 폴백, 극단값, Hypothesis ±500 ulp·광역 300예제×2 mpmath 대조).
* **v0.2.0 추가 — ICRA 4-pillar 수치 검증기 (`pk_audit/icra.py`)**: Bateman 1구획 경구 모형(dose=V=F=1)을 대상으로
  * `bateman_stable(ka, ke, t)` — 정의역 검증(유한·비음수 실수만; bool·복소수·음수·NaN/Inf 거부) + 소거오차·오버플로 안전 구현(`min(ka,ke)` 인수분해, `z ≤ 1`은 `−expm1(−z)/z`, `m·t > 700`은 로그공간, `isinf(m·t)`는 `0.0`),
  * `bateman_ref_mp(ka, ke, t, dps=80)` — float64 입력을 정확히 반영한 mpmath 고정밀 폐형 참조해,
  * `bateman_ref_quad(ka, ke, t, dps=80)` — 독립 합성곱 적분 참조해(`mp.quad`),
  * `check_value_against_ref(val, ref, abs_tol="1e-15", rel_tol="1e-12", dps=80)` — 유한값 가드 비교기(NaN·±Inf·bool·오버플로 정수 거부),
  * `run_verifier_mutation_suite(checker, ref_value=0.36787944117144233)` — **R14 10검사 양방향 자기검증**.
* **R14 10검사** = 수용 대조 2개(`positive_ref` 정답, `inside_rel_tol` = `ref·(1+5e-13)` 허용) + 거부 변이 8종(`nan`, `pos_inf`, `neg_inf`, `constant_zero`, `negated(−ref)`, `near_miss_plus(+1e-9)`, `near_miss_minus(−1e-9)`, `outside_rel_tol(+2e-12)`). 결과는 `case_name → True/False`, 10/10 통과.
* **왜**: 2026-12-29 `pharmpy/pharmpy#5122` 읽기 전용 감사에서 `get_concentration_parameters_from_data()`가 `idxmax()` **행 라벨**과 `GroupBy.indices` **행 위치**를 비교해 Cmax 다음 관측을 버리는 결함이 재현됐다(`10→4→6` → 6 @ 3, `10→4` → NaN, 행 라벨 0/1/10 → 4/6/NaN). 선행 도구(`PKNCA` 등)를 존중하며 "최초"를 주장하지 않고, **여러 라이브러리에 재사용 가능한 독립 경계조건 시험 자료(golden cases) + 명시적 약학적 계산 정의(spec)**에 기여를 둔다.
* **6개 규칙**:
  * **PK-01** `Cmin`/`Tmin` — 첫 Cmax **이후** 최저, 시간 정렬 **위치** 기준, 동점은 **최초 도달**, Cmax 뒤 관측이 없으면 `null`.
  * **PK-02** `Cmin` vs `Ctrough` — Ctrough는 투여 간격 끝(`TAD == tau`) 관측값. `10→4→6`(tau 3 h)이면 Cmin=4@2, Ctrough=6@3으로 **다름**. tau에 샘플이 없으면 `null`.
  * **PK-03** `Cmax`/`Tmax` — 최대 관측값과 **최초** 관측 시점, Tmax는 관측 시각이어야 함.
  * **PK-04** `AUC` — 선형 사다리꼴 vs 로그선형 구간(양 끝점 > 0일 때만 로그식, 0 끝점은 선형 폴백 → WARN), 시간은 엄격 증가, 농도 ≥ 0.
  * **PK-05** `BLQ` — `null`로 표기, `zero` / `lloq_half`(LLOQ/2) / `drop` 정책을 **명시**해야 하며 선언된 정책으로 재계산해 일치해야 함. 미선언은 FAIL.
  * **PK-06** `tau` 경계·단위 차원 — 인식 단위, `tau > 0`, `0 ≤ TAD ≤ tau`, `reported_units` 환산(`mg/L` 수치를 `ng/mL`로 라벨한 1000× 오류 진단).
* **골든 스위트** `golden_cases/cmin_tmin.json`: Pharmpy #5122 경계사례 6종(`10→4→6`, `10→4`, `10→6→4`, `3→6→10`, `10→4→4` 동점, `2→10→6`) + `Cmin`/`Ctrough` 분리. 각 케이스를 행 라벨 0/1/10-based로 다시 돌려도 결과가 같아야 한다(라벨 불변성).
* **실행 3줄** (저장소 루트에서 설치 없이 그대로 실행 가능 — 검증됨):
  ```bash
  python3 -m pk_audit demo
  python3 -m pk_audit check case.json
  python3 -m pk_audit rules
  python3 -m pytest -v      # 115 passed (Python 3.12.16, pytest 9.2.0)
  ```
  `pip install -e .`(setuptools≥77)와 `pip install 'pk-audit[icra]'`는 `pyproject.toml`에 선언만 되어 있고, 제작 환경에 `setuptools`가 없어 **검증하지 않았다**(설치 없이 `python3 -m ...` 경로만 검증).
* **테스트**: `python3 -m pytest -v` → **115 passed** = PK-01…06 **83개**(`tests/test_pk_audit.py`) + ICRA **12개**(`tests/test_icra_bateman.py`) + PK-04 정밀도 **20개**(`tests/test_pk04_loglinear_precision.py`). ICRA 12개는 Hypothesis(속성 300예제×2), mpmath(폐형 vs 합성곱 < 1e-60), SymPy(`ka→ke±` 양측 극한), pytest + R14 변이 10/10. PK-04 20개는 외부 회귀 5픽스처 + Hypothesis(±500 ulp·광역 300예제) vs 80자리 mpmath(최대 상대오차 ~2.6e-16). `mpmath`·`sympy`·`hypothesis`가 없으면 ICRA 12개와 PK-04 정밀도 20개는 skip되고 83개만 돈다(`pytest.importorskip`).
* **데모**: `demo`는 외부 프로젝트 감사가 아니라 **검출기 자기검증** — 골든 6/6 PASS·라벨 불변 6/6, 규칙별 정상(대조) 6/6 PASS, 주입 반례 12/12 FAIL 검출(PK-01 반례는 pharmpy 2.4.0의 실제 출력 6.0 @ 3.0), 규약 WARN 예시 1/1. 실제 출력은 `examples/demo_output.md`(룰 엔진 v0.2.1 기준). 데모/체크 헤더의 버전은 룰 엔진 버전(`0.2.1`)이고 패키지 버전도 `0.2.1`이다.
* **정직한 한계**: PASS는 "이 검사들이 걸리지 않았다"는 뜻일 뿐 소프트웨어 전체의 정확성 증명이 아니고, FAIL은 수치 불일치이지 의도에 대한 판정이 아니다. 구획 모형(다구획)·정상상태·부분 AUC·다회 투여는 PK 규칙 범위 밖. ICRA는 Bateman 1구획 경구 모형 하나만 다룬다. `bateman_stable`은 표준 float64 정의역(유한·비음수 실수)이 대상이고, `m·t` 오버플로(`isinf(prod)`)에서는 `0.0`을 반환하며(`(1e308, 1e308, 2.0)`, `(2.0, 2.0, 1e308)`), subnormal `t = 5e-324`는 `0.0`으로 언더플로하지만 `abs_tol = 1e-15` 덕에 통과한다(상대정밀도 보장 아님). Hypothesis 속성은 `ka, ke ∈ [0.01, 10]`, `t ∈ [0, 100]` 300예제(결정론적)에 대한 근거이지 모든 float64 입력의 증명이 아니다.
* **라이선스**: MIT. GitHub: <https://github.com/jacobach5025-blip/pk-audit> · 태그 `v0.2.1`
