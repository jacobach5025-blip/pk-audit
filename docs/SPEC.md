# pk-audit v0.2.1 — Specification

**업데이트: 2026-12-30 22:50 KST** · Version 0.2.1 · MIT License · Author: Gilboda (@gilboda1)

This document fixes the **pharmacometric definitions, boundary conditions and
decision criteria** that pk-audit v0.2.1 checks. Every rule recomputes a metric
from raw observations and compares the result with the values a case supplies
(`reported` from the software under audit and/or `expected` from a golden
reference). The specification is deliberately small and explicit: if a
definition here differs from a particular software package, that difference is
exactly what the tool is meant to expose.

---

## 1. Scope and non-claims

* pk-audit is a **numerical verification aid** for summary PK metrics derived
  from observed concentration–time data: Cmax/Tmax, Cmin/Tmin, Ctrough, AUC
  (linear and log-linear trapezoid), BLQ substitution, tau boundaries and unit
  dimensions.
* It is **not** an NCA engine, not a population-PK / NLME estimator, not a
  regulatory validation package, and not the first tool of its kind (established
  tools such as `PKNCA` already perform NCA). Its contribution is **reusable
  golden boundary cases plus explicit definitions** that any library can be
  checked against.
* A `PASS` means "the independent recomputation reproduces every value this case
  supplied". `FAIL` describes a numeric inconsistency or a missing mandatory
  declaration, not intent or authorship.
* pk-audit never fits models, never interpolates, and never uses the network.
  All computations use observed sampling times only.

---

## 2. Case schema — `pk-audit.case/0.1`

One JSON object:

| Field | Type | Required | Meaning |
| --- | --- | --- | --- |
| `schema` | string | no | `"pk-audit.case/0.1"` |
| `case_id` | string | recommended | identifier used in reports |
| `title` | string | no | human-readable label |
| `source` | string | no | origin of the case (issue, dataset, audit note) |
| `input` | object | **yes** | raw observations and declarations (see below) |
| `reported` | object | no | metrics reported by the software under audit |
| `expected` | object | no | golden reference values |

### 2.1 `input`

| Field | Type | Meaning |
| --- | --- | --- |
| `time` | number[] | sampling times (absolute time; with `dose_time = 0` these are TAD) |
| `conc` | (number \| null)[] | observed concentrations; `null` encodes a BLQ observation |
| `index_labels` | any[] | optional row labels of the source dataset; echoed in evidence, **never used in computation** |
| `dose_time` | number | time of the dose row (default `0.0`), same unit as `time` |
| `tau` | number | dosing interval (same unit as `time`); required for Ctrough and PK-06 |
| `time_unit` | string | `h`, `hr`, `hour`, `min`, `s` |
| `conc_unit` | string | `g/L`, `mg/mL`, `mg/L`, `ug/mL` (`µg/mL`), `ug/L`, `ng/mL`, `ng/L`, `pg/mL` |
| `lloq` | number | lower limit of quantification (required for `lloq_half`) |
| `blq_policy` | string | `zero` \| `lloq_half` \| `drop` |
| `auc_method` | string | `linear` (default) \| `log-linear` — used when `reported.AUC` (generic) is supplied |

### 2.2 `reported` / `expected`

| Key | Unit | Compared by |
| --- | --- | --- |
| `Cmax` | `conc_unit` | PK-03, PK-05, PK-06 |
| `Tmax` | `time_unit` | PK-03, PK-06 |
| `Cmin` | `conc_unit` | PK-01, PK-05, PK-06 |
| `Tmin` | `time_unit` | PK-01, PK-05, PK-06 |
| `Ctrough` | `conc_unit` | PK-02, PK-05, PK-06 |
| `AUC_linear` | conc × time | PK-04, PK-05 |
| `AUC_loglinear` | conc × time | PK-04, PK-05 |
| `AUC` | conc × time | PK-04 (method from `input.auc_method`), PK-05 |
| `reported_units` | object | PK-06 and normalization — `{"conc_unit": ..., "time_unit": ...}` of the printed values |

`reported` values are converted to the input units before comparison when
`reported_units` are supplied (e.g. `10000 ng/mL → 10 mg/L`). A value that
matches the input-unit number while labelled with a different unit is flagged
by PK-06 as a unit-label error.

### 2.3 Golden suite schema — `pk-audit.golden/0.1`

`golden_cases/cmin_tmin.json` holds `schema`, `suite_id`, `title`, `source`,
`updated`, `conventions` (free-text definitions) and `cases` — each an object
with `case_id`, `sequence`, `note`, `input`, `expected`. `pk-audit check` accepts
either a single case object or a suite file.

---

## 3. Pharmacometric definitions

### 3.1 Ordering and row labels

1. Rows are stably sorted by sampling time before any computation (ties keep
   input order).
2. Every computation indexes the **sorted positions** `0 … n−1`. Dataset row
   labels (`index_labels`) are carried into evidence only. Changing the labels
   must never change any result — the golden suite re-runs each case with
   as-given, 0-based, 1-based and 10-based labels and requires identical
   Cmin/Tmin.
3. Input checks: `time` and `conc` must have equal length, at least two
   observations, finite times, concentrations finite and ≥ 0, no duplicate
   sampling times.

### 3.2 `Cmax` / `Tmax` (PK-03)

* **Cmax** = maximum observed concentration.
* **Tmax** = the sampling time at which Cmax is **first** reached.
  * Tie example: `5 → 10 → 10 → 4` at TAD 1–4 → `Cmax = 10, Tmax = 2` (not 3).
* Tmax must be one of the observed sampling times; a reported Tmax that is not
  observed (e.g. from an interpolated curve) is a FAIL.
* Boundary: single observation → `Cmax` = that value, `Tmax` = its time.

### 3.3 `Cmin` / `Tmin` (PK-01)

* **Cmin** = the minimum concentration among observations **strictly after the
  first occurrence of Cmax** (in time-ordered positions).
* **Tmin** = sampling time of that minimum; on ties the **first reach** wins.
* If no observation follows the first Cmax (e.g. monotone increase `3 → 6 → 10`),
  `Cmin` and `Tmin` are **undefined (`null`)**.
* Boundary cases (all from pharmpy/pharmpy#5122):

| DV sequence (TAD 1,2,3) | Cmin | Tmin | Note |
| --- | ---: | ---: | --- |
| `10 → 4 → 6` | 4 | 2 | Cmin ≠ Ctrough (6 @ TAD 3) |
| `10 → 4` | 4 | 2 | sole post-Cmax observation |
| `10 → 6 → 4` | 4 | 3 | last point is the minimum |
| `3 → 6 → 10` | null | null | no observation after Cmax |
| `10 → 4 → 4` | 4 | 2 | tie at the minimum → first reach |
| `2 → 10 → 6` | 6 | 3 | Cmax in the middle |

* Failure pattern observed in pharmpy-core 2.4.0 (`get_concentration_parameters_from_data()`):
  `idxmax()` returns a pandas **index label** while `GroupBy.indices` yields
  0-based **positions**; with the 1-based labels produced by `add_time_after_dose()`
  the observation immediately after Cmax is always dropped:
  `10 → 4 → 6` → `Cmin = 6 @ 3`; `10 → 4` → `NaN`; `10 → 6 → 4` → `4 @ 3` (by coincidence);
  changing only the row labels (`0 / 1 / 10`) gives `4 / 6 / NaN`.
* A **Cmin-only check is insufficient**: for `10 → 4 → 4` the buggy result
  `Cmin = 4, Tmin = 3` has the right Cmin and the wrong Tmin. pk-audit therefore
  always compares Tmin as well and records the tie counts in evidence.

### 3.4 `Ctrough` (PK-02)

* **Ctrough** = the observed concentration at the end of the dosing interval,
  i.e. at `TAD = time − dose_time = tau` (within `1e-9 · max(1, tau)`).
* If no sample lies at `tau`, Ctrough is **undefined (`null`)** and a reported
  Ctrough is a FAIL.
* Cmin and Ctrough are **separate fields** with separate timestamps. They may
  coincide (e.g. `10 → 6 → 4` with tau 3: both 4) but must not be copied from
  one another. For `10 → 4 → 6` with tau 3: `Cmin = 4 @ TAD 2`, `Ctrough = 6 @ TAD 3`.
* A reported Cmin that equals the reported Ctrough while the independent values
  differ is flagged as a conflation even if the Ctrough comparison alone would
  pass.

### 3.5 `AUC` (PK-04)

Observations are time-ordered (3.1). Times must be **strictly increasing** and
concentrations **≥ 0**; otherwise AUC is undefined (FAIL).

* **Linear trapezoid** over consecutive observations `(t_i, c_i)`:

  AUC_linear = Σ (c_i + c_{i+1}) / 2 · (t_{i+1} − t_i)

* **Log-linear trapezoid**: a segment uses the log formula only when **both**
  endpoints are > 0:

  AUC_seg = (c_i − c_{i+1}) · (t_{i+1} − t_i) / ln(c_i / c_{i+1})   for c_i ≠ c_{i+1} > 0
  AUC_seg = c_i · (t_{i+1} − t_i)                                    for c_i = c_{i+1} > 0

  Implementation note (v0.2.1): the same logarithmic-mean formula is evaluated
  without near-equal cancellation as AUC_seg = L · (t_{i+1} − t_i) with
  L = (c_hi − c_lo) / log1p((c_hi − c_lo) / c_lo), c_hi = max(c_i, c_{i+1}),
  c_lo = min(c_i, c_{i+1}) > 0; when (c_hi − c_lo) / c_lo overflows float64,
  L = (c_hi − c_lo) / (ln c_hi − ln c_lo). (v0.2.0 computed
  (c_i − c_{i+1}) / ln(c_i / c_{i+1}) directly, which lost the ratio's
  precision when c_i ≈ c_{i+1}: see Self-Audit Errata in README.)

  If either endpoint is 0, the segment falls back to the linear trapezoid and is
  listed in `evidence.loglinear_fallback_segments`. A reported log-linear AUC
  that matches this fallback convention returns **WARN** (state the convention
  explicitly); a mismatch is FAIL.
* A value that equals the other method's AUC is diagnosed as a method-label
  error (e.g. the log-linear number 10.8202 reported as `AUC_linear` when the
  linear value is 11.25 for `10 → 5 → 2.5` at t = 0,1,2).

### 3.6 BLQ handling (PK-05)

* A below-quantification observation is encoded as `conc = null`.
* Exactly one policy must be declared for the whole profile:

| `blq_policy` | Substitution | Requirement |
| --- | --- | --- |
| `zero` | 0 | — |
| `lloq_half` | LLOQ / 2 | numeric `lloq > 0` |
| `drop` | row removed from the series | — |

* `null` present **without** a valid `blq_policy` → FAIL (ambiguous result).
* With a policy declared, every reported metric is recomputed under that policy
  and must match; a value that matches a *different* policy is diagnosed
  (e.g. "target matches policy 'zero' (7), not the declared 'lloq_half' (7.25)").
* No BLQ values → PASS with `applicable = false`.

### 3.7 `tau` and unit dimensions (PK-06)

* Recognized time units (→ h): `h`, `hr`, `hour` = 1; `min` = 1/60; `s` = 1/3600.
* Recognized concentration units (→ g/L): `g/L` = 1; `mg/mL` = 1; `mg/L` = 1e-3;
  `ug/mL` = `µg/mL` = 1e-3; `ug/L` = `µg/L` = 1e-6; `ng/mL` = 1e-6; `ng/L` = 1e-9;
  `pg/mL` = 1e-9.
* `conc_unit` and `time_unit` must be declared and recognized; `tau` must be
  numeric and > 0.
* Every sample must satisfy `0 ≤ TAD ≤ tau` (tolerance `1e-9 · max(1, tau)`).
  A sample beyond `tau` is a FAIL. A pre-dose sample (`TAD < 0`) is a WARN.
* When `reported_units` differ from the input units, reported values are
  converted (`value × factor(reported) / factor(input)`) and compared with the
  independent values. If the printed number equals the input-unit value under a
  different unit label, PK-06 reports a unit-label error and the factor
  (e.g. `mg/L` numbers labelled `ng/mL` → factor 1000).

---

## 4. Rule decision table

| Rule | PASS | FAIL | WARN |
| --- | --- | --- | --- |
| PK-01 | Cmin and Tmin (reported/expected) equal the position-based recomputation | any mismatch; invalid input; unresolved BLQ | no Cmin/Tmin supplied |
| PK-02 | Ctrough equals the value at TAD = tau; Cmin/Ctrough not conflated | Ctrough mismatch; Ctrough reported when no sample at tau; conflation; invalid tau | `tau` missing; no Ctrough supplied |
| PK-03 | Cmax/Tmax equal the recomputation and Tmax is observed | mismatch; Tmax not an observed sampling time | no Cmax/Tmax supplied |
| PK-04 | AUC values match; times strictly increasing; conc ≥ 0 | method swap; invalid input (duplicate time, negative conc); mismatch | log-linear reported on zero-endpoint data and matches the linear-fallback convention |
| PK-05 | no BLQ, or declared policy reproduces every supplied metric | BLQ present without policy; LLOQ/2 without lloq; metric matches a different policy | — |
| PK-06 | units recognized, `tau > 0`, `0 ≤ TAD ≤ tau`, reported-unit conversion consistent | missing/unrecognized unit; `tau ≤ 0`; TAD > tau; unit-label factor error | pre-dose sample (TAD < 0) |

Rules run on a case automatically when their fields are present
(`applicable_rules(case)`), or explicitly with `run_case(case, only=[...])`.

---

## 5. Tolerances

| Comparison | Tolerance |
| --- | --- |
| float equality (`_num_equal`) | `rel = 1e-6`, `abs = 1e-9` |
| sample at `tau` (Ctrough) | `|TAD − tau| ≤ 1e-9 · max(1, tau)` |
| TAD bound check | `tau + 1e-9 · max(1, tau)` |
| `None` vs number | mismatch (except `None` vs `None`, or NaN treated as `None`) |

---

## 6. Statuses and exit codes

* `PASS` — checked and reproduced; `FAIL` — numeric inconsistency or missing
  mandatory declaration; `WARN` — convention-dependent result or non-blocking
  observation.
* `pk-audit check CASE.json`: exit 0 = no FAIL (PASS/WARN allowed), 1 = at least
  one FAIL, 2 = input error.
* `pk-audit demo`: exit 0 when the golden cases, label invariance, controls,
  counterexamples and the WARN example behave as expected, else 1.

---

## 7. Golden suite — `golden_cases/cmin_tmin.json`

Six boundary cases from pharmpy/pharmpy#5122 (pharmpy-core 2.4.0,
`main@adadf551e3`, `src/pharmpy/modeling/data.py` L1372–1388):

| # | case_id | DV sequence | row labels | expected Cmin @ Tmin | expected Ctrough (tau 3 h) |
| --- | --- | --- | --- | --- | --- |
| 1 | `pharmpy-5122-01-10-4-6` | 10 → 4 → 6 | 2,3,4 | 4 @ 2 | 6 |
| 2 | `pharmpy-5122-02-10-4` | 10 → 4 | 2,3 | 4 @ 2 | null (no sample at tau) |
| 3 | `pharmpy-5122-03-10-6-4` | 10 → 6 → 4 | 2,3,4 | 4 @ 3 | 4 |
| 4 | `pharmpy-5122-04-3-6-10` | 3 → 6 → 10 | 2,3,4 | null @ null | 10 |
| 5 | `pharmpy-5122-05-10-4-4-tie` | 10 → 4 → 4 | 2,3,4 | 4 @ 2 | 4 |
| 6 | `pharmpy-5122-06-2-10-6` | 2 → 10 → 6 | 2,3,4 | 6 @ 3 | 6 |

The first three rows are the sequences directly reproduced in the #5122 audit
(pharmpy returned `6.0 @ 3.0`, `NaN`, `4.0 @ 3.0`); rows 5–6 record the
result of the same mechanism (1-based label = position + 1 drops the row right
after Cmax) as noted in each case's `note`. These cases are a reusable test
asset for any pharmacometric library, not a claim of being the first to define
Cmin.

---

## 8. Limitations

* Only observed-data summary metrics are covered; compartmental modelling,
  steady-state accumulation, partial AUC, interpolation and dosing-history
  handling (multiple doses / dose IDs) are out of scope for v0.2.1.
* The definitions encode one explicit convention each (e.g. first reach on ties,
  linear fallback at zero endpoints for log-linear AUC). Software that uses a
  different but stated convention will get a FAIL/WARN that names the convention.
* Unit parsing covers the listed strings only; other spellings must be converted
  by the caller.
* pk-audit does not check the software's source code or its intent — only the
  numbers it prints for the case you supply.

---

## Version history

| Version | Time (KST) | Change |
| --- | --- | --- |
| v0.1.0 | 2026-12-29 21:50 KST | Initial local draft — rules PK-01 … PK-06, golden suite `cmin_tmin` (6 Pharmpy #5122 boundary cases + Cmin vs Ctrough), CLI (`demo` / `check` / `rules`), pytest suite |
| v0.2.0 | 2026-12-30 18:44 KST | ICRA 4-pillar numeric verifier `pk_audit/icra.py` (Bateman stable + mpmath references + R14 mutation suite); no rule code changed |
| v0.2.1 | 2026-12-30 22:50 KST | PK-04 errata — log-linear AUC near-equal cancellation fixed (`_loglinear_mean`, `math.log1p`; up to ~50% error at one ulp removed); 5-fixture regression + Hypothesis/mpmath precision tests |

**업데이트: 2026-12-30 22:50 KST**
