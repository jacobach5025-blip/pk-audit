# pk-audit — independent numerical verification of pharmacokinetic summary metrics (v0.1.0)

**업데이트: 2026-12-29 21:50 KST** · Version 0.1.0 · MIT License · Author: Gilboda (@gilboda1)

`pk-audit` is a small, local, deterministic checker that recomputes pharmacokinetic summary metrics from raw observations — **Cmax/Tmax, Cmin/Tmin, Ctrough, AUC (linear and log-linear), BLQ substitution, tau boundaries and unit dimensions** — and compares them with the numbers a case supplies (the output of the software under audit and/or golden expected values). It ships **6 rules (PK-01 … PK-06)** and a **reusable golden boundary suite** (`golden_cases/cmin_tmin.json`, 6 cases from pharmpy/pharmpy#5122, including the `Cmin` vs `Ctrough` distinction).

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

## Install and run

```bash
pip install -e .                          # Python >= 3.9; runtime deps: numpy, pandas (stdlib otherwise)
python -m pk_audit demo                   # golden suite + rule control/counterexample self-test
python -m pk_audit check case.json        # audit one case (or the golden suite file)
python -m pk_audit rules                  # print the rule catalogue
```

After installation the `pk-audit` console command is equivalent to `python -m pk_audit`.

### CLI

| Command | What it does | Exit code |
| --- | --- | --- |
| `pk-audit demo [--out md] [--json json] [--quiet]` | Golden boundary cases (6) under 4 row-label schemes + one control and counterexample(s) per rule + one convention WARN example | 0 when the self-test is green, 1 otherwise |
| `pk-audit check CASE.json [--out md] [--json json] [--quiet]` | Runs the applicable rules on a case object (`pk-audit.case/0.1`) or a golden suite file and prints a Markdown audit report | 0 = no FAIL, 1 = at least one FAIL, 2 = input error |
| `pk-audit rules` | Prints the rule catalogue | 0 |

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
├── pyproject.toml                    # package metadata (name pk-audit, version 0.1.0, MIT)
├── LICENSE                           # MIT
├── README.md                         # this file (English + 한국어 한눈 요약)
├── golden_cases/
│   └── cmin_tmin.json                # 6 boundary cases (pharmpy #5122) + Cmin vs Ctrough — pk-audit.golden/0.1
├── pk_audit/
│   ├── __init__.py                   # public API
│   ├── __main__.py                   # python -m pk_audit
│   ├── rules.py                      # computations + PK-01 … PK-06 + case runner (applicable_rules, run_case)
│   ├── golden.py                     # golden-suite loader + label-invariance runner
│   ├── synth.py                      # rule controls + injected counterexamples + WARN example
│   ├── report.py                     # Markdown + JSON renderers
│   └── cli.py                        # demo / check / rules
├── tests/
│   └── test_pk_audit.py              # pytest suite (computations, rules, golden, CLI, stamps)
├── examples/
│   ├── demo_output.md                # actual output of `pk-audit demo`
│   ├── demo_output.json              # machine-readable payload of the same run
│   └── sample_case_pharmpy_5122.json # `check` input: pharmpy 2.4.0 output for 10→4→6 (PK-01 FAIL)
└── docs/
    └── SPEC.md                       # definitions, boundary conditions, decision table, tolerances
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
python -m pytest -q          # 83 passed at v0.1.0
```

Tests cover every core computation (Cmax/Tmax ties, the six Cmin/Tmin boundary sequences, label invariance, Ctrough at/off tau, AUC linear/log-linear and fallback), the golden suite, PASS/FAIL/WARN paths of all six rules (including the pharmpy #5122 counterexample and the Tmin tie trap), the CLI exit codes and the update stamps.

## Limitations (what a PASS does not mean)

* Only observed-data summary metrics are covered. Compartmental modelling, steady-state accumulation, partial AUC, interpolation and multi-dose (dose-ID) handling are out of scope for v0.1.0.
* The definitions encode one explicit convention each; software that uses another stated convention will receive a FAIL/WARN naming the convention.
* Unit parsing accepts only the listed spellings (see `docs/SPEC.md` §3.7).
* `FAIL` describes a numeric inconsistency, not intent or authorship. A `PASS` on a case says nothing about the software's other functions or datasets.

## License

MIT — see [`LICENSE`](LICENSE).

---

## 한국어 한눈 요약

**업데이트: 2026-12-29 21:50 KST**

* **무엇**: 약동학 요약 지표를 원시 관측값(시간·농도)에서 **독립 재계산**해, 소프트웨어가 보고한 값(`reported`)이나 골든 기대값(`expected`)과 비교하는 로컬 전용 결정론적 검증 도구(`v0.1.0`, 의존성 `numpy`·`pandas` + 표준 라이브러리, 선택 `pytest`).
* **왜**: 2026-12-29 `pharmpy/pharmpy#5122` 읽기 전용 감사에서 `get_concentration_parameters_from_data()`가 `idxmax()` **행 라벨**과 `GroupBy.indices` **행 위치**를 비교해 Cmax 다음 관측을 버리는 결함이 재현됐다(`10→4→6` → 6 @ 3, `10→4` → NaN, 행 라벨 0/1/10 → 4/6/NaN). 선행 도구(`PKNCA` 등)를 존중하며 "최초"를 주장하지 않고, **여러 라이브러리에 재사용 가능한 독립 경계조건 시험 자료(golden cases) + 명시적 약학적 계산 정의(spec)**에 기여를 둔다.
* **6개 규칙**:
  * **PK-01** `Cmin`/`Tmin` — 첫 Cmax **이후** 최저, 시간 정렬 **위치** 기준, 동점은 **최초 도달**, Cmax 뒤 관측이 없으면 `null`.
  * **PK-02** `Cmin` vs `Ctrough` — Ctrough는 투여 간격 끝(`TAD == tau`) 관측값. `10→4→6`(tau 3 h)이면 Cmin=4@2, Ctrough=6@3으로 **다름**. tau에 샘플이 없으면 `null`.
  * **PK-03** `Cmax`/`Tmax` — 최대 관측값과 **최초** 관측 시점, Tmax는 관측 시각이어야 함.
  * **PK-04** `AUC` — 선형 사다리꼴 vs 로그선형 구간(양 끝점 > 0일 때만 로그식, 0 끝점은 선형 폴백 → WARN), 시간은 엄격 증가, 농도 ≥ 0.
  * **PK-05** `BLQ` — `null`로 표기, `zero` / `lloq_half`(LLOQ/2) / `drop` 정책을 **명시**해야 하며 선언된 정책으로 재계산해 일치해야 함. 미선언은 FAIL.
  * **PK-06** `tau` 경계·단위 차원 — 인식 단위, `tau > 0`, `0 ≤ TAD ≤ tau`, `reported_units` 환산(`mg/L` 수치를 `ng/mL`로 라벨한 1000× 오류 진단).
* **골든 스위트** `golden_cases/cmin_tmin.json`: Pharmpy #5122 경계사례 6종(`10→4→6`, `10→4`, `10→6→4`, `3→6→10`, `10→4→4` 동점, `2→10→6`) + `Cmin`/`Ctrough` 분리. 각 케이스를 행 라벨 0/1/10-based로 다시 돌려도 결과가 같아야 한다(라벨 불변성).
* **실행 3줄**:
  ```bash
  pip install -e .
  python -m pk_audit demo
  python -m pk_audit check case.json
  ```
* **데모**: `demo`는 외부 프로젝트 감사가 아니라 **검출기 자기검증** — 골든 6/6 PASS·라벨 불변 6/6, 규칙별 정상(대조) 6/6 PASS, 주입 반례 12/12 FAIL 검출(PK-01 반례는 pharmpy 2.4.0의 실제 출력 6.0 @ 3.0), 규약 WARN 예시 1/1. 실제 출력은 `examples/demo_output.md`.
* **정직한 한계**: PASS는 "이 검사들이 걸리지 않았다"는 뜻일 뿐 소프트웨어 전체의 정확성 증명이 아니고, FAIL은 수치 불일치이지 의도에 대한 판정이 아니다. 구획 모형·정상상태·부분 AUC·다회 투여는 v0.1.0 범위 밖이다.
* **라이선스**: MIT. (로컬 초안 — GitHub 저장소 생성·push 없음.)
