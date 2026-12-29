# pk-audit v0.1.0 — demo self-test

**업데이트: 2026-12-29 21:51 KST** · version 0.1.0 · MIT License · Gilboda (@gilboda1)

Deterministic self-test of the reference implementation: six golden boundary cases (pharmpy/pharmpy#5122) re-run under four row-label schemes, plus one control and injected counterexamples for every rule PK-01 … PK-06. It is not an audit of any external project.

## Summary

| Item | Result |
| --- | --- |
| Golden boundary cases (cmin_tmin) | 6 / 6 PASS |
| Row-label invariance (as-given / 0- / 1- / 10-based) | 6 / 6 invariant |
| Rule controls (PK-01 … PK-06) | 6 / 6 PASS |
| Injected counterexamples detected | 12 / 12 as expected (FAIL) |
| Convention WARN example | 1 / 1 WARN |
| **Overall** | **OK** |

## A. Golden boundary cases — Cmin/Tmin vs Ctrough

**Suite:** `golden_cases/cmin_tmin.json` — Pharmpy #5122 boundary cases — Cmin/Tmin vs Ctrough (label-invariant)

**Source:** pharmpy/pharmpy#5122 — get_concentration_parameters_from_data() compares idxmax() index labels with GroupBy.indices row positions; pharmpy-core 2.4.0 / main@adadf551e3

**Conventions (explicit):**
- `Cmax`: maximum observed concentration
- `Tmax`: sampling time of the first occurrence of Cmax
- `Cmin`: minimum observed concentration strictly after the first occurrence of Cmax (time-ordered positions); first reach on ties; null if no observation follows Cmax
- `Tmin`: sampling time of Cmin; null when Cmin is null
- `Ctrough`: observed concentration at the end of the dosing interval, TAD == tau; null when no sample lies at tau
- `index_labels`: row labels carried by the source dataset; Pharmpy add_time_after_dose() assigns 1..N so the dose row is 1 and observations are 2,3,4. Labels must never change Cmin/Tmin.
- `time_unit`: h
- `conc_unit`: mg/L
- `dose_time`: 0.0

| # | case_id | DV sequence | row labels | independent Cmax @ Tmax | independent Cmin @ Tmin | expected Cmin @ Tmin | independent Ctrough @ tau | expected Ctrough | label invariance (as-given / 0 / 1 / 10) | status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | `pharmpy-5122-01-10-4-6` | 10.0 → 4.0 → 6.0 | 2,3,4 | 10.0 @ 1.0 | 4.0 @ 2.0 | 4.0 @ 2.0 | 6.0 | 6.0 | 4.0 @ 2.0 (all 4 schemes) | **PASS** |
| 2 | `pharmpy-5122-02-10-4` | 10.0 → 4.0 | 2,3 | 10.0 @ 1.0 | 4.0 @ 2.0 | 4.0 @ 2.0 | null | null | 4.0 @ 2.0 (all 4 schemes) | **PASS** |
| 3 | `pharmpy-5122-03-10-6-4` | 10.0 → 6.0 → 4.0 | 2,3,4 | 10.0 @ 1.0 | 4.0 @ 3.0 | 4.0 @ 3.0 | 4.0 | 4.0 | 4.0 @ 3.0 (all 4 schemes) | **PASS** |
| 4 | `pharmpy-5122-04-3-6-10` | 3.0 → 6.0 → 10.0 | 2,3,4 | 10.0 @ 3.0 | null @ null | null @ null | 10.0 | 10.0 | null @ null (all 4 schemes) | **PASS** |
| 5 | `pharmpy-5122-05-10-4-4-tie` | 10.0 → 4.0 → 4.0 | 2,3,4 | 10.0 @ 1.0 | 4.0 @ 2.0 | 4.0 @ 2.0 | 4.0 | 4.0 | 4.0 @ 2.0 (all 4 schemes) | **PASS** |
| 6 | `pharmpy-5122-06-2-10-6` | 2.0 → 10.0 → 6.0 | 2,3,4 | 10.0 @ 2.0 | 6.0 @ 3.0 | 6.0 @ 3.0 | 6.0 | 6.0 | 6.0 @ 3.0 (all 4 schemes) | **PASS** |

**Case notes**

- **`pharmpy-5122-01-10-4-6`** (10.0 → 4.0 → 6.0, tau = 3.0): 1-based labels (dose row = 1, observations = 2,3,4). Cmin is 4 at TAD 2; the interval end at TAD 3 is 6, so Ctrough = 6 differs from Cmin. Pharmpy 2.4.0 returned Cmin 6.0 (Tmin 3.0) — the Ctrough value — because the observation right after Cmax was dropped.
- **`pharmpy-5122-02-10-4`** (10.0 → 4.0, tau = 3.0): Two observations: the only post-Cmax point is 4 at TAD 2. tau = 3 with no sample at TAD 3, so Ctrough is undefined (null) and must not be filled with 4. Pharmpy 2.4.0 returned Cmin NaN (expected 4).
- **`pharmpy-5122-03-10-6-4`** (10.0 → 6.0 → 4.0, tau = 3.0): The last observation is the minimum, so Pharmpy 2.4.0 agrees by coincidence (4.0 @ 3.0). Cmin is also the interval-end sample, so Cmin == Ctrough == 4.
- **`pharmpy-5122-04-3-6-10`** (3.0 → 6.0 → 10.0, tau = 3.0): Monotonically increasing: Cmax is the last observation, no observation follows it, so Cmin/Tmin are undefined (null). Ctrough = 10 at TAD 3 still exists and must not be written into Cmin.
- **`pharmpy-5122-05-10-4-4-tie`** (10.0 → 4.0 → 4.0, tau = 3.0): Tie at the minimum: the first reach (TAD 2) must be reported. A Cmin-only check passes either way (4 == 4); under the #5122 label/position mechanism (1-based labels) Pharmpy 2.4.0 returns Cmin 4.0 but Tmin 3.0 — the Tmin trap (mechanism-derived, not separately run in the #5122 audit).
- **`pharmpy-5122-06-2-10-6`** (2.0 → 10.0 → 6.0, tau = 3.0): Cmax is the middle point (TAD 2); the only post-Cmax observation is 6 at TAD 3, which is also the interval end (Cmin == Ctrough == 6). Under the #5122 mechanism (1-based labels) the single post-Cmax row is dropped and Cmin comes back NaN (mechanism-derived, not separately run in the #5122 audit).

**Rule results per golden case**

| case_id | rule | status | message |
| --- | --- | --- | --- |
| `pharmpy-5122-01-10-4-6` | PK-01 | PASS | independent Cmin=4 @ Tmin=2 matches expected.Cmin, expected.Tmin |
| `pharmpy-5122-01-10-4-6` | PK-02 | PASS | Cmin=4 @ Tmin=2 and Ctrough=6 @ TAD=3 are handled as distinct fields and match expected.Ctrough |
| `pharmpy-5122-01-10-4-6` | PK-03 | PASS | independent Cmax=10 @ Tmax=1 matches expected.Cmax, expected.Tmax |
| `pharmpy-5122-01-10-4-6` | PK-06 | PASS | units recognized (mg/L, h), tau=3.0 h, TAD within [0, tau] |
| `pharmpy-5122-02-10-4` | PK-01 | PASS | independent Cmin=4 @ Tmin=2 matches expected.Cmin, expected.Tmin |
| `pharmpy-5122-02-10-4` | PK-02 | PASS | Ctrough undefined as expected (no sample at TAD=3); Cmin=4 @ Tmin=2 |
| `pharmpy-5122-02-10-4` | PK-03 | PASS | independent Cmax=10 @ Tmax=1 matches expected.Cmax, expected.Tmax |
| `pharmpy-5122-02-10-4` | PK-06 | PASS | units recognized (mg/L, h), tau=3.0 h, TAD within [0, tau] |
| `pharmpy-5122-03-10-6-4` | PK-01 | PASS | independent Cmin=4 @ Tmin=3 matches expected.Cmin, expected.Tmin |
| `pharmpy-5122-03-10-6-4` | PK-02 | PASS | Cmin=4 @ Tmin=3 and Ctrough=4 @ TAD=3 are handled as distinct fields and match expected.Ctrough |
| `pharmpy-5122-03-10-6-4` | PK-03 | PASS | independent Cmax=10 @ Tmax=1 matches expected.Cmax, expected.Tmax |
| `pharmpy-5122-03-10-6-4` | PK-06 | PASS | units recognized (mg/L, h), tau=3.0 h, TAD within [0, tau] |
| `pharmpy-5122-04-3-6-10` | PK-01 | PASS | independent Cmin=null @ Tmin=null matches expected.Cmin, expected.Tmin |
| `pharmpy-5122-04-3-6-10` | PK-02 | PASS | Cmin=null @ Tmin=null and Ctrough=10 @ TAD=3 are handled as distinct fields and match expected.Ctrough |
| `pharmpy-5122-04-3-6-10` | PK-03 | PASS | independent Cmax=10 @ Tmax=3 matches expected.Cmax, expected.Tmax |
| `pharmpy-5122-04-3-6-10` | PK-06 | PASS | units recognized (mg/L, h), tau=3.0 h, TAD within [0, tau] |
| `pharmpy-5122-05-10-4-4-tie` | PK-01 | PASS | independent Cmin=4 @ Tmin=2 matches expected.Cmin, expected.Tmin |
| `pharmpy-5122-05-10-4-4-tie` | PK-02 | PASS | Cmin=4 @ Tmin=2 and Ctrough=4 @ TAD=3 are handled as distinct fields and match expected.Ctrough |
| `pharmpy-5122-05-10-4-4-tie` | PK-03 | PASS | independent Cmax=10 @ Tmax=1 matches expected.Cmax, expected.Tmax |
| `pharmpy-5122-05-10-4-4-tie` | PK-06 | PASS | units recognized (mg/L, h), tau=3.0 h, TAD within [0, tau] |
| `pharmpy-5122-06-2-10-6` | PK-01 | PASS | independent Cmin=6 @ Tmin=3 matches expected.Cmin, expected.Tmin |
| `pharmpy-5122-06-2-10-6` | PK-02 | PASS | Cmin=6 @ Tmin=3 and Ctrough=6 @ TAD=3 are handled as distinct fields and match expected.Ctrough |
| `pharmpy-5122-06-2-10-6` | PK-03 | PASS | independent Cmax=10 @ Tmax=2 matches expected.Cmax, expected.Tmax |
| `pharmpy-5122-06-2-10-6` | PK-06 | PASS | units recognized (mg/L, h), tau=3.0 h, TAD within [0, tau] |

## B. Rule self-test — control vs injected counterexample

| Rule | Case | Expected | Got | Outcome | Message |
| --- | --- | --- | --- | --- | --- |
| PK-01 | control `pk01-control` — Cmin 4 @ Tmin 2 reported correctly | PASS | PASS | ok | independent Cmin=4 @ Tmin=2 matches reported.Cmin, reported.Tmin |
| PK-02 | control `pk02-control` — Cmin 4 @ 2 and Ctrough 6 @ 3 kept as separate fields | PASS | PASS | ok | Cmin=4 @ Tmin=2 and Ctrough=6 @ TAD=3 are handled as distinct fields and match reported.Ctrough |
| PK-03 | control `pk03-control` — Cmax 10 tie → Tmax 2 (first occurrence) | PASS | PASS | ok | independent Cmax=10 @ Tmax=2 matches reported.Cmax, reported.Tmax |
| PK-04 | control `pk04-control` — AUC_linear and AUC_loglinear both reported correctly (10→5→2.5) | PASS | PASS | ok | independent AUC_linear=11.25, AUC_loglinear=10.82021281 match reported.AUC_linear, reported.AUC_loglinear |
| PK-05 | control `pk05-control` — BLQ → LLOQ/2 = 0.25 declared and reproduced | PASS | PASS | ok | BLQ policy 'lloq_half' (1 value(s)) reproduces reported.AUC_linear, reported.Cmin, reported.Tmin |
| PK-06 | control `pk06-control` — ng/mL reported values convert to the mg/L input units (×1000) | PASS | PASS | ok | units recognized (mg/L, h), tau=3.0 h, TAD within [0, tau]; reported values in ng/mL/h convert consistently |
| PK-01 | counterexample `pk01-ce-pharmpy` — Cmin read from the row after the dropped post-Cmax observation (pharmpy #5122: index label vs row position) | FAIL | FAIL | detected | Cmin/Tmin mismatch — reported.Cmin=6 vs independent 4; reported.Tmin=3 vs independent 2 |
| PK-01 | counterexample `pk01-ce-tie` — first Tmin tie choose last occurrence — Cmin value matches, only Tmin betrays it | FAIL | FAIL | detected | Cmin/Tmin mismatch — reported.Tmin=3 vs independent 2 |
| PK-02 | counterexample `pk02-ce-conflated` — Cmin and Ctrough conflated — Cmin filled with the last sample | FAIL | FAIL | detected | Cmin and Ctrough conflated — reported Cmin == reported Ctrough == 6 while independent Cmin=4 @ 2 and Ctrough=6 @ TAD 3 differ |
| PK-02 | counterexample `pk02-ce-no-sample-at-tau` — Ctrough filled with the last observation when no sample lies at TAD == tau | FAIL | FAIL | detected | Ctrough mismatch — reported.Ctrough=4 vs independent Ctrough=null — no observation lies at TAD == tau, so Ctrough is undefined |
| PK-03 | counterexample `pk03-ce-tie-last` — tie broken to the last occurrence instead of the first | FAIL | FAIL | detected | Cmax/Tmax mismatch — reported.Tmax=3 vs independent 2 |
| PK-03 | counterexample `pk03-ce-interpolated` — Tmax taken from an interpolated curve instead of an observation | FAIL | FAIL | detected | Cmax/Tmax mismatch — reported.Tmax=2.5 vs independent 2 — Tmax 2.5 is not an observed sampling time ([1.0, 2.0, 3.0, 4.0]) |
| PK-04 | counterexample `pk04-ce-method-swap` — AUC method mislabelled — the log-linear number is reported as linear | FAIL | FAIL | detected | AUC mismatch — reported.AUC_linear=10.82021281 vs independent 11.25 — target equals the log-linear value (10.82021281), not the declared method (11.25) |
| PK-04 | counterexample `pk04-ce-duplicate-time` — duplicate observation time breaks the trapezoidal segment definition | FAIL | FAIL | detected | invalid AUC input: duplicate observation times |
| PK-05 | counterexample `pk05-ce-wrong-policy` — BLQ substituted with 0 although the policy says LLOQ/2 | FAIL | FAIL | detected | BLQ recomputation mismatch — reported.AUC_linear=7 vs independent 7.25; reported.Cmin=0 vs independent 0.25 — target matches policy 'zero' (7), not the declared 'lloq_half' (7.25) |
| PK-05 | counterexample `pk05-ce-no-policy` — BLQ handling rule not stated | FAIL | FAIL | detected | BLQ values present (1 of 3) but blq_policy is None — declare one of zero / lloq_half / drop |
| PK-06 | counterexample `pk06-ce-unit-label` — unit label off by 1000× (mg/L numbers reported as ng/mL) | FAIL | FAIL | detected | unit label mismatch — reported Cmax=10 ng/mL converts to 0.01 mg/L but the independent value is 10 mg/L (the printed number equals the input-unit value — unit label off by a factor of 1000) |
| PK-06 | counterexample `pk06-ce-beyond-tau` — sample time beyond the dosing interval (TAD 4 > tau 3) | FAIL | FAIL | detected | observation(s) at TAD [4.0] exceed tau=3.0 h — outside the dosing interval |

## C. Convention WARN example

| Rule | Case | Expected | Got | Message |
| --- | --- | --- | --- | --- |
| PK-04 | `pk04-warn-zero-endpoint` — log-linear AUC with a zero endpoint (linear fallback on the last segment) | WARN | WARN | AUC matches, but reported.AUC_loglinear matches the convention with a linear fallback on 1 zero-endpoint segment(s) (state the fallback convention explicitly) |

_AUC_loglinear = 9.713475204 uses a linear fallback on 1 zero-endpoint segment(s); matches the convention → WARN_

## D. Rule catalogue (short form)

| Rule | Title |
| --- | --- |
| **PK-01** | Cmin / Tmin — minimum observed concentration strictly after the first Cmax |
| **PK-02** | Cmin vs Ctrough — the minimum after Cmax is not the end-of-interval sample |
| **PK-03** | Cmax / Tmax — maximum observed concentration and its first sampling time |
| **PK-04** | AUC — linear vs log-linear trapezoidal segments |
| **PK-05** | BLQ handling — an explicit policy (zero / LLOQ/2 / drop) is required |
| **PK-06** | tau boundaries and unit dimensions |

**업데이트: 2026-12-29 21:51 KST**
