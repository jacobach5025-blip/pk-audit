"""Synthetic control / counterexample cases for the pk-audit rule self-test.

Each rule PK-01 … PK-06 gets a control case (a reported value that equals the
independent recomputation → PASS) and one or more counterexamples (one
documented defect injected → FAIL).  The PK-01 counterexample is the actual
pharmpy-core 2.4.0 output from pharmpy/pharmpy#5122.  All numbers are computed
with the same reference functions the rules use, so the cases cannot drift.
"""

from __future__ import annotations

from typing import Any, Dict, List

from . import rules

UNITS = {"time_unit": "h", "conc_unit": "mg/L"}


def _case(case_id: str, title: str, inp: Dict[str, Any], reported: Dict[str, Any]) -> Dict[str, Any]:
    return {"case_id": case_id, "title": title, "input": inp, "reported": reported}


def _input(time, conc, tau=None, labels=None, **extra) -> Dict[str, Any]:
    d: Dict[str, Any] = {"time": list(time), "conc": list(conc), "dose_time": 0.0, **UNITS}
    if labels is not None:
        d["index_labels"] = list(labels)
    if tau is not None:
        d["tau"] = float(tau)
    d.update(extra)
    return d


def build_rule_self_test() -> List[Dict[str, Any]]:
    """Control + counterexample cases for every rule, in catalog order."""
    entries: List[Dict[str, Any]] = []

    # ------------------------------------------------------------------ PK-01
    inp01 = _input([1, 2, 3], [10, 4, 6], tau=3, labels=[2, 3, 4])
    entries.append(
        {
            "rule_id": "PK-01",
            "control": {
                "case": _case("pk01-control", "Cmin 4 @ Tmin 2 reported correctly", inp01, {"Cmin": 4.0, "Tmin": 2.0}),
                "expected_status": rules.STATUS_PASS,
            },
            "counterexamples": [
                {
                    "case": _case(
                        "pk01-ce-pharmpy",
                        "pharmpy-core 2.4.0 output for 10→4→6 (Cmin 6.0, Tmin 3.0)",
                        inp01,
                        {"Cmin": 6.0, "Tmin": 3.0},
                    ),
                    "injected": "Cmin read from the row after the dropped post-Cmax observation (pharmpy #5122: index label vs row position)",
                    "expected_status": rules.STATUS_FAIL,
                },
                {
                    "case": _case(
                        "pk01-ce-tie",
                        "minimum tie broken to the last occurrence (10→4→4 → Tmin 3)",
                        _input([1, 2, 3], [10, 4, 4], tau=3, labels=[2, 3, 4]),
                        {"Cmin": 4.0, "Tmin": 3.0},
                    ),
                    "injected": "first Tmin tie choose last occurrence — Cmin value matches, only Tmin betrays it",
                    "expected_status": rules.STATUS_FAIL,
                },
            ],
        }
    )

    # ------------------------------------------------------------------ PK-02
    inp02 = _input([1, 2, 3], [10, 4, 6], tau=3, labels=[2, 3, 4])
    entries.append(
        {
            "rule_id": "PK-02",
            "control": {
                "case": _case(
                    "pk02-control",
                    "Cmin 4 @ 2 and Ctrough 6 @ 3 kept as separate fields",
                    inp02,
                    {"Cmin": 4.0, "Tmin": 2.0, "Ctrough": 6.0},
                ),
                "expected_status": rules.STATUS_PASS,
            },
            "counterexamples": [
                {
                    "case": _case(
                        "pk02-ce-conflated",
                        "Cmin reported as the interval-end value (6.0 @ 3) while Ctrough = 6",
                        inp02,
                        {"Cmin": 6.0, "Tmin": 3.0, "Ctrough": 6.0},
                    ),
                    "injected": "Cmin and Ctrough conflated — Cmin filled with the last sample",
                    "expected_status": rules.STATUS_FAIL,
                },
                {
                    "case": _case(
                        "pk02-ce-no-sample-at-tau",
                        "Ctrough reported as 4 although tau = 4 h was never sampled",
                        _input([1, 2], [10, 4], tau=4, labels=[2, 3]),
                        {"Ctrough": 4.0},
                    ),
                    "injected": "Ctrough filled with the last observation when no sample lies at TAD == tau",
                    "expected_status": rules.STATUS_FAIL,
                },
            ],
        }
    )

    # ------------------------------------------------------------------ PK-03
    inp03 = _input([1, 2, 3, 4], [5, 10, 10, 4], tau=4, labels=[2, 3, 4, 5])
    entries.append(
        {
            "rule_id": "PK-03",
            "control": {
                "case": _case("pk03-control", "Cmax 10 tie → Tmax 2 (first occurrence)", inp03, {"Cmax": 10.0, "Tmax": 2.0}),
                "expected_status": rules.STATUS_PASS,
            },
            "counterexamples": [
                {
                    "case": _case(
                        "pk03-ce-tie-last",
                        "Cmax 10 tie → Tmax 3 (last occurrence)",
                        inp03,
                        {"Cmax": 10.0, "Tmax": 3.0},
                    ),
                    "injected": "tie broken to the last occurrence instead of the first",
                    "expected_status": rules.STATUS_FAIL,
                },
                {
                    "case": _case(
                        "pk03-ce-interpolated",
                        "Tmax 2.5 not an observed sampling time",
                        inp03,
                        {"Cmax": 10.0, "Tmax": 2.5},
                    ),
                    "injected": "Tmax taken from an interpolated curve instead of an observation",
                    "expected_status": rules.STATUS_FAIL,
                },
            ],
        }
    )

    # ------------------------------------------------------------------ PK-04
    t04, c04 = [0.0, 1.0, 2.0], [10.0, 5.0, 2.5]
    lin04 = rules.auc_linear(t04, c04)
    ll04, _ = rules.auc_loglinear(t04, c04)
    inp04 = _input(t04, c04, tau=2)
    entries.append(
        {
            "rule_id": "PK-04",
            "control": {
                "case": _case(
                    "pk04-control",
                    "AUC_linear and AUC_loglinear both reported correctly (10→5→2.5)",
                    inp04,
                    {"AUC_linear": lin04, "AUC_loglinear": ll04},
                ),
                "expected_status": rules.STATUS_PASS,
            },
            "counterexamples": [
                {
                    "case": _case(
                        "pk04-ce-method-swap",
                        "log-linear value reported under the AUC_linear label",
                        inp04,
                        {"AUC_linear": ll04},
                    ),
                    "injected": "AUC method mislabelled — the log-linear number is reported as linear",
                    "expected_status": rules.STATUS_FAIL,
                },
                {
                    "case": _case(
                        "pk04-ce-duplicate-time",
                        "duplicate sampling time (1, 1, 2) — trapezoid undefined",
                        _input([1, 1, 2], [10, 5, 2.5], tau=2),
                        {"AUC_linear": 5.0},
                    ),
                    "injected": "duplicate observation time breaks the trapezoidal segment definition",
                    "expected_status": rules.STATUS_FAIL,
                },
            ],
        }
    )

    # ------------------------------------------------------------------ PK-05
    t05, raw05 = [1.0, 2.0, 3.0], [10.0, None, 4.0]
    inp05 = _input(t05, raw05, tau=3, lloq=0.5, blq_policy="lloq_half")
    res05 = rules.resolve_blq(inp05)[1]
    auc05 = rules.auc_linear(t05, res05)
    cmin05, tmin05 = rules.cmin_tmin(t05, res05)
    entries.append(
        {
            "rule_id": "PK-05",
            "control": {
                "case": _case(
                    "pk05-control",
                    "BLQ → LLOQ/2 = 0.25 declared and reproduced",
                    inp05,
                    {"AUC_linear": auc05, "Cmin": cmin05, "Tmin": tmin05},
                ),
                "expected_status": rules.STATUS_PASS,
            },
            "counterexamples": [
                {
                    "case": _case(
                        "pk05-ce-wrong-policy",
                        "lloq_half declared but numbers computed with zero substitution",
                        inp05,
                        {"AUC_linear": 7.0, "Cmin": 0.0, "Tmin": 2.0},
                    ),
                    "injected": "BLQ substituted with 0 although the policy says LLOQ/2",
                    "expected_status": rules.STATUS_FAIL,
                },
                {
                    "case": _case(
                        "pk05-ce-no-policy",
                        "BLQ present with no blq_policy declared",
                        _input(t05, raw05, tau=3, lloq=0.5),
                        {"AUC_linear": 7.25},
                    ),
                    "injected": "BLQ handling rule not stated",
                    "expected_status": rules.STATUS_FAIL,
                },
            ],
        }
    )

    # ------------------------------------------------------------------ PK-06
    inp06 = _input([1, 2, 3], [10, 4, 6], tau=3, labels=[2, 3, 4])
    entries.append(
        {
            "rule_id": "PK-06",
            "control": {
                "case": _case(
                    "pk06-control",
                    "ng/mL reported values convert to the mg/L input units (×1000)",
                    inp06,
                    {
                        "Cmax": 10000.0,
                        "Cmin": 4000.0,
                        "reported_units": {"conc_unit": "ng/mL", "time_unit": "h"},
                    },
                ),
                "expected_status": rules.STATUS_PASS,
            },
            "counterexamples": [
                {
                    "case": _case(
                        "pk06-ce-unit-label",
                        "mg/L numbers labelled ng/mL (Cmax 10 ng/mL = 0.01 mg/L vs 10 mg/L)",
                        inp06,
                        {
                            "Cmax": 10.0,
                            "Cmin": 4.0,
                            "reported_units": {"conc_unit": "ng/mL", "time_unit": "h"},
                        },
                    ),
                    "injected": "unit label off by 1000× (mg/L numbers reported as ng/mL)",
                    "expected_status": rules.STATUS_FAIL,
                },
                {
                    "case": _case(
                        "pk06-ce-beyond-tau",
                        "observation at TAD 4 h reported inside a tau = 3 h interval",
                        _input([1, 2, 4], [10, 4, 6], tau=3),
                        {"Cmin": 4.0, "Tmin": 2.0},
                    ),
                    "injected": "sample time beyond the dosing interval (TAD 4 > tau 3)",
                    "expected_status": rules.STATUS_FAIL,
                },
            ],
        }
    )

    return entries


def build_warn_example() -> Dict[str, Any]:
    """A convention-dependent case that must come back WARN (not PASS/FAIL)."""
    t, c = [0.0, 1.0, 2.0], [10.0, 5.0, 0.0]
    ll, fb = rules.auc_loglinear(t, c)
    return {
        "rule_id": "PK-04",
        "case": _case(
            "pk04-warn-zero-endpoint",
            "log-linear AUC with a zero endpoint (linear fallback on the last segment)",
            _input(t, c, tau=2),
            {"AUC_loglinear": ll},
        ),
        "expected_status": rules.STATUS_WARN,
        "note": f"AUC_loglinear = {ll:.10g} uses a linear fallback on {len(fb)} zero-endpoint segment(s); matches the convention → WARN",
    }


__all__ = ["build_rule_self_test", "build_warn_example"]
