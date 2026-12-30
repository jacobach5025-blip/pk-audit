"""Tests for pk-audit v0.2.1 — computations, rules PK-01 … PK-06, golden suite, CLI."""

from __future__ import annotations

import json
import math
import re
from pathlib import Path

import pytest

import pk_audit
from pk_audit import cli, golden, report, rules, synth

ROOT = Path(__file__).resolve().parent.parent
UNITS = {"time_unit": "h", "conc_unit": "mg/L"}


def _inp(time, conc, tau=3.0, labels=None, **extra):
    d = {"time": list(time), "conc": list(conc), "dose_time": 0.0, **UNITS}
    if tau is not None:
        d["tau"] = tau
    if labels is not None:
        d["index_labels"] = list(labels)
    d.update(extra)
    return d


# --------------------------------------------------------------------------- #
# Core computations
# --------------------------------------------------------------------------- #


def test_cmax_tmax_basic():
    assert rules.cmax_tmax([1, 2, 3], [10, 4, 6]) == (10.0, 1.0)


def test_cmax_tmax_tie_returns_first():
    assert rules.cmax_tmax([1, 2, 3, 4], [5, 10, 10, 4]) == (10.0, 2.0)


def test_cmax_tmax_sorts_by_time():
    # rows supplied out of time order: (t=3, 3), (t=1, 7), (t=2, 9)
    assert rules.cmax_tmax([3, 1, 2], [3, 7, 9]) == (9.0, 2.0)


@pytest.mark.parametrize(
    "conc, expected",
    [
        ([10, 4, 6], (4.0, 2.0)),
        ([10, 4], (4.0, 2.0)),
        ([10, 6, 4], (4.0, 3.0)),
        ([3, 6, 10], (None, None)),
        ([10, 4, 4], (4.0, 2.0)),
        ([2, 10, 6], (6.0, 3.0)),
    ],
)
def test_cmin_tmin_pharmpy_boundary_sequences(conc, expected):
    time = list(range(1, len(conc) + 1))
    assert rules.cmin_tmin(time, conc) == expected


def test_cmin_tmin_monotone_increase_is_none():
    assert rules.cmin_tmin([1, 2, 3], [3, 6, 10]) == (None, None)


def test_cmin_tmin_tie_first_reach():
    assert rules.cmin_tmin([1, 2, 3], [10, 4, 4]) == (4.0, 2.0)


def test_cmin_tmin_max_tie_uses_first_max():
    # first Cmax at t=2; observations after it: 10 @ t=3 and 4 @ t=4 → Cmin 4 @ 4
    assert rules.cmin_tmin([1, 2, 3, 4], [5, 10, 10, 4]) == (4.0, 4.0)


def test_cmin_tmin_ignores_index_labels():
    t, c = [1, 2, 3], [10, 4, 6]
    values = {rules.cmin_tmin(t, c, labs) for labs in ([2, 3, 4], [0, 1, 2], [1, 2, 3], [10, 11, 12])}
    assert values == {(4.0, 2.0)}


def test_cmin_tmin_single_observation_undefined():
    assert rules.cmin_tmin([1], [10]) == (None, None)


def test_ctrough_at_tau():
    assert rules.ctrough([1, 2, 3], [10, 4, 6], tau=3.0) == 6.0


def test_ctrough_none_without_sample_at_tau():
    assert rules.ctrough([1, 2], [10, 4], tau=3.0) is None


def test_ctrough_respects_dose_time():
    # absolute times 11,12,13 with dose at 10 → TAD 1,2,3; tau 3 → sample at 13
    assert rules.ctrough([11, 12, 13], [10, 4, 6], tau=3.0, dose_time=10.0) == 6.0


def test_ctrough_last_duplicate_at_tau():
    assert rules.ctrough([1, 3, 3], [10, 4, 5], tau=3.0) == 5.0


def test_auc_linear_known():
    assert rules.auc_linear([1, 2, 3], [10, 4, 6]) == pytest.approx(0.5 * 14 + 0.5 * 10)
    assert rules.auc_linear([0, 1, 2], [10, 5, 2.5]) == pytest.approx(11.25)


def test_auc_loglinear_known():
    val, fb = rules.auc_loglinear([0, 1, 2], [10, 5, 2.5])
    assert fb == []
    assert val == pytest.approx(5 / math.log(2) + 2.5 / math.log(2), rel=1e-12)


def test_auc_loglinear_equal_endpoints_rectangle():
    val, fb = rules.auc_loglinear([0, 2], [4, 4])
    assert fb == []
    assert val == pytest.approx(8.0)


def test_auc_loglinear_zero_endpoint_fallback():
    val, fb = rules.auc_loglinear([0, 1, 2], [10, 5, 0])
    assert len(fb) == 1
    assert fb[0]["t1"] == 1.0 and fb[0]["c2"] == 0.0
    assert val == pytest.approx(5 / math.log(2) + 2.5)


def test_auc_loglinear_negative_raises():
    with pytest.raises(ValueError):
        rules.auc_loglinear([0, 1], [10, -1])


def test_auc_duplicate_time_raises():
    with pytest.raises(ValueError):
        rules.auc_linear([1, 1, 2], [10, 5, 2.5])


def test_validate_series_issues():
    issues = rules.validate_series([1, 1, 2], [10, -1, 2])
    text = " ".join(issues)
    assert "duplicate" in text
    assert ">= 0" in text
    assert rules.validate_series([1, 2, 3], [10, 4, 6]) == []


def test_resolve_blq_policies():
    base = {"time": [1, 2, 3], "conc": [10.0, None, 4.0], "lloq": 0.5}
    t, c, info = rules.resolve_blq(dict(base, blq_policy="zero"))
    assert c == [10.0, 0.0, 4.0] and info["n_blq"] == 1
    _, c, _ = rules.resolve_blq(dict(base, blq_policy="lloq_half"))
    assert c == [10.0, 0.25, 4.0]
    t, c, info = rules.resolve_blq(dict(base, blq_policy="drop"))
    assert t == [1.0, 3.0] and c == [10.0, 4.0] and info["dropped_times"] == [2.0]
    with pytest.raises(ValueError):
        rules.resolve_blq(base)


# --------------------------------------------------------------------------- #
# Golden suite
# --------------------------------------------------------------------------- #


def test_golden_suite_loads_six_cases():
    suite = golden.load_golden()
    assert suite["schema"] == "pk-audit.golden/0.1"
    assert suite["suite_id"] == "cmin_tmin"
    assert len(suite["cases"]) == 6


def test_golden_cases_have_required_fields():
    suite = golden.load_golden()
    for case in suite["cases"]:
        assert "Cmin" in case["expected"] and "Tmin" in case["expected"] and "Ctrough" in case["expected"]
        assert len(case["input"]["time"]) == len(case["input"]["conc"])
        assert case["input"]["tau"] > 0


def test_golden_suite_all_pass():
    g = golden.run_golden_suite()
    assert g["summary"] == {"cases": 6, "pass": 6, "fail": 0, "label_invariant": 6}


def test_golden_label_invariance_all():
    suite = golden.load_golden()
    for case in suite["cases"]:
        inv = golden.label_invariance(case)
        assert inv["invariant"] is True
        assert set(inv["schemes"]) == {"as_given", "zero_based", "one_based", "ten_based"}


def test_golden_case_01_cmin_vs_ctrough():
    row = golden.run_golden_suite()["rows"][0]
    assert row["computed"]["Cmin"] == 4.0 and row["computed"]["Tmin"] == 2.0
    assert row["computed"]["Ctrough"] == 6.0
    assert row["computed"]["Cmin"] != row["computed"]["Ctrough"]


def test_golden_case_02_ctrough_null():
    row = golden.run_golden_suite()["rows"][1]
    assert row["computed"]["Cmin"] == 4.0 and row["computed"]["Tmin"] == 2.0
    assert row["computed"]["Ctrough"] is None


def test_golden_case_04_cmin_null_ctrough_10():
    row = golden.run_golden_suite()["rows"][3]
    assert row["computed"]["Cmin"] is None and row["computed"]["Tmin"] is None
    assert row["computed"]["Ctrough"] == 10.0
    assert row["computed"]["Cmax"] == 10.0 and row["computed"]["Tmax"] == 3.0


def test_golden_case_05_tie_tmin_is_2():
    row = golden.run_golden_suite()["rows"][4]
    assert row["computed"]["Cmin"] == 4.0
    assert row["computed"]["Tmin"] == 2.0
    assert row["computed"]["Ctrough"] == 4.0


def test_golden_case_06_cmin_6_tmin_3():
    row = golden.run_golden_suite()["rows"][5]
    assert row["computed"]["Cmin"] == 6.0 and row["computed"]["Tmin"] == 3.0
    assert row["computed"]["Cmax"] == 10.0 and row["computed"]["Tmax"] == 2.0


# --------------------------------------------------------------------------- #
# Rule checks
# --------------------------------------------------------------------------- #


def test_pk01_counterexample_pharmpy_fail():
    case = {
        "case_id": "ce",
        "input": _inp([1, 2, 3], [10, 4, 6], labels=[2, 3, 4]),
        "reported": {"Cmin": 6.0, "Tmin": 3.0},
    }
    res = rules.evaluate_pk01(case)
    assert res.status == rules.STATUS_FAIL
    assert "reported.Cmin=6" in res.message and "independent 4" in res.message
    assert res.remediation


def test_pk01_warn_no_target():
    res = rules.evaluate_pk01({"input": _inp([1, 2, 3], [10, 4, 6])})
    assert res.status == rules.STATUS_WARN


def test_pk01_invalid_input_fail():
    res = rules.evaluate_pk01({"input": _inp([1, 1, 2], [10, 4, 6]), "reported": {"Cmin": 4.0, "Tmin": 2.0}})
    assert res.status == rules.STATUS_FAIL
    assert "duplicate" in res.message


def test_pk01_tie_trap_evidence():
    case = {
        "case_id": "tie",
        "input": _inp([1, 2, 3], [10, 4, 4], labels=[2, 3, 4]),
        "reported": {"Cmin": 4.0, "Tmin": 3.0},
    }
    res = rules.evaluate_pk01(case)
    assert res.status == rules.STATUS_FAIL
    assert "trap" in res.evidence
    assert res.evidence["ties"]["n_at_cmin_after_cmax"] == 2


def test_pk02_conflation_fail():
    case = {
        "case_id": "conflated",
        "input": _inp([1, 2, 3], [10, 4, 6]),
        "reported": {"Cmin": 6.0, "Tmin": 3.0, "Ctrough": 6.0},
    }
    res = rules.evaluate_pk02(case)
    assert res.status == rules.STATUS_FAIL
    assert res.evidence["conflation_suspected"] is True
    assert "conflated" in res.message


def test_pk02_distinct_fields_pass():
    case = {
        "case_id": "ok",
        "input": _inp([1, 2, 3], [10, 4, 6]),
        "reported": {"Cmin": 4.0, "Tmin": 2.0, "Ctrough": 6.0},
    }
    res = rules.evaluate_pk02(case)
    assert res.status == rules.STATUS_PASS


def test_pk02_ctrough_no_sample_fail():
    case = {"case_id": "x", "input": _inp([1, 2], [10, 4], tau=4.0), "reported": {"Ctrough": 4.0}}
    res = rules.evaluate_pk02(case)
    assert res.status == rules.STATUS_FAIL
    assert "no observation lies at TAD == tau" in res.message


def test_pk02_missing_tau_warn():
    res = rules.evaluate_pk02({"input": _inp([1, 2, 3], [10, 4, 6], tau=None), "reported": {"Ctrough": 6.0}})
    assert res.status == rules.STATUS_WARN


def test_pk03_tie_last_fail():
    case = {
        "case_id": "tie",
        "input": _inp([1, 2, 3, 4], [5, 10, 10, 4], tau=4.0),
        "reported": {"Cmax": 10.0, "Tmax": 3.0},
    }
    res = rules.evaluate_pk03(case)
    assert res.status == rules.STATUS_FAIL
    assert res.evidence["ties"]["n_at_cmax"] == 2


def test_pk03_non_observed_tmax_fail():
    case = {
        "case_id": "interp",
        "input": _inp([1, 2, 3, 4], [5, 10, 10, 4], tau=4.0),
        "reported": {"Cmax": 10.0, "Tmax": 2.5},
    }
    res = rules.evaluate_pk03(case)
    assert res.status == rules.STATUS_FAIL
    assert "not an observed sampling time" in res.message


def test_pk03_control_pass():
    case = {
        "case_id": "ok",
        "input": _inp([1, 2, 3, 4], [5, 10, 10, 4], tau=4.0),
        "reported": {"Cmax": 10.0, "Tmax": 2.0},
    }
    assert rules.evaluate_pk03(case).status == rules.STATUS_PASS


def test_pk04_method_swap_fail_with_diagnosis():
    t, c = [0, 1, 2], [10, 5, 2.5]
    ll, _ = rules.auc_loglinear(t, c)
    case = {"case_id": "swap", "input": _inp(t, c, tau=2.0), "reported": {"AUC_linear": ll}}
    res = rules.evaluate_pk04(case)
    assert res.status == rules.STATUS_FAIL
    assert res.evidence["mismatches"][0]["matches_other_method"] is True
    assert "log-linear" in res.message


def test_pk04_control_pass():
    t, c = [0, 1, 2], [10, 5, 2.5]
    lin = rules.auc_linear(t, c)
    ll, _ = rules.auc_loglinear(t, c)
    case = {"case_id": "ok", "input": _inp(t, c, tau=2.0), "reported": {"AUC_linear": lin, "AUC_loglinear": ll}}
    assert rules.evaluate_pk04(case).status == rules.STATUS_PASS


def test_pk04_zero_endpoint_warn():
    t, c = [0, 1, 2], [10, 5, 0]
    ll, fb = rules.auc_loglinear(t, c)
    case = {"case_id": "fb", "input": _inp(t, c, tau=2.0), "reported": {"AUC_loglinear": ll}}
    res = rules.evaluate_pk04(case)
    assert res.status == rules.STATUS_WARN
    assert len(fb) == 1


def test_pk04_generic_auc_uses_declared_method():
    t, c = [0, 1, 2], [10, 5, 2.5]
    ll, _ = rules.auc_loglinear(t, c)
    ok_case = {"input": _inp(t, c, tau=2.0, auc_method="log-linear"), "reported": {"AUC": ll}}
    assert rules.evaluate_pk04(ok_case).status == rules.STATUS_PASS
    bad_case = {"input": _inp(t, c, tau=2.0, auc_method="bogus"), "reported": {"AUC": ll}}
    assert rules.evaluate_pk04(bad_case).status == rules.STATUS_FAIL


def test_pk04_duplicate_time_fails():
    case = {"input": _inp([1, 1, 2], [10, 5, 2.5], tau=2.0), "reported": {"AUC_linear": 5.0}}
    res = rules.evaluate_pk04(case)
    assert res.status == rules.STATUS_FAIL
    assert "duplicate" in res.message


def test_pk05_no_blq_pass():
    case = {"input": _inp([1, 2, 3], [10, 4, 6]), "reported": {"AUC_linear": 11.0}}
    res = rules.evaluate_pk05(case)
    assert res.status == rules.STATUS_PASS
    assert res.evidence["applicable"] is False


def test_pk05_missing_policy_fail():
    case = {"input": _inp([1, 2, 3], [10, None, 4]), "reported": {"AUC_linear": 7.0}}
    res = rules.evaluate_pk05(case)
    assert res.status == rules.STATUS_FAIL
    assert "blq_policy" in res.message


def test_pk05_wrong_policy_diagnosis():
    case = {
        "input": _inp([1, 2, 3], [10, None, 4], lloq=0.5, blq_policy="lloq_half"),
        "reported": {"AUC_linear": 7.0},
    }
    res = rules.evaluate_pk05(case)
    assert res.status == rules.STATUS_FAIL
    assert res.evidence["mismatches"][0]["matches_alternative_policy"] == "zero"


def test_pk05_lloq_half_control_pass():
    case = {
        "input": _inp([1, 2, 3], [10, None, 4], lloq=0.5, blq_policy="lloq_half"),
        "reported": {"AUC_linear": 7.25, "Cmin": 0.25, "Tmin": 2.0},
    }
    assert rules.evaluate_pk05(case).status == rules.STATUS_PASS


def test_pk05_drop_policy():
    case = {
        "input": _inp([1, 2, 3], [10, None, 4], lloq=0.5, blq_policy="drop"),
        "reported": {"AUC_linear": 14.0, "Cmin": 4.0},
    }
    res = rules.evaluate_pk05(case)
    assert res.status == rules.STATUS_PASS
    assert res.evidence["dropped_times"] == [2.0]
    # dropped row (t=2) leaves t=[1,3] → linear AUC = (10+4)/2 * 2 = 14


def test_pk05_lloq_half_needs_lloq():
    case = {"input": _inp([1, 2, 3], [10, None, 4], blq_policy="lloq_half"), "reported": {"AUC_linear": 7.25}}
    assert rules.evaluate_pk05(case).status == rules.STATUS_FAIL


def test_pk06_unit_conversion_pass():
    case = {
        "input": _inp([1, 2, 3], [10, 4, 6], labels=[2, 3, 4]),
        "reported": {"Cmax": 10000.0, "Cmin": 4000.0, "reported_units": {"conc_unit": "ng/mL", "time_unit": "h"}},
    }
    res = rules.run_case(case, only=["PK-06"])[0]
    assert res.status == rules.STATUS_PASS
    assert "convert consistently" in res.message


def test_pk06_unit_label_fail():
    case = {
        "input": _inp([1, 2, 3], [10, 4, 6]),
        "reported": {"Cmax": 10.0, "Cmin": 4.0, "reported_units": {"conc_unit": "ng/mL", "time_unit": "h"}},
    }
    res = rules.run_case(case, only=["PK-06"])[0]
    assert res.status == rules.STATUS_FAIL
    assert "factor of 1000" in res.message


def test_pk06_observation_beyond_tau_fail():
    case = {"input": _inp([1, 2, 4], [10, 4, 6], tau=3.0), "reported": {"Cmin": 4.0, "Tmin": 2.0}}
    res = rules.evaluate_pk06(case)
    assert res.status == rules.STATUS_FAIL
    assert res.evidence["beyond_tau"] == [4.0]


def test_pk06_pre_dose_warn():
    case = {"input": _inp([-0.5, 1, 2, 3], [0.1, 10, 4, 6], tau=3.0)}
    res = rules.evaluate_pk06(case)
    assert res.status == rules.STATUS_WARN
    assert res.evidence["pre_dose"] == [-0.5]


def test_pk06_tau_missing_fail():
    case = {"input": _inp([1, 2, 3], [10, 4, 6], tau=None)}
    res = rules.evaluate_pk06(case)
    assert res.status == rules.STATUS_FAIL
    assert "tau" in res.message


def test_pk06_unrecognized_unit_fail():
    case = {"input": {"time": [1, 2], "conc": [10, 4], "tau": 2.0, "time_unit": "h", "conc_unit": "furlongs"}}
    res = rules.evaluate_pk06(case)
    assert res.status == rules.STATUS_FAIL
    assert "conc_unit" in res.message


def test_run_case_applicable_rules():
    case = {
        "input": _inp([1, 2, 3], [10, 4, 6], labels=[2, 3, 4]),
        "expected": {"Cmax": 10.0, "Tmax": 1.0, "Cmin": 4.0, "Tmin": 2.0, "Ctrough": 6.0},
    }
    ids = rules.applicable_rules(case)
    assert ids == ["PK-01", "PK-02", "PK-03", "PK-06"]
    assert all(r.status == rules.STATUS_PASS for r in rules.run_case(case))


def test_run_case_unknown_rule_raises():
    with pytest.raises(ValueError):
        rules.run_case({"input": _inp([1, 2], [10, 4])}, only=["PK-99"])


def test_run_case_not_a_dict_raises():
    with pytest.raises(ValueError):
        rules.run_case(["not", "a", "case"])  # type: ignore[arg-type]


def test_run_case_handles_garbage_input_as_fail():
    res = rules.run_case({"input": {"time": ["a", "b"], "conc": [1, 2], "tau": 3}, "reported": {"Cmin": 1.0}})
    assert any(r.status == rules.STATUS_FAIL for r in res)


def test_rule_catalog_has_six_rules():
    assert [s.rule_id for s in rules.RULE_CATALOG] == ["PK-01", "PK-02", "PK-03", "PK-04", "PK-05", "PK-06"]


def test_self_test_controls_pass_and_counterexamples_fail():
    entries = synth.build_rule_self_test()
    assert [e["rule_id"] for e in entries] == ["PK-01", "PK-02", "PK-03", "PK-04", "PK-05", "PK-06"]
    for entry in entries:
        ctrl = rules.run_case(entry["control"]["case"], only=[entry["rule_id"]])[0]
        assert ctrl.status == entry["control"]["expected_status"], (entry["rule_id"], ctrl.message)
        assert entry["counterexamples"], entry["rule_id"]
        for ce in entry["counterexamples"]:
            res = rules.run_case(ce["case"], only=[entry["rule_id"]])[0]
            assert res.status == ce["expected_status"], (ce["case"]["case_id"], res.message)


def test_warn_example_is_warn():
    w = synth.build_warn_example()
    res = rules.run_case(w["case"], only=[w["rule_id"]])[0]
    assert res.status == rules.STATUS_WARN


# --------------------------------------------------------------------------- #
# CLI and rendering
# --------------------------------------------------------------------------- #


def test_cli_demo_exit0_and_summary(capsys):
    rc = cli.main(["demo", "--quiet"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "golden 6/6 PASS" in out
    assert "controls 6/6 PASS" in out
    assert "counterexamples 12/12 detected" in out
    assert out.strip().endswith("-> OK")


def test_cli_demo_full_output_and_files(tmp_path, capsys):
    md_path = tmp_path / "demo.md"
    json_path = tmp_path / "demo.json"
    rc = cli.main(["demo", "--out", str(md_path), "--json", str(json_path)])
    out = capsys.readouterr().out
    assert rc == 0
    assert "## A. Golden boundary cases" in out
    assert "## B. Rule self-test" in out
    assert md_path.read_text(encoding="utf-8").startswith("# pk-audit v0.2.1")
    payload = json.loads(json_path.read_text(encoding="utf-8"))
    assert payload["summary"]["all_ok"] is True
    assert payload["summary"]["golden_pass"] == 6
    assert payload["summary"]["counterexamples_detected"] == 12


def test_cli_rules_lists_all_rules(capsys):
    rc = cli.main(["rules"])
    out = capsys.readouterr().out
    assert rc == 0
    for rid in ("PK-01", "PK-02", "PK-03", "PK-04", "PK-05", "PK-06"):
        assert rid in out
    assert "업데이트:" in out and "KST" in out


def test_cli_check_single_case_pass(tmp_path, capsys):
    case = {
        "schema": "pk-audit.case/0.1",
        "case_id": "cli-pass",
        "title": "cli pass case",
        "input": _inp([1, 2, 3], [10, 4, 6], labels=[2, 3, 4]),
        "reported": {"Cmin": 4.0, "Tmin": 2.0, "Ctrough": 6.0, "Cmax": 10.0, "Tmax": 1.0},
    }
    p = tmp_path / "case.json"
    p.write_text(json.dumps(case), encoding="utf-8")
    rc = cli.main(["check", str(p)])
    out = capsys.readouterr().out
    assert rc == 0
    assert "cli pass case" in out
    table = out.split("| Rule | Status | Message |")[1].split("\n\n")[0]
    assert "| **FAIL** |" not in table
    assert "| **PASS** |" in table


def test_cli_check_single_case_fail(tmp_path, capsys):
    case = {
        "schema": "pk-audit.case/0.1",
        "case_id": "cli-fail",
        "input": _inp([1, 2, 3], [10, 4, 6], labels=[2, 3, 4]),
        "reported": {"Cmin": 6.0, "Tmin": 3.0},
    }
    p = tmp_path / "case.json"
    p.write_text(json.dumps(case), encoding="utf-8")
    json_path = tmp_path / "out.json"
    rc = cli.main(["check", str(p), "--json", str(json_path), "--quiet"])
    assert rc == 1
    payload = json.loads(json_path.read_text(encoding="utf-8"))
    assert payload["summary"]["fail"] >= 1
    assert payload["summary"]["pass"] >= 1


def test_cli_check_missing_file_exit2(tmp_path, capsys):
    rc = cli.main(["check", str(tmp_path / "nope.json")])
    assert rc == 2
    assert "not found" in capsys.readouterr().err


def test_cli_check_invalid_json_exit2(tmp_path, capsys):
    p = tmp_path / "bad.json"
    p.write_text("{not json", encoding="utf-8")
    assert cli.main(["check", str(p)]) == 2
    p2 = tmp_path / "list.json"
    p2.write_text("[1, 2, 3]", encoding="utf-8")
    assert cli.main(["check", str(p2)]) == 2


def test_cli_check_golden_suite_file(capsys):
    rc = cli.main(["check", str(golden.DEFAULT_GOLDEN_PATH), "--quiet"])
    assert rc == 0
    capsys.readouterr()


def test_cli_check_suite_output_has_case_column(tmp_path, capsys):
    out_path = tmp_path / "suite.md"
    rc = cli.main(["check", str(golden.DEFAULT_GOLDEN_PATH), "--out", str(out_path)])
    out = capsys.readouterr().out
    assert rc == 0
    assert "| Case | Rule | Status | Message |" in out
    assert "pharmpy-5122-01-10-4-6" in out_path.read_text(encoding="utf-8")


def test_demo_markdown_has_update_stamp():
    payload = cli.build_demo_payload()
    md = report.render_demo_markdown(payload)
    assert re.search(r"\*\*업데이트: \d{4}-\d{2}-\d{2} \d{2}:\d{2} KST\*\*", md)
    assert md.count("업데이트:") >= 2


def test_generated_outputs_have_update_stamp():
    for name in ("README.md", "docs/SPEC.md", "examples/demo_output.md"):
        text = (ROOT / name).read_text(encoding="utf-8")
        assert "업데이트:" in text, name
        assert "KST" in text, name
    suite = json.loads((ROOT / "golden_cases" / "cmin_tmin.json").read_text(encoding="utf-8"))
    assert suite["updated"].endswith("KST")


def test_examples_demo_output_matches_current_run():
    payload = cli.build_demo_payload()
    md = report.render_demo_markdown(payload)
    example = (ROOT / "examples" / "demo_output.md").read_text(encoding="utf-8")
    # identical except for the generated update timestamp(s)
    strip = lambda s: re.sub(r"업데이트: \d{4}-\d{2}-\d{2} \d{2}:\d{2} KST", "업데이트: <TS>", s)
    assert strip(example) == strip(md)


def test_package_version_and_exports():
    assert pk_audit.__version__ == "0.2.1"
    assert rules.__version__ == "0.2.1"
    for name in ("run_case", "RULE_CATALOG", "run_golden_suite", "cmin_tmin", "ctrough", "auc_loglinear"):
        assert hasattr(pk_audit, name)
