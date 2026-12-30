"""Golden boundary-case loader and label-invariance runner for pk-audit v0.2.1.

The initial suite is ``golden_cases/cmin_tmin.json`` — six boundary
cases from pharmpy/pharmpy#5122 plus the Cmin vs Ctrough distinction.  Each
case is re-run under 0-based, 1-based and 10-based row labels; Cmin/Tmin must
be identical for every label scheme (the #5122 defect changed the answer with
the row labels alone).
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Optional

from . import rules

DEFAULT_GOLDEN_PATH = Path(__file__).resolve().parent.parent / "golden_cases" / "cmin_tmin.json"


def load_golden(path: Optional[str] = None) -> Dict[str, Any]:
    """Load and lightly validate a golden suite JSON (schema pk-audit.golden/0.1)."""
    p = Path(path) if path else DEFAULT_GOLDEN_PATH
    suite = json.loads(p.read_text(encoding="utf-8"))
    if not isinstance(suite, dict) or not isinstance(suite.get("cases"), list):
        raise ValueError(f"{p}: not a pk-audit golden suite (missing 'cases' list)")
    if suite.get("schema") != "pk-audit.golden/0.1":
        raise ValueError(f"{p}: unexpected schema {suite.get('schema')!r}")
    for c in suite["cases"]:
        if not isinstance(c, dict) or "input" not in c or "expected" not in c or "case_id" not in c:
            raise ValueError(f"{p}: every case needs case_id, input and expected")
    return suite


def label_schemes(n: int, given: Optional[List[Any]] = None) -> Dict[str, List[Any]]:
    """Row-label schemes a case is re-run under."""
    base = list(given) if given else list(range(1, n + 1))
    return {
        "as_given": base,
        "zero_based": list(range(0, n)),
        "one_based": list(range(1, n + 1)),
        "ten_based": list(range(10, 10 + n)),
    }


def label_invariance(case: Dict[str, Any]) -> Dict[str, Any]:
    """Re-run Cmin/Tmin under every label scheme; report whether all agree."""
    inp = case["input"]
    t = [float(x) for x in inp["time"]]
    c = [None if x is None else float(x) for x in inp["conc"]]
    schemes = label_schemes(len(t), inp.get("index_labels"))
    out: Dict[str, Any] = {}
    for name, labs in schemes.items():
        cmin, tmin = rules.cmin_tmin(t, c, labs)
        out[name] = {"labels": labs, "Cmin": cmin, "Tmin": tmin}
    values = {(o["Cmin"], o["Tmin"]) for o in out.values()}
    invariant = len(values) == 1
    value = next(iter(values)) if invariant else None
    return {
        "schemes": out,
        "invariant": invariant,
        "value": {"Cmin": value[0], "Tmin": value[1]} if value else None,
    }


def run_golden_suite(path: Optional[str] = None) -> Dict[str, Any]:
    """Run every golden case through the applicable rules and label invariance."""
    suite = load_golden(path)
    rows: List[Dict[str, Any]] = []
    for case in suite["cases"]:
        results = rules.run_case(case)
        inv = label_invariance(case)
        exp = case.get("expected") or {}
        by_rule = {r.rule_id: r for r in results}
        pk01 = by_rule.get("PK-01")
        computed = pk01.evidence.get("computed", {}) if pk01 else {}
        statuses = [r.status for r in results]
        ok = all(s == rules.STATUS_PASS for s in statuses) and inv["invariant"]
        rows.append(
            {
                "case_id": case["case_id"],
                "sequence": case.get("sequence", ""),
                "note": case.get("note", ""),
                "time": case["input"].get("time"),
                "conc": case["input"].get("conc"),
                "index_labels": case["input"].get("index_labels"),
                "tau": case["input"].get("tau"),
                "expected": exp,
                "computed": {
                    "Cmax": computed.get("Cmax"),
                    "Tmax": computed.get("Tmax"),
                    "Cmin": computed.get("Cmin"),
                    "Tmin": computed.get("Tmin"),
                    "Ctrough": (by_rule.get("PK-02").evidence.get("computed", {}).get("Ctrough") if by_rule.get("PK-02") else None),
                },
                "label_invariance": inv,
                "results": [r.to_dict() for r in results],
                "status": rules.STATUS_PASS if ok else rules.STATUS_FAIL,
            }
        )
    n = len(rows)
    return {
        "suite_id": suite.get("suite_id"),
        "title": suite.get("title"),
        "source": suite.get("source"),
        "updated": suite.get("updated"),
        "conventions": suite.get("conventions", {}),
        "rows": rows,
        "summary": {
            "cases": n,
            "pass": sum(1 for r in rows if r["status"] == rules.STATUS_PASS),
            "fail": sum(1 for r in rows if r["status"] == rules.STATUS_FAIL),
            "label_invariant": sum(1 for r in rows if r["label_invariance"]["invariant"]),
        },
    }


__all__ = ["DEFAULT_GOLDEN_PATH", "load_golden", "label_schemes", "label_invariance", "run_golden_suite"]
