"""Command-line interface for pk-audit v0.2.1.

Commands
--------
``pk-audit demo``           golden boundary cases (pharmpy #5122) + rule control/counterexample self-test
``pk-audit check CASE``     audit one case JSON (schema ``pk-audit.case/0.1``) or a golden-suite file
``pk-audit rules``          print the rule catalogue

Exit codes: ``check`` returns 0 when no rule FAILs (PASS/WARN allowed), 1 when at
least one rule FAILs, 2 on input errors.  ``demo`` returns 0 when the self-test
is fully green, 1 otherwise.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

from . import __version__
from . import golden, report, rules, synth


def _write(path: Optional[str], text: str) -> None:
    if not path:
        return
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text, encoding="utf-8")


def _run_rule(case: Dict[str, Any], rule_id: str) -> rules.RuleResult:
    return rules.run_case(case, only=[rule_id])[0]


def build_demo_payload() -> Dict[str, Any]:
    """Run the golden suite, the rule self-test and the WARN example."""
    g = golden.run_golden_suite()
    entries = synth.build_rule_self_test()
    st: List[Dict[str, Any]] = []
    for entry in entries:
        rid = entry["rule_id"]
        ctrl_case = entry["control"]["case"]
        ctrl_res = _run_rule(ctrl_case, rid)
        ctrl = {
            "rule_id": rid,
            "case_id": ctrl_case["case_id"],
            "title": ctrl_case.get("title", ""),
            "status": ctrl_res.status,
            "expected_status": entry["control"]["expected_status"],
            "message": ctrl_res.message,
        }
        ces = []
        for ce in entry["counterexamples"]:
            ce_case = ce["case"]
            res = _run_rule(ce_case, rid)
            ces.append(
                {
                    "rule_id": rid,
                    "case_id": ce_case["case_id"],
                    "title": ce_case.get("title", ""),
                    "injected": ce.get("injected", ""),
                    "status": res.status,
                    "expected_status": ce["expected_status"],
                    "message": res.message,
                }
            )
        st.append({"rule_id": rid, "control": ctrl, "counterexamples": ces})

    warn = synth.build_warn_example()
    w_res = _run_rule(warn["case"], warn["rule_id"])
    warn_example = {
        "rule_id": warn["rule_id"],
        "case_id": warn["case"]["case_id"],
        "title": warn["case"].get("title", ""),
        "expected_status": warn["expected_status"],
        "status": w_res.status,
        "message": w_res.message,
        "note": warn.get("note", ""),
    }
    return report.build_demo_payload(g, st, warn_example)


def _run_demo(args: argparse.Namespace) -> int:
    payload = build_demo_payload()
    md = report.render_demo_markdown(payload)
    text_json = report.dumps_json(payload)
    if args.out:
        _write(args.out, md)
    if args.json:
        _write(args.json, text_json)
    if not args.quiet:
        sys.stdout.write(md)
    else:
        s = payload["summary"]
        sys.stdout.write(
            f"pk-audit demo: golden {s['golden_pass']}/{s['golden_cases']} PASS, "
            f"invariant {s['label_invariant']}/{s['golden_cases']}, "
            f"controls {s['controls_pass']}/{s['controls']} PASS, "
            f"counterexamples {s['counterexamples_detected']}/{s['counterexamples']} detected, "
            f"warn {'ok' if s.get('warn_example_ok') else 'n/a'} -> "
            f"{'OK' if s['all_ok'] else 'NOT OK'}\n"
        )
    return 0 if payload["summary"]["all_ok"] else 1


def _run_check(args: argparse.Namespace) -> int:
    path = Path(args.case)
    if not path.exists():
        sys.stderr.write(f"pk-audit: case file not found: {path}\n")
        return 2
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        sys.stderr.write(f"pk-audit: cannot parse {path}: {exc}\n")
        return 2
    if not isinstance(data, dict):
        sys.stderr.write("pk-audit: case must be a JSON object\n")
        return 2

    try:
        if isinstance(data.get("cases"), list):
            suite = data
            all_results: List[Dict[str, Any]] = []
            for case in suite["cases"]:
                if not isinstance(case, dict):
                    raise ValueError("every entry in 'cases' must be an object")
                for res in rules.run_case(case):
                    d = res.to_dict()
                    d["case_id"] = case.get("case_id", "")
                    all_results.append(d)
            counts = {
                "pass": sum(1 for r in all_results if r["status"] == rules.STATUS_PASS),
                "fail": sum(1 for r in all_results if r["status"] == rules.STATUS_FAIL),
                "warn": sum(1 for r in all_results if r["status"] == rules.STATUS_WARN),
            }
            payload = {
                "tool": report.TOOL,
                "version": __version__,
                "generated_kst": rules.now_kst(),
                "target": {
                    "case_id": suite.get("suite_id", ""),
                    "source": suite.get("source", ""),
                    "path": str(path),
                },
                "title": suite.get("title") or f"golden suite {suite.get('suite_id', '')}",
                "results": all_results,
                "summary": counts,
            }
        else:
            results = rules.run_case(data)
            target = {
                "case_id": data.get("case_id"),
                "source": data.get("source"),
                "path": str(path),
            }
            payload = report.build_audit_payload(data, results, target, title=data.get("title"))
    except (ValueError, KeyError, TypeError) as exc:
        sys.stderr.write(f"pk-audit: invalid case file {path}: {exc}\n")
        return 2

    md = report.render_case_markdown(payload)
    text_json = report.dumps_json(payload)
    if args.out:
        _write(args.out, md)
    if args.json:
        _write(args.json, text_json)
    if not args.quiet:
        sys.stdout.write(md)
    return 1 if payload["summary"]["fail"] else 0


def _run_rules(args: argparse.Namespace) -> int:
    sys.stdout.write(report.render_rules_markdown())
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="pk-audit",
        description="pk-audit v%s — independent numerical verification of pharmacokinetic summary metrics." % __version__,
    )
    parser.add_argument("--version", action="version", version=f"pk-audit {__version__}")
    sub = parser.add_subparsers(dest="command")

    p_demo = sub.add_parser("demo", help="golden boundary cases + rule control/counterexample self-test")
    p_demo.add_argument("--out", metavar="PATH", help="also write the Markdown report to PATH")
    p_demo.add_argument("--json", metavar="PATH", help="also write the machine-readable JSON payload to PATH")
    p_demo.add_argument("--quiet", action="store_true", help="print only the one-line summary")
    p_demo.set_defaults(func=_run_demo)

    p_check = sub.add_parser("check", help="audit one case JSON (pk-audit.case/0.1) or a golden-suite file")
    p_check.add_argument("case", help="path to the case JSON")
    p_check.add_argument("--out", metavar="PATH", help="also write the Markdown report to PATH")
    p_check.add_argument("--json", metavar="PATH", help="also write the machine-readable JSON payload to PATH")
    p_check.add_argument("--quiet", action="store_true", help="suppress the Markdown output on stdout")
    p_check.set_defaults(func=_run_check)

    p_rules = sub.add_parser("rules", help="print the rule catalogue")
    p_rules.set_defaults(func=_run_rules)

    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if not getattr(args, "command", None):
        parser.print_help()
        return 0
    return int(args.func(args))


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
