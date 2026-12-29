"""Markdown and JSON renderers for pk-audit v0.1.0."""

from __future__ import annotations

import json
from typing import Any, Dict, List, Optional, Sequence

from . import rules

TOOL = "pk-audit"


def _fmt(v: Any) -> str:
    if v is None:
        return "null"
    if isinstance(v, bool):
        return str(v).lower()
    if isinstance(v, (int, float)):
        f = float(v)
        if f == int(f) and abs(f) < 1e15:
            return f"{f:.1f}"
        return f"{f:.6g}"
    return str(v)


def _esc(s: Any) -> str:
    return str(s).replace("|", "\\|").replace("\n", " ")


def _seq(conc: Sequence[Any]) -> str:
    return " \u2192 ".join("null" if x is None else _fmt(x) for x in conc)


# --------------------------------------------------------------------------- #
# Payload builders
# --------------------------------------------------------------------------- #


def build_demo_payload(golden: Dict[str, Any], self_test: List[Dict[str, Any]], warn_example: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    control_rows: List[Dict[str, Any]] = []
    ce_rows: List[Dict[str, Any]] = []
    for entry in self_test:
        control_rows.append(entry["control"])
        ce_rows.extend(entry["counterexamples"])

    n_cases = golden["summary"]["cases"]
    golden_pass = golden["summary"]["pass"]
    invariant = golden["summary"]["label_invariant"]
    controls_pass = sum(1 for r in control_rows if r["status"] == r["expected_status"])
    ce_detected = sum(1 for r in ce_rows if r["status"] == r["expected_status"])
    warn_ok = None
    if warn_example is not None:
        warn_ok = warn_example["status"] == warn_example["expected_status"]
    all_ok = (
        golden_pass == n_cases
        and invariant == n_cases
        and controls_pass == len(control_rows)
        and ce_detected == len(ce_rows)
        and (warn_ok is not False)
    )
    return {
        "tool": TOOL,
        "version": rules.__version__,
        "generated_kst": rules.now_kst(),
        "golden": golden,
        "self_test": {"controls": control_rows, "counterexamples": ce_rows},
        "warn_example": warn_example,
        "summary": {
            "golden_cases": n_cases,
            "golden_pass": golden_pass,
            "label_invariant": invariant,
            "controls": len(control_rows),
            "controls_pass": controls_pass,
            "counterexamples": len(ce_rows),
            "counterexamples_detected": ce_detected,
            "warn_example_ok": warn_ok,
            "all_ok": bool(all_ok),
        },
    }


def build_audit_payload(case: Dict[str, Any], results: Sequence[rules.RuleResult], target: Dict[str, Any], title: Optional[str] = None) -> Dict[str, Any]:
    counts = rules.summarise(results)
    return {
        "tool": TOOL,
        "version": rules.__version__,
        "generated_kst": rules.now_kst(),
        "target": target,
        "title": title or case.get("title") or case.get("case_id"),
        "results": [r.to_dict() for r in results],
        "summary": counts,
    }


def dumps_json(payload: Dict[str, Any]) -> str:
    return json.dumps(payload, ensure_ascii=False, indent=2) + "\n"


# --------------------------------------------------------------------------- #
# Rules catalogue
# --------------------------------------------------------------------------- #


def render_rules_markdown() -> str:
    lines = [
        "# pk-audit — rule catalogue (v%s)" % rules.__version__,
        "",
        "**업데이트: %s** · MIT License · Gilboda (@gilboda1)" % rules.now_kst(),
        "",
        "| Rule | Title | Definition | What is checked | Typical failure |",
        "| --- | --- | --- | --- | --- |",
    ]
    for s in rules.RULE_CATALOG:
        lines.append(
            f"| **{s.rule_id}** | {_esc(s.title)} | {_esc(s.definition)} | {_esc(s.checks)} | {_esc(s.failure_pattern)} |"
        )
    lines += [
        "",
        "Statuses: **PASS** = checked and reproduced; **FAIL** = numeric inconsistency or missing mandatory "
        "declaration; **WARN** = convention-dependent result or non-blocking observation. Full definitions: `docs/SPEC.md`.",
        "",
    ]
    return "\n".join(lines)


# --------------------------------------------------------------------------- #
# Demo report
# --------------------------------------------------------------------------- #


def render_demo_markdown(payload: Dict[str, Any]) -> str:
    s = payload["summary"]
    g = payload["golden"]
    lines: List[str] = []
    lines.append(f"# {TOOL} v{payload['version']} — demo self-test")
    lines.append("")
    lines.append(f"**업데이트: {payload['generated_kst']}** · version {payload['version']} · MIT License · Gilboda (@gilboda1)")
    lines.append("")
    lines.append(
        "Deterministic self-test of the reference implementation: six golden boundary cases "
        "(pharmpy/pharmpy#5122) re-run under four row-label schemes, plus one control and injected "
        "counterexamples for every rule PK-01 … PK-06. It is not an audit of any external project."
    )
    lines.append("")
    lines.append("## Summary")
    lines.append("")
    lines.append("| Item | Result |")
    lines.append("| --- | --- |")
    lines.append(f"| Golden boundary cases ({g['suite_id']}) | {s['golden_pass']} / {s['golden_cases']} PASS |")
    lines.append(f"| Row-label invariance (as-given / 0- / 1- / 10-based) | {s['label_invariant']} / {s['golden_cases']} invariant |")
    lines.append(f"| Rule controls (PK-01 … PK-06) | {s['controls_pass']} / {s['controls']} PASS |")
    lines.append(f"| Injected counterexamples detected | {s['counterexamples_detected']} / {s['counterexamples']} as expected (FAIL) |")
    if s.get("warn_example_ok") is not None:
        lines.append(f"| Convention WARN example | {'1 / 1 WARN' if s['warn_example_ok'] else 'NOT as expected'} |")
    lines.append(f"| **Overall** | **{'OK' if s['all_ok'] else 'NOT OK'}** |")
    lines.append("")

    # Golden cases
    lines.append("## A. Golden boundary cases — Cmin/Tmin vs Ctrough")
    lines.append("")
    lines.append(f"**Suite:** `golden_cases/cmin_tmin.json` — {g.get('title', '')}")
    lines.append("")
    lines.append(f"**Source:** {g.get('source', '')}")
    lines.append("")
    conv = g.get("conventions") or {}
    if conv:
        lines.append("**Conventions (explicit):**")
        for k, v in conv.items():
            lines.append(f"- `{k}`: {v}")
        lines.append("")
    lines.append(
        "| # | case_id | DV sequence | row labels | independent Cmax @ Tmax | independent Cmin @ Tmin | expected Cmin @ Tmin | independent Ctrough @ tau | expected Ctrough | label invariance (as-given / 0 / 1 / 10) | status |"
    )
    lines.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for i, row in enumerate(g["rows"], start=1):
        comp = row["computed"]
        exp = row["expected"]
        inv = row["label_invariance"]
        inv_txt = f"{_fmt(inv['value']['Cmin'])} @ {_fmt(inv['value']['Tmin'])} (all 4 schemes)" if inv["invariant"] else "DIFFERS"
        lines.append(
            "| {i} | `{cid}` | {seq} | {labels} | {cmax} @ {tmax} | {cmin} @ {tmin} | {ecmin} @ {etmin} | {ctr} | {ectr} | {inv} | **{st}** |".format(
                i=i,
                cid=row["case_id"],
                seq=_seq(row["conc"]),
                labels=",".join(str(x) for x in (row.get("index_labels") or [])),
                cmax=_fmt(comp.get("Cmax")),
                tmax=_fmt(comp.get("Tmax")),
                cmin=_fmt(comp.get("Cmin")),
                tmin=_fmt(comp.get("Tmin")),
                ecmin=_fmt(exp.get("Cmin")),
                etmin=_fmt(exp.get("Tmin")),
                ctr=_fmt(comp.get("Ctrough")),
                ectr=_fmt(exp.get("Ctrough")),
                inv=inv_txt,
                st=row["status"],
            )
        )
    lines.append("")
    lines.append("**Case notes**")
    lines.append("")
    for row in g["rows"]:
        lines.append(f"- **`{row['case_id']}`** ({_seq(row['conc'])}, tau = {_fmt(row.get('tau'))}): {row.get('note', '')}")
    lines.append("")
    lines.append("**Rule results per golden case**")
    lines.append("")
    lines.append("| case_id | rule | status | message |")
    lines.append("| --- | --- | --- | --- |")
    for row in g["rows"]:
        for r in row["results"]:
            lines.append(f"| `{row['case_id']}` | {r['rule_id']} | {r['status']} | {_esc(r['message'])} |")
    lines.append("")

    # Rule self-test
    lines.append("## B. Rule self-test — control vs injected counterexample")
    lines.append("")
    lines.append("| Rule | Case | Expected | Got | Outcome | Message |")
    lines.append("| --- | --- | --- | --- | --- | --- |")
    for r in payload["self_test"]["controls"]:
        ok = r["status"] == r["expected_status"]
        lines.append(
            f"| {r['rule_id']} | control `{r['case_id']}` — {_esc(r['title'])} | {r['expected_status']} | {r['status']} | "
            f"{'ok' if ok else '**MISMATCH**'} | {_esc(r['message'])} |"
        )
    for r in payload["self_test"]["counterexamples"]:
        ok = r["status"] == r["expected_status"]
        lines.append(
            f"| {r['rule_id']} | counterexample `{r['case_id']}` — {_esc(r['injected'])} | {r['expected_status']} | {r['status']} | "
            f"{'detected' if ok else '**MISSED**'} | {_esc(r['message'])} |"
        )
    lines.append("")

    # WARN example
    w = payload.get("warn_example")
    if w:
        lines.append("## C. Convention WARN example")
        lines.append("")
        lines.append("| Rule | Case | Expected | Got | Message |")
        lines.append("| --- | --- | --- | --- | --- |")
        lines.append(
            f"| {w['rule_id']} | `{w['case_id']}` — {_esc(w['title'])} | {w['expected_status']} | {w['status']} | {_esc(w['message'])} |"
        )
        lines.append("")
        lines.append(f"_{w.get('note', '')}_")
        lines.append("")

    # Rule catalogue
    lines.append("## D. Rule catalogue (short form)")
    lines.append("")
    lines.append("| Rule | Title |")
    lines.append("| --- | --- |")
    for spec in rules.RULE_CATALOG:
        lines.append(f"| **{spec.rule_id}** | {_esc(spec.title)} |")
    lines.append("")
    lines.append(f"**업데이트: {payload['generated_kst']}**")
    lines.append("")
    return "\n".join(lines)


# --------------------------------------------------------------------------- #
# Single-case report
# --------------------------------------------------------------------------- #


def render_case_markdown(payload: Dict[str, Any]) -> str:
    s = payload["summary"]
    t = payload.get("target") or {}
    lines: List[str] = []
    lines.append(f"# {TOOL} v{payload['version']} — case audit")
    lines.append("")
    lines.append(f"**업데이트: {payload['generated_kst']}** · version {payload['version']} · MIT License")
    lines.append("")
    lines.append(f"- **Case:** {payload.get('title') or t.get('case_id') or '(untitled)'}")
    if t.get("case_id"):
        lines.append(f"- **case_id:** `{t.get('case_id')}`")
    if t.get("source"):
        lines.append(f"- **source:** {t.get('source')}")
    if t.get("path"):
        lines.append(f"- **input file:** `{t.get('path')}`")
    lines.append(f"- **Summary:** {s['pass']} PASS · {s['fail']} FAIL · {s['warn']} WARN")
    lines.append("")
    has_case = any(r.get("case_id") for r in payload["results"])
    if has_case:
        lines.append("| Case | Rule | Status | Message |")
        lines.append("| --- | --- | --- | --- |")
        for r in payload["results"]:
            lines.append(f"| `{r.get('case_id', '')}` | {r['rule_id']} | **{r['status']}** | {_esc(r['message'])} |")
    else:
        lines.append("| Rule | Status | Message |")
        lines.append("| --- | --- | --- |")
        for r in payload["results"]:
            lines.append(f"| {r['rule_id']} | **{r['status']}** | {_esc(r['message'])} |")
    lines.append("")
    for r in payload["results"]:
        if r["status"] in (rules.STATUS_FAIL, rules.STATUS_WARN):
            cid = f" [{r.get('case_id')}]" if r.get("case_id") else ""
            lines.append(f"### {r['rule_id']}{cid} — {r['status']}")
            lines.append("")
            lines.append(f"- **Message:** {r['message']}")
            if r.get("remediation"):
                lines.append(f"- **Remediation:** {r['remediation']}")
            ev = r.get("evidence") or {}
            if ev:
                lines.append("- **Evidence:**")
                lines.append("")
                lines.append("```json")
                lines.append(json.dumps(ev, ensure_ascii=False, indent=2))
                lines.append("```")
            lines.append("")
    lines.append(f"**업데이트: {payload['generated_kst']}**")
    lines.append("")
    return "\n".join(lines)


__all__ = [
    "build_demo_payload",
    "build_audit_payload",
    "dumps_json",
    "render_rules_markdown",
    "render_demo_markdown",
    "render_case_markdown",
]
