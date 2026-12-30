"""pk-audit — independent numerical verification of pharmacokinetic summary metrics.

Public API::

    from pk_audit import run_case, RULE_CATALOG, RuleResult
    results = run_case(case_dict)          # case_dict: pk-audit.case/0.1
    from pk_audit import run_golden_suite
    suite = run_golden_suite()             # golden_cases/cmin_tmin.json
"""

from __future__ import annotations

__version__ = "0.2.1"

from .rules import (  # noqa: E402
    RULE_CATALOG,
    RuleResult,
    RuleSpec,
    STATUS_FAIL,
    STATUS_PASS,
    STATUS_WARN,
    applicable_rules,
    auc_linear,
    auc_loglinear,
    cmax_tmax,
    cmin_tmin,
    ctrough,
    now_kst,
    resolve_blq,
    run_case,
    run_rules,
    summarise,
    validate_series,
)
from .golden import (  # noqa: E402
    DEFAULT_GOLDEN_PATH,
    label_invariance,
    label_schemes,
    load_golden,
    run_golden_suite,
)
from .report import (  # noqa: E402
    build_audit_payload,
    build_demo_payload,
    dumps_json,
    render_case_markdown,
    render_demo_markdown,
    render_rules_markdown,
)
from .synth import build_rule_self_test, build_warn_example  # noqa: E402
from .icra import (  # noqa: E402
    bateman_ref_mp,
    bateman_ref_quad,
    bateman_stable,
    check_value_against_ref,
    run_verifier_mutation_suite,
)

__all__ = [
    "__version__",
    "RULE_CATALOG",
    "RuleResult",
    "RuleSpec",
    "STATUS_PASS",
    "STATUS_FAIL",
    "STATUS_WARN",
    "applicable_rules",
    "auc_linear",
    "auc_loglinear",
    "cmax_tmax",
    "cmin_tmin",
    "ctrough",
    "now_kst",
    "resolve_blq",
    "run_case",
    "run_rules",
    "summarise",
    "validate_series",
    "DEFAULT_GOLDEN_PATH",
    "label_invariance",
    "label_schemes",
    "load_golden",
    "run_golden_suite",
    "build_audit_payload",
    "build_demo_payload",
    "dumps_json",
    "render_case_markdown",
    "render_demo_markdown",
    "render_rules_markdown",
    "build_rule_self_test",
    "build_warn_example",
    "bateman_ref_mp",
    "bateman_ref_quad",
    "bateman_stable",
    "check_value_against_ref",
    "run_verifier_mutation_suite",
]
