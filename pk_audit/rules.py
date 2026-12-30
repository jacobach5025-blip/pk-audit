"""pk-audit — deterministic, independent numerical checks for pharmacokinetic
summary metrics (v0.2.1).

Rules PK-01 … PK-06 are specified in ``docs/SPEC.md``.  Every rule recomputes a
metric from the raw observations (time, concentration) and compares the result
with values a case supplies (``reported`` from software under audit and/or
``expected`` from a golden reference).  Statuses are tri-state: PASS / FAIL /
WARN.  No network, no fitting, no randomness.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from datetime import datetime, timedelta, timezone
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

__version__ = "0.2.1"

KST = timezone(timedelta(hours=9))

STATUS_PASS = "PASS"
STATUS_FAIL = "FAIL"
STATUS_WARN = "WARN"

REL_TOL = 1e-6
ABS_TOL = 1e-9
TIME_TOL = 1e-9

#: concentration units → grams per litre (the common dimension)
CONC_UNITS_TO_G_PER_L: Dict[str, float] = {
    "g/L": 1.0,
    "mg/mL": 1.0,
    "mg/L": 1e-3,
    "ug/mL": 1e-3,
    "\u00b5g/mL": 1e-3,
    "ug/L": 1e-6,
    "\u00b5g/L": 1e-6,
    "ng/mL": 1e-6,
    "ng/L": 1e-9,
    "pg/mL": 1e-9,
}

#: time units → hours (the common dimension)
TIME_UNITS_TO_H: Dict[str, float] = {
    "h": 1.0,
    "hr": 1.0,
    "hour": 1.0,
    "min": 1.0 / 60.0,
    "s": 1.0 / 3600.0,
}

BLQ_POLICIES: Tuple[str, ...] = ("zero", "lloq_half", "drop")


def now_kst() -> str:
    """Current time as ``YYYY-MM-DD HH:MM KST`` (the project's update stamp)."""
    return datetime.now(KST).strftime("%Y-%m-%d %H:%M KST")


# --------------------------------------------------------------------------- #
# Rule catalogue
# --------------------------------------------------------------------------- #


@dataclass
class RuleSpec:
    rule_id: str
    title: str
    definition: str
    checks: str
    failure_pattern: str
    remediation: str


RULE_CATALOG: List[RuleSpec] = [
    RuleSpec(
        rule_id="PK-01",
        title="Cmin / Tmin — minimum observed concentration strictly after the first Cmax",
        definition=(
            "Cmin is the minimum concentration among observations strictly after the "
            "first occurrence of Cmax (time-ordered, position-based). Tmin is the "
            "sampling time of that minimum; on ties the first reach wins. If no "
            "observation follows Cmax (e.g. monotone increase), Cmin/Tmin are "
            "undefined (null). Row index labels are never used in the computation."
        ),
        checks=(
            "Independent recomputation from time-ordered positions; compare with "
            "reported/expected Cmin and Tmin; ties resolved to first reach; the "
            "golden suite re-runs every case with 0-based, 1-based and 10-based row "
            "labels and requires identical results."
        ),
        failure_pattern=(
            "Cmin read from the wrong row because index labels were compared with "
            "integer positions (pharmpy/pharmpy#5122: 10→4→6 returned 6.0 @ 3.0); "
            "a minimum tie broken to the last occurrence (10→4→4 → Tmin 3 instead of 2)."
        ),
        remediation=(
            "Compute over sorted row positions after the first Cmax (never index "
            "labels); always report Tmin beside Cmin; test 10→4→6 and the tie 10→4→4."
        ),
    ),
    RuleSpec(
        rule_id="PK-02",
        title="Cmin vs Ctrough — the minimum after Cmax is not the end-of-interval sample",
        definition=(
            "Ctrough is the observed concentration at the end of the dosing interval, "
            "TAD == tau (null when no sample lies at tau). Cmin and Ctrough are "
            "separate fields: for 10→4→6 with tau = 3 h, Cmin is 4 @ TAD 2 while "
            "Ctrough is 6 @ TAD 3."
        ),
        checks=(
            "Recompute Ctrough at TAD == tau; compare with reported/expected Ctrough; "
            "FAIL when Ctrough is reported but no sample exists at tau; FAIL when "
            "reported Cmin equals reported Ctrough although the independent values differ."
        ),
        failure_pattern=(
            "Cmin filled with the last sample (Ctrough), or Ctrough copied from Cmin; "
            "both fields returning the same number when they must differ."
        ),
        remediation=(
            "Emit Cmin/Tmin and Ctrough/Ttrough as separate fields, each with its "
            "sampling time; leave Ctrough null if the interval end was not sampled."
        ),
    ),
    RuleSpec(
        rule_id="PK-03",
        title="Cmax / Tmax — maximum observed concentration and its first sampling time",
        definition=(
            "Cmax is the maximum observed concentration; Tmax is the sampling time of "
            "its first occurrence (ties → first). Tmax must be an observed sampling "
            "time, not an interpolated model parameter."
        ),
        checks=(
            "Recompute Cmax/Tmax; compare with reported/expected; record every tied "
            "time; FAIL if reported Tmax is not one of the observed times."
        ),
        failure_pattern=(
            "Tie broken to the last occurrence (5→10→10→4 giving Tmax 3); Tmax taken "
            "from a fitted curve instead of the observation."
        ),
        remediation=(
            "Use the first time the maximum is observed and store it with Cmax."
        ),
    ),
    RuleSpec(
        rule_id="PK-04",
        title="AUC — linear vs log-linear trapezoidal segments",
        definition=(
            "Observations are stably sorted by time; times must be strictly increasing "
            "and concentrations ≥ 0. Linear: Σ (c1+c2)/2 · Δt. Log-linear: for a "
            "segment whose endpoints are both > 0, (c1−c2)·Δt / ln(c1/c2) (c1 == c2 "
            "→ c1·Δt), evaluated cancellation-free as L·Δt with "
            "L = (c_hi−c_lo)/log1p((c_hi−c_lo)/c_lo), c_hi ≥ c_lo > 0; if either "
            "endpoint is 0 the segment falls back to the linear trapezoid and is "
            "reported as a fallback segment."
        ),
        checks=(
            "Validate times (strictly increasing) and concentrations (≥ 0); compute "
            "both AUCs; compare with reported/expected AUC_linear, AUC_loglinear, or "
            "AUC using input.auc_method (default linear)."
        ),
        failure_pattern=(
            "Log-linear value labelled linear (or vice versa); log formula applied "
            "across a zero endpoint; duplicate or decreasing time points."
        ),
        remediation=(
            "State the AUC method per value; apply log-linear only to segments whose "
            "two endpoints are positive; keep sampling times unique."
        ),
    ),
    RuleSpec(
        rule_id="PK-05",
        title="BLQ handling — an explicit policy (zero / LLOQ/2 / drop) is required",
        definition=(
            "Below-quantification observations are encoded as null in conc. "
            "blq_policy must be one of zero (substitute 0), lloq_half (substitute "
            "LLOQ/2, needs lloq > 0) or drop (row removed). NULL present without a "
            "policy is a FAIL; recomputation under the declared policy must reproduce "
            "the reported metrics."
        ),
        checks=(
            "Detect BLQ values; validate the declared policy; recompute metrics under "
            "that policy; compare with reported/expected; diagnose values that match "
            "a different policy."
        ),
        failure_pattern=(
            "BLQ present and policy undeclared; lloq_half declared but numbers computed "
            "with 0 substitution (or a mix of rules across rows)."
        ),
        remediation=(
            "Declare blq_policy, lloq and n_blq next to every summary metric; use one "
            "policy for the whole profile."
        ),
    ),
    RuleSpec(
        rule_id="PK-06",
        title="tau boundaries and unit dimensions",
        definition=(
            "time_unit ∈ {h, min, s}; conc_unit ∈ {g/L, mg/mL, mg/L, ug/mL, ug/L, "
            "ng/mL, ng/L, pg/mL}; tau > 0 in time_unit. Every sample must satisfy "
            "0 ≤ TAD = time − dose_time ≤ tau (TAD < 0 → WARN pre-dose sample). "
            "reported_units must convert to the input units consistently."
        ),
        checks=(
            "Unit strings recognized; tau positive; TAD within [0, tau]; when "
            "reported_units differ from input units, convert and compare; diagnose a "
            "value that equals the input-unit number under a different unit label."
        ),
        failure_pattern=(
            "Sample at TAD > tau reported inside one interval; mg/L numbers labelled "
            "ng/mL (1000×); tau missing so Ctrough is meaningless."
        ),
        remediation=(
            "Carry units on every input and output value; convert reported values with "
            "the declared factors before comparison."
        ),
    ),
]

_SPEC_BY_ID: Dict[str, RuleSpec] = {s.rule_id: s for s in RULE_CATALOG}


# --------------------------------------------------------------------------- #
# Result object
# --------------------------------------------------------------------------- #


@dataclass
class RuleResult:
    rule_id: str
    title: str
    status: str
    message: str
    evidence: Dict[str, Any] = field(default_factory=dict)
    remediation: str = ""

    def to_dict(self) -> Dict[str, Any]:
        return {
            "rule_id": self.rule_id,
            "title": self.title,
            "status": self.status,
            "message": self.message,
            "evidence": self.evidence,
            "remediation": self.remediation,
        }


def _result(
    spec: RuleSpec,
    status: str,
    message: str,
    evidence: Optional[Dict[str, Any]] = None,
) -> RuleResult:
    return RuleResult(
        rule_id=spec.rule_id,
        title=spec.title,
        status=status,
        message=message,
        evidence=evidence or {},
        remediation=spec.remediation if status in (STATUS_FAIL, STATUS_WARN) else "",
    )


# --------------------------------------------------------------------------- #
# Series helpers and core computations
# --------------------------------------------------------------------------- #


def _is_num(x: Any) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def _num_equal(computed: Optional[float], target: Any, rel: float = REL_TOL, abs_tol: float = ABS_TOL) -> bool:
    """Compare an independent value with a supplied one; None/NaN match None."""
    if isinstance(target, float) and math.isnan(target):
        target = None
    if computed is None or target is None:
        return computed is None and target is None
    try:
        return math.isclose(float(computed), float(target), rel_tol=rel, abs_tol=abs_tol)
    except (TypeError, ValueError):
        return False


def _show(v: Any) -> str:
    """Compact display of a number or None for messages / evidence strings."""
    if v is None:
        return "null"
    if isinstance(v, bool):
        return str(v).lower()
    if isinstance(v, (int, float)):
        return f"{float(v):.10g}"
    return str(v)


def _order_by_time(
    times: Sequence[float],
    concs: Sequence[Optional[float]],
    labels: Optional[Sequence[Any]] = None,
) -> Tuple[List[float], List[Optional[float]], List[Any]]:
    """Stable sort of rows by time; returns (times, concs, labels) in time order.

    Labels are carried only so they can be echoed in evidence — every
    computation below indexes the sorted lists by *position*.
    """
    order = sorted(range(len(times)), key=lambda i: (times[i], i))
    t = [float(times[i]) for i in order]
    c = [None if concs[i] is None else float(concs[i]) for i in order]
    if labels is None:
        lab: List[Any] = list(range(len(times)))
    else:
        lab = [labels[i] for i in order]
    return t, c, lab


def validate_series(
    times: Sequence[float],
    concs: Sequence[Optional[float]],
    labels: Optional[Sequence[Any]] = None,
) -> List[str]:
    """Return a list of input problems (empty when the series is valid)."""
    issues: List[str] = []
    if len(times) != len(concs):
        issues.append("time and conc have different lengths")
        return issues
    if len(times) < 2:
        issues.append("at least two observations are required")
    for tt in times:
        if not _is_num(tt):
            issues.append(f"non-finite or non-numeric time: {tt!r}")
    for cc in concs:
        if cc is None:
            continue
        if not _is_num(cc) or float(cc) < 0:
            issues.append(f"concentration must be finite and >= 0: {cc!r}")
    if labels is not None and len(labels) != len(times):
        issues.append("index_labels length differs from time length")
    if len({float(x) for x in times if _is_num(x)}) != len([x for x in times if _is_num(x)]):
        issues.append("duplicate observation times")
    return issues


def resolve_blq(inp: Dict[str, Any]) -> Tuple[List[float], List[float], Dict[str, Any]]:
    """Apply the declared BLQ policy and return numeric ``(time, conc, info)``.

    Raises ``ValueError`` when BLQ values (``conc`` null) exist but no valid
    policy / LLOQ is declared.
    """
    time = [float(x) for x in inp.get("time", [])]
    raw = list(inp.get("conc", []))
    if len(time) != len(raw):
        raise ValueError("time and conc have different lengths")
    policy = inp.get("blq_policy")
    lloq = inp.get("lloq")
    info: Dict[str, Any] = {
        "blq_present": any(x is None for x in raw),
        "n_blq": sum(1 for x in raw if x is None),
        "policy": policy,
        "lloq": lloq,
        "substitutions": [],
        "dropped_times": [],
    }
    if not info["blq_present"]:
        return time, [float(x) for x in raw], info
    if policy not in BLQ_POLICIES:
        raise ValueError(
            "BLQ values present (conc=null) but blq_policy is not one of " + " / ".join(BLQ_POLICIES)
        )
    if policy == "lloq_half":
        if not _is_num(lloq) or float(lloq) <= 0:
            raise ValueError("blq_policy 'lloq_half' requires a positive numeric lloq")
        sub = float(lloq) / 2.0
    elif policy == "zero":
        sub = 0.0
    else:  # drop
        sub = None
    t_out: List[float] = []
    c_out: List[float] = []
    for tt, cc in zip(time, raw):
        if cc is None:
            if policy == "drop":
                info["dropped_times"].append(tt)
                continue
            t_out.append(tt)
            c_out.append(float(sub))  # type: ignore[arg-type]
            info["substitutions"].append({"time": tt, "raw": None, "used": sub})
        else:
            t_out.append(tt)
            c_out.append(float(cc))
    return t_out, c_out, info


def cmax_tmax(
    times: Sequence[float],
    concs: Sequence[Optional[float]],
    labels: Optional[Sequence[Any]] = None,
) -> Tuple[Optional[float], Optional[float]]:
    """Cmax and Tmax — maximum concentration and the time of its first occurrence."""
    t, c, _ = _order_by_time(times, concs, labels)
    vals = [x for x in c if x is not None]
    if not vals:
        return None, None
    m = max(vals)
    i = c.index(m)
    return float(m), float(t[i])


def cmin_tmin(
    times: Sequence[float],
    concs: Sequence[Optional[float]],
    labels: Optional[Sequence[Any]] = None,
) -> Tuple[Optional[float], Optional[float]]:
    """Cmin and Tmin — minimum strictly after the first Cmax; first reach on ties.

    Position-based on the time-ordered series; index labels never enter.
    Returns ``(None, None)`` if no observation follows the first Cmax.
    """
    t, c, _ = _order_by_time(times, concs, labels)
    vals = [x for x in c if x is not None]
    if not vals:
        return None, None
    cmax = max(vals)
    i_max = c.index(cmax)  # first occurrence in time order
    after = [(t[j], c[j]) for j in range(i_max + 1, len(c)) if c[j] is not None]
    if not after:
        return None, None
    m = min(cc for _, cc in after)
    tmin = next(tt for tt, cc in after if cc == m)
    return float(m), float(tmin)


def ctrough(
    times: Sequence[float],
    concs: Sequence[Optional[float]],
    tau: float,
    dose_time: float = 0.0,
    time_tol: float = TIME_TOL,
) -> Optional[float]:
    """Concentration at the end of the dosing interval (TAD == tau), else None."""
    t, c, _ = _order_by_time(times, concs)
    hits = [
        cc
        for tt, cc in zip(t, c)
        if cc is not None and abs((tt - float(dose_time)) - float(tau)) <= time_tol * max(1.0, abs(float(tau)))
    ]
    return float(hits[-1]) if hits else None


def _auc_validate(t: List[float], c: List[Optional[float]]) -> None:
    if len(t) < 2:
        raise ValueError("AUC needs at least two observations")
    for i in range(len(t) - 1):
        if t[i + 1] - t[i] <= 0:
            raise ValueError("observation times must be strictly increasing for AUC")
    for cc in c:
        if cc is None:
            raise ValueError("BLQ value (null) present; apply a PK-05 blq_policy first")
        if cc < 0:
            raise ValueError("negative concentration: AUC undefined")


def auc_linear(times: Sequence[float], concs: Sequence[Optional[float]]) -> float:
    """Linear trapezoidal AUC over time-ordered observations."""
    t, c, _ = _order_by_time(times, concs)
    _auc_validate(t, c)
    total = 0.0
    for i in range(len(t) - 1):
        total += 0.5 * (float(c[i]) + float(c[i + 1])) * (t[i + 1] - t[i])  # type: ignore[arg-type]
    return total


def _loglinear_mean(c1: float, c2: float) -> float:
    """Logarithmic mean ``(c1 - c2) / ln(c1 / c2)`` of two positive floats.

    Cancellation-free for nearly equal endpoints (v0.2.1 errata): forming the
    ratio ``c_hi / c_lo`` first rounds it to a multiple of ``2^-52`` before the
    logarithm, so ``math.log(c_hi / c_lo)`` is badly quantised and the segment
    area can be off by up to ~50% (33.33% for ``1.5`` vs ``nextafter(1.5)``).
    Instead the difference ``diff = c_hi - c_lo`` (exact by Sterbenz when the
    ratio is within 2) is taken on the raw observations, the relative
    difference ``x = diff / c_lo`` is formed, and ``ln(1 + x)`` is evaluated
    with ``math.log1p``.  The result is symmetric in its arguments and has
    relative error of a few ulps across the float64 range.
    """
    if c1 == c2:
        return c1
    c_hi, c_lo = (c1, c2) if c1 > c2 else (c2, c1)
    diff = c_hi - c_lo
    x = diff / c_lo
    if math.isinf(x):
        # ratio exceeds the float64 range: the log-space denominator is large
        # (>= ~709), so subtracting the two logarithms has no cancellation.
        return diff / (math.log(c_hi) - math.log(c_lo))
    return diff / math.log1p(x)


def auc_loglinear(times: Sequence[float], concs: Sequence[Optional[float]]) -> Tuple[float, List[Dict[str, Any]]]:
    """Log-linear trapezoidal AUC with a linear fallback at zero endpoints.

    Returns ``(auc, fallback_segments)``.  A segment uses the log formula only
    when both endpoints are > 0; otherwise the linear trapezoid is used and the
    segment is listed in ``fallback_segments``.

    The log-linear segment area is ``log_mean(c1, c2) * dt`` with
    ``log_mean = (c_hi - c_lo) / log1p((c_hi - c_lo) / c_lo)`` — the same
    definition as ``(c1 - c2) / ln(c1 / c2)``, evaluated without the
    near-equal cancellation that affected v0.2.0 (see ``_loglinear_mean``).
    """
    t, c, _ = _order_by_time(times, concs)
    _auc_validate(t, c)
    total = 0.0
    fallback: List[Dict[str, Any]] = []
    for i in range(len(t) - 1):
        c1 = float(c[i])  # type: ignore[arg-type]
        c2 = float(c[i + 1])  # type: ignore[arg-type]
        dt = t[i + 1] - t[i]
        if c1 > 0 and c2 > 0:
            if c1 == c2:
                area = c1 * dt
            else:
                area = _loglinear_mean(c1, c2) * dt
        else:
            area = 0.5 * (c1 + c2) * dt
            fallback.append({"t1": t[i], "c1": c1, "t2": t[i + 1], "c2": c2, "linear_area": area})
        total += area
    return total, fallback


# --------------------------------------------------------------------------- #
# Case helpers
# --------------------------------------------------------------------------- #


def _get_input(case: Dict[str, Any]) -> Dict[str, Any]:
    inp = case.get("input")
    if not isinstance(inp, dict):
        raise ValueError("case has no 'input' object")
    return inp


def _targets(case: Dict[str, Any], keys: Iterable[str]) -> List[Tuple[str, Any, str]]:
    """Collect supplied values as ``(field, value, origin)``; origin reported/expected."""
    out: List[Tuple[str, Any, str]] = []
    for origin in ("reported", "expected"):
        block = case.get(origin)
        if not isinstance(block, dict):
            continue
        for k in keys:
            if k in block:
                v = block[k]
                if isinstance(v, float) and math.isnan(v):
                    v = None
                out.append((k, v, origin))
    return out


def _tie_summary(t: List[float], c: List[Optional[float]]) -> Dict[str, Any]:
    vals = [x for x in c if x is not None]
    if not vals:
        return {}
    cmax = max(vals)
    cmax_times = [tt for tt, cc in zip(t, c) if cc == cmax]
    cmin, tmin = cmin_tmin(t, c)
    cmin_times: List[float] = []
    if cmin is not None:
        cmax_i = c.index(cmax)
        cmin_times = [tt for tt, cc in zip(t[cmax_i + 1:], c[cmax_i + 1:]) if cc == cmin]
    return {
        "times_at_cmax": cmax_times,
        "n_at_cmax": len(cmax_times),
        "times_at_cmin_after_cmax": cmin_times,
        "n_at_cmin_after_cmax": len(cmin_times),
        "tie_rule": "first occurrence",
    }


def _sort_echo(times: Sequence[float], concs: Sequence[Optional[float]], labels: Optional[Sequence[Any]]) -> Dict[str, Any]:
    t, c, lab = _order_by_time(times, concs, labels)
    return {"time_sorted": t, "conc_sorted": c, "labels_sorted": lab}


# --------------------------------------------------------------------------- #
# PK-01 — Cmin / Tmin
# --------------------------------------------------------------------------- #


def evaluate_pk01(case: Dict[str, Any]) -> RuleResult:
    spec = _SPEC_BY_ID["PK-01"]
    inp = _get_input(case)
    try:
        t, c, blq_info = resolve_blq(inp)
    except ValueError as exc:
        return _result(spec, STATUS_FAIL, f"cannot evaluate Cmin: {exc}", {"error": str(exc)})
    labels = inp.get("index_labels")
    issues = validate_series(t, c, labels)
    if issues:
        return _result(spec, STATUS_FAIL, "invalid input: " + "; ".join(issues), {"issues": issues})

    cmin, tmin = cmin_tmin(t, c, labels)
    cmax, tmax = cmax_tmax(t, c, labels)
    targets = _targets(case, ("Cmin", "Tmin"))
    echo = _sort_echo(t, c, labels)
    evidence: Dict[str, Any] = {
        "conc_by_time": echo["conc_sorted"],
        "time_sorted": echo["time_sorted"],
        "index_labels_sorted": echo["labels_sorted"],
        "computed": {"Cmin": cmin, "Tmin": tmin, "Cmax": cmax, "Tmax": tmax},
        "ties": _tie_summary(t, c),
        "definition": "min over observations strictly after the first Cmax, time-ordered positions; first reach on ties",
        "targets": {f"{origin}.{k}": v for k, v, origin in targets},
    }
    if blq_info.get("blq_present"):
        evidence["blq"] = blq_info
    if not targets:
        return _result(spec, STATUS_WARN, "no Cmin/Tmin value supplied (reported or expected) to compare", evidence)

    mismatches = []
    for k, v, origin in targets:
        comp = cmin if k == "Cmin" else tmin
        if not _num_equal(comp, v):
            mismatches.append({"field": k, "origin": origin, "target": v, "computed": comp})
    if mismatches:
        detail = "; ".join(
            f"{m['origin']}.{m['field']}={_show(m['target'])} vs independent {_show(m['computed'])}" for m in mismatches
        )
        evidence["mismatches"] = mismatches
        if any(m["field"] == "Tmin" for m in mismatches) and all(
            m["field"] == "Tmin" or _num_equal(cmin, m["target"]) for m in mismatches
        ):
            evidence["trap"] = "Cmin value matches but Tmin differs — a Cmin-only check passes; the Tmin tie trap is only visible when Tmin is compared."
        return _result(spec, STATUS_FAIL, f"Cmin/Tmin mismatch — {detail}", evidence)
    return _result(
        spec,
        STATUS_PASS,
        f"independent Cmin={_show(cmin)} @ Tmin={_show(tmin)} matches {', '.join(f'{o}.{k}' for k, _, o in targets)}",
        evidence,
    )


# --------------------------------------------------------------------------- #
# PK-02 — Cmin vs Ctrough
# --------------------------------------------------------------------------- #


def evaluate_pk02(case: Dict[str, Any]) -> RuleResult:
    spec = _SPEC_BY_ID["PK-02"]
    inp = _get_input(case)
    try:
        t, c, _ = resolve_blq(inp)
    except ValueError as exc:
        return _result(spec, STATUS_FAIL, f"cannot evaluate Ctrough: {exc}", {"error": str(exc)})
    issues = validate_series(t, c, inp.get("index_labels"))
    if issues:
        return _result(spec, STATUS_FAIL, "invalid input: " + "; ".join(issues), {"issues": issues})

    tau = inp.get("tau")
    dose_time = float(inp.get("dose_time", 0.0) or 0.0)
    cmin, tmin = cmin_tmin(t, c)
    evidence: Dict[str, Any] = {
        "tau": tau,
        "dose_time": dose_time,
        "computed": {"Cmin": cmin, "Tmin": tmin, "Ctrough": None, "Ctrough_time": None},
    }
    if tau is None:
        return _result(
            spec,
            STATUS_WARN,
            "tau not supplied — Ctrough cannot be evaluated (Cmin is still defined independently)",
            evidence,
        )
    if not _is_num(tau) or float(tau) <= 0:
        return _result(spec, STATUS_FAIL, f"tau must be a positive number (got {tau!r})", evidence)
    tau_f = float(tau)
    ctr = ctrough(t, c, tau_f, dose_time)
    samples_at_tau = [tt for tt in t if abs((tt - dose_time) - tau_f) <= TIME_TOL * max(1.0, tau_f)]
    rep = case.get("reported") if isinstance(case.get("reported"), dict) else {}
    evidence["computed"]["Ctrough"] = ctr
    evidence["computed"]["Ctrough_time"] = dose_time + tau_f if ctr is not None else None
    evidence["samples_at_tau"] = samples_at_tau
    evidence["distinct_fields"] = ["Cmin/Tmin", "Ctrough/Ttrough"]

    targets = _targets(case, ("Ctrough",))
    evidence["targets"] = {f"{origin}.{k}": v for k, v, origin in targets}
    conflation = (
        "Cmin" in rep
        and "Ctrough" in rep
        and cmin is not None
        and ctr is not None
        and not _num_equal(cmin, ctr)
        and _num_equal(rep.get("Cmin"), rep.get("Ctrough"))
    )
    evidence["conflation_suspected"] = bool(conflation)

    mismatches = []
    for k, v, origin in targets:
        if not _num_equal(ctr, v):
            mismatches.append({"field": k, "origin": origin, "target": v, "computed": ctr})
    if mismatches:
        detail = "; ".join(
            f"{m['origin']}.{m['field']}={_show(m['target'])} vs independent Ctrough={_show(m['computed'])}" for m in mismatches
        )
        evidence["mismatches"] = mismatches
        if any(m["target"] is not None and ctr is None for m in mismatches):
            detail += " — no observation lies at TAD == tau, so Ctrough is undefined"
        return _result(spec, STATUS_FAIL, f"Ctrough mismatch — {detail}", evidence)
    if conflation:
        evidence["note"] = (
            f"reported Cmin == reported Ctrough == {_show(rep.get('Cmin'))} while independent "
            f"Cmin={_show(cmin)} @ {_show(tmin)} and Ctrough={_show(ctr)} @ TAD {_show(tau_f)} differ"
        )
        return _result(spec, STATUS_FAIL, "Cmin and Ctrough conflated — " + evidence["note"], evidence)
    if targets and ctr is None:
        return _result(
            spec,
            STATUS_PASS,
            f"Ctrough undefined as expected (no sample at TAD={_show(tau_f)}); Cmin={_show(cmin)} @ Tmin={_show(tmin)}",
            evidence,
        )
    msg = f"Cmin={_show(cmin)} @ Tmin={_show(tmin)} and Ctrough={_show(ctr)} @ TAD={_show(tau_f)} are handled as distinct fields"
    if targets:
        msg += f" and match {', '.join(f'{o}.{k}' for k, _, o in targets)}"
    return _result(spec, STATUS_PASS, msg, evidence)


# --------------------------------------------------------------------------- #
# PK-03 — Cmax / Tmax
# --------------------------------------------------------------------------- #


def evaluate_pk03(case: Dict[str, Any]) -> RuleResult:
    spec = _SPEC_BY_ID["PK-03"]
    inp = _get_input(case)
    try:
        t, c, _ = resolve_blq(inp)
    except ValueError as exc:
        return _result(spec, STATUS_FAIL, f"cannot evaluate Cmax: {exc}", {"error": str(exc)})
    issues = validate_series(t, c, inp.get("index_labels"))
    if issues:
        return _result(spec, STATUS_FAIL, "invalid input: " + "; ".join(issues), {"issues": issues})

    cmax, tmax = cmax_tmax(t, c)
    ts, cs, _ = _order_by_time(t, c)
    targets = _targets(case, ("Cmax", "Tmax"))
    evidence: Dict[str, Any] = {
        "computed": {"Cmax": cmax, "Tmax": tmax},
        "observed_times": list(ts),
        "ties": _tie_summary(ts, cs),
        "definition": "max observed concentration; Tmax = first observed sampling time reaching it",
        "targets": {f"{origin}.{k}": v for k, v, origin in targets},
    }
    if not targets:
        return _result(spec, STATUS_WARN, "no Cmax/Tmax value supplied (reported or expected) to compare", evidence)

    mismatches = []
    non_observed = []
    for k, v, origin in targets:
        comp = cmax if k == "Cmax" else tmax
        if not _num_equal(comp, v):
            mismatches.append({"field": k, "origin": origin, "target": v, "computed": comp})
        if k == "Tmax" and v is not None:
            if not any(_num_equal(tt, v) for tt in ts):
                non_observed.append({"origin": origin, "Tmax": v})
    if non_observed:
        evidence["non_observed_tmax"] = non_observed
    if mismatches:
        detail = "; ".join(
            f"{m['origin']}.{m['field']}={_show(m['target'])} vs independent {_show(m['computed'])}" for m in mismatches
        )
        if non_observed:
            detail += f" — Tmax {_show(non_observed[0]['Tmax'])} is not an observed sampling time ({ts})"
        evidence["mismatches"] = mismatches
        return _result(spec, STATUS_FAIL, f"Cmax/Tmax mismatch — {detail}", evidence)
    return _result(
        spec,
        STATUS_PASS,
        f"independent Cmax={_show(cmax)} @ Tmax={_show(tmax)} matches {', '.join(f'{o}.{k}' for k, _, o in targets)}",
        evidence,
    )


# --------------------------------------------------------------------------- #
# PK-04 — AUC
# --------------------------------------------------------------------------- #


def evaluate_pk04(case: Dict[str, Any]) -> RuleResult:
    spec = _SPEC_BY_ID["PK-04"]
    inp = _get_input(case)
    try:
        t, c, _ = resolve_blq(inp)
    except ValueError as exc:
        return _result(spec, STATUS_FAIL, f"cannot evaluate AUC: {exc}", {"error": str(exc)})
    issues = validate_series(t, c)
    if issues:
        return _result(spec, STATUS_FAIL, "invalid AUC input: " + "; ".join(issues), {"issues": issues})

    try:
        lin = auc_linear(t, c)
        ll, fb = auc_loglinear(t, c)
    except ValueError as exc:
        return _result(spec, STATUS_FAIL, f"AUC undefined: {exc}", {"error": str(exc)})

    ts, cs, _ = _order_by_time(t, c)
    method = inp.get("auc_method", "linear")
    evidence: Dict[str, Any] = {
        "time_sorted": ts,
        "conc_sorted": cs,
        "computed": {"AUC_linear": lin, "AUC_loglinear": ll},
        "n_segments": len(ts) - 1,
        "loglinear_fallback_segments": fb,
        "positive_segments": sum(1 for i in range(len(cs) - 1) if float(cs[i]) > 0 and float(cs[i + 1]) > 0),
        "auc_method_declared": method,
    }
    targets = _targets(case, ("AUC", "AUC_linear", "AUC_loglinear"))
    evidence["targets"] = {f"{origin}.{k}": v for k, v, origin in targets}
    if not targets:
        return _result(spec, STATUS_PASS, "AUC inputs valid (strictly increasing times, conc >= 0); no AUC value to compare", evidence)

    mismatches = []
    warn_notes = []
    for k, v, origin in targets:
        if k == "AUC_linear":
            comp: Optional[float] = lin
            other: Optional[float] = ll
        elif k == "AUC_loglinear":
            comp = ll
            other = lin
        else:  # generic AUC uses the declared method
            if method not in ("linear", "log-linear"):
                return _result(spec, STATUS_FAIL, f"unknown auc_method {method!r} (use 'linear' or 'log-linear')", evidence)
            comp = lin if method == "linear" else ll
            other = ll if method == "linear" else lin
        if not _num_equal(comp, v):
            m = {"field": k, "origin": origin, "target": v, "computed": comp}
            if other is not None and _num_equal(other, v):
                m["diagnosis"] = f"target equals the {'log-linear' if comp == lin else 'linear'} value ({_show(other)}), not the declared method ({_show(comp)})"
                m["matches_other_method"] = True
            mismatches.append(m)
        elif k == "AUC_loglinear" and fb:
            warn_notes.append(
                f"{origin}.AUC_loglinear matches the convention with a linear fallback on {len(fb)} zero-endpoint segment(s)"
            )
    if mismatches:
        detail = "; ".join(
            f"{m['origin']}.{m['field']}={_show(m['target'])} vs independent {_show(m['computed'])}" for m in mismatches
        )
        diag = [m["diagnosis"] for m in mismatches if m.get("diagnosis")]
        if diag:
            detail += " — " + diag[0]
        evidence["mismatches"] = mismatches
        return _result(spec, STATUS_FAIL, f"AUC mismatch — {detail}", evidence)
    if warn_notes:
        evidence["warn_notes"] = warn_notes
        return _result(
            spec,
            STATUS_WARN,
            "AUC matches, but " + warn_notes[0] + " (state the fallback convention explicitly)",
            evidence,
        )
    used = ", ".join(f"{o}.{k}" for k, _, o in targets)
    return _result(spec, STATUS_PASS, f"independent AUC_linear={_show(lin)}, AUC_loglinear={_show(ll)} match {used}", evidence)


# --------------------------------------------------------------------------- #
# PK-05 — BLQ
# --------------------------------------------------------------------------- #


def _metric_snapshot(t: List[float], c: List[float], tau: Optional[float] = None, dose_time: float = 0.0) -> Dict[str, Any]:
    snap: Dict[str, Any] = {"n_used": len(t)}
    if len(t) >= 1:
        snap["Cmax"], snap["Tmax"] = cmax_tmax(t, c)
        snap["Cmin"], snap["Tmin"] = cmin_tmin(t, c)
    else:
        snap["Cmax"] = snap["Tmax"] = snap["Cmin"] = snap["Tmin"] = None
    if tau is not None and _is_num(tau) and float(tau) > 0:
        snap["Ctrough"] = ctrough(t, c, float(tau), dose_time) if t else None
    if len(t) >= 2:
        try:
            snap["AUC_linear"] = auc_linear(t, c)
        except ValueError:
            snap["AUC_linear"] = None
        try:
            snap["AUC_loglinear"] = auc_loglinear(t, c)[0]
        except ValueError:
            snap["AUC_loglinear"] = None
    return snap


def evaluate_pk05(case: Dict[str, Any]) -> RuleResult:
    spec = _SPEC_BY_ID["PK-05"]
    inp = _get_input(case)
    raw = list(inp.get("conc", []))
    time = [float(x) for x in inp.get("time", [])]
    has_blq = any(x is None for x in raw)
    policy = inp.get("blq_policy")
    lloq = inp.get("lloq")
    evidence: Dict[str, Any] = {
        "n_obs": len(raw),
        "n_blq": sum(1 for x in raw if x is None),
        "blq_present": has_blq,
        "blq_policy": policy,
        "lloq": lloq,
        "allowed_policies": list(BLQ_POLICIES),
    }
    if not has_blq:
        evidence["applicable"] = False
        return _result(spec, STATUS_PASS, "no BLQ values (conc contains no null); BLQ policy not applicable", evidence)
    if policy not in BLQ_POLICIES:
        evidence["applicable"] = True
        return _result(
            spec,
            STATUS_FAIL,
            f"BLQ values present ({evidence['n_blq']} of {len(raw)}) but blq_policy is "
            f"{policy!r} — declare one of zero / lloq_half / drop",
            evidence,
        )
    try:
        t, c, info = resolve_blq(inp)
    except ValueError as exc:
        return _result(spec, STATUS_FAIL, f"BLQ policy cannot be applied: {exc}", evidence)
    evidence["substitutions"] = info["substitutions"]
    evidence["dropped_times"] = info["dropped_times"]
    tau = inp.get("tau")
    dose_time = float(inp.get("dose_time", 0.0) or 0.0)
    computed = _metric_snapshot(t, c, tau=tau, dose_time=dose_time)
    evidence["computed_under_policy"] = computed
    evidence["resolved_conc_by_time"] = c

    alternatives: Dict[str, Any] = {}
    for p in BLQ_POLICIES:
        if p == policy:
            continue
        try:
            tp, cp, _ = resolve_blq(dict(inp, blq_policy=p))
            alternatives[p] = _metric_snapshot(tp, cp, tau=tau, dose_time=dose_time)
        except ValueError:
            continue
    evidence["alternatives"] = alternatives

    keys = ("AUC_linear", "AUC_loglinear", "AUC", "Cmax", "Cmin", "Tmin", "Ctrough")
    targets = _targets(case, keys)
    evidence["targets"] = {f"{origin}.{k}": v for k, v, origin in targets}
    if not targets:
        return _result(
            spec,
            STATUS_PASS,
            f"BLQ policy '{policy}' declared for {evidence['n_blq']} BLQ value(s); no metric supplied to verify",
            evidence,
        )

    method = inp.get("auc_method", "linear")
    mismatches = []
    for k, v, origin in targets:
        if k == "AUC":
            comp = computed.get("AUC_linear") if method == "linear" else computed.get("AUC_loglinear")
        else:
            comp = computed.get(k)
        if not _num_equal(comp, v):
            m: Dict[str, Any] = {"field": k, "origin": origin, "target": v, "computed": comp}
            for alt_name, alt_snap in alternatives.items():
                alt_key = k if k != "AUC" else ("AUC_linear" if method == "linear" else "AUC_loglinear")
                if _num_equal(alt_snap.get(alt_key), v):
                    m["diagnosis"] = f"target matches policy '{alt_name}' ({_show(alt_snap.get(alt_key))}), not the declared '{policy}' ({_show(comp)})"
                    m["matches_alternative_policy"] = alt_name
                    break
            mismatches.append(m)
    if mismatches:
        detail = "; ".join(
            f"{m['origin']}.{m['field']}={_show(m['target'])} vs independent {_show(m['computed'])}" for m in mismatches
        )
        diag = [m["diagnosis"] for m in mismatches if m.get("diagnosis")]
        if diag:
            detail += " — " + diag[0]
        evidence["mismatches"] = mismatches
        return _result(spec, STATUS_FAIL, f"BLQ recomputation mismatch — {detail}", evidence)
    return _result(
        spec,
        STATUS_PASS,
        f"BLQ policy '{policy}' ({evidence['n_blq']} value(s)) reproduces {', '.join(f'{o}.{k}' for k, _, o in targets)}",
        evidence,
    )


# --------------------------------------------------------------------------- #
# PK-06 — tau and units
# --------------------------------------------------------------------------- #


def evaluate_pk06(case: Dict[str, Any]) -> RuleResult:
    spec = _SPEC_BY_ID["PK-06"]
    inp = _get_input(case)
    time_unit = inp.get("time_unit")
    conc_unit = inp.get("conc_unit")
    tau = inp.get("tau")
    dose_time = float(inp.get("dose_time", 0.0) or 0.0)
    time = [float(x) for x in inp.get("time", [])]
    evidence: Dict[str, Any] = {
        "time_unit": time_unit,
        "conc_unit": conc_unit,
        "tau": tau,
        "dose_time": dose_time,
        "recognized_conc_units": sorted(CONC_UNITS_TO_G_PER_L),
        "recognized_time_units": sorted(TIME_UNITS_TO_H),
    }
    problems: List[str] = []
    if conc_unit not in CONC_UNITS_TO_G_PER_L:
        problems.append(f"conc_unit missing or unrecognized: {conc_unit!r}")
    if time_unit not in TIME_UNITS_TO_H:
        problems.append(f"time_unit missing or unrecognized: {time_unit!r}")
    if not _is_num(tau) or float(tau) <= 0:
        problems.append(f"tau must be a positive number (got {tau!r})")
    if problems:
        evidence["problems"] = problems
        return _result(spec, STATUS_FAIL, "unit/tau problem — " + "; ".join(problems), evidence)

    tau_f = float(tau)
    tads = [tt - dose_time for tt in time]
    tol = TIME_TOL * max(1.0, abs(tau_f))
    beyond = [tt for tt, tad in zip(time, tads) if tad > tau_f + tol]
    pre = [tt for tt, tad in zip(time, tads) if tad < -tol]
    evidence["tad_range"] = [min(tads), max(tads)] if tads else None
    evidence["beyond_tau"] = beyond
    evidence["pre_dose"] = pre
    if beyond:
        return _result(
            spec,
            STATUS_FAIL,
            f"observation(s) at TAD {beyond} exceed tau={tau_f} {time_unit} — outside the dosing interval",
            evidence,
        )

    rep = case.get("reported") if isinstance(case.get("reported"), dict) else {}
    ru = rep.get("reported_units") if isinstance(rep.get("reported_units"), dict) else {}
    r_conc = ru.get("conc_unit", conc_unit)
    r_time = ru.get("time_unit", time_unit)
    if r_conc not in CONC_UNITS_TO_G_PER_L:
        evidence["reported_units"] = ru
        return _result(spec, STATUS_FAIL, f"reported_units.conc_unit unrecognized: {r_conc!r}", evidence)
    if r_time not in TIME_UNITS_TO_H:
        evidence["reported_units"] = ru
        return _result(spec, STATUS_FAIL, f"reported_units.time_unit unrecognized: {r_time!r}", evidence)

    conv_info = {
        "input": {"conc_unit": conc_unit, "time_unit": time_unit},
        "reported_units": {"conc_unit": r_conc, "time_unit": r_time},
    }
    unit_override = (r_conc != conc_unit) or (r_time != time_unit)
    evidence["unit_conversion"] = conv_info

    if unit_override and rep:
        try:
            t_res, c_res, _ = resolve_blq(inp)
        except ValueError as exc:
            return _result(spec, STATUS_FAIL, f"cannot verify unit conversion: {exc}", evidence)
        cmax, tmax = cmax_tmax(t_res, c_res)
        cmin, tmin = cmin_tmin(t_res, c_res)
        ctr = ctrough(t_res, c_res, tau_f, dose_time)
        indep = {"Cmax": cmax, "Cmin": cmin, "Ctrough": ctr, "Tmax": tmax, "Tmin": tmin}
        f_conc = CONC_UNITS_TO_G_PER_L[r_conc] / CONC_UNITS_TO_G_PER_L[conc_unit]
        f_time = TIME_UNITS_TO_H[r_time] / TIME_UNITS_TO_H[time_unit]
        comparisons = []
        label_errors = []
        for k in ("Cmax", "Cmin", "Ctrough", "Tmax", "Tmin"):
            if k not in rep or rep[k] is None:
                continue
            norm_val = rep.get(k)  # run_case normalizes reported values to input units
            if not _is_num(norm_val):
                continue
            norm_val = float(norm_val)
            comp = indep.get(k)
            f = f_conc if k in ("Cmax", "Cmin", "Ctrough") else f_time
            raw_val = norm_val / f  # as printed by the software, in reported_units
            row = {
                "field": k,
                "reported_in_reported_units": raw_val,
                "converted_to_input_units": norm_val,
                "independent_input_units": comp,
                "factor_reported_to_input": f,
            }
            comparisons.append(row)
            if not _num_equal(norm_val, comp):
                if comp is not None and _num_equal(raw_val, comp):
                    label_errors.append(row)
        evidence["comparisons"] = comparisons
        if label_errors:
            row = label_errors[0]
            factor = 1.0 / row["factor_reported_to_input"]
            return _result(
                spec,
                STATUS_FAIL,
                f"unit label mismatch — reported {row['field']}={_show(row['reported_in_reported_units'])} "
                f"{r_conc if row['field'] != 'Tmax' and row['field'] != 'Tmin' else r_time} converts to "
                f"{_show(row['converted_to_input_units'])} {conc_unit if row['field'] not in ('Tmax', 'Tmin') else time_unit} "
                f"but the independent value is {_show(row['independent_input_units'])} {conc_unit if row['field'] not in ('Tmax', 'Tmin') else time_unit} "
                f"(the printed number equals the input-unit value — unit label off by a factor of {_show(factor)})",
                evidence,
            )
        bad = [r for r in comparisons if not _num_equal(r["converted_to_input_units"], r["independent_input_units"])]
        if bad:
            r0 = bad[0]
            return _result(
                spec,
                STATUS_FAIL,
                f"unit conversion mismatch — {r0['field']}: {_show(r0['reported_in_reported_units'])} {r_conc} → "
                f"{_show(r0['converted_to_input_units'])} {conc_unit} vs independent {_show(r0['independent_input_units'])}",
                evidence,
            )
        msg = (
            f"units recognized ({conc_unit}, {time_unit}), tau={tau_f} {time_unit}, TAD within [0, tau]; "
            f"reported values in {r_conc}/{r_time} convert consistently"
        )
        if pre:
            return _result(spec, STATUS_WARN, msg + f" — pre-dose sample(s) at TAD<0: {pre}", evidence)
        return _result(spec, STATUS_PASS, msg, evidence)

    msg = f"units recognized ({conc_unit}, {time_unit}), tau={tau_f} {time_unit}, TAD within [0, tau]"
    if pre:
        return _result(spec, STATUS_WARN, msg + f" — pre-dose sample(s) at TAD<0: {pre}", evidence)
    return _result(spec, STATUS_PASS, msg, evidence)


# --------------------------------------------------------------------------- #
# Case runner
# --------------------------------------------------------------------------- #

_RUNNERS = {
    "PK-01": evaluate_pk01,
    "PK-02": evaluate_pk02,
    "PK-03": evaluate_pk03,
    "PK-04": evaluate_pk04,
    "PK-05": evaluate_pk05,
    "PK-06": evaluate_pk06,
}


def _normalize_reported(case: Dict[str, Any]) -> Tuple[Dict[str, Any], Optional[Dict[str, Any]]]:
    """Convert ``reported`` metrics from ``reported_units`` to the input units."""
    rep = case.get("reported")
    inp = case.get("input") or {}
    if not isinstance(rep, dict):
        return case, None
    ru = rep.get("reported_units")
    if not isinstance(ru, dict):
        return case, None
    out = dict(rep)
    info: Dict[str, Any] = {}
    r_conc, in_conc = ru.get("conc_unit"), inp.get("conc_unit")
    if r_conc and in_conc and r_conc != in_conc:
        if r_conc in CONC_UNITS_TO_G_PER_L and in_conc in CONC_UNITS_TO_G_PER_L:
            f = CONC_UNITS_TO_G_PER_L[r_conc] / CONC_UNITS_TO_G_PER_L[in_conc]
            for k in ("Cmax", "Cmin", "Ctrough"):
                if _is_num(out.get(k)):
                    out[k] = float(out[k]) * f
            info["conc_unit"] = {"from": r_conc, "to": in_conc, "factor": f}
    r_time, in_time = ru.get("time_unit"), inp.get("time_unit")
    if r_time and in_time and r_time != in_time:
        if r_time in TIME_UNITS_TO_H and in_time in TIME_UNITS_TO_H:
            f = TIME_UNITS_TO_H[r_time] / TIME_UNITS_TO_H[in_time]
            for k in ("Tmax", "Tmin"):
                if _is_num(out.get(k)):
                    out[k] = float(out[k]) * f
            info["time_unit"] = {"from": r_time, "to": in_time, "factor": f}
    if not info:
        return case, None
    new_case = dict(case)
    new_case["reported"] = out
    return new_case, info


def applicable_rules(case: Dict[str, Any]) -> List[str]:
    """Rules that have something to check on this case, in catalog order."""
    inp = case.get("input") if isinstance(case.get("input"), dict) else {}
    rep = case.get("reported") if isinstance(case.get("reported"), dict) else {}
    exp = case.get("expected") if isinstance(case.get("expected"), dict) else {}
    keys = set(rep) | set(exp)
    sel: List[str] = []
    if keys & {"Cmin", "Tmin"}:
        sel.append("PK-01")
    if "Ctrough" in keys or "tau" in inp:
        sel.append("PK-02")
    if keys & {"Cmax", "Tmax"}:
        sel.append("PK-03")
    if keys & {"AUC", "AUC_linear", "AUC_loglinear"} or "auc_method" in inp:
        sel.append("PK-04")
    if any(x is None for x in (inp.get("conc") or [])) or "blq_policy" in inp or "lloq" in inp:
        sel.append("PK-05")
    if any(k in inp for k in ("tau", "time_unit", "conc_unit", "dose_time")) or "reported_units" in rep:
        sel.append("PK-06")
    return sel


def run_case(case: Dict[str, Any], only: Optional[Sequence[str]] = None) -> List[RuleResult]:
    """Run the applicable rules (or ``only``) on one pk-audit case object."""
    if not isinstance(case, dict):
        raise ValueError("case must be a JSON object")
    norm_case, _ = _normalize_reported(case)
    ids = list(only) if only is not None else applicable_rules(norm_case)
    results: List[RuleResult] = []
    for rid in ids:
        runner = _RUNNERS.get(rid)
        if runner is None:
            raise ValueError(f"unknown rule id: {rid!r}")
        try:
            results.append(runner(norm_case))
        except Exception as exc:  # noqa: BLE001 — malformed input becomes a FAIL, never a crash
            results.append(
                RuleResult(
                    rule_id=rid,
                    title=_SPEC_BY_ID[rid].title,
                    status=STATUS_FAIL,
                    message=f"evaluation error: {type(exc).__name__}: {exc}",
                    evidence={"error": str(exc)},
                    remediation=_SPEC_BY_ID[rid].remediation,
                )
            )
    return results


def run_rules(case: Dict[str, Any], only: Optional[Sequence[str]] = None) -> List[RuleResult]:
    """Alias of :func:`run_case` kept for symmetry with other audit tools."""
    return run_case(case, only=only)


def summarise(results: Sequence[RuleResult]) -> Dict[str, int]:
    return {
        "pass": sum(1 for r in results if r.status == STATUS_PASS),
        "fail": sum(1 for r in results if r.status == STATUS_FAIL),
        "warn": sum(1 for r in results if r.status == STATUS_WARN),
    }
