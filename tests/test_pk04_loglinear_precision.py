"""v0.2.1 errata regression tests — PK-04 log-linear AUC near-equal cancellation.

Updated: 2026-12-30 22:50 KST

Before v0.2.1, ``auc_loglinear`` computed a segment as
``(c1 - c2) * dt / math.log(c1 / c2)``.  When the two endpoints are within one
float64 ulp, ``c1 / c2`` rounds to ``1.0`` (or a couple of ulps above 1), so
``math.log`` returned a denominator quantised to 2^-52 (or 2^-51), so the
segment area was off by up to ~50%.  For ``1.5`` and
``math.nextafter(1.5, inf)`` the area came out as 1.0 or 2.0 instead of 1.5
(33.33% error), and PK-04 PASSed reported AUC values of 1.0 and 2.0.

v0.2.1 evaluates the logarithmic mean as
``(c_hi - c_lo) / math.log1p((c_hi - c_lo) / c_lo)`` (``_loglinear_mean``).

The five fixtures mirror ``PK04_regression.py`` (external review attachment):
near-down, near-up, flat, regular-down, regular-up.  The Hypothesis tests
compare against an 80-digit mpmath reference built from the exact float64
inputs, with no Decimal exponent limits.
"""

from __future__ import annotations

import math

import pytest

mp = pytest.importorskip("mpmath")
hypothesis = pytest.importorskip("hypothesis")
from hypothesis import assume, given, settings, strategies as st  # noqa: E402

from pk_audit import rules  # noqa: E402

LO = 1.5
HI = math.nextafter(LO, math.inf)

#: (label, first endpoint, second endpoint, value the buggy v0.2.0 reported
#: or accepted wrongly, correct verdict target is the mpmath reference)
REGRESSION_FIXTURES = [
    ("near-down", HI, LO, 1.0),
    ("near-up", LO, HI, 2.0),
    ("flat", LO, LO, 1.0),
    ("regular-down", 4.0, 2.0, 3.0),
    ("regular-up", 2.0, 4.0, 3.0),
]

#: measured worst relative error on the normal float64 range is ~2.6e-16
#: (~1.2 ulp); the bound below leaves ~40x headroom for dt multiplication.
REL_TOL = 1e-14


def _mp_reference(a: float, b: float):
    """Logarithmic mean over a unit interval from exact float64 inputs (80 dps)."""
    with mp.workdps(80):
        x, y = mp.mpf(a), mp.mpf(b)
        if x == y:
            return x
        return (x - y) / (mp.log(x) - mp.log(y))


def _assert_matches_mp(got: float, a: float, b: float) -> None:
    assert math.isfinite(got)
    lo, hi = (a, b) if a <= b else (b, a)
    assert lo <= got <= hi
    with mp.workdps(80):
        ref = _mp_reference(a, b)
        rel = abs(mp.mpf(got) - ref) / abs(ref)
        assert rel < mp.mpf(REL_TOL), f"got={got!r} ref={mp.nstr(ref, 25)} rel={mp.nstr(rel, 5)}"


def _pk04(reported: float):
    case = {
        "input": {"time": [0.0, 1.0], "conc": [0.0, 0.0], "auc_method": "log-linear"},
        "reported": {"AUC": reported},
    }
    return case


def _verdict(a: float, b: float, reported: float) -> str:
    case = _pk04(reported)
    case["input"]["conc"] = [a, b]
    result, = rules.run_case(case, only=["PK-04"])
    assert not result.evidence.get("error"), result.message
    return result.status


@pytest.mark.parametrize("label,a,b,wrong", REGRESSION_FIXTURES, ids=[f[0] for f in REGRESSION_FIXTURES])
def test_pk04_regression_five_fixtures(label, a, b, wrong):
    got, fallback = rules.auc_loglinear([0.0, 1.0], [a, b])
    assert fallback == []
    ref = float(_mp_reference(a, b))
    # the regression fixture budget is rel_tol 1e-12 (unit interval)
    assert math.isclose(got, ref, rel_tol=1e-12, abs_tol=0.0)
    _assert_matches_mp(got, a, b)
    # symmetric in the two endpoints
    rev, _ = rules.auc_loglinear([0.0, 1.0], [b, a])
    assert rev == got
    # verdict: the reference value PASSes, the wrong (old buggy) value FAILs
    assert _verdict(a, b, ref) == rules.STATUS_PASS
    assert _verdict(a, b, wrong) == rules.STATUS_FAIL


def test_pk04_one_ulp_pair_gives_exactly_the_log_mean():
    # v0.2.0 returned 1.0000000000000002 (near-down) and 2.0 (near-up)
    down, fb_down = rules.auc_loglinear([0.0, 1.0], [HI, LO])
    up, fb_up = rules.auc_loglinear([0.0, 1.0], [LO, HI])
    assert fb_down == [] and fb_up == []
    assert down == 1.5 and up == 1.5
    # the five-fixture verdicts for the two one-ulp pairs
    assert _verdict(HI, LO, 1.5) == rules.STATUS_PASS
    assert _verdict(HI, LO, 1.0) == rules.STATUS_FAIL
    assert _verdict(LO, HI, 1.5) == rules.STATUS_PASS
    assert _verdict(LO, HI, 2.0) == rules.STATUS_FAIL
    # flat segment stays the rectangle
    flat, fb_flat = rules.auc_loglinear([0.0, 2.0], [LO, LO])
    assert fb_flat == [] and flat == 3.0


def test_pk04_dt_scaling_and_zero_endpoint_fallback():
    a, b = 2.0, 4.0
    unit, _ = rules.auc_loglinear([0.0, 1.0], [a, b])
    double, _ = rules.auc_loglinear([0.0, 2.0], [a, b])
    assert double == 2.0 * unit
    # zero endpoint → linear trapezoid fallback, never the log formula
    area, fb = rules.auc_loglinear([0.0, 1.0], [0.0, 6.0])
    assert len(fb) == 1 and area == 3.0
    area, fb = rules.auc_loglinear([0.0, 1.0], [6.0, 0.0])
    assert len(fb) == 1 and area == 3.0
    area, fb = rules.auc_loglinear([0.0, 1.0], [0.0, 0.0])
    assert len(fb) == 1 and area == 0.0
    # dt == 0 (duplicate times) is rejected, not divided by
    with pytest.raises(ValueError):
        rules.auc_loglinear([1.0, 1.0], [1.5, 1.5])
    with pytest.raises(ValueError):
        rules.auc_loglinear([0.0, 1.0, 1.0], [1.0, 1.0, 1.0])


@pytest.mark.parametrize(
    "a,b",
    [
        (1e300, 1e-300),                 # ratio overflows float64 → log-space branch
        (1e-300, 1e300),
        (1.7976931348623157e308, 1.0),   # max float vs 1
        (1.0, 1.7976931348623157e308),
        (1.7976931348623157e308, 1.7976931348623157e308),  # flat max float
        (5e-324, 5e-324),                # flat min subnormal
        (2.2250738585072014e-308, 2.2250738585072014e-308 * 2.0),  # min normal × 2
        (1.0, math.nextafter(1.0, 2.0)),
        (1e-300, math.nextafter(1e-300, math.inf)),
    ],
)
def test_pk04_extreme_endpoints_finite_and_accurate(a, b):
    got, fb = rules.auc_loglinear([0.0, 1.0], [a, b])
    assert fb == []
    assert not math.isnan(got) and not math.isinf(got)
    if a != b:
        _assert_matches_mp(got, a, b)
    else:
        assert got == a


def test_pk04_subnormal_pair_stays_in_bounds_without_error():
    # Result magnitude is below the subnormal spacing precision, so only
    # finiteness and endpoint bounds are claimed (no NaN / ZeroDivisionError).
    a, b = 5e-324, 1e-323
    got, fb = rules.auc_loglinear([0.0, 1.0], [a, b])
    assert fb == []
    assert math.isfinite(got)
    assert a <= got <= b
    assert _verdict(a, b, got) == rules.STATUS_PASS


@st.composite
def _near_pair(draw):
    """Two positive normal float64 values within ±500 ulps of each other."""
    exp = draw(st.integers(min_value=-1020, max_value=1020))
    mant = draw(st.integers(min_value=0, max_value=(1 << 52) - 1))
    base = math.ldexp(1.0 + mant * 2.0 ** -52, exp)
    assume(math.isfinite(base) and base > 0)
    delta = draw(st.integers(min_value=-500, max_value=500))
    other = base
    direction = math.inf if delta > 0 else -math.inf
    for _ in range(abs(delta)):
        other = math.nextafter(other, direction)
        if not (math.isfinite(other) and other > 0):
            other = base
            break
    return base, other


@settings(max_examples=300, deadline=None, derandomize=True)
@given(pair=_near_pair())
def test_hypothesis_near_equal_loglinear_vs_mpmath(pair):
    a, b = pair
    got, fb = rules.auc_loglinear([0.0, 1.0], [a, b])
    assert fb == []
    _assert_matches_mp(got, a, b)
    # symmetry is exact because the helper orders (c_hi, c_lo)
    rev, _ = rules.auc_loglinear([0.0, 1.0], [b, a])
    assert rev == got


@st.composite
def _wide_pair(draw):
    """Positive normal float64 values, exponents spread to hit the log-space branch."""
    def _one():
        exp = draw(st.integers(min_value=-300, max_value=300))
        mant = draw(st.integers(min_value=0, max_value=(1 << 52) - 1))
        return math.ldexp(1.0 + mant * 2.0 ** -52, exp)

    a = _one()
    b = _one()
    assume(math.isfinite(a) and math.isfinite(b) and a > 0 and b > 0)
    return a, b


@settings(max_examples=300, deadline=None, derandomize=True)
@given(pair=_wide_pair())
def test_hypothesis_wide_range_loglinear_vs_mpmath(pair):
    a, b = pair
    got, fb = rules.auc_loglinear([0.0, 1.0], [a, b])
    assert fb == []
    _assert_matches_mp(got, a, b)


@settings(max_examples=100, deadline=None, derandomize=True)
@given(pair=_wide_pair(), dt=st.floats(min_value=1e-3, max_value=1e3, allow_nan=False, allow_infinity=False))
def test_hypothesis_segment_area_scales_with_dt(pair, dt):
    a, b = pair
    got, _ = rules.auc_loglinear([0.0, dt], [a, b])
    unit, _ = rules.auc_loglinear([0.0, 1.0], [a, b])
    with mp.workdps(80):
        expected = mp.mpf(unit) * mp.mpf(dt)
        if mp.isfinite(expected) and expected != 0:
            rel = abs(mp.mpf(got) - expected) / abs(expected)
            assert rel < mp.mpf("1e-13")
