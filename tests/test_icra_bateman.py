"""ICRA 4-pillar test suite for pk-audit (Hypothesis + mpmath + SymPy + pytest + R14 mutations).

Updated: 2026-12-30 18:30 KST
"""

from __future__ import annotations

import math

import numpy as np
import pytest

mp = pytest.importorskip("mpmath")
sp = pytest.importorskip("sympy")
hypothesis = pytest.importorskip("hypothesis")
from hypothesis import given, settings, strategies as st  # noqa: E402

from pk_audit.icra import (  # noqa: E402
    bateman_ref_mp,
    bateman_ref_quad,
    bateman_stable,
    check_value_against_ref,
    run_verifier_mutation_suite,
)


def _bateman_naive(ka: float, ke: float, t: float) -> float:
    """Intentionally naive implementation vulnerable to catastrophic cancellation."""
    if ka == ke:
        return ka * t * math.exp(-ka * t)
    return ka * (math.exp(-ke * t) - math.exp(-ka * t)) / (ka - ke)


def test_r14_verifier_mutation_suite():
    results = run_verifier_mutation_suite(check_value_against_ref)
    assert all(results.values()), f"Verifier failed R14 checks: {results}"
    assert len(results) == 10


def test_claude_audit_counterexamples_fixed():
    # 1) ref_mp extreme stiffness (previously 1.0e-90 instead of ~1.38e-177)
    r_extreme = bateman_ref_mp(1.0, 1e90, 200.0, dps=120)
    with mp.workdps(120):
        expected = mp.mpf(1.0) / (mp.mpf(1e90) - mp.mpf(1.0)) * mp.exp(mp.mpf(-200.0))
        assert abs(r_extreme - expected) / expected < mp.mpf("1e-80")

    # 2) bateman_stable extreme ka*t overflow (previously nan instead of 1.0)
    assert bateman_stable(1e308, 1e-308, 10.0) == pytest.approx(1.0, rel=1e-12)

    # 3) numpy uint8 wraparound (previously -3.74e108 instead of ~0.2325)
    val_u8 = bateman_stable(np.uint8(1), np.uint8(2), np.uint8(1))
    assert check_value_against_ref(val_u8, bateman_ref_mp(1.0, 2.0, 1.0))

    # 4) non-finite ref, bool, numpy scalar, huge int
    assert check_value_against_ref(1.0, float("inf")) is False
    assert check_value_against_ref(1.0, float("nan")) is False
    assert check_value_against_ref(True, 1.0) is False
    assert check_value_against_ref(np.float32(1.0), 1.0) is True
    assert check_value_against_ref(np.int64(1), 1.0) is True
    assert check_value_against_ref(10**400, 1.0) is False

    # 5) domain validation rejects negative & bool
    with pytest.raises(ValueError):
        bateman_stable(1.0, 1.0, -1.0)
    with pytest.raises(ValueError):
        bateman_stable(-0.5, 1.0, 1.0)
    with pytest.raises(TypeError):
        bateman_stable(True, 1.0, 1.0)


def test_chatgpt_audit_counterexamples_fixed():
    # 1) bateman_ref_quad relative accuracy at large t (previously 1.188% error at ka=10, ke=5, t=100)
    r_closed = bateman_ref_mp(10.0, 5.0, 100.0, dps=120)
    r_quad = bateman_ref_quad(10.0, 5.0, 100.0, dps=120)
    with mp.workdps(120):
        rel_err = abs(r_closed - r_quad) / r_closed
        assert rel_err < mp.mpf("1e-60")

    # 2) Premature underflow: ka=ke=8, t=93.25 -> 746 * exp(-746) ~= 7.7456e-322 (not 0.0!)
    r_u = bateman_ref_mp(8.0, 8.0, 93.25, dps=120)
    val_u = bateman_stable(8.0, 8.0, 93.25)
    assert val_u > 0.0
    with mp.workdps(120):
        assert abs(mp.mpf(val_u) - r_u) / r_u < mp.mpf("1e-2")

    # 3) Physical non-negativity + exact 0 at t=0 + inf prod guard (log(inf)-inf -> nan)
    assert bateman_stable(1.0, 1.0, 0.0) == 0.0
    assert bateman_stable(1.0, 1.0, 42.0) > 0.0
    assert bateman_stable(1e308, 1e308, 2.0) == 0.0
    assert bateman_stable(2.0, 2.0, 1e308) == 0.0
    assert check_value_against_ref(0.5, 1.0, abs_tol=True) is False
    assert check_value_against_ref(0.5, 1.0, rel_tol=True) is False


def test_sympy_two_sided_limit():
    ka, ke, t = sp.symbols("ka ke t", positive=True)
    expr = ka * (sp.exp(-ke * t) - sp.exp(-ka * t)) / (ka - ke)
    expected = ke * t * sp.exp(-ke * t)
    assert sp.simplify(sp.limit(expr, ka, ke, "+") - expected) == 0
    assert sp.simplify(sp.limit(expr, ka, ke, "-") - expected) == 0


@pytest.mark.parametrize(
    "ka,ke,t",
    [
        (1.0, math.nextafter(1.0, math.inf), 1.0),
        (1.0, math.nextafter(1.0, math.inf), 0.25),
        (0.1, math.nextafter(0.1, -math.inf), 0.25),
        (10.0, math.nextafter(10.0, -math.inf), 0.1),
        (0.5, 0.5, 2.0),
    ],
)
def test_mpmath_integral_and_cancellation_regression(ka: float, ke: float, t: float):
    r_closed = bateman_ref_mp(ka, ke, t)
    r_quad = bateman_ref_quad(ka, ke, t)
    with mp.workdps(80):
        assert abs(r_closed - r_quad) < mp.mpf("1e-60")
    assert check_value_against_ref(bateman_stable(ka, ke, t), r_quad)
    if ka != ke:
        assert not check_value_against_ref(_bateman_naive(ka, ke, t), r_quad)


def test_subnormal_underflow_note():
    """Subnormal t=5e-324 has 100% relative error (underflows to 0.0) but satisfies abs_tol."""
    ka, ke, t = 0.5, 1.0, 5e-324
    r = bateman_ref_mp(ka, ke, t)
    val = bateman_stable(ka, ke, t)
    assert val == 0.0
    assert check_value_against_ref(val, r)  # passes absolute tolerance 1e-15


@settings(max_examples=300, deadline=None, derandomize=True)
@given(
    ka=st.floats(min_value=0.01, max_value=10.0, allow_nan=False, allow_infinity=False),
    delta_ulps=st.integers(min_value=-500, max_value=500),
    t=st.floats(min_value=0.0, max_value=100.0, allow_nan=False, allow_infinity=False),
)
def test_hypothesis_near_equal_bateman_stable(ka: float, delta_ulps: int, t: float):
    ke = min(10.0, max(0.01, ka + delta_ulps * math.ulp(ka)))
    r = bateman_ref_mp(ka, ke, t)
    val = bateman_stable(ka, ke, t)
    assert val >= 0.0
    assert check_value_against_ref(val, r)


@settings(max_examples=300, deadline=None, derandomize=True)
@given(
    ka=st.floats(min_value=0.01, max_value=10.0, allow_nan=False, allow_infinity=False),
    ke=st.floats(min_value=0.01, max_value=10.0, allow_nan=False, allow_infinity=False),
    t=st.floats(min_value=0.0, max_value=100.0, allow_nan=False, allow_infinity=False),
)
def test_hypothesis_full_domain_bateman_stable(ka: float, ke: float, t: float):
    r = bateman_ref_mp(ka, ke, t)
    assert check_value_against_ref(bateman_stable(ka, ke, t), r)
