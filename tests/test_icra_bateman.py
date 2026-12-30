"""ICRA 4-pillar test suite for pk-audit (Hypothesis + mpmath + SymPy + pytest + R14 mutations).

Updated: 2026-12-30 18:22 KST
"""

from __future__ import annotations

import math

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
    assert all(results.values()), f"Verifier failed to reject mutants: {results}"
    assert len(results) == 5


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
    ke = ka + delta_ulps * math.ulp(ka)
    if not (0.01 <= ke <= 10.0):
        return
    r = bateman_ref_mp(ka, ke, t)
    assert check_value_against_ref(bateman_stable(ka, ke, t), r)


@settings(max_examples=300, deadline=None, derandomize=True)
@given(
    ka=st.floats(min_value=0.01, max_value=10.0, allow_nan=False, allow_infinity=False),
    ke=st.floats(min_value=0.01, max_value=10.0, allow_nan=False, allow_infinity=False),
    t=st.floats(min_value=0.0, max_value=100.0, allow_nan=False, allow_infinity=False),
)
def test_hypothesis_full_domain_bateman_stable(ka: float, ke: float, t: float):
    r = bateman_ref_mp(ka, ke, t)
    assert check_value_against_ref(bateman_stable(ka, ke, t), r)
