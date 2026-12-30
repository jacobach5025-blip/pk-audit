"""ICRA (Independent Computational Reproducibility Audit) numeric verifier for pk-audit.

Provides:
- Cancellation-safe Bateman 1-compartment oral model (`bateman_stable`)
- Exact binary-input high-precision `mpmath` closed-form reference (`bateman_ref_mp`)
- Independent convolution-integral reference (`bateman_ref_quad`)
- Finite-guarded value checker (`check_value_against_ref`) that rejects NaN, Inf, and constant errors
- R14 verifier mutation self-test (`run_verifier_mutation_suite`)

Updated: 2026-12-30 18:22 KST
"""

from __future__ import annotations

import math
from typing import Callable, Dict

try:
    import mpmath as mp
except ImportError:  # pragma: no cover - optional extra `pk-audit[icra]`
    mp = None  # type: ignore[assignment]


def bateman_stable(ka: float, ke: float, t: float) -> float:
    """Cancellation-safe Bateman 1-compartment concentration (dose=1, V=1, F=1).

    Uses ``-expm1(-z) / z`` with ``z = abs(ka - ke) * t`` to avoid catastrophic
    cancellation when ``ka`` is close to ``ke``.
    """
    z = abs(ka - ke) * t
    factor = -math.expm1(-z) / z if z else 1.0
    return ka * t * math.exp(-min(ka, ke) * t) * factor


def _require_mpmath() -> None:
    if mp is None:
        raise RuntimeError(
            "mpmath is required for ICRA high-precision checks. "
            "Install with: pip install 'pk-audit[icra]'"
        )


def bateman_ref_mp(ka: float, ke: float, t: float, dps: int = 80):
    """High-precision closed-form Bateman reference using exact IEEE-754 float values."""
    _require_mpmath()
    with mp.workdps(dps):
        mka, mke, mt = mp.mpf(ka), mp.mpf(ke), mp.mpf(t)
        if mt == 0:
            return mp.mpf(0)
        if mka == mke:
            return mka * mt * mp.exp(-mka * mt)
        z = (mka - mke) * mt
        return mka * mt * mp.exp(-mke * mt) * (-mp.expm1(-z) / z)


def bateman_ref_quad(ka: float, ke: float, t: float, dps: int = 80):
    """Independent convolution integral: ``integral_0^t ka*exp(-ka*s)*exp(-ke*(t-s)) ds``."""
    _require_mpmath()
    with mp.workdps(dps):
        if t == 0.0:
            return mp.mpf(0)
        mka, mke, mt = mp.mpf(ka), mp.mpf(ke), mp.mpf(t)
        return mp.quad(lambda s: mka * mp.exp(-mka * s) * mp.exp(-mke * (mt - s)), [0, mt])


def check_value_against_ref(
    val: float,
    ref,
    abs_tol: str = "1e-15",
    rel_tol: str = "1e-12",
    dps: int = 80,
) -> bool:
    """Return True iff ``val`` is finite and within ``abs_tol + rel_tol * abs(ref)``.

    Explicitly guards against IEEE-754 ``NaN`` comparisons returning ``False``
    on ``error > tol`` checks (ICRA R14).
    """
    _require_mpmath()
    if not isinstance(val, (int, float)) or not math.isfinite(val):
        return False
    with mp.workdps(dps):
        mval = mp.mpf(val)
        mref = mp.mpf(ref)
        tol = mp.mpf(abs_tol) + mp.mpf(rel_tol) * abs(mref)
        return bool(abs(mval - mref) <= tol)


def run_verifier_mutation_suite(
    checker: Callable[[float, object], bool],
    ref_value: float = 0.36787944117144233,
) -> Dict[str, bool]:
    """ICRA R14: verify a checker rejects all 5 sabotage mutants.

    Returns a mapping ``mutant_name -> rejected (True means checker passed the test)``.
    """
    mutants = {
        "nan": float("nan"),
        "pos_inf": float("inf"),
        "neg_inf": float("-inf"),
        "constant_zero": 0.0,
        "negated": -ref_value,
    }
    return {name: (not bool(checker(bad_val, ref_value))) for name, bad_val in mutants.items()}
