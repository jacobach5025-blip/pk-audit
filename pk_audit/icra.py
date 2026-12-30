"""ICRA (Independent Computational Reproducibility Audit) numeric verifier for pk-audit.

Provides:
- Domain-validated, overflow/cancellation-safe Bateman 1-compartment oral model (`bateman_stable`)
- Exact binary-input high-precision `mpmath` closed-form reference (`bateman_ref_mp`)
- Independent convolution-integral reference (`bateman_ref_quad`)
- Finite-guarded value checker (`check_value_against_ref`) rejecting NaN, Inf, bool,
  non-finite references, huge ints, and constant errors
- R14 verifier mutation + positive-control self-test (`run_verifier_mutation_suite`)

Updated: 2026-12-30 18:30 KST
"""

from __future__ import annotations

import math
import numbers
from typing import Callable, Dict

try:
    import mpmath as mp
except ImportError:  # pragma: no cover - optional extra `pk-audit[icra]`
    mp = None  # type: ignore[assignment]


def _require_mpmath() -> None:
    if mp is None:
        raise RuntimeError(
            "mpmath is required for ICRA high-precision checks. "
            "Install with: pip install 'pk-audit[icra]'"
        )


def _to_nonneg_real_float(x: object, name: str) -> float:
    """Convert a real scalar (excluding bool) to a finite non-negative Python float."""
    if isinstance(x, bool) or not isinstance(x, numbers.Real):
        raise TypeError(f"{name} must be a real scalar (not bool), got {type(x).__name__}")
    try:
        val = float(x)
    except OverflowError as exc:
        raise ValueError(f"{name} overflows IEEE-754 float64") from exc
    if not math.isfinite(val) or val < 0.0:
        raise ValueError(f"{name} must be finite and >= 0, got {val!r}")
    return val


def bateman_stable(ka: object, ke: object, t: object) -> float:
    """Cancellation- and overflow-safe Bateman 1-compartment concentration (dose=1, V=1, F=1).

    Rejects bool, complex, negative, and non-finite inputs.
    Uses ``min(ka, ke)`` factoring and splits at ``z = abs(ka - ke) * t <= 1`` vs ``> 1``
    to prevent both catastrophic cancellation and intermediate ``ka * t`` overflow.
    """
    fka = _to_nonneg_real_float(ka, "ka")
    fke = _to_nonneg_real_float(ke, "ke")
    ft = _to_nonneg_real_float(t, "t")
    if ft == 0.0 or fka == 0.0:
        return 0.0
    m = min(fka, fke)
    d = abs(fka - fke)
    z = d * ft
    prod = m * ft
    if math.isinf(prod):
        return 0.0
    # Avoid premature underflow of exp(-m*t) when m*t > 700 (e.g., 8, 8, 93.25 -> 746*e^-746)
    if z == 0.0:
        pref = fka * ft
        if prod > 700.0 and pref > 0.0:
            if math.isinf(pref):
                return math.exp(math.log(fka) + math.log(ft) - prod)
            return math.exp(math.log(pref) - prod)
        return pref * math.exp(-prod)
    if z <= 1.0:
        pref = fka * ft * (-math.expm1(-z) / z)
    else:
        pref = (fka / d) * (-math.expm1(-z))
    if prod > 700.0 and pref > 0.0:
        if math.isinf(pref):
            return math.exp(math.log(fka) + math.log(ft) - prod)
        return math.exp(math.log(pref) - prod)
    return pref * math.exp(-prod)


def bateman_ref_mp(ka: object, ke: object, t: object, dps: int = 80):
    """High-precision closed-form Bateman reference using exact IEEE-754 float inputs."""
    _require_mpmath()
    fka = _to_nonneg_real_float(ka, "ka")
    fke = _to_nonneg_real_float(ke, "ke")
    ft = _to_nonneg_real_float(t, "t")
    with mp.workdps(dps):
        if ft == 0.0 or fka == 0.0:
            return mp.mpf(0)
        mka, mke, mt = mp.mpf(fka), mp.mpf(fke), mp.mpf(ft)
        m = min(mka, mke)
        d = abs(mka - mke)
        if d == 0:
            return mka * mt * mp.exp(-m * mt)
        z = d * mt
        if z <= 1:
            return mka * mt * mp.exp(-m * mt) * (-mp.expm1(-z) / z)
        return (mka / d) * mp.exp(-m * mt) * (-mp.expm1(-z))


def bateman_ref_quad(ka: object, ke: object, t: object, dps: int = 80):
    """Independent convolution integral: ``integral_0^t ka*exp(-ka*s)*exp(-ke*(t-s)) ds``."""
    _require_mpmath()
    fka = _to_nonneg_real_float(ka, "ka")
    fke = _to_nonneg_real_float(ke, "ke")
    ft = _to_nonneg_real_float(t, "t")
    with mp.workdps(dps):
        if ft == 0.0 or fka == 0.0:
            return mp.mpf(0)
        mka, mke, mt = mp.mpf(fka), mp.mpf(fke), mp.mpf(ft)
        # Factor out slow exponential to preserve relative accuracy at large t
        m = min(mka, mke)
        d = abs(mka - mke)
        if d == 0:
            return mka * mt * mp.exp(-m * mt)
        # Integral_0^t exp(-d * u) du = (1 - exp(-d*t)) / d, factored outside exp(-m*t)
        return mka * mp.exp(-m * mt) * mp.quad(lambda u: mp.exp(-d * u), [0, mt])


def check_value_against_ref(
    val: object,
    ref: object,
    abs_tol: str = "1e-15",
    rel_tol: str = "1e-12",
    dps: int = 80,
) -> bool:
    """Return True iff ``val`` and ``ref`` are finite reals within ``abs_tol + rel_tol * abs(ref)``.

    Explicitly rejects bool, complex, None, NaN, Inf, non-finite references, and
    overflowing integers (ICRA R14).
    """
    _require_mpmath()
    if isinstance(val, bool) or not isinstance(val, numbers.Real):
        return False
    try:
        fval = float(val)
    except OverflowError:
        return False
    if not math.isfinite(fval):
        return False

    if isinstance(ref, bool) or isinstance(abs_tol, bool) or isinstance(rel_tol, bool):
        return False
    with mp.workdps(dps):
        try:
            mref = ref if isinstance(ref, mp.mpf) else mp.mpf(ref)
            matol = mp.mpf(abs_tol)
            mrtol = mp.mpf(rel_tol)
        except (TypeError, ValueError, OverflowError):
            return False
        if not (mp.isfinite(mref) and mp.isfinite(matol) and mp.isfinite(mrtol)):
            return False
        if matol < 0 or mrtol < 0:
            return False
        mval = mp.mpf(fval)
        tol = matol + mrtol * abs(mref)
        return bool(abs(mval - mref) <= tol)


def run_verifier_mutation_suite(
    checker: Callable[[object, object], bool],
    ref_value: float = 0.36787944117144233,
) -> Dict[str, bool]:
    """ICRA R14: verify a checker accepts ``ref_value`` and rejects all 7 sabotage mutants.

    Returns a mapping ``case_name -> passed (True means checker behaved as required)``.
    """
    mutants = {
        "nan": float("nan"),
        "pos_inf": float("inf"),
        "neg_inf": float("-inf"),
        "constant_zero": 0.0,
        "negated": -ref_value,
        "near_miss_plus": ref_value * (1.0 + 1e-9),
        "near_miss_minus": ref_value * (1.0 - 1e-9),
        "outside_rel_tol": ref_value * (1.0 + 2e-12),
    }
    results: Dict[str, bool] = {
        "positive_ref": (checker(ref_value, ref_value) is True),
        "inside_rel_tol": (checker(ref_value * (1.0 + 5e-13), ref_value) is True),
    }
    for name, bad_val in mutants.items():
        results[name] = (checker(bad_val, ref_value) is False)
    return results
