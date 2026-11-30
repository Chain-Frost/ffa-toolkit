"""Outward deterministic transforms for estimated-scale lognormal references.

These are interval primitives, not admission of any new precision output.
"""

from decimal import Decimal, DecimalException
from math import isfinite

from ffa_methods.censored_reference import (
    CensoredReferenceError,
    ReferenceBounds,
    _Arithmetic,  # pyright: ignore[reportPrivateUsage]
    _point,  # pyright: ignore[reportPrivateUsage]
)

_MAX_NORMAL_ARGUMENT = Decimal(64)
_NORMAL_BISECTIONS = 64


def _search_tail(a: _Arithmetic, target: Decimal, *, lower_bound: bool) -> Decimal:
    low, high = Decimal(0), _MAX_NORMAL_ARGUMENT
    for _ in range(_NORMAL_BISECTIONS):
        # At most 64 halvings of 64: all these dyadics fit in 64 digits.
        mid = a.nearest.divide(a.nearest.add(low, high), Decimal(2))
        probability = a.sf(_point(mid))
        if lower_bound:
            if probability.lower >= target:
                low = mid
            else:
                high = mid
        elif probability.upper <= target:
            high = mid
        else:
            low = mid
    return low if lower_bound else high


def normal_quantile_reference(non_exceedance: float) -> ReferenceBounds:
    """Enclose Phi^-1(p) for the exact stored binary64 p, with a fixed work limit."""
    if not isfinite(non_exceedance) or not 0 < non_exceedance < 1:
        msg = "normal reference probability must be strictly between zero and one"
        raise CensoredReferenceError(msg)
    if non_exceedance == 0.5:
        return _point(0)
    # For p>=0.5, subtraction from 1 is exact in binary64 (Sterbenz).
    target = _point(min(non_exceedance, 1 - non_exceedance)).lower
    a = _Arithmetic()
    if a.sf(_point(_MAX_NORMAL_ARGUMENT)).upper > target:
        msg = "normal quantile reference bracket is unresolved"
        raise CensoredReferenceError(msg)
    lower = _search_tail(a, target, lower_bound=True)
    upper = _search_tail(a, target, lower_bound=False)
    if non_exceedance < 0.5:
        return ReferenceBounds(upper.copy_negate(), lower.copy_negate())
    return ReferenceBounds(lower, upper)


def reciprocal_normal_score_reference(period: float) -> tuple[ReferenceBounds, ReferenceBounds]:
    """Enclose 1/t and Phi^-1(1/t) for the exact stored finite period t>1.

    Invert the smaller tail directly. Do not round a reciprocal to binary64
    or subtract a rounded near-one probability. Monotonicity lets the upper
    tail-probability bound determine the lower positive score bound.
    """
    if not isfinite(period) or period <= 1:
        msg = "return period endpoint must be finite and strictly greater than one"
        raise CensoredReferenceError(msg)
    a = _Arithmetic()
    value = _point(period)
    reciprocal = a.div(_point(1), value)
    if period == 2:
        return reciprocal, _point(0)
    tail = reciprocal if period > 2 else a.div(a.sub(value, _point(1)), value)
    if not 0 < tail.lower <= tail.upper < Decimal("0.5"):
        msg = "return period reciprocal Normal tail is unresolved"
        raise CensoredReferenceError(msg)
    if a.sf(_point(_MAX_NORMAL_ARGUMENT)).upper > tail.lower:
        msg = "return period Normal score bracket is unresolved"
        raise CensoredReferenceError(msg)
    lower = _search_tail(a, tail.upper, lower_bound=True)
    upper = _search_tail(a, tail.lower, lower_bound=False)
    score = ReferenceBounds(upper.copy_negate(), lower.copy_negate()) if period > 2 else ReferenceBounds(lower, upper)
    return reciprocal, score


def _reference_discharge(reference_discharge: float) -> ReferenceBounds:
    if not isfinite(reference_discharge) or reference_discharge <= 0:
        msg = "reference discharge must be positive and finite"
        raise CensoredReferenceError(msg)
    return _point(reference_discharge)


def _log_ratio(a: _Arithmetic, mu: ReferenceBounds, sigma: ReferenceBounds, z: ReferenceBounds) -> ReferenceBounds:
    return a.add(mu, a.mul(z, sigma))


def expected_parameter_quantile_reference(
    reference_discharge: float, non_exceedance: float, mean_mu: ReferenceBounds, mean_eta: ReferenceBounds
) -> ReferenceBounds:
    """Enclose R exp(E[mu]+Phi^-1(p) exp(E[eta])) over a joint mean rectangle."""
    reference = _reference_discharge(reference_discharge)
    z = normal_quantile_reference(non_exceedance)
    a = _Arithmetic()
    try:
        log_ratio = mean_mu if non_exceedance == 0.5 else _log_ratio(a, mean_mu, a.exp(mean_eta), z)
        value = a.mul(reference, a.exp(log_ratio))
    except DecimalException as exc:
        msg = "expected-parameter discharge enclosure unresolved"
        raise CensoredReferenceError(msg) from exc
    if value.lower <= 0:
        msg = "expected-parameter discharge lower endpoint is not resolved as positive"
        raise CensoredReferenceError(msg)
    return value


def log10_quantile_mean_reference(
    reference_discharge: float, non_exceedance: float, mean_mu: ReferenceBounds, mean_sigma: ReferenceBounds
) -> ReferenceBounds:
    """Enclose E[log10(q_p)] using E[exp(eta)], not exp(E[eta])."""
    reference = _reference_discharge(reference_discharge)
    z = normal_quantile_reference(non_exceedance)
    if mean_sigma.lower < 0 or mean_sigma.upper <= 0:
        msg = "mean scale enclosure must identify a positive scale"
        raise CensoredReferenceError(msg)
    a = _Arithmetic()
    try:
        numerator = a.add(a.ln(reference), _log_ratio(a, mean_mu, mean_sigma, z))
        return a.div(numerator, a.ln(_point(10)))
    except DecimalException as exc:
        msg = "log10 design mean enclosure unresolved"
        raise CensoredReferenceError(msg) from exc
