"""Stable binary64 lognormal transforms and temporary legacy audit reference helpers."""

from decimal import Context, Decimal, localcontext
from functools import lru_cache
from math import exp, frexp, inf, isfinite, log, log1p, ulp
from sys import float_info

from scipy.special import ndtri


def stable_log_ratio(numerator: float, denominator: float) -> float:
    """Return ln(numerator/denominator) without cancellation or lost symmetry.

    Both operands must be finite and positive. For the larger/smaller
    quotient use log1p of its *positive difference* near unity, ordinary
    log for normal ratios, and frexp exponent decomposition if division
    overflows. Apply the sign last, so a reciprocal pair is antisymmetric.
    """
    if numerator == denominator:
        return 0.0
    upper, lower = (numerator, denominator) if numerator > denominator else (denominator, numerator)
    difference = upper - lower
    if difference <= lower:
        magnitude = log1p(difference / lower)
    else:
        quotient = upper / lower
        if isfinite(quotient):
            magnitude = log(quotient)
        else:
            upper_mantissa, upper_exponent = frexp(upper)
            lower_mantissa, lower_exponent = frexp(lower)
            magnitude = (upper_exponent - lower_exponent) * log(2.0) + log(upper_mantissa / lower_mantissa)
    return magnitude if numerator > denominator else -magnitude


def _normal_sd(eta: float) -> float:
    """Reject scales that cannot retain ordinary relative precision."""
    sd = exp(eta)
    if sd < float_info.min:
        msg = "lognormal scale is subnormal or unrepresentable"
        raise ArithmeticError(msg)
    return sd


def centered_log_coordinate(flow: float, reference: float, mean: float = 0.0, eta: float = 0.0) -> float:
    """Standardize in binary64, avoiding subtraction of near-identical discharge logs."""
    if flow == inf:
        return inf
    sd = _normal_sd(eta)
    ratio = stable_log_ratio(flow, reference)
    residual = ratio - mean
    if flow != reference and sd <= ulp(ratio) and abs(residual) <= ulp(ratio):
        msg = "lognormal scale is unresolved at the centered log-coordinate precision"
        raise ArithmeticError(msg)
    return residual / sd


def scaled_discharge(reference: float, mean: float, *, eta: float = 0.0, score: float = 0.0) -> float:
    """Use the ordinary exponential transform, scaling in discharge units where possible."""
    shift = _normal_sd(eta) * score
    if mean == shift == 0.0:
        return reference
    if not isfinite(shift) or ((mean < 0 < shift or shift < 0 < mean) and max(ulp(mean), ulp(shift)) >= 1.0):
        msg = "lognormal inverse score and location cannot resolve a log-discharge unit"
        raise ArithmeticError(msg)
    ratio = mean + shift
    try:
        factor = exp(ratio)
    except OverflowError:
        factor = inf
    if float_info.min <= factor < inf:
        return reference * factor
    # Avoid intermediate exp underflow/overflow when the final discharge is representable.
    try:
        return exp(log(reference) + ratio)
    except OverflowError:
        return inf


# Historical reference-only arithmetic remains here until the separate audit retirement.
# Ordinary distribution kernels do not use this code.
_from_float = Decimal.from_float
_ZERO = Decimal(0)
_ONE = Decimal(1)


@lru_cache(maxsize=16)
def _normal_constant(digits: int) -> Decimal:
    """Compute 1/sqrt(2*pi) by the quadratically convergent arithmetic-geometric mean."""
    with localcontext(Context(prec=digits)):
        a, b, t, power = _ONE, _ONE / Decimal(2).sqrt(), Decimal("0.25"), _ONE
        while True:
            midpoint = (a + b) / 2
            geometric = (a * b).sqrt()
            if midpoint == a:
                break
            t -= power * (a - midpoint) ** 2
            a, b, power = midpoint, geometric, 2 * power
        return (2 * t).sqrt() / (a + b)


@lru_cache(maxsize=256)
def normal_score(probability: float) -> Decimal:
    """Legacy internal audit only: refine the Normal score for old reference calculations.

    Integrate exp(-t^2/2) by its entire power series on [0, |z|]. The working
    precision provides extra digits for terms as large as exp(z^2/2) and
    for subtraction from 1/2 to reach the smaller tail. A binary64 starting
    score already provides about 15 digits; Newton doubles precision locally.
    """
    if probability == 0.5:
        return _ZERO
    small = min(probability, 1 - probability)
    initial = abs(float(ndtri(small)))
    target = _from_float(small)
    # At most 39 standard deviations for a positive binary64 probability.
    # More than 308 score digits preserve absolute accuracy even when the
    # largest admitted SD multiplies score error before cancellation of mu.
    digits = 372 + 2 * abs(target.adjusted())
    with localcontext(Context(prec=digits)):
        constant = _normal_constant(digits)
        x = _from_float(initial)
        tolerance = target.scaleb(-356)
        for _ in range(6):
            factor = -x * x / 2
            term = total = x
            k = 0
            while abs(term) > tolerance:
                k += 1
                term *= factor * (2 * k - 1) / (k * (2 * k + 1))
                total += term
            residual = Decimal("0.5") - constant * total - target
            step = residual / (constant * factor.exp())
            x += step
            if abs(step) <= abs(x).scaleb(-350):
                return x.copy_negate() if probability < 0.5 else x
    msg = "lognormal inverse Normal score unresolved"
    raise ArithmeticError(msg)
