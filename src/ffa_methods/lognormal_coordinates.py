"""Stable float64 natural-log coordinates for the continuous log-flow kernels."""

import math
import sys
from decimal import Context, Decimal, localcontext
from functools import lru_cache

from scipy.special import ndtri


def log_ratio(flow: float, reference: float) -> float:
    """Compute ln(Q/R) without subtracting nearly equal logarithms."""
    if flow == math.inf:
        return math.inf
    ratio = flow / reference
    if 0.5 <= ratio <= 2.0:
        # In this range subtraction of the positive stored floats is exact.
        return math.log1p((flow - reference) / reference)
    if sys.float_info.min <= ratio < math.inf:
        return math.log(ratio)
    # Avoid underflow/overflow of the ratio. Here the logarithms are far apart.
    return math.log(flow) - math.log(reference)


def centered_log_coordinate(flow: float, reference: float, mean: float = 0.0, eta: float = 0.0) -> float:
    """Standardize the log ratio, refusing unresolved central cancellation."""
    if flow == math.inf:
        return math.inf
    scale = math.exp(eta)
    if scale < sys.float_info.min:
        msg = "lognormal standard deviation is below the normal float64 range"
        raise ValueError(msg)
    value = log_ratio(flow, reference)
    residual = value - mean
    # A rounded logarithm can erase the residual when its resolution is
    # material relative to the SD. Do not pretend such central scores are known.
    # The exact identity Q == R has no logarithm rounding uncertainty.
    if flow != reference and abs(residual) <= 8 * scale and math.ulp(value) > 1e-6 * scale:
        msg = "lognormal central coordinate is ill-conditioned at float64 precision"
        raise ValueError(msg)
    return residual / scale


def scaled_discharge(reference: float, mean: float, *, eta: float = 0.0, score: float = 0.0) -> float:
    """Evaluate R exp(mu + sigma*z) without premature exponential overflow/underflow."""
    shift = math.exp(eta) * score if score else 0.0
    exponent = mean + shift
    if exponent > 1500:
        return math.inf
    if exponent < -1500:
        return 0.0
    if score and math.ulp(shift) > 1e-6:
        msg = "lognormal inverse coordinate is ill-conditioned at float64 precision"
        raise ValueError(msg)
    if abs(exponent) <= 700:
        return reference * math.exp(exponent)
    # Split an extreme exponential into normal finite factors. The
    # intermediate products move monotonically towards the final discharge.
    factor = math.exp(exponent / 4)
    return (((reference * factor) * factor) * factor) * factor


# Transitional dependency of the held #111 opt-in reference engine ONLY.
# The ordinary distribution kernels do not call this code. Assignment A
# must delete this block when its importance_precision callers are retired.
# Retain the historical implementation unchanged until then; do not silently
# downgrade the old reference calculations to rounded scores.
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
    """Refine the binary64 Normal score before the scale can amplify its rounding.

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
