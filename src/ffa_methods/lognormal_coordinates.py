"""Scalar natural-log coordinates from the exact stored discharges and parameters."""

from decimal import ROUND_CEILING, ROUND_FLOOR, Context, Decimal, localcontext
from functools import lru_cache
from math import inf

from scipy.special import ndtri

# Exact input conversion independent of the caller's FloatOperation trap.
_from_float = Decimal.from_float

_ZERO = Decimal(0)
_ONE = Decimal(1)
Bounds = tuple[Decimal, Decimal]


@lru_cache(maxsize=3)
def _contexts(digits: int) -> tuple[Context, Context, Context]:
    return (
        Context(prec=digits),
        Context(prec=digits, rounding=ROUND_FLOOR),
        Context(prec=digits, rounding=ROUND_CEILING),
    )


@lru_cache(maxsize=8192)
def _log_bounds(value: float, digits: int) -> Bounds:
    if value == 1:
        return _ZERO, _ZERO
    nearest, _, _ = _contexts(digits)
    result = nearest.ln(_from_float(value))
    return nearest.next_minus(result), nearest.next_plus(result)


@lru_cache(maxsize=8192)
def _scale_bounds(eta: float, digits: int) -> Bounds:
    if eta == 0:
        return _ONE, _ONE
    nearest, _, _ = _contexts(digits)
    result = nearest.exp(_from_float(eta))
    return nearest.next_minus(result), nearest.next_plus(result)


@lru_cache(maxsize=8192)
def _ratio_bounds(flow: float, reference: float, digits: int) -> Bounds:
    if flow == reference:
        return _ZERO, _ZERO
    _, down, up = _contexts(digits)
    qlo, qhi = _log_bounds(flow, digits)
    rlo, rhi = _log_bounds(reference, digits)
    return down.subtract(qlo, rhi), up.subtract(qhi, rlo)


def centered_log_coordinate(flow: float, reference: float, mean: float = 0.0, eta: float = 0.0) -> float:
    """Round (ln(Q/R) - mu)/exp(eta) once; scales include real subnormal exponentials."""
    if flow == inf:
        return inf
    mu = _from_float(mean)
    for digits in (48, 120, 800):
        _, down, up = _contexts(digits)
        low, high = _ratio_bounds(flow, reference, digits)
        low, high = down.subtract(low, mu), up.subtract(high, mu)
        slo, shi = _scale_bounds(eta, digits)
        left = float(down.divide(low, slo if low < 0 else shi))
        right = float(up.divide(high, shi if high < 0 else slo))
        if left == right:
            return left
    msg = "lognormal coordinate rounding is unresolved"
    raise ArithmeticError(msg)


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


def scaled_discharge(reference: float, mean: float, *, eta: float = 0.0, score: Decimal = _ZERO) -> float:
    """Round R exp(mu + exp(eta)*score) in discharge units, including subnormals."""
    if mean == score == 0:
        return reference
    r, mu = _from_float(reference), _from_float(mean)
    for digits in (48, 120, 800):
        nearest, down, up = _contexts(digits)
        slo, shi = _scale_bounds(eta, digits) if score else (_ONE, _ONE)
        low = down.fma(slo if score >= 0 else shi, score, mu)
        high = up.fma(shi if score >= 0 else slo, score, mu)
        # All finite positive binary64 R have |ln R| < 745. No Decimal exp
        # of a possibly enormous affine term is needed outside this window.
        if low > 1500:
            return inf
        if high < -1500:
            return 0.0
        left = float(down.multiply(r, nearest.next_minus(nearest.exp(max(low, Decimal(-1500))))))
        right = float(up.multiply(r, nearest.next_plus(nearest.exp(min(high, Decimal(1500))))))
        if left == right:
            return left
    msg = "lognormal discharge rounding is unresolved"
    raise ArithmeticError(msg)
