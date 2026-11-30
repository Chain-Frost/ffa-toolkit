"""Certified log-space indicator comparisons for estimated-scale design quantiles."""

from dataclasses import dataclass
from decimal import DecimalException
from math import isfinite

from ffa_methods.censored_reference import (
    CensoredReferenceError,
    ReferenceBounds,
    _Arithmetic,  # pyright: ignore[reportPrivateUsage]
    _point,  # pyright: ignore[reportPrivateUsage]
)

_ZERO = _point(0)
_ONE = _point(1)


@dataclass(frozen=True, slots=True)
class EstimatedDesignIndicator:
    """Complete comparison parameters for the event Q_p <= q or Q_p > q."""

    score: ReferenceBounds
    log_threshold: ReferenceBounds
    survival: bool

    def integrand(self, a: _Arithmetic, mu: ReferenceBounds, sigma: ReferenceBounds) -> ReferenceBounds:
        value = mu if self.score.lower == self.score.upper == 0 else a.add(mu, a.mul(self.score, sigma))
        if value.upper <= self.log_threshold.lower:
            return _ZERO if self.survival else _ONE
        if value.lower > self.log_threshold.upper:
            return _ONE if self.survival else _ZERO
        return ReferenceBounds(_ZERO.lower, _ONE.upper)

    def sample_values(self, draws: tuple[tuple[float, ...], ...]) -> tuple[float, ...]:
        """Unlike reference cells, an unresolved individual draw must refuse."""
        a = _Arithmetic()
        values: list[float] = []
        try:
            for draw in draws:
                if len(draw) != 2 or not all(isfinite(value) for value in draw):
                    msg = "estimated-scale design comparison requires finite two-coordinate draws"
                    raise CensoredReferenceError(msg)
                sigma = _ONE if self.score.lower == self.score.upper == 0 else a.exp(_point(draw[1]))
                if sigma.lower <= 0:
                    msg = "positive sampled scale enclosure unresolved"
                    raise CensoredReferenceError(msg)
                result = self.integrand(a, _point(draw[0]), sigma)
                if result.lower != result.upper:
                    msg = "estimated-scale sampled design indicator unresolved"
                    raise CensoredReferenceError(msg)
                values.append(float(result.lower))
        except DecimalException as exc:
            msg = "estimated-scale sampled design comparison is not representable"
            raise CensoredReferenceError(msg) from exc
        return tuple(values)


def estimated_design_indicator(
    reference_discharge: float, discharge: float, score: ReferenceBounds, *, survival: bool
) -> EstimatedDesignIndicator:
    """Compute a directed log ratio, without rounding the design flood first."""
    if not all(isfinite(value) and value > 0 for value in (reference_discharge, discharge)):
        msg = "design indicator requires finite positive reference and endpoint discharges"
        raise CensoredReferenceError(msg)
    a = _Arithmetic()
    try:
        threshold = a.sub(a.ln(_point(discharge)), a.ln(_point(reference_discharge)))
    except DecimalException as exc:
        msg = "estimated-scale design endpoint log ratio is not representable"
        raise CensoredReferenceError(msg) from exc
    return EstimatedDesignIndicator(score, threshold, survival)
