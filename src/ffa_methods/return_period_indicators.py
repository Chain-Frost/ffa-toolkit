"""Directed posterior return-period indicator comparisons in original lognormal coordinates."""

from dataclasses import dataclass
from decimal import DecimalException
from math import isfinite

from ffa_methods.censored_reference import (
    CensoredReferenceError,
    ReferenceBounds,
    _Arithmetic,  # pyright: ignore[reportPrivateUsage]
    _point,  # pyright: ignore[reportPrivateUsage]
)
from ffa_methods.estimated_scale_transforms import reciprocal_normal_score_reference

_ZERO = _point(0)
_ONE = _point(1)
_UNIT = ReferenceBounds(_ZERO.lower, _ONE.upper)
# 129 bounded Normal probability calls plus 64 setup/transform terms.
PERIOD_ENDPOINT_WORK = 193


@dataclass(frozen=True, slots=True, kw_only=True)
class ReturnPeriodProbabilityRequest:
    discharge: float
    return_period: float
    survival: bool

    def __post_init__(self) -> None:
        if not isfinite(self.discharge) or self.discharge <= 0:
            msg = "return period probability requires positive finite discharge"
            raise CensoredReferenceError(msg)
        if not isfinite(self.return_period) or self.return_period <= 1:
            msg = "return period endpoint must be finite and strictly greater than one"
            raise CensoredReferenceError(msg)


@dataclass(frozen=True, slots=True)
class ReturnPeriodIndicator:
    """T(q)<=t iff mu>=log(q/R)+sigma Phi^-1(1/t); SF is the strict complement."""

    request: ReturnPeriodProbabilityRequest
    reciprocal: ReferenceBounds
    score: ReferenceBounds
    log_discharge_ratio: ReferenceBounds

    def threshold(self, a: _Arithmetic, sigma: ReferenceBounds) -> ReferenceBounds:
        if self.score.lower == self.score.upper == 0:
            return self.log_discharge_ratio
        return a.add(self.log_discharge_ratio, a.mul(self.score, sigma))

    def integrand(self, a: _Arithmetic, mu: ReferenceBounds, sigma: ReferenceBounds) -> ReferenceBounds:
        threshold = self.threshold(a, sigma)
        if mu.lower >= threshold.upper:
            return _ZERO if self.request.survival else _ONE
        if mu.upper < threshold.lower:
            return _ONE if self.request.survival else _ZERO
        return _UNIT

    def sample_values(
        self, draws: tuple[tuple[float, ...], ...], *, fixed_log_sd: float | None
    ) -> tuple[float, ...]:
        """Unresolved individual draws refuse; genuine indicator zeros are allowed."""
        a = _Arithmetic()
        values: list[float] = []
        zero_score = self.score.lower == self.score.upper == 0
        try:
            fixed_sigma = None if fixed_log_sd is None else _ONE if zero_score else a.exp(_point(fixed_log_sd))
            for draw in draws:
                if len(draw) != (2 if fixed_log_sd is None else 1) or not all(isfinite(v) for v in draw):
                    msg = "return period comparison draw does not identify finite admitted coordinates"
                    raise CensoredReferenceError(msg)
                sigma = fixed_sigma if fixed_sigma is not None else _ONE if zero_score else a.exp(_point(draw[1]))
                if sigma.lower <= 0:
                    msg = "positive sampled return period scale enclosure unresolved"
                    raise CensoredReferenceError(msg)
                result = self.integrand(a, _point(draw[0]), sigma)
                if result.lower != result.upper:
                    msg = "sampled return period indicator unresolved"
                    raise CensoredReferenceError(msg)
                values.append(float(result.lower))
        except DecimalException as exc:
            msg = "sampled return period comparison is not representable"
            raise CensoredReferenceError(msg) from exc
        return tuple(values)


def return_period_indicator(
    reference_discharge: float, request: ReturnPeriodProbabilityRequest
) -> ReturnPeriodIndicator:
    """Bind the exact period reciprocal and original discharge threshold."""
    if not isfinite(reference_discharge) or reference_discharge <= 0:
        msg = "return period comparison requires a positive finite reference discharge"
        raise CensoredReferenceError(msg)
    a = _Arithmetic()
    try:
        reciprocal, score = reciprocal_normal_score_reference(request.return_period)
        # Exact equality can be resolved without two rounded logarithms.
        log_ratio = (
            _ZERO
            if request.discharge == reference_discharge
            else a.sub(a.ln(_point(request.discharge)), a.ln(_point(reference_discharge)))
        )
    except DecimalException as exc:
        msg = "return period threshold enclosure unresolved"
        raise CensoredReferenceError(msg) from exc
    return ReturnPeriodIndicator(request, reciprocal, score, log_ratio)
