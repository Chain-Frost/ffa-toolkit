"""Checked fixed-location GP evaluations for the annual-maximum scale posterior."""

from decimal import ROUND_CEILING, ROUND_FLOOR, Context, Decimal, DecimalException
from fractions import Fraction
from functools import cached_property
from math import exp, expm1, inf, isfinite, isnan, log, log1p, ulp
from sys import float_info

from ffa_methods.distributions import GeneralizedPareto
from ffa_methods.estimated_scale_kernel import (
    Bounds,
    _transform_bounds,  # pyright: ignore[reportPrivateUsage]  # existing checked scale transform
)
from ffa_methods.lognormal_posterior import PosteriorBindingError

_ENDPOINT_PRECISION = 80


def _log_fraction_bounds(lower: Fraction, upper: Fraction) -> Bounds:
    """Enclose the logarithm of a positive rational interval."""
    if not 0 < lower <= upper:
        msg = "unresolved interior GP endpoint residual"
        raise PosteriorBindingError(msg)
    down = Context(prec=_ENDPOINT_PRECISION, rounding=ROUND_FLOOR)
    up = Context(prec=_ENDPOINT_PRECISION, rounding=ROUND_CEILING)
    try:
        lo = down.divide(Decimal(lower.numerator), Decimal(lower.denominator))
        hi = up.divide(Decimal(upper.numerator), Decimal(upper.denominator))
        # Decimal ln is correctly rounded (nearest), irrespective of
        # context rounding. Adjacent decimals enclose its exact result.
        return Fraction(down.next_minus(down.ln(lo))), Fraction(up.next_plus(up.ln(hi)))
    except (DecimalException, OverflowError, ValueError) as exc:
        msg = "unresolved interior GP endpoint logarithm"
        raise PosteriorBindingError(msg) from exc


def _rounded_log(bounds: Bounds, name: str) -> float:
    """Admit a finite binary64 log value only with a common rounded enclosure."""
    try:
        lower, upper = map(float, bounds)
    except OverflowError as exc:
        msg = f"unresolved interior GP log {name}"
        raise PosteriorBindingError(msg) from exc
    if not isfinite(lower) or lower != upper:
        msg = f"unresolved interior GP log {name}"
        raise PosteriorBindingError(msg)
    return lower


class FixedLocationGPKernel:
    """Exact lower-support decision and enclosed moving upper-support decision.

    The fixed location is the lower endpoint of the *annual maximum* law,
    not an event-selection threshold. Interior failures are never assigned
    zero likelihood as though they were exterior points.
    """

    def __init__(self, raw: GeneralizedPareto) -> None:
        self.raw = raw
        self._float_scale = exp(raw.log_scale)

    @cached_property
    def _scale(self) -> Bounds:
        return _transform_bounds(self.raw.log_scale, logarithm=False)

    @cached_property
    def _shape(self) -> Fraction:
        return Fraction(self.raw.xi)

    @cached_property
    def _edge(self) -> Fraction | None:
        return -1 / self._shape if self._shape < 0 else None

    def _coordinate_bounds(self, discharge: float) -> Bounds | float:
        """Ordinary float64 coordinate, support sentinel, or exceptional enclosure."""
        if isnan(discharge):
            msg = "discharge must not be NaN"
            raise PosteriorBindingError(msg)
        if discharge < self.raw.location:
            return -inf
        if discharge == self.raw.location:
            return 0.0
        if discharge == inf:
            return inf
        delta = discharge - self.raw.location
        z = (
            delta / self._float_scale
            if isfinite(delta)
            else discharge / self._float_scale - self.raw.location / self._float_scale
        )
        # Retain the original #98 enclosure across the cancellation-prone
        # negative-shape region, including exact support and the 32-spacing guard.
        # Retain the subnormal-coordinate regressions as well.
        if self.raw.xi * z <= -0.5 or z < float_info.min or self._float_scale < float_info.min:
            exact_delta = Fraction(discharge) - Fraction(self.raw.location)
            return exact_delta / self._scale[1], exact_delta / self._scale[0]
        if not isfinite(z):
            msg = "unresolved standardized GP coordinate"
            raise PosteriorBindingError(msg)
        return z

    def _standardized(self, discharge: float) -> tuple[float, Bounds | None]:
        bounds = self._coordinate_bounds(discharge)
        if not isinstance(bounds, tuple):
            return bounds, None
        z = self._resolved_standardized(*bounds)
        return z, bounds if isfinite(z) else None

    def _resolved_standardized(self, low: Fraction, high: Fraction) -> float:
        if self._edge is not None:
            if low >= self._edge:
                return inf
            if high >= self._edge:
                msg = "unresolved moving upper GP endpoint"
                raise PosteriorBindingError(msg)
        try:
            z = float(low)
            resolved = z == float(high) and isfinite(z) and z > 0
        except OverflowError as exc:
            msg = "unresolved standardized GP coordinate"
            raise PosteriorBindingError(msg) from exc
        if not resolved:
            msg = "unresolved standardized GP coordinate"
            raise PosteriorBindingError(msg)
        if self._edge is not None and self._edge - Fraction(z) <= 32 * Fraction(ulp(z)):
            msg = "unresolved interior GP endpoint distance"
            raise PosteriorBindingError(msg)
        return z

    def _endpoint_log_survival(self, z: float, bounds: Bounds | None) -> Bounds | None:
        # When xi*z approaches -1, forming 1+xi*z from rounded operands
        # amplifies their errors. Do not reconstruct the residual from z.
        # The ordinary log1p ratio remains well-conditioned for xi*z > -1/2.
        if bounds is None or self._shape >= 0 or self.raw.xi * z > -0.5:
            return None
        low, high = bounds
        logarithms = _log_fraction_bounds(1 + self._shape * high, 1 + self._shape * low)
        factor = -1 / self._shape
        return logarithms[0] * factor, logarithms[1] * factor

    def _log_survival(self, z: float) -> float:
        if z <= 0:
            return 0.0
        if z == inf:
            return -inf
        product = self.raw.xi * z
        if not isfinite(product) or product <= -1:
            msg = "unresolved interior GP shape product"
            raise PosteriorBindingError(msg)
        # Writing log1p(x)/x rather than dividing by xi preserves the
        # exponential limit when xi*z rounds to zero or a subnormal.
        ratio = log1p(product) / product if product else 1.0
        value = -z * ratio
        if not isfinite(value) or value >= 0:
            msg = "unresolved interior GP log survival"
            raise PosteriorBindingError(msg)
        return value

    def logpdf(self, discharge: float) -> float:
        z, bounds = self._standardized(discharge)
        if not isfinite(z):
            return -inf
        endpoint = self._endpoint_log_survival(z, bounds)
        if endpoint is not None:
            factor = 1 + self._shape
            eta = Fraction(self.raw.log_scale)
            first, last = (factor * value - eta for value in endpoint)
            return _rounded_log((min(first, last), max(first, last)), "density")
        value = (1 + self.raw.xi) * self._log_survival(z) - self.raw.log_scale
        if not isfinite(value):
            msg = "unresolved interior GP log density"
            raise PosteriorBindingError(msg)
        return value

    def logsf(self, discharge: float) -> float:
        z, bounds = self._standardized(discharge)
        endpoint = self._endpoint_log_survival(z, bounds)
        return self._log_survival(z) if endpoint is None else _rounded_log(endpoint, "survival")

    def logcdf(self, discharge: float) -> float:
        survival = self.logsf(discharge)
        if survival == 0:
            return -inf
        return log1p(-exp(survival)) if survival < -log(2.0) else log(-expm1(survival))

    @staticmethod
    def _probability(value: float) -> float:
        probability = exp(value)
        if probability == 0.0 and isfinite(value):
            msg = "unresolved interior GP probability"
            raise PosteriorBindingError(msg)
        return probability

    def cdf(self, discharge: float) -> float:
        survival = self.logsf(discharge)
        # Keep representable subnormal CDFs on runtimes where exp(log(p)) underflows.
        return 0.0 if survival == 0.0 else -expm1(survival)

    def sf(self, discharge: float) -> float:
        return self._probability(self.logsf(discharge))

    def _checked_inverse(self, discharge: float, probability: float, *, survival: bool) -> float:
        if not 0 < probability < 1:
            return discharge
        if not isfinite(discharge) or discharge <= self.raw.location:
            msg = "interior GP quantile is not representable"
            raise PosteriorBindingError(msg)
        use_sf = survival if probability <= 0.5 else not survival
        target = log(probability) if probability <= 0.5 else log1p(-probability)
        observed = self.logsf(discharge) if use_sf else self.logcdf(discharge)
        if abs(observed - target) > 1e-8:
            msg = "GP quantile does not resolve its requested tail probability"
            raise PosteriorBindingError(msg)
        return discharge

    def ppf(self, non_exceedance_probability: float) -> float:
        return self._checked_inverse(
            self.raw.ppf(non_exceedance_probability), non_exceedance_probability, survival=False
        )

    def isf(self, survival_probability: float) -> float:
        return self._checked_inverse(self.raw.isf(survival_probability), survival_probability, survival=True)


class FreeLocationGPKernel(FixedLocationGPKernel):
    """GP with positive location exp(log_location) in the declared source coordinates."""

    def __init__(self, log_location: float, log_scale: float, xi: float) -> None:
        try:
            location = exp(log_location)
        except OverflowError as exc:
            msg = "GP location is not representable"
            raise PosteriorBindingError(msg) from exc
        if not isfinite(location) or location < float_info.min:
            msg = "GP location requires a positive normal binary64 representation"
            raise PosteriorBindingError(msg)
        self._log_location = log_location
        super().__init__(GeneralizedPareto(location, log_scale, xi))

    @cached_property
    def _location_bounds(self) -> Bounds:
        bounds = _transform_bounds(self._log_location, logarithm=False)
        try:
            low, high = map(float, bounds)
        except OverflowError as exc:
            msg = "GP location transform is numerically unresolved"
            raise PosteriorBindingError(msg) from exc
        if low != high or not isfinite(low) or low < float_info.min:
            msg = "GP location transform is numerically unresolved"
            raise PosteriorBindingError(msg)
        return bounds

    def _coordinate_bounds(self, discharge: float) -> Bounds | float:
        if isnan(discharge):
            msg = "discharge must not be NaN"
            raise PosteriorBindingError(msg)
        if discharge <= 0:
            return -inf
        if discharge == inf:
            return inf
        location = self.raw.location
        delta = discharge - location
        # Practical float64 cancellation screen, not an error certificate.
        # Retain the original log-location near the moving lower endpoint.
        near_lower = 8 * ulp(location) > 1e-12 * abs(delta)
        if delta < 0 and not near_lower:
            return -inf
        if not near_lower:
            z = delta / self._float_scale
            # Use the same exceptional path as the accepted fixed GP, but
            # form the enclosure from BOTH original exponential coordinates.
            if not (self.raw.xi * z <= -0.5 or z < float_info.min or self._float_scale < float_info.min):
                if not isfinite(z):
                    msg = "unresolved standardized GP coordinate"
                    raise PosteriorBindingError(msg)
                return z
        return self._enclosed_coordinate_bounds(discharge)

    def _enclosed_coordinate_bounds(self, discharge: float) -> Bounds | float:
        q = Fraction(discharge)
        a, b = self._location_bounds
        if q < a:
            return -inf
        if q == a == b:
            return 0.0
        if q <= b:
            msg = "unresolved moving lower GP endpoint"
            raise PosteriorBindingError(msg)
        return (q - b) / self._scale[1], (q - a) / self._scale[0]
