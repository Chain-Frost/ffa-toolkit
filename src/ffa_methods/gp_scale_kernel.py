"""Checked fixed-location GP evaluations for the annual-maximum scale posterior."""

from fractions import Fraction
from math import exp, expm1, inf, isfinite, isnan, log, log1p, ulp
from sys import float_info

from ffa_methods.distributions import GeneralizedPareto
from ffa_methods.estimated_scale_kernel import (
    _transform_bounds,  # pyright: ignore[reportPrivateUsage]  # existing checked scale transform
)
from ffa_methods.lognormal_posterior import PosteriorBindingError


class FixedLocationGPKernel:
    """Exact lower-support decision and enclosed moving upper-support decision.

    The fixed location is the lower endpoint of the *annual maximum* law,
    not an event-selection threshold. Interior failures are never assigned
    zero likelihood as though they were exterior points.
    """

    def __init__(self, raw: GeneralizedPareto) -> None:
        self.raw = raw
        self._scale = _transform_bounds(raw.log_scale, logarithm=False)
        self._edge = -1 / Fraction(raw.xi) if raw.xi < 0 else None

    def _standardized(self, discharge: float) -> float:
        if isnan(discharge):
            msg = "discharge must not be NaN"
            raise PosteriorBindingError(msg)
        if discharge < self.raw.location:
            return -inf
        if discharge == self.raw.location:
            return 0.0
        if discharge == inf:
            return inf
        delta = Fraction(discharge) - Fraction(self.raw.location)
        low = delta / self._scale[1]
        high = delta / self._scale[0]
        return self._resolved_standardized(low, high)

    def _resolved_standardized(self, low: Fraction, high: Fraction) -> float:
        if self._edge is not None and low >= self._edge:
            return inf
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
        z = self._standardized(discharge)
        if not isfinite(z):
            return -inf
        value = (1 + self.raw.xi) * self._log_survival(z) - self.raw.log_scale
        if not isfinite(value):
            msg = "unresolved interior GP log density"
            raise PosteriorBindingError(msg)
        return value

    def logsf(self, discharge: float) -> float:
        return self._log_survival(self._standardized(discharge))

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
        return self._probability(self.logcdf(discharge))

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
    """GP with positive location exp(log_location), enclosed before support decisions."""

    def __init__(self, log_location: float, log_scale: float, xi: float) -> None:
        try:
            approximate = exp(log_location)
        except OverflowError as exc:
            msg = "GP location is not representable"
            raise PosteriorBindingError(msg) from exc
        if not isfinite(approximate) or approximate < float_info.min:
            msg = "GP location requires a positive normal binary64 representation"
            raise PosteriorBindingError(msg)
        self._location_bounds = _transform_bounds(log_location, logarithm=False)
        low, high = self._location_bounds
        location = float(low)
        if location != float(high) or not isfinite(location) or location < float_info.min:
            msg = "GP location transform is numerically unresolved"
            raise PosteriorBindingError(msg)
        super().__init__(GeneralizedPareto(location, log_scale, xi))

    def _standardized(self, discharge: float) -> float:
        if isnan(discharge):
            msg = "discharge must not be NaN"
            raise PosteriorBindingError(msg)
        if discharge == inf:
            return inf
        if discharge == -inf:
            return -inf
        q = Fraction(discharge)
        a, b = self._location_bounds
        if q < a:
            return -inf
        if q == a == b:
            return 0.0
        if q <= b:
            msg = "unresolved moving lower GP endpoint"
            raise PosteriorBindingError(msg)
        low = (q - b) / self._scale[1]
        high = (q - a) / self._scale[0]
        if self._edge is not None and low < self._edge <= high:
            msg = "unresolved moving upper GP endpoint"
            raise PosteriorBindingError(msg)
        return self._resolved_standardized(low, high)
