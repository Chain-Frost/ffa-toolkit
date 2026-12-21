"""Standardize ordinary family observations in their declared float64 coordinates."""

from collections.abc import Sequence
from decimal import Context, Decimal, localcontext
from fractions import Fraction
from math import exp, inf, isfinite, isnan, log, log1p, ulp
from sys import float_info
from typing import cast

import numpy as np
from numpy.typing import NDArray
from scipy.stats import genextreme

from ffa_methods.contracts import DistributionKernel, PosteriorBindingError
from ffa_methods.distributions import GEV, LogCoordinates, LogPearsonIII, gev_xi_to_scipy_c, pearson3_probabilities
from ffa_methods.lognormal_coordinates import log_ratio

Bounds = tuple[Fraction, Fraction]


def _transform_bounds(value: float, *, logarithm: bool) -> Bounds:
    """Retained exact-input enclosure for exceptional moving-endpoint checks."""
    if logarithm and value == 1.0:
        return Fraction(0), Fraction(0)
    if not logarithm and value == 0.0:
        return Fraction(1), Fraction(1)
    with localcontext(Context(prec=80)):
        operand = Decimal(value)
        result = operand.ln() if logarithm else operand.exp()
        return Fraction(result.next_minus()), Fraction(result.next_plus())


class EstimatedScaleKernel:
    """Use WP03 standardized laws for both likelihood terms and predictions."""

    def __init__(self, raw: GEV | LogPearsonIII) -> None:
        self.raw = raw
        if isinstance(raw, GEV):
            self.unit_law = GEV(0.0, 0.0, raw.xi)
            self._reference = None
            self._mean = raw.location
            self._eta = raw.log_scale
            self._slope = raw.xi
        else:
            unit = LogPearsonIII(LogCoordinates(0.0, 0.0), raw.skew)
            self.unit_law = unit.log_flow_law()
            self._reference = raw.log.reference_discharge
            self._mean = raw.log.mean
            self._eta = raw.log.log_sd
            self._slope = raw.skew / 2
        self._scale = exp(self._eta)

    def _standardized(self, flow: float) -> float:
        if isnan(flow):
            msg = "discharge must not be NaN"
            raise PosteriorBindingError(msg)
        if self._reference is not None and flow <= 0:
            return -inf
        if not isfinite(flow):
            return flow
        if self._scale < float_info.min:
            # An exceptional scale still permits a proven exterior point.
            if self._slope:
                z = self._endpoint_coordinate(flow)
                if not isfinite(z):
                    return z
            msg = "unresolved standardized family coordinate: scale is below the normal float64 range"
            raise PosteriorBindingError(msg)
        z, spacing = self._float_coordinate(flow)
        return self._checked_support(flow, z, spacing)

    def _float_coordinate(self, flow: float) -> tuple[float, float]:
        if self._reference is None:
            delta = flow - self._mean
            z = delta / self._scale if isfinite(delta) else flow / self._scale - self._mean / self._scale
            return z, 0.0
        statistic = log_ratio(flow, self._reference)
        z = (statistic - self._mean) / self._scale
        # The stable log ratio has a small rounding error in log units,
        # which can be amplified by centring and dividing by the SD.
        # Eight spacings are a practical screen, not a rigorous enclosure.
        spacing = 0.0 if flow == self._reference else 8 * ulp(statistic) / self._scale
        if isfinite(z) and spacing > 1e-6 * max(1.0, abs(z)):
            msg = "unresolved standardized family coordinate: ill-conditioned LP3 log ratio"
            raise PosteriorBindingError(msg)
        return z, spacing

    def _checked_support(self, flow: float, z: float, spacing: float) -> float:
        product = self._slope * z
        if not isfinite(z):
            if self._slope and product < 0:
                return self._endpoint_coordinate(flow)
            msg = "unresolved standardized family coordinate"
            raise PosteriorBindingError(msg)
        # Account for amplified log-coordinate rounding before assigning
        # structural zero, as well as rounding of the scaled endpoint product.
        if self._slope and abs(1 + product) <= 64 * ulp(1.0) + abs(self._slope) * spacing:
            return self._endpoint_coordinate(flow)
        if self._slope and product < -1:
            return -inf if self._slope > 0 else inf
        if isinstance(self.raw, GEV) and not isfinite(product):
            msg = "interior GEV shape times standardized discharge is not representable"
            raise PosteriorBindingError(msg)
        return z

    def _endpoint_coordinate(self, flow: float) -> float:
        """Retain the original exact-input decision only close to moving support."""
        if self._reference is None:
            lower = upper = Fraction(flow)
        elif flow == self._reference:
            lower = upper = Fraction(0)
        else:
            low, high = _transform_bounds(flow, logarithm=True)
            ref_low, ref_high = _transform_bounds(self._reference, logarithm=True)
            lower, upper = low - ref_high, high - ref_low
        lower -= Fraction(self._mean)
        upper -= Fraction(self._mean)
        scale = _transform_bounds(self._eta, logarithm=False)
        low = lower / scale[0 if lower < 0 else 1]
        high = upper / scale[1 if upper < 0 else 0]
        slope = Fraction(self.raw.xi) if isinstance(self.raw, GEV) else Fraction(self.raw.skew) / 2
        edge = -1 / slope
        if slope > 0 and high <= edge:
            return -inf
        if slope < 0 and low >= edge:
            return inf
        try:
            z = float(low)
            resolved = z == float(high) and isfinite(z)
        except OverflowError as exc:
            msg = "unresolved standardized family coordinate"
            raise PosteriorBindingError(msg) from exc
        if not resolved:
            msg = "unresolved standardized family coordinate"
            raise PosteriorBindingError(msg)
        if abs(Fraction(z) - edge) <= 32 * Fraction(ulp(z)):
            msg = "unresolved interior moving-endpoint distance"
            raise PosteriorBindingError(msg)
        return z

    @staticmethod
    def _log_result(value: float) -> float:
        if not isfinite(value):
            msg = "unresolved interior log likelihood"
            raise PosteriorBindingError(msg)
        return value

    def logpdf(self, discharge: float) -> float:
        z = self._standardized(discharge)
        if not isfinite(z):
            return -inf
        jacobian = -log(discharge) if self._reference is not None else 0.0
        if isinstance(self.raw, GEV):
            # SciPy's GEV log density can overflow in an intermediate exp
            # for an extreme interior score. Check the final log result;
            # do not turn an unresolved likelihood into exterior zero mass.
            with np.errstate(over="ignore"):
                value = float(self.unit_law.logpdf(z))
            if not isfinite(value):
                msg = "unresolved interior GEV log density: nonfinite result; review location, scale and shape"
                raise PosteriorBindingError(msg)
        else:
            value = float(self.unit_law.logpdf(z))
        return self._log_result(value - self._eta + jacobian)

    def logcdf(self, discharge: float) -> float:
        z = self._standardized(discharge)
        if not isfinite(z):
            return -inf if z < 0 else 0.0
        return self._log_result(float(self.unit_law.logcdf(z)))

    def logsf(self, discharge: float) -> float:
        z = self._standardized(discharge)
        if not isfinite(z):
            return 0.0 if z < 0 else -inf
        return self._log_result(float(self.unit_law.logsf(z)))

    @staticmethod
    def _probability_result(value: float) -> float:
        if not 0.0 < value <= 1.0:
            msg = "unresolved interior family probability"
            raise PosteriorBindingError(msg)
        return value

    @staticmethod
    def _batch_law(kernels: Sequence[DistributionKernel]) -> GEV | LogPearsonIII | None:
        """Batch only the two exact kernel types with their known CDF and survival contracts."""
        if not kernels:
            return None
        first = kernels[0]
        if type(first) is EstimatedShapeKernel:
            raw = first.raw
            if type(raw) in (GEV, LogPearsonIII) and all(
                type(k) is EstimatedShapeKernel and type(k.raw) is type(raw) for k in kernels
            ):
                return raw
            return None
        if type(first) is not EstimatedScaleKernel:
            return None
        raw = first.raw
        if type(raw) is GEV and all(
            type(k) is EstimatedScaleKernel and type(k.raw) is GEV and k.raw.xi == raw.xi for k in kernels
        ):
            return raw
        if type(raw) is LogPearsonIII and all(
            type(k) is EstimatedScaleKernel and type(k.raw) is LogPearsonIII and k.raw.skew == raw.skew for k in kernels
        ):
            return raw
        return None

    @staticmethod
    def batch_probabilities(
        discharge: float, kernels: Sequence[DistributionKernel], *, survival: bool
    ) -> NDArray[np.float64] | None:
        """Batch eligible GEV or LP3 draws in their original order. None delegates to scalar dispatch."""
        raw = EstimatedScaleKernel._batch_law(kernels)
        if raw is None:
            return None
        draws = cast(Sequence[EstimatedScaleKernel], kernels)
        try:
            z = np.fromiter(
                (EstimatedScaleKernel._standardized(k, discharge) for k in draws), dtype=np.float64, count=len(draws)
            )
        except PosteriorBindingError:
            # An earlier component could already have failed its probability check.
            # Preserve the original order of reported failures on exceptional inputs.
            return None
        interior = np.isfinite(z)
        result = (z < 0 if survival else z > 0).astype(np.float64)
        if np.any(interior):
            if type(draws[0]) is EstimatedShapeKernel:
                laws = [k.unit_law for k, keep in zip(draws, interior, strict=True) if keep]
                if isinstance(raw, GEV):
                    shapes = np.fromiter(
                        (gev_xi_to_scipy_c(cast(GEV, law).xi) for law in laws), dtype=np.float64, count=len(laws)
                    )
                    law = genextreme.sf if survival else genextreme.cdf
                    values = np.asarray(law(z[interior], shapes), dtype=np.float64)
                else:
                    values = pearson3_probabilities(laws, z[interior], survival=survival)
            elif isinstance(raw, GEV):
                law = genextreme.sf if survival else genextreme.cdf
                values = law(z[interior], gev_xi_to_scipy_c(raw.xi))
            else:
                values = raw.standardized_probabilities(z[interior], survival=survival)
            if values is None:
                return None
            for value in values:
                EstimatedScaleKernel._probability_result(float(value))
            result[interior] = values
        return result

    def cdf(self, discharge: float) -> float:
        z = self._standardized(discharge)
        if not isfinite(z):
            return 0.0 if z < 0 else 1.0
        return self._probability_result(float(self.unit_law.cdf(z)))

    def sf(self, discharge: float) -> float:
        z = self._standardized(discharge)
        if not isfinite(z):
            return 1.0 if z < 0 else 0.0
        return self._probability_result(float(self.unit_law.sf(z)))

    def ppf(self, non_exceedance_probability: float) -> float:
        return self.raw.ppf(non_exceedance_probability)

    def isf(self, survival_probability: float) -> float:
        return self.raw.isf(survival_probability)


class EstimatedShapeKernel(EstimatedScaleKernel):
    """Checked inverse used by bounded-shape posterior draws and the Gumbel limit."""

    def _checked_inverse(self, discharge: float, probability: float, *, survival: bool) -> float:
        if not 0 < probability < 1:
            return discharge
        if not isfinite(discharge) or (isinstance(self.raw, LogPearsonIII) and discharge <= 0):
            msg = "interior design quantile is not representable in flow units"
            raise PosteriorBindingError(msg)
        use_sf = survival if probability <= 0.5 else not survival
        log_target = log(probability) if probability <= 0.5 else log1p(-probability)
        observed = self.logsf(discharge) if use_sf else self.logcdf(discharge)
        if abs(observed - log_target) > 1e-8:
            msg = "conditional design quantile does not resolve its requested tail probability"
            raise PosteriorBindingError(msg)
        return discharge

    def ppf(self, non_exceedance_probability: float) -> float:
        return self._checked_inverse(
            self.raw.ppf(non_exceedance_probability), non_exceedance_probability, survival=False
        )

    def isf(self, survival_probability: float) -> float:
        return self._checked_inverse(self.raw.isf(survival_probability), survival_probability, survival=True)
