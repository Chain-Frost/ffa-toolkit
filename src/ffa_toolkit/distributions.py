"""Independent continuous probability kernels for the legacy Flike family set.

This module defines mathematical coordinates, not unverified Flike defaults or fits.
Probability arguments are fractions in [0, 1], not AEP percentages. The SciPy
GEV shape is the negative of the standard extreme-value xi; GP uses the same xi.
"""

from __future__ import annotations

import math
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Protocol, cast

import numpy as np
from numpy.typing import NDArray
from scipy.integrate import quad
from scipy.special import log_ndtr, ndtr, ndtri
from scipy.stats import gamma, genextreme, genpareto, gumbel_r, norm

from ffa_toolkit.lognormal_coordinates import centered_log_coordinate, log_ratio, scaled_discharge


class _ContinuousLaw(Protocol):
    """Scalar statistic-space law operations needed by the kernels."""

    def support(self) -> tuple[float, float]: ...
    def logpdf(self, value: float) -> float: ...
    def logcdf(self, value: float) -> float: ...
    def logsf(self, value: float) -> float: ...
    def cdf(self, value: float) -> float: ...
    def sf(self, value: float) -> float: ...
    def ppf(self, probability: float) -> float: ...
    def isf(self, probability: float) -> float: ...


class _ScipyDistribution(Protocol):
    """Parameterized scalar operations of the selected SciPy continuous laws."""

    def support(self, *shapes: float, loc: float, scale: float) -> tuple[float, float]: ...

    def logpdf(self, value: float, *shapes: float, loc: float, scale: float) -> float: ...

    def logcdf(self, value: float, *shapes: float, loc: float, scale: float) -> float: ...

    def logsf(self, value: float, *shapes: float, loc: float, scale: float) -> float: ...

    def cdf(self, value: float, *shapes: float, loc: float, scale: float) -> float: ...

    def sf(self, value: float, *shapes: float, loc: float, scale: float) -> float: ...

    def ppf(self, probability: float, *shapes: float, loc: float, scale: float) -> float: ...

    def isf(self, probability: float, *shapes: float, loc: float, scale: float) -> float: ...


@dataclass(frozen=True, slots=True)
class _ScipyLaw:
    """Bind scalar parameters without constructing a SciPy frozen distribution.

    These selected laws' public parameterized operations perform the same
    evaluation as their frozen wrappers. No probability, support or tail
    approximation is introduced; no per-particle SciPy object is retained.
    """

    distribution: _ScipyDistribution
    shapes: tuple[float, ...] = ()
    location: float = 0.0
    scale: float = 1.0

    def support(self) -> tuple[float, float]:
        return self.distribution.support(*self.shapes, loc=self.location, scale=self.scale)

    def logpdf(self, value: float) -> float:
        return self.distribution.logpdf(value, *self.shapes, loc=self.location, scale=self.scale)

    def logcdf(self, value: float) -> float:
        return self.distribution.logcdf(value, *self.shapes, loc=self.location, scale=self.scale)

    def logsf(self, value: float) -> float:
        return self.distribution.logsf(value, *self.shapes, loc=self.location, scale=self.scale)

    def cdf(self, value: float) -> float:
        return self.distribution.cdf(value, *self.shapes, loc=self.location, scale=self.scale)

    def sf(self, value: float) -> float:
        return self.distribution.sf(value, *self.shapes, loc=self.location, scale=self.scale)

    def ppf(self, probability: float) -> float:
        return self.distribution.ppf(probability, *self.shapes, loc=self.location, scale=self.scale)

    def isf(self, probability: float) -> float:
        return self.distribution.isf(probability, *self.shapes, loc=self.location, scale=self.scale)


def _finite(value: float, name: str) -> None:
    if not math.isfinite(value):
        message = f"{name} must be finite"
        raise ValueError(message)


def _positive(value: float, name: str) -> None:
    if not math.isfinite(value) or value <= 0.0:
        message = f"{name} must be finite and positive"
        raise ValueError(message)


def _scale(log_scale: float) -> float:
    _finite(log_scale, "log_scale")
    try:
        value = math.exp(log_scale)
    except OverflowError as exc:
        message = "log_scale gives an unrepresentable scale"
        raise ValueError(message) from exc
    _positive(value, "scale")
    return value


def _probability(value: float) -> float:
    if not math.isfinite(value) or not 0.0 <= value <= 1.0:
        message = "probability must be finite and between 0 and 1"
        raise ValueError(message)
    return value


def _point(value: float) -> float:
    if math.isnan(value):
        message = "prediction or observation must not be NaN"
        raise ValueError(message)
    return value


@dataclass(frozen=True, slots=True)
class LogCoordinates:
    """Mean and ln(standard deviation) of log_base(Q / reference).

    Parameters
    ----------
    mean : float
        Expected log-base ratio, not the logarithm of the expected peak.
    log_sd : float
        Natural logarithm of the standard deviation on that log-base scale.
    base : float, optional
        Logarithm base greater than one. Defaults to Euler's number.
    reference_discharge : float, optional
        Positive reference in the same physical units as Q. Defaults to one.

    Notes
    -----
    The outer logarithm of the SD is always natural even when base != e.
    Bases > 1 make the log transform monotone increasing.
    """

    mean: float
    log_sd: float
    base: float = math.e
    reference_discharge: float = 1.0

    def __post_init__(self) -> None:
        _finite(self.mean, "mean")
        _positive(self.base, "base")
        if self.base <= 1.0:
            message = "base must exceed one"
            raise ValueError(message)
        _positive(self.reference_discharge, "reference_discharge")
        _scale(self.log_sd)
        # A valid source SD can still become unrepresentable in natural-log space.
        _scale(self.natural_log_sd)
        _finite(self.natural_mean, "natural_mean")

    @property
    def natural_mean(self) -> float:
        return self.mean * math.log(self.base)

    @property
    def natural_log_sd(self) -> float:
        return self.log_sd + math.log(math.log(self.base))

    def with_base(self, base: float) -> LogCoordinates:
        _positive(base, "base")
        if base <= 1.0:
            message = "base must exceed one"
            raise ValueError(message)
        ln_base = math.log(base)
        return LogCoordinates(
            mean=self.natural_mean / ln_base,
            log_sd=self.natural_log_sd - math.log(ln_base),
            base=base,
            reference_discharge=self.reference_discharge,
        )

    def with_reference(self, reference_discharge: float) -> LogCoordinates:
        _positive(reference_discharge, "reference_discharge")
        if reference_discharge == self.reference_discharge:
            return self
        shifted = centered_log_coordinate(self.reference_discharge, reference_discharge, -self.natural_mean)
        return LogCoordinates(
            mean=shifted / math.log(self.base),
            log_sd=self.log_sd,
            base=self.base,
            reference_discharge=reference_discharge,
        )

    def in_rescaled_discharge_units(self, factor: float) -> LogCoordinates:
        """For Q_new = factor * Q_old; the reference scales with Q."""
        _positive(factor, "factor")
        return LogCoordinates(self.mean, self.log_sd, self.base, self.reference_discharge * factor)

    def log_abs_det_natural_wrt_source(self) -> float:
        """Log |d(mu_ln, ln(sd_ln)) / d(mu_base, ln(sd_base))|.

        Use with the *joint* parameter density; skew is unchanged.
        """
        return math.log(math.log(self.base))

    @property
    def log_abs_det_sd_wrt_log_sd(self) -> float:
        """Log |d(sd_base)/d(ln(sd_base))| for prior coordinate changes."""
        return self.log_sd


class _ContinuousKernel:
    """Scalar evaluation contract. Outside-support queries are not parameter errors."""

    def _law(self) -> _ContinuousLaw:
        raise NotImplementedError

    def _to_statistic(self, discharge: float) -> float:
        return discharge

    def _from_statistic(self, statistic: float) -> float:
        return statistic

    def _log_jacobian(self, _discharge: float) -> float:
        return 0.0

    @property
    def _is_log_flow(self) -> bool:
        return False

    def support(self) -> tuple[float, float]:
        lower, upper = self._law().support()
        return self._from_statistic(float(lower)), self._from_statistic(float(upper))

    def logpdf(self, discharge: float) -> float:
        discharge = _point(discharge)
        if math.isinf(discharge) or (self._is_log_flow and discharge <= 0.0):
            return -math.inf
        return float(self._law().logpdf(self._to_statistic(discharge))) + self._log_jacobian(discharge)

    def logcdf(self, discharge: float) -> float:
        discharge = _point(discharge)
        if self._is_log_flow and discharge <= 0.0:
            return -math.inf
        return float(self._law().logcdf(self._to_statistic(discharge)))

    def logsf(self, discharge: float) -> float:
        discharge = _point(discharge)
        if self._is_log_flow and discharge <= 0.0:
            return 0.0
        return float(self._law().logsf(self._to_statistic(discharge)))

    def cdf(self, discharge: float) -> float:
        discharge = _point(discharge)
        if self._is_log_flow and discharge <= 0.0:
            return 0.0
        return float(self._law().cdf(self._to_statistic(discharge)))

    def sf(self, discharge: float) -> float:
        discharge = _point(discharge)
        if self._is_log_flow and discharge <= 0.0:
            return 1.0
        return float(self._law().sf(self._to_statistic(discharge)))

    def ppf(self, probability: float) -> float:
        value = float(self._law().ppf(_probability(probability)))
        return self._from_statistic(value)

    def isf(self, probability: float) -> float:
        value = float(self._law().isf(_probability(probability)))
        return self._from_statistic(value)


class _LogFlowKernel(_ContinuousKernel):
    log: LogCoordinates

    @property
    def _is_log_flow(self) -> bool:
        return True

    def _to_statistic(self, discharge: float) -> float:
        return log_ratio(discharge, self.log.reference_discharge)

    def _from_statistic(self, statistic: float) -> float:
        return scaled_discharge(self.log.reference_discharge, statistic)

    def _log_jacobian(self, discharge: float) -> float:
        # Density with respect to Q rather than natural-log Q.
        return -math.log(discharge)


@dataclass(frozen=True, slots=True)
class Lognormal(_LogFlowKernel):
    """Model positive annual maxima with a normal log ratio.

    Parameters
    ----------
    log : LogCoordinates
        Mean and log standard deviation of log_base(Q / reference). Both physical quantities use the same units.
    """

    log: LogCoordinates

    def __post_init__(self) -> None:
        if math.exp(self.log.natural_log_sd) < sys.float_info.min:
            msg = "lognormal standard deviation is below the normal float64 range"
            raise ValueError(msg)

    def _law(self) -> _ContinuousLaw:
        return _ScipyLaw(
            cast(_ScipyDistribution, norm), location=self.log.natural_mean, scale=math.exp(self.log.natural_log_sd)
        )

    def _z(self, discharge: float) -> float:
        discharge = _point(discharge)
        if discharge <= 0:
            return -math.inf
        return centered_log_coordinate(
            discharge, self.log.reference_discharge, self.log.natural_mean, self.log.natural_log_sd
        )

    def logpdf(self, discharge: float) -> float:
        discharge = _point(discharge)
        if math.isinf(discharge) or discharge <= 0:
            return -math.inf
        z = self._z(discharge)
        return math.fsum((-0.5 * z * z, -0.5 * math.log(2 * math.pi), -self.log.natural_log_sd, -math.log(discharge)))

    @staticmethod
    def _probability(z: float) -> float:
        probability = float(ndtr(z))
        if probability == 0 and z > -39:
            return math.exp(float(log_ndtr(z)))
        return probability

    @staticmethod
    def _log_probability(z: float) -> float:
        if z > 37:
            return math.log1p(-Lognormal._probability(-z))
        return float(log_ndtr(z))

    def cdf(self, discharge: float) -> float:
        return self._probability(self._z(discharge))

    def sf(self, discharge: float) -> float:
        return self._probability(-self._z(discharge))

    def logcdf(self, discharge: float) -> float:
        return self._log_probability(self._z(discharge))

    def logsf(self, discharge: float) -> float:
        return self._log_probability(-self._z(discharge))

    def ppf(self, probability: float) -> float:
        p = _probability(probability)
        if p == 0 or p == 1:
            return 0.0 if p == 0 else math.inf
        score = float(ndtri(p))
        return scaled_discharge(
            self.log.reference_discharge, self.log.natural_mean, eta=self.log.natural_log_sd, score=score
        )

    def isf(self, probability: float) -> float:
        p = _probability(probability)
        if p == 0 or p == 1:
            return math.inf if p == 0 else 0.0
        score = -float(ndtri(p))
        return scaled_discharge(
            self.log.reference_discharge, self.log.natural_mean, eta=self.log.natural_log_sd, score=score
        )


def _log_gamma_prefactor(shape: float, x: float) -> float:
    """Evaluate shape*log(x)-x-lgamma(shape) without large-shape cancellation.

    Stirling's correction is valid at shape >= 10000; close to shape, evaluate
    log1p(delta)-delta by its alternating power series when delta is small.
    """
    if shape < 10_000.0 or not 0.9 * shape < x < 1.1 * shape:
        return shape * math.log(x) - x - math.lgamma(shape)
    delta = (x - shape) / shape
    if abs(delta) < 0.01:
        power = delta * delta
        log1pmx = -power / 2.0
        for order in range(3, 17):
            power *= delta
            log1pmx += power / order if order % 2 else -power / order
    else:
        log1pmx = math.log1p(delta) - delta
    return shape * log1pmx + 0.5 * math.log(shape / (2.0 * math.pi)) - 1.0 / (12.0 * shape) + 1.0 / (360.0 * shape**3)


def _expm1_minus_linear(value: float) -> float:
    """Accurate exp(value)-1-value for the endpoint-integral curvature."""
    if abs(value) >= 0.1:
        return math.expm1(value) - value
    term = value * value / 2.0
    total = term
    for order in range(3, 14):
        term *= value / order
        total += term
    return total


def _gamma_endpoint_log_tail(shape: float, x: float, *, upper: bool) -> float:
    """Integrate the documented gamma endpoint identity with SciPy QUADPACK.

    The transformation factors out the small probability before integration.
    Use only on the appropriate side of the mode, when the ordinary gamma
    tail underflows or has a documented large-shape lower-tail error.
    """
    delta = x - shape if upper else shape - x
    if not math.isfinite(delta) or delta <= 0.0:
        msg = "LP3 gamma logarithmic tail is unresolved"
        raise ValueError(msg)

    def integrand(v: float) -> float:
        t = v / delta if upper else -v / delta
        if upper and t > 700.0:
            return 0.0
        return math.exp(-v - x * _expm1_minus_linear(t))

    integral, error = quad(integrand, 0.0, math.inf, epsabs=1e-12, epsrel=1e-12)
    if not math.isfinite(integral) or integral <= 0.0 or not math.isfinite(error) or error > 1e-10 * integral:
        msg = "LP3 gamma logarithmic tail quadrature is unresolved"
        raise ValueError(msg)
    return min(0.0, _log_gamma_prefactor(shape, x) - math.log(delta) + math.log(integral))


def _prefer_lower_quadrature(shape: float, x: float) -> bool:
    # Independently reproduced finite SciPy lower-tail errors at small skew.
    return shape >= 100_000.0 and 0.0 < x < shape - 4.4 * math.sqrt(shape)


@dataclass(frozen=True, slots=True)
class _GammaPearson3:
    """Gamma-transform implementation to retain both Pearson III extreme tails.

    scipy.stats.pearson3.isf can lose rare survival probabilities in the
    negative-skew case. Gamma PPF/ISF keep the required tail distinct.
    """

    mean: float
    sd: float
    skew: float

    def __post_init__(self) -> None:
        if not math.isfinite(self._edge):
            message = "LP3 gamma support endpoint is not representable"
            raise ValueError(message)
        if not math.isfinite(self._shape) or self._shape <= 0.0:
            message = "LP3 gamma shape is not representable"
            raise ValueError(message)
        _positive(self._gamma_scale, "LP3 gamma scale")

    @property
    def _shape(self) -> float:
        # Squaring skew directly can overflow before its reciprocal is taken.
        return (2.0 / abs(self.skew)) ** 2

    @property
    def _edge(self) -> float:
        return self.mean - self.sd * (2.0 / self.skew)

    @property
    def _gamma_scale(self) -> float:
        return (self.sd / 2.0) * abs(self.skew)

    def _gamma(self) -> _ContinuousLaw:
        return _ScipyLaw(cast(_ScipyDistribution, gamma), (self._shape,))

    def _arg(self, value: float) -> float:
        sign = 1.0 if self.skew > 0.0 else -1.0
        delta = value - self._edge
        if math.isfinite(delta):
            return sign * (delta / self._gamma_scale)
        # The difference can overflow even though the scaled result is finite.
        return sign * (value / self._gamma_scale - self._edge / self._gamma_scale)

    def _value(self, arg: float) -> float:
        # Centre the transform at its mean. In the high-scale case, the
        # uncentred scale * arg can overflow while the quantile is finite.
        return self.mean + ((self.sd / 2.0) * self.skew) * (arg - self._shape)

    def support(self) -> tuple[float, float]:
        if self.skew > 0.0:
            return self._edge, math.inf
        return -math.inf, self._edge

    def logpdf(self, value: float) -> float:
        x = self._arg(value)
        if self._shape >= 10_000.0 and 0.9 * self._shape < x < 1.1 * self._shape:
            return _log_gamma_prefactor(self._shape, x) - math.log(x) - math.log(self._gamma_scale)
        # Ordinary density and support/endpoint conventions are SciPy's.
        return float(self._gamma().logpdf(x)) - math.log(self._gamma_scale)

    def logcdf(self, value: float) -> float:
        x = self._arg(value)
        upper = self.skew < 0.0
        if not upper and _prefer_lower_quadrature(self._shape, x):
            return _gamma_endpoint_log_tail(self._shape, x, upper=False)
        gam = self._gamma()
        result = float(gam.logsf(x) if upper else gam.logcdf(x))
        if not math.isfinite(result) and math.isfinite(x) and x > 0.0:
            return _gamma_endpoint_log_tail(self._shape, x, upper=upper)
        return result

    def logsf(self, value: float) -> float:
        x = self._arg(value)
        upper = self.skew > 0.0
        if not upper and _prefer_lower_quadrature(self._shape, x):
            return _gamma_endpoint_log_tail(self._shape, x, upper=False)
        gam = self._gamma()
        result = float(gam.logsf(x) if upper else gam.logcdf(x))
        if not math.isfinite(result) and math.isfinite(x) and x > 0.0:
            return _gamma_endpoint_log_tail(self._shape, x, upper=upper)
        return result

    def gamma_coordinates(self, value: float) -> tuple[float, float]:
        """Return shape and argument for a direct gamma tail evaluation."""
        return self._shape, self._arg(value)

    def cdf(self, value: float) -> float:
        shape, x = self.gamma_coordinates(value)
        if self.skew > 0.0 and _prefer_lower_quadrature(shape, x):
            return math.exp(_gamma_endpoint_log_tail(shape, x, upper=False))
        gam = self._gamma()
        return float(gam.cdf(x) if self.skew > 0.0 else gam.sf(x))

    def sf(self, value: float) -> float:
        shape, x = self.gamma_coordinates(value)
        if self.skew < 0.0 and _prefer_lower_quadrature(shape, x):
            return math.exp(_gamma_endpoint_log_tail(shape, x, upper=False))
        gam = self._gamma()
        return float(gam.sf(x) if self.skew > 0.0 else gam.cdf(x))

    def probabilities(self, values: NDArray[np.float64], *, survival: bool) -> NDArray[np.float64] | None:
        """Keep the scalar gamma transform and defer exceptional tails to scalar evaluation."""
        shape = self._shape
        x = np.fromiter((self._arg(float(z)) for z in values), dtype=np.float64, count=len(values))
        upper = survival if self.skew > 0.0 else not survival
        if not upper and any(_prefer_lower_quadrature(shape, float(arg)) for arg in x):
            return None
        return gamma.sf(x, shape) if upper else gamma.cdf(x, shape)

    def ppf(self, probability: float) -> float:
        gam = self._gamma()
        arg = gam.ppf(probability) if self.skew > 0.0 else gam.isf(probability)
        return self._value(float(arg))

    def isf(self, probability: float) -> float:
        gam = self._gamma()
        arg = gam.isf(probability) if self.skew > 0.0 else gam.ppf(probability)
        return self._value(float(arg))


def pearson3_probabilities(
    laws: Sequence[_ContinuousLaw | GEV], values: NDArray[np.float64], *, survival: bool
) -> NDArray[np.float64] | None:
    """Pair each bounded-skew coordinate with its own scalar gamma transform.

    Parameters
    ----------
    laws : sequence
        Nonempty sequence of per-draw laws in the coordinates of the evaluation points.
    values : ndarray
        One evaluation point per law. For LP3 these are transformed log flows.
    survival : bool
        Request the upper tail if true, otherwise the lower tail.

    Returns
    -------
    ndarray or None
        Paired probabilities as fractions, or None to request the scalar path
        for incompatible kernels, mixed skew signs or lower-tail quadrature.

    Raises
    ------
    ValueError
        If the strict pairing encounters unequal lengths.

    Notes
    -----
    Negative skew reverses the gamma tail. These conditional probabilities
    still require weighting before they describe a posterior predictive event.
    See docs/distribution-kernels.md and docs/examples/ordinary-lp3-settings.json.
    """
    first = laws[0]
    if not isinstance(first, _GammaPearson3):
        return None
    positive = first.skew > 0
    upper = survival if positive else not survival
    shapes = np.empty(len(values), dtype=np.float64)
    arguments = np.empty_like(shapes)
    for i, (law, z) in enumerate(zip(laws, values, strict=True)):
        if not isinstance(law, _GammaPearson3) or (law.skew > 0) != positive:
            return None
        shape, x = law.gamma_coordinates(float(z))
        if not upper and _prefer_lower_quadrature(shape, x):
            return None
        shapes[i], arguments[i] = shape, x
    evaluate = gamma.sf if upper else gamma.cdf
    return np.asarray(evaluate(arguments, shapes), dtype=np.float64)


@dataclass(frozen=True, slots=True)
class LogPearsonIII(_LogFlowKernel):
    """Model positive annual maxima with a Pearson III log ratio.

    Parameters
    ----------
    log : LogCoordinates
        Mean and log standard deviation of log_base(Q / reference). Both physical quantities use the same units.
    skew : float
        Signed skewness of log ratios. The normal limit is used for absolute
        skew below 1.6e-5, as described in docs/distribution-kernels.md.
    """

    log: LogCoordinates
    skew: float

    def __post_init__(self) -> None:
        _finite(self.skew, "skew")
        if abs(self.skew) >= 1.6e-5:
            # Validate derived gamma parameters during construction.
            _ = _GammaPearson3(self.log.natural_mean, math.exp(self.log.natural_log_sd), self.skew)

    def _law(self) -> _ContinuousLaw:
        return self.log_flow_law()

    def log_flow_law(self) -> _ContinuousLaw:
        """Pearson III law in natural-log coordinates before the discharge transform."""
        mean, sd = self.log.natural_mean, math.exp(self.log.natural_log_sd)
        if abs(self.skew) < 1.6e-5:
            return _ScipyLaw(cast(_ScipyDistribution, norm), location=mean, scale=sd)
        return _GammaPearson3(mean, sd, self.skew)

    def standardized_probabilities(self, z: NDArray[np.float64], *, survival: bool) -> NDArray[np.float64] | None:
        """Evaluate already standardised log flows under the same unit law as scalar draws."""
        law = LogPearsonIII(LogCoordinates(0.0, 0.0), self.skew).log_flow_law()
        if isinstance(law, _GammaPearson3):
            return law.probabilities(z, survival=survival)
        return norm.sf(z) if survival else norm.cdf(z)


@dataclass(frozen=True, slots=True)
class Gumbel(_ContinuousKernel):
    """Represent the maximum-type Gumbel law for annual peaks.

    Parameters
    ----------
    location : float
        Location in the fitted physical unit.
    log_scale : float
        Natural log of the numerical scale in that unit.
    """

    location: float
    log_scale: float

    def __post_init__(self) -> None:
        _finite(self.location, "location")
        _scale(self.log_scale)

    def _law(self) -> _ContinuousLaw:
        return _ScipyLaw(cast(_ScipyDistribution, gumbel_r), location=self.location, scale=math.exp(self.log_scale))


def gev_xi_to_scipy_c(xi: float) -> float:
    """Convert the extreme-value GEV shape to the SciPy convention.

    Parameters
    ----------
    xi : float
        Dimensionless EVT shape. Positive values give an unbounded upper tail.

    Returns
    -------
    float
        SciPy genextreme shape c = -xi.

    Raises
    ------
    ValueError
        If the shape is nonfinite.

    Notes
    -----
    For F(q) = exp(-(1 + xi * (q - mu) / scale)**(-1/xi)), SciPy uses
    c = -xi. This sign change does not apply to scipy.stats.genpareto.

    References
    ----------
    See docs/method-registry.json and docs/distribution-kernels.md.

    Examples
    --------
    >>> gev_xi_to_scipy_c(0.2)
    -0.2
    """
    _finite(xi, "xi")
    return -xi


def gev_scipy_c_to_xi(c: float) -> float:
    """Recover the extreme-value GEV shape from SciPy.

    Parameters
    ----------
    c : float
        Dimensionless genextreme shape. Positive values give a finite upper endpoint.

    Returns
    -------
    float
        EVT shape xi = -c. Zero is the Gumbel limit.

    Raises
    ------
    ValueError
        If the shape is nonfinite.

    Notes
    -----
    For F(q) = exp(-(1 + xi * (q - mu) / scale)**(-1/xi)), SciPy uses
    c = -xi. This sign change does not apply to scipy.stats.genpareto.

    References
    ----------
    See docs/method-registry.json and docs/distribution-kernels.md.

    Examples
    --------
    >>> gev_scipy_c_to_xi(0.2)
    -0.2
    """
    _finite(c, "c")
    return -c


@dataclass(frozen=True, slots=True)
class GEV(_ContinuousKernel):
    """Extreme-value xi convention: xi>0 has an unbounded upper tail.

    Parameters
    ----------
    location : float
        Location in the fitted physical unit.
    log_scale : float
        Natural log of the numerical scale in that unit.
    xi : float
        Dimensionless EVT shape. The zero limit is Gumbel.

    Notes
    -----
    Flike's reported k sign is NOT yet proven to equal xi or -xi.
    The reported u and ln(a) may be supplied as location and log_scale;
    mapping k must be independently verified before claiming replication.
    """

    location: float
    log_scale: float
    xi: float

    def __post_init__(self) -> None:
        _finite(self.location, "location")
        _scale(self.log_scale)
        _finite(self.xi, "xi")

    def logsf(self, discharge: float) -> float:
        discharge = _point(discharge)
        if math.isinf(discharge):
            return -math.inf if discharge > 0.0 else 0.0
        z = (discharge - self.location) / math.exp(self.log_scale)
        if self.xi == 0.0:
            log_intensity = -z
        else:
            offset = self.xi * z
            if offset <= -1.0:
                return 0.0 if self.xi > 0.0 else -math.inf
            log_intensity = -z if abs(offset) < 1e-16 else -math.log1p(offset) / self.xi
        # S = 1 - exp(-intensity). At this cutoff the correction to
        # log(intensity) is smaller than one binary64 ulp.
        if log_intensity <= -36.0:
            return log_intensity
        if log_intensity >= 7.0:
            return 0.0
        intensity = math.exp(log_intensity)
        if intensity >= math.log(2.0):
            return math.log1p(-math.exp(-intensity))
        return math.log(-math.expm1(-intensity))

    def _law(self) -> _ContinuousLaw:
        return _ScipyLaw(
            cast(_ScipyDistribution, genextreme),
            (gev_xi_to_scipy_c(self.xi),),
            self.location,
            math.exp(self.log_scale),
        )


@dataclass(frozen=True, slots=True)
class GeneralizedPareto(_ContinuousKernel):
    """Represent a continuous GP law for annual maxima.

    Parameters
    ----------
    location : float
        Lower endpoint in the fitted physical unit.
    log_scale : float
        Natural log of the numerical scale in that unit.
    xi : float
        Dimensionless shape with the same sign as SciPy genpareto.c.
        Negative values give a finite upper endpoint.

    Notes
    -----
    The model excludes peaks-over-threshold event rates and arrival times.
    See docs/examples/bayesian-gp-settings.json.
    """

    location: float
    log_scale: float
    xi: float

    def __post_init__(self) -> None:
        _finite(self.location, "location")
        _scale(self.log_scale)
        _finite(self.xi, "xi")

    def _law(self) -> _ContinuousLaw:
        # Unlike GEV, SciPy's genpareto c has the same sign as xi.
        return _ScipyLaw(cast(_ScipyDistribution, genpareto), (self.xi,), self.location, math.exp(self.log_scale))
