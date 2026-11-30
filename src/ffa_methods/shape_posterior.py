"""Explicit GEV, LP3 and GP posteriors under a supplied bounded logit-Normal shape law."""

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from decimal import Context, Decimal, localcontext
from fractions import Fraction
from math import exp, fsum, inf, isclose, isfinite, log, log1p, nextafter, pi, tanh
from random import Random
from sys import float_info
from typing import ClassVar

from scipy.special import gammainc, gammaincc

from ffa_methods import __version__
from ffa_methods.bayesian_outputs import ImportanceParticles, PosteriorMoments
from ffa_methods.compatibility import LEGACY_FLIKE_PROFILE
from ffa_methods.contracts import (
    DistributionKernel,
    EvidenceStatus,
    ObservationKind,
    ParameterCoordinate,
    RunProvenance,
)
from ffa_methods.distributions import GEV, GeneralizedPareto, LogCoordinates, LogPearsonIII
from ffa_methods.estimated_scale_kernel import EstimatedScaleKernel
from ffa_methods.family_posterior import (
    GEV_LOCATION,
    GEV_LOG_SCALE,
    LP3_LOG_SD,
    LP3_MEAN,
    ClassifiedFamilySource,
    PosteriorFamily,
)
from ffa_methods.gp_scale_kernel import FixedLocationGPKernel, FreeLocationGPKernel
from ffa_methods.importance_sampling import (
    ExplicitNormalProposal,
    ExplicitPosteriorTarget,
    ExplicitSamplingControls,
    independent_importance_sample,
)
from ffa_methods.likelihood import log_likelihood
from ffa_methods.lognormal_posterior import PosteriorBindingError

GEV_COORDINATES = (GEV_LOCATION, GEV_LOG_SCALE, "gev.shape_xi")
LP3_COORDINATES = (LP3_MEAN, LP3_LOG_SD, ParameterCoordinate.LP3_SKEW_LOGE_FLOW.value)
GEV_LATENT = (GEV_LOCATION, GEV_LOG_SCALE, "gev.logit_shape_fraction")
LP3_LATENT = (LP3_MEAN, LP3_LOG_SD, "lp3.logit_skew_fraction")
GP_FIXED_LOCATION_LATENT = ("gp.log_scale", "gp.logit_shape_fraction")
GP_FIXED_LOCATION_COORDINATES = ("gp.log_scale", "gp.shape_xi")
GP_FREE_LOCATION_LATENT = ("gp.log_location", "gp.log_scale", "gp.logit_shape_fraction")
GP_FREE_LOCATION_COORDINATES = ("gp.log_location", "gp.log_scale", "gp.shape_xi")
METHOD_VERSION = "bounded-shape-posterior/1"


def _conditional_logit(odds: Fraction, center: Fraction, sd: Fraction) -> float:
    """Enclose the conditional innovation before converting to binary64.

    The exactly supplied binary64 center can be much closer to the true
    log odds than one ulp of a rounded logit. Normalizing first preserves
    that difference even for a small positive conditional SD.
    """
    if odds == 1:
        return float(-center / sd)
    for digits in (48, 96, 192, 384, 768, 1536):
        with localcontext(Context(prec=digits)):
            ratio = Decimal(odds.numerator) / Decimal(odds.denominator)
            low = Fraction(ratio.next_minus().ln().next_minus())
            high = Fraction(ratio.next_plus().ln().next_plus())
        u = float((low - center) / sd)
        if u == float((high - center) / sd) and isfinite(u):
            return u
    msg = "conditional shape innovation is numerically unresolved"
    raise PosteriorBindingError(msg)


@dataclass(frozen=True, slots=True, kw_only=True)
class BoundedShapePrior:
    """Push forward independent standard Normals using a named lower factor and a scaled logit."""

    coordinates: tuple[str, ...]
    means: tuple[float, ...]
    lower_factor: tuple[tuple[float, ...], ...]
    bounds: tuple[float, float]
    source: str
    _log_det: float = field(init=False, repr=False)

    def __post_init__(self) -> None:
        if (
            self.coordinates not in (GEV_LATENT, LP3_LATENT, GP_FIXED_LOCATION_LATENT, GP_FREE_LOCATION_LATENT)
            or not self.source.strip()
        ):
            msg = "supply the ordered latent family coordinates and prior source"
            raise PosteriorBindingError(msg)
        dimension = len(self.coordinates)
        if (
            len(self.means) != dimension
            or not all(isfinite(v) for v in self.means)
            or len(self.lower_factor) != dimension
        ):
            msg = "supply finite prior means and the full lower factor in the declared dimension"
            raise PosteriorBindingError(msg)
        for i, row in enumerate(self.lower_factor):
            if len(row) != dimension or not all(isfinite(x) for x in row) or row[i] <= 0 or any(row[i + 1 :]):
                msg = "prior factor must be finite, lower triangular and have strictly positive diagonal"
                raise PosteriorBindingError(msg)
        a, b = self.bounds
        if not isfinite(b - a) or nextafter(a, inf) >= b:
            msg = "shape bounds require a finite width and a representable open interior"
            raise PosteriorBindingError(msg)
        object.__setattr__(self, "_log_det", fsum(log(row[i]) for i, row in enumerate(self.lower_factor)))

    def physical(self, u: tuple[float, ...]) -> tuple[float, ...]:
        if len(u) != len(self.coordinates) or not all(isfinite(x) for x in u):
            msg = "finite Gaussian innovations in the declared dimension are required"
            raise PosteriorBindingError(msg)
        *linear, z = (
            fsum((mean, *(v * x for v, x in zip(row, u, strict=True))))
            for mean, row in zip(self.means, self.lower_factor, strict=True)
        )
        a, b = self.bounds
        if abs(z) < 1:
            shape = fsum((a, (b - a) / 2, ((b - a) / 2) * tanh(z / 2)))
        else:
            tail = exp(-abs(z))
            distance = (b - a) * (tail / (1 + tail))
            shape = b - distance if z > 0 else a + distance
        if not a < shape < b or not all(isfinite(v) for v in (*linear, z)):
            msg = "bounded shape or location/scale transform is unresolved in binary64"
            raise PosteriorBindingError(msg)
        return (*linear, shape)

    def innovations(self, physical: tuple[float, ...]) -> tuple[float, ...]:
        """Invert the exact supplied triangular factor without forming a rounded covariance."""
        if len(physical) != len(self.coordinates) or not all(isfinite(v) for v in physical):
            msg = "finite physical coordinates in the declared dimension are required"
            raise PosteriorBindingError(msg)
        *linear, s = physical
        a, b = self.bounds
        left, right = Fraction(s) - Fraction(a), Fraction(b) - Fraction(s)
        if min(left, right) <= 0:
            msg = "shape must be inside the declared open interval"
            raise PosteriorBindingError(msg)
        residuals: list[Fraction] = []
        for i, value in enumerate(linear):
            row = self.lower_factor[i]
            residual = (
                Fraction(value) - Fraction(self.means[i]) - sum(Fraction(row[j]) * u for j, u in enumerate(residuals))
            )
            residuals.append(residual / Fraction(row[i]))
        row = self.lower_factor[-1]
        center = Fraction(self.means[-1]) + sum(Fraction(row[j]) * u for j, u in enumerate(residuals))
        last = _conditional_logit(left / right, center, Fraction(row[-1]))
        return (*map(float, residuals), last)

    def logpdf(self, values: tuple[float, ...], *, gamma: float = 1.0) -> float:
        dimension = len(self.coordinates)
        if len(values) != dimension or not all(isfinite(v) for v in values) or not isfinite(gamma) or gamma <= 0:
            msg = "density requires finite physical coordinates and a positive finite innovation scale"
            raise PosteriorBindingError(msg)
        a, b = self.bounds
        shape = values[-1]
        if not a < shape < b:
            return -inf
        u = self.innovations(values)
        log_jacobian = self._log_det + log(shape - a) + log(b - shape) - log(b - a)
        value = (
            -0.5 * dimension * log(2 * pi)
            - dimension * log(gamma)
            - 0.5 * fsum((x / gamma) ** 2 for x in u)
            - log_jacobian
        )
        if not isfinite(value):
            msg = "interior shape prior/proposal density is unresolved"
            raise PosteriorBindingError(msg)
        return value


class _ShapeKernel(EstimatedScaleKernel):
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


@dataclass(frozen=True, slots=True, kw_only=True)
class ClassifiedShapePosterior(ClassifiedFamilySource):
    prior: BoundedShapePrior
    method_version: ClassVar[str] = METHOD_VERSION

    def __post_init__(self) -> None:
        self.validate_source()
        a, b = self.prior.bounds
        if self.family == PosteriorFamily.GEV:
            if self.prior.coordinates != GEV_LATENT or self.reference_discharge is not None or a <= -1:
                msg = "GEV needs EVT shape bounds strictly above -1, ordered GEV coordinates and no log reference"
                raise PosteriorBindingError(msg)
        elif self.family == PosteriorFamily.LP3:
            if (
                self.reference_discharge is None
                or not isfinite(self.reference_discharge)
                or self.reference_discharge <= 0
                or self.prior.coordinates != LP3_LATENT
            ):
                msg = "LP3 requires a positive finite reference and ordered LP3 coordinates"
                raise PosteriorBindingError(msg)
            if not (-2 < a < b <= -1.6e-5 or 1.6e-5 <= a < b < 2):
                msg = "LP3 skew support must be nonsingular and entirely outside the near-normal band on one side"
                raise PosteriorBindingError(msg)
        else:
            msg = "unsupported estimated-shape family"
            raise PosteriorBindingError(msg)

    @property
    def coordinates(self) -> tuple[str, ...]:
        return GEV_COORDINATES if self.family == PosteriorFamily.GEV else LP3_COORDINATES

    def kernel(self, values: tuple[float, ...]) -> DistributionKernel:
        if (
            len(values) != 3
            or not all(isfinite(v) for v in values)
            or not self.prior.bounds[0] < values[2] < self.prior.bounds[1]
        ):
            msg = "expected three finite physical coordinates with strictly interior shape"
            raise PosteriorBindingError(msg)
        mu, eta, s = values
        if self.family == PosteriorFamily.GEV:
            if 0 < abs(s) < float_info.min:
                msg = "nonzero subnormal GEV shape is unresolved"
                raise PosteriorBindingError(msg)
            return _ShapeKernel(GEV(mu, eta, s))
        if self.reference_discharge is None:
            msg = "missing LP3 reference"
            raise PosteriorBindingError(msg)
        return _ShapeKernel(LogPearsonIII(LogCoordinates(mu, eta, reference_discharge=self.reference_discharge), s))

    def log_likelihood(self, values: tuple[float, ...]) -> float:
        return log_likelihood(self.kernel(values), self.series).log_value

    def raw_mean_undefined_reason(self, p: float) -> str | None:
        if not 0 < p < 1:
            msg = "design probability must be interior"
            raise PosteriorBindingError(msg)
        if self.family == PosteriorFamily.GEV:
            return None
        # Pinelis, Thm 1(c=0): F_standard(0;g) increases with signed skew.
        g = self.prior.bounds[0]
        alpha = (2 / g) ** 2
        cutoff = float(gammainc(alpha, alpha) if g > 0 else gammaincc(alpha, alpha))
        if abs(p - cutoff) < 1e-12:
            msg = "LP3 design moment classification is numerically unresolved at the shape-support cutoff"
            raise PosteriorBindingError(msg)
        return (
            "raw LP3 design-quantile mean diverges on an open set of positive standardized quantiles"
            if p > cutoff
            else None
        )


@dataclass(frozen=True, slots=True, kw_only=True)
class _ClassifiedGPShapePosterior(ClassifiedShapePosterior, ABC):
    """Shared conditions for separately admitted bounded-shape GP models."""

    latent_coordinates: ClassVar[tuple[str, ...]]

    def __post_init__(self) -> None:
        self.validate_source()
        if self.family != PosteriorFamily.GP or self.reference_discharge is not None:
            msg = "GP annual maxima require the GP family and no log-flow reference"
            raise PosteriorBindingError(msg)
        if self.prior.coordinates != self.latent_coordinates or self.prior.bounds[0] <= -1:
            msg = "GP needs ordered latent coordinates and EVT shape bounds strictly above -1"
            raise PosteriorBindingError(msg)

    @property
    def coordinates(self) -> tuple[str, ...]:
        return (*self.latent_coordinates[:-1], "gp.shape_xi")

    def _validate_gp_values(self, values: tuple[float, ...]) -> None:
        if (
            len(values) != len(self.coordinates)
            or not all(isfinite(v) for v in values)
            or not self.prior.bounds[0] < values[-1] < self.prior.bounds[1]
        ):
            msg = "finite declared GP coordinates and a strictly interior EVT shape are required"
            raise PosteriorBindingError(msg)
        if 0 < abs(values[-1]) < float_info.min:
            msg = "nonzero subnormal GP shape is unresolved"
            raise PosteriorBindingError(msg)

    @abstractmethod
    def kernel(self, values: tuple[float, ...]) -> DistributionKernel: ...

    def raw_mean_undefined_reason(self, p: float) -> str | None:
        if not 0 < p < 1:
            msg = "design probability must be interior"
            raise PosteriorBindingError(msg)
        return None

    def predictive_moment_exists(self, order: float) -> bool:
        """Classify raw predictive moments under the full bounded logit-Normal prior."""
        if not isfinite(order) or order <= 0:
            msg = "predictive moment order must be positive and finite"
            raise PosteriorBindingError(msg)
        # At equality the beta moment's reciprocal distance to the upper
        # shape bound has finite expectation under a Gaussian logit tilt.
        return Fraction(order) * Fraction(self.prior.bounds[1]) <= 1


@dataclass(frozen=True, slots=True, kw_only=True)
class ClassifiedFixedLocationGPShapePosterior(_ClassifiedGPShapePosterior):
    """Estimate log-scale and physical EVT shape at a fixed nonnegative location."""

    fixed_location: float
    latent_coordinates: ClassVar[tuple[str, ...]] = GP_FIXED_LOCATION_LATENT
    method_version: ClassVar[str] = "gp-fixed-location-bounded-shape-posterior/1"

    def __post_init__(self) -> None:
        _ClassifiedGPShapePosterior.__post_init__(self)
        if not isfinite(self.fixed_location) or self.fixed_location < 0:
            msg = "GP requires a fixed finite nonnegative location"
            raise PosteriorBindingError(msg)
        for row in self.series.annual:
            if row.kind == ObservationKind.EXACT and row.value is not None and row.value <= self.fixed_location:
                msg = "GP exact observations must lie strictly above the fixed annual-maximum lower endpoint"
                raise PosteriorBindingError(msg)
            if row.upper_bound is not None and row.upper_bound <= self.fixed_location:
                msg = "GP censor intervals must have positive mass above the fixed annual-maximum lower endpoint"
                raise PosteriorBindingError(msg)

    def kernel(self, values: tuple[float, ...]) -> DistributionKernel:
        self._validate_gp_values(values)
        eta, shape = values
        return FixedLocationGPKernel(GeneralizedPareto(self.fixed_location, eta, shape))


@dataclass(frozen=True, slots=True, kw_only=True)
class ClassifiedFreeLocationGPShapePosterior(_ClassifiedGPShapePosterior):
    """Jointly estimate positive location, positive scale and physical EVT shape."""

    latent_coordinates: ClassVar[tuple[str, ...]] = GP_FREE_LOCATION_LATENT
    method_version: ClassVar[str] = "gp-free-location-bounded-shape-posterior/1"

    def kernel(self, values: tuple[float, ...]) -> DistributionKernel:
        self._validate_gp_values(values)
        lam, eta, shape = values
        return FreeLocationGPKernel(lam, eta, shape)


@dataclass(frozen=True, slots=True)
class _ShapeProposal:
    prior: BoundedShapePrior
    normal: ExplicitNormalProposal
    gamma: float
    coordinates: tuple[str, ...]
    algorithm: ClassVar[str] = "independent transformed-Normal self-normalized importance sampling"

    @property
    def source(self) -> str:
        return f"pushforward of {self.normal.source}; prior={self.prior!r}"

    def draw(self, rng: Random) -> tuple[float, ...]:
        u = self.normal.draw(rng)
        values = self.prior.physical(u)
        recovered = self.prior.innovations(values)
        if any(not isclose(x, y, rel_tol=1e-10, abs_tol=1e-10) for x, y in zip(u, recovered, strict=True)):
            msg = "sampled physical coordinates cannot resolve the Gaussian innovations"
            raise PosteriorBindingError(msg)
        return values

    def logpdf(self, values: tuple[float, ...]) -> float:
        return self.prior.logpdf(values, gamma=self.gamma)


@dataclass(frozen=True, slots=True)
class ExecutedShapePosterior:
    particles: ImportanceParticles
    moments: PosteriorMoments
    log_evidence: float


def execute_shape_posterior(
    model: ClassifiedShapePosterior,
    *,
    gamma: float,
    sampling: ExplicitSamplingControls,
    settings_sha256: str | None = None,
) -> ExecutedShapePosterior:
    if not isfinite(gamma) or gamma <= 0 or 2 * Fraction(gamma) ** 2 <= 1 or not isfinite(gamma * gamma):
        msg = "proposal requires finite innovation variance and 2 gamma squared > 1 for the second-weight-moment bound"
        raise PosteriorBindingError(msg)
    variance = gamma * gamma
    dimension = len(model.coordinates)
    normal = ExplicitNormalProposal(
        coordinates=tuple(f"u{i}" for i in range(dimension)),
        means=(0.0,) * dimension,
        covariance=tuple(tuple(variance if i == j else 0.0 for j in range(dimension)) for i in range(dimension)),
        source=f"N(0, gamma^2 I), gamma={gamma!r}",
    )
    proposal = _ShapeProposal(model.prior, normal, gamma, model.coordinates)
    source = (
        f"{model.source}; {model.series.year_definition}; {model.series.discharge_unit}; "
        f"reference={model.reference_discharge}; {model.source_classification}; prior={model.prior!r}"
    )
    if isinstance(model, ClassifiedFixedLocationGPShapePosterior):
        source += f"; fixed annual-maximum location={model.fixed_location!r}"
    target = ExplicitPosteriorTarget(
        coordinates=model.coordinates,
        log_likelihood=model.log_likelihood,
        log_prior=model.prior.logpdf,
        source=source,
    )
    result = independent_importance_sample(
        proposal=proposal,
        target=target,
        controls=sampling,
        provenance=RunProvenance(
            compatibility_profile=LEGACY_FLIKE_PROFILE.identifier,
            method_id="quantile-estimands",
            method_version=model.method_version,
            package_version=__version__,
            evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
            input_sha256=model.source_sha256,
            settings_sha256=settings_sha256,
        ),
    )
    particles = result.particles
    # All free coordinates have positive variance under this full-rank prior
    # and positive posterior on an open set, even if the particle variance
    # rounds to zero or the effective support collapses to a single point.
    if any(result.moments.covariance[i][i] == 0 for i in range(dimension)):
        msg = "posterior coordinate variance is unresolved in the reported covariance"
        raise PosteriorBindingError(msg)
    ratios = tuple(
        fsum((ll, lp, -lq))
        for ll, lp, lq in zip(particles.log_likelihood, particles.log_prior, particles.log_proposal, strict=True)
    )
    if any(isfinite(r) and w == 0 for r, w in zip(ratios, particles.weights, strict=True)):
        msg = "positive interior importance weight was lost numerically"
        raise PosteriorBindingError(msg)
    peak = max(ratios)
    log_evidence = peak + log(fsum(exp(r - peak) for r in ratios) / sampling.draw_count)
    return ExecutedShapePosterior(particles, result.moments, log_evidence)
