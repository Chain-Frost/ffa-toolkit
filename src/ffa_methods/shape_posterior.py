"""Explicit GEV, LP3 and GP posteriors under a supplied bounded logit-Normal shape law."""

from abc import ABC, abstractmethod
from collections.abc import Callable
from dataclasses import dataclass, field
from fractions import Fraction
from functools import lru_cache
from math import exp, fsum, hypot, inf, isclose, isfinite, log, nextafter, pi, sqrt, tanh, ulp
from random import Random
from sys import float_info
from typing import ClassVar

import numpy as np
from numpy.typing import NDArray
from scipy.linalg import solve_triangular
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
from ffa_methods.estimated_scale_kernel import EstimatedShapeKernel as _ShapeKernel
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
from ffa_methods.lognormal_coordinates import log_ratio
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


_InnovationEvaluator = Callable[[tuple[float, ...]], tuple[float, ...]]


@dataclass(frozen=True, slots=True, kw_only=True)
class BoundedShapePrior:
    """Push forward independent standard Normals using a named lower factor and a scaled logit."""

    coordinates: tuple[str, ...]
    means: tuple[float, ...]
    lower_factor: tuple[tuple[float, ...], ...]
    bounds: tuple[float, float]
    source: str
    _log_det: float = field(init=False, repr=False)
    _lower: NDArray[np.float64] = field(init=False, repr=False, compare=False)
    _row_scales: tuple[float, ...] = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        families = (
            GEV_LATENT,
            LP3_LATENT,
            GEV_LATENT[1:],
            LP3_LATENT[1:],
            GEV_LATENT[::2],
            LP3_LATENT[::2],
            GEV_LATENT[-1:],
            LP3_LATENT[-1:],
            GP_FIXED_LOCATION_LATENT,
            GP_FREE_LOCATION_LATENT,
        )
        if self.coordinates not in families or not self.source.strip():
            msg = "supply the ordered latent family coordinates and prior source"
            raise PosteriorBindingError(msg)
        dimension = len(self.coordinates)
        if (
            len(self.means) != dimension
            or not all(isfinite(v) for v in self.means)
            or len(self.lower_factor) != dimension
        ):
            msg = "supply finite prior means and the full square lower factor matching the latent coordinates"
            raise PosteriorBindingError(msg)
        for i, row in enumerate(self.lower_factor):
            if len(row) != dimension or not all(isfinite(x) for x in row) or row[i] <= 0 or any(row[i + 1 :]):
                msg = "prior factor must be finite, lower triangular and have strictly positive diagonal"
                raise PosteriorBindingError(msg)
        a, b = self.bounds
        if not isfinite(b - a) or nextafter(a, inf) >= b:
            msg = "shape bounds require a finite width and a representable open interior"
            raise PosteriorBindingError(msg)
        # Normalize by row scale, so conditioning does not depend on units.
        # The supplied factor, rather than a reconstructed covariance, defines the law.
        scales = tuple(hypot(*row) for row in self.lower_factor)
        if not all(isfinite(scale) for scale in scales):
            msg = "prior factor row scale is unresolved"
            raise PosteriorBindingError(msg)
        lower = np.asarray(self.lower_factor, dtype=np.float64) / np.asarray(scales, dtype=np.float64)[:, None]
        try:
            condition = float(np.linalg.cond(lower))
        except np.linalg.LinAlgError as exc:
            msg = "prior factor conditioning is unresolved"
            raise PosteriorBindingError(msg) from exc
        # The squared factor condition is the correlation condition; use
        # the same practical 1e8 cap as the shared Gaussian geometry.
        if not isfinite(condition) or condition >= 1e4:
            msg = "prior factor must be numerically well-conditioned in correlation coordinates"
            raise PosteriorBindingError(msg)
        lower.setflags(write=False)
        object.__setattr__(self, "_lower", lower)
        object.__setattr__(self, "_row_scales", scales)
        object.__setattr__(self, "_log_det", fsum(log(row[i]) for i, row in enumerate(self.lower_factor)))

    def physical(self, u: tuple[float, ...]) -> tuple[float, ...]:
        if len(u) != len(self.coordinates) or not all(isfinite(x) for x in u):
            msg = "finite Gaussian innovations matching the declared coordinates are required"
            raise PosteriorBindingError(msg)
        latent = tuple(
            fsum((mean, *(v * x for v, x in zip(row, u, strict=True))))
            for mean, row in zip(self.means, self.lower_factor, strict=True)
        )
        z = latent[-1]
        a, b = self.bounds
        if abs(z) < 1:
            shape = fsum((a, (b - a) / 2, ((b - a) / 2) * tanh(z / 2)))
        else:
            tail = exp(-abs(z))
            distance = (b - a) * (tail / (1 + tail))
            shape = b - distance if z > 0 else a + distance
        if not a < shape < b or not all(isfinite(v) for v in latent):
            msg = "bounded shape or location/scale transform is unresolved in binary64"
            raise PosteriorBindingError(msg)
        return (*latent[:-1], shape)

    def innovations(self, physical: tuple[float, ...]) -> tuple[float, ...]:
        """Invert the stored physical coordinates with a scaled triangular solve."""
        if len(physical) != len(self.coordinates) or not all(isfinite(v) for v in physical):
            msg = "finite physical coordinates matching the declared dimension are required"
            raise PosteriorBindingError(msg)
        s = physical[-1]
        a, b = self.bounds
        left, right = s - a, b - s
        if min(left, right) <= 0:
            msg = "shape must be inside the declared open interval"
            raise PosteriorBindingError(msg)
        z = log_ratio(left, right)
        residuals: list[float] = []
        for value, mean, scale in zip((*physical[:-1], z), self.means, self._row_scales, strict=True):
            delta = value - mean
            residuals.append(delta / scale if isfinite(delta) else value / scale - mean / scale)
        if not all(isfinite(v) for v in residuals):
            msg = "shape innovations are numerically unresolved"
            raise PosteriorBindingError(msg)
        solved = solve_triangular(self._lower, np.asarray(residuals, dtype=np.float64), lower=True, check_finite=False)
        u = tuple(float(value) for value in solved)
        if not all(isfinite(v) for v in u):
            msg = "shape innovations are numerically unresolved"
            raise PosteriorBindingError(msg)
        row = self.lower_factor[-1]
        # Estimate whether float64 log-odds/conditional-center spacing is
        # material in units of the conditional SD. This is a practical
        # admission check, not a certified error bound.
        spacing = max(
            ulp(left) / left,
            ulp(right) / right,
            ulp(z),
            ulp(self.means[-1]),
            *(ulp(coefficient * innovation) for coefficient, innovation in zip(row[:-1], u[:-1], strict=True)),
        )
        if spacing > 1e-6 * row[-1]:
            msg = "conditional shape logit is ill-conditioned at float64 precision"
            raise PosteriorBindingError(msg)
        return u

    def logpdf(
        self,
        values: tuple[float, ...],
        *,
        gamma: float = 1.0,
        _recover: _InnovationEvaluator | None = None,
    ) -> float:
        dimension = len(self.coordinates)
        if len(values) != dimension or not all(isfinite(v) for v in values) or not isfinite(gamma) or gamma <= 0:
            msg = "density requires finite physical coordinates and a positive finite innovation scale"
            raise PosteriorBindingError(msg)
        a, b = self.bounds
        shape = values[-1]
        if not a < shape < b:
            return -inf
        u = self.innovations(values) if _recover is None else _recover(values)
        log_jacobian = self._log_det + log(shape - a) + log(b - shape) - log(b - a)
        radius = hypot(*(x / gamma for x in u))
        value = -(dimension / 2) * log(2 * pi) - dimension * log(gamma) - (0.5 * radius) * radius - log_jacobian
        if not isfinite(value):
            msg = "interior shape prior/proposal density is unresolved"
            raise PosteriorBindingError(msg)
        return value


@dataclass(frozen=True, slots=True, kw_only=True)
class ClassifiedShapePosterior(ClassifiedFamilySource):
    prior: BoundedShapePrior
    method_version: ClassVar[str] = METHOD_VERSION

    def __post_init__(self) -> None:
        self._validate_family(GEV_LATENT, LP3_LATENT)

    def _validate_family(self, gev: tuple[str, ...], lp3: tuple[str, ...]) -> None:
        self.validate_source()
        a, b = self.prior.bounds
        if self.family == PosteriorFamily.GEV:
            if self.prior.coordinates != gev or self.reference_discharge is not None or a <= -1:
                msg = "GEV needs EVT shape bounds strictly above -1, ordered GEV coordinates and no log reference"
                raise PosteriorBindingError(msg)
        elif self.family == PosteriorFamily.LP3:
            if (
                self.reference_discharge is None
                or not isfinite(self.reference_discharge)
                or self.reference_discharge <= 0
                or self.prior.coordinates != lp3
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
        return self._kernel_at(*values)

    def _kernel_at(self, mu: float, eta: float, s: float) -> DistributionKernel:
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
        return self.prepared_likelihood.log_value(self.kernel(values))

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
class ClassifiedFixedLocationShapePosterior(ClassifiedShapePosterior):
    """A separately supplied two-coordinate law for log-scale and bounded shape."""

    fixed_location: float
    method_version: ClassVar[str] = "fixed-location-bounded-shape-posterior/1"

    def __post_init__(self) -> None:
        self._validate_family(GEV_LATENT[1:], LP3_LATENT[1:])
        if not isfinite(self.fixed_location):
            msg = "fixed location/log-flow mean must be finite"
            raise PosteriorBindingError(msg)

    @property
    def coordinates(self) -> tuple[str, ...]:
        return GEV_COORDINATES[1:] if self.family == PosteriorFamily.GEV else LP3_COORDINATES[1:]

    def kernel(self, values: tuple[float, ...]) -> DistributionKernel:
        if len(values) != 2:
            msg = "fixed-location shape model requires exactly log-scale and shape"
            raise PosteriorBindingError(msg)
        return ClassifiedShapePosterior.kernel(self, (self.fixed_location, *values))


@dataclass(frozen=True, slots=True, kw_only=True)
class ClassifiedFixedScaleShapePosterior(ClassifiedShapePosterior):
    """Estimate bounded physical shape alone or jointly with location at known scale."""

    fixed_location: float | None
    fixed_log_scale: float
    method_version: ClassVar[str] = "fixed-scale-bounded-shape-posterior/1"

    def __post_init__(self) -> None:
        self._validate_family(self._free(GEV_LATENT), self._free(LP3_LATENT))
        if not isfinite(self.fixed_log_scale):
            msg = "fixed log-scale must be finite"
            raise PosteriorBindingError(msg)
        if self.fixed_location is None:
            return
        if not isfinite(self.fixed_location):
            msg = "fixed location/log-flow mean must be finite"
            raise PosteriorBindingError(msg)
        # Support is widest at the shape nearest zero in the closed interval.
        # A positive limiting likelihood implies an open interior region by
        # continuity. The bound itself is never a prior or posterior particle.
        a, b = self.prior.bounds
        widest = max(a, min(0.0, b))
        kernel = self._kernel_at(self.fixed_location, self.fixed_log_scale, widest)
        if self.prepared_likelihood.log_value(kernel) == -inf:
            msg = "no shape inside the supplied bounds can support all observations at the fixed location and scale"
            raise PosteriorBindingError(msg)

    def _free(self, names: tuple[str, ...]) -> tuple[str, ...]:
        location, _, shape = names
        return (shape,) if self.fixed_location is not None else (location, shape)

    @property
    def coordinates(self) -> tuple[str, ...]:
        return self._free(GEV_COORDINATES if self.family == PosteriorFamily.GEV else LP3_COORDINATES)

    def kernel(self, values: tuple[float, ...]) -> DistributionKernel:
        if len(values) != len(self.coordinates):
            msg = "expected only the declared free location and shape coordinates at fixed scale"
            raise PosteriorBindingError(msg)
        mu = self.fixed_location if self.fixed_location is not None else values[0]
        return ClassifiedShapePosterior.kernel(self, (mu, self.fixed_log_scale, values[-1]))

    def raw_mean_undefined_reason(self, p: float) -> str | None:
        if not 0 < p < 1:
            msg = "design probability must be interior"
            raise PosteriorBindingError(msg)
        # Bounded standardized design scores, fixed scale and at most a
        # Gaussian location tilt give finite raw LP3 design means, too.
        return None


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
    recover: _InnovationEvaluator
    algorithm: ClassVar[str] = "independent transformed-Normal self-normalized importance sampling"

    @property
    def source(self) -> str:
        return f"pushforward of {self.normal.source}; prior={self.prior!r}"

    def draw(self, rng: Random) -> tuple[float, ...]:
        u = self.normal.draw(rng)
        values = self.prior.physical(u)
        recovered = self.recover(values)
        if any(not isclose(x, y, rel_tol=1e-10, abs_tol=1e-10) for x, y in zip(u, recovered, strict=True)):
            msg = "sampled physical coordinates cannot resolve the Gaussian innovations"
            raise PosteriorBindingError(msg)
        return values

    def logpdf(self, values: tuple[float, ...]) -> float:
        return self.prior.logpdf(values, gamma=self.gamma, _recover=self.recover)


@dataclass(frozen=True, slots=True)
class ExecutedShapePosterior:
    particles: ImportanceParticles
    moments: PosteriorMoments
    log_evidence: float


def validate_shape_gamma(gamma: float) -> None:
    """Check the scaled innovation variance before constructing or sampling the proposal."""
    # sqrt(0.5) rounds above the exact threshold in binary64.
    if not isfinite(gamma) or gamma < sqrt(0.5) or not isfinite(gamma * gamma):
        msg = "proposal requires finite innovation variance and 2 gamma squared > 1 for the second-weight-moment bound"
        raise PosteriorBindingError(msg)


def execute_shape_posterior(
    model: ClassifiedShapePosterior,
    *,
    gamma: float,
    sampling: ExplicitSamplingControls,
    settings_sha256: str | None = None,
) -> ExecutedShapePosterior:
    validate_shape_gamma(gamma)
    variance = gamma * gamma
    dimension = len(model.coordinates)
    normal = ExplicitNormalProposal(
        coordinates=tuple(f"u{i}" for i in range(dimension)),
        means=(0.0,) * dimension,
        covariance=tuple(tuple(variance if i == j else 0.0 for j in range(dimension)) for i in range(dimension)),
        source=f"N(0, gamma^2 I), gamma={gamma!r}",
    )
    # Share one inversion of the stored physical tuple across the draw
    # check, proposal density and prior density. Cache is local to this fit;
    # never use the pre-transform random innovation for density evaluation.
    recover = lru_cache(maxsize=1)(model.prior.innovations)
    proposal = _ShapeProposal(model.prior, normal, gamma, model.coordinates, recover)
    source = (
        f"{model.source}; {model.series.year_definition}; {model.series.discharge_unit}; "
        f"reference={model.reference_discharge}; {model.source_classification}; prior={model.prior!r}"
    )
    if isinstance(model, ClassifiedFixedLocationGPShapePosterior):
        source += f"; fixed annual-maximum location={model.fixed_location!r}"
    elif isinstance(model, ClassifiedFixedLocationShapePosterior):
        source += f"; fixed location/log-flow mean={model.fixed_location!r}"
    elif isinstance(model, ClassifiedFixedScaleShapePosterior):
        source += f"; fixed log-scale={model.fixed_log_scale!r}"
        if model.fixed_location is not None:
            source += f"; fixed location/log-flow mean={model.fixed_location!r}"
    target = ExplicitPosteriorTarget(
        coordinates=model.coordinates,
        log_likelihood=model.log_likelihood,
        log_prior=lambda values: model.prior.logpdf(values, _recover=recover),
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
