"""Explicit Gumbel and fixed-shape GP annual-maximum posteriors."""

from dataclasses import dataclass
from fractions import Fraction
from math import isfinite
from sys import float_info
from typing import ClassVar

from ffa_methods import __version__
from ffa_methods.compatibility import LEGACY_FLIKE_PROFILE
from ffa_methods.contracts import DistributionKernel, EvidenceStatus, ObservationKind, RunProvenance
from ffa_methods.distributions import GEV, GeneralizedPareto
from ffa_methods.family_posterior import ClassifiedFamilySource, PosteriorFamily
from ffa_methods.gp_scale_kernel import FixedLocationGPKernel, FreeLocationGPKernel
from ffa_methods.importance_sampling import (
    ExplicitNormalProposal,
    ExplicitPosteriorTarget,
    ExplicitSamplingControls,
    IndependentSamplingResult,
    independent_importance_sample,
)
from ffa_methods.likelihood import log_likelihood
from ffa_methods.lognormal_posterior import PosteriorBindingError
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode
from ffa_methods.shape_posterior import (
    _ShapeKernel,  # pyright: ignore[reportPrivateUsage]  # checked inverse of existing zero-shape GEV
)

GUMBEL_COORDINATES = ("gumbel.location", "gumbel.log_scale")
GP_COORDINATES = ("gp.log_scale",)
GP_FREE_LOCATION_COORDINATES = ("gp.log_location", "gp.log_scale")
METHOD_VERSION = "gumbel-fixed-location-gp-posterior/1"


@dataclass(frozen=True, slots=True, kw_only=True)
class ClassifiedAdditionalPosterior(ClassifiedFamilySource):
    """Estimate Gumbel location/log-scale or GP log-scale alone.

    All prior densities are in the exact free coordinates. GP has an explicitly
    fixed nonnegative lower endpoint and nonsingular EVT shape. This is a GP
    model of complete classified annual maxima, not a POT model.
    """

    fixed_location: float | None
    fixed_shape: float | None
    prior: JointGaussianPrior
    method_version: ClassVar[str] = METHOD_VERSION

    def __post_init__(self) -> None:
        self.validate_source()
        if self.family == PosteriorFamily.GUMBEL:
            if self.fixed_location is not None or self.fixed_shape is not None:
                msg = "Gumbel estimates both location and log-scale and has no shape parameter"
                raise PosteriorBindingError(msg)
        elif self.family == PosteriorFamily.GP:
            self._validate_gp()
        else:
            msg = "only Gumbel and fixed-location/fixed-shape GP are admitted"
            raise PosteriorBindingError(msg)
        if self.reference_discharge is not None:
            msg = "Gumbel and GP use raw discharge, not a log-flow reference"
            raise PosteriorBindingError(msg)
        if self.prior.mode != LegacyPriorMode.SUPPLIED or self.prior.coordinates != self.coordinates:
            msg = "supplied Gaussian prior coordinates must match the ordered free family coordinates"
            raise PosteriorBindingError(msg)
        if self.family == PosteriorFamily.GUMBEL and self.prior.covariance[0][1] != self.prior.covariance[1][0]:
            msg = "Gumbel prior covariance must be exactly symmetric"
            raise PosteriorBindingError(msg)

    def _validate_gp(self) -> None:
        location, shape = self.fixed_location, self.fixed_shape
        if location is None or not isfinite(location) or location < 0:
            msg = "GP requires an explicitly fixed finite nonnegative location"
            raise PosteriorBindingError(msg)
        if shape is None or not isfinite(shape) or shape <= -1 or 0 < abs(shape) < float_info.min:
            msg = "GP requires an explicitly fixed nonsingular EVT xi > -1, zero or normal binary64"
            raise PosteriorBindingError(msg)
        for row in self.series.annual:
            if row.kind == ObservationKind.EXACT and row.value is not None and row.value <= location:
                msg = "GP exact observations must lie strictly above the fixed annual-maximum lower endpoint"
                raise PosteriorBindingError(msg)
            if row.upper_bound is not None and row.upper_bound <= location:
                msg = "GP censor intervals must have positive mass above the fixed annual-maximum lower endpoint"
                raise PosteriorBindingError(msg)

    @property
    def coordinates(self) -> tuple[str, ...]:
        return GUMBEL_COORDINATES if self.family == PosteriorFamily.GUMBEL else GP_COORDINATES

    def kernel(self, values: tuple[float, ...]) -> DistributionKernel:
        if len(values) != len(self.coordinates) or not all(isfinite(v) for v in values):
            msg = "finite free family parameters are required in the declared coordinate order"
            raise PosteriorBindingError(msg)
        if self.family == PosteriorFamily.GUMBEL:
            return _ShapeKernel(GEV(values[0], values[1], 0.0))
        if self.fixed_location is None or self.fixed_shape is None:
            msg = "GP location and shape must be fixed explicitly"
            raise PosteriorBindingError(msg)
        return FixedLocationGPKernel(GeneralizedPareto(self.fixed_location, values[0], self.fixed_shape))

    def log_likelihood(self, values: tuple[float, ...]) -> float:
        return log_likelihood(self.kernel(values), self.series).log_value

    def target(self) -> ExplicitPosteriorTarget:
        return ExplicitPosteriorTarget(
            coordinates=self.coordinates,
            log_likelihood=self.log_likelihood,
            log_prior=self.prior.logpdf,
            source=(
                f"{self.method_version}; {self.family}; annual maxima; {self.source}; sha256={self.source_sha256}; "
                f"{self.source_classification}; unit={self.series.discharge_unit}; year={self.series.year_definition}; "
                f"fixed location={self.fixed_location}; fixed EVT xi={self.fixed_shape}; "
                f"prior={self.prior.source}; means={self.prior.means}; covariance={self.prior.covariance}"
            ),
        )


@dataclass(frozen=True, slots=True, kw_only=True)
class ClassifiedFreeLocationGPPosterior(ClassifiedAdditionalPosterior):
    """Positive free location and scale with an explicitly fixed nonsingular EVT shape.

    The supplied Gaussian law is in (ln(location), ln(scale)). The weighted
    outputs, including expected-parameter quantiles, use those source coordinates.
    """

    method_version: ClassVar[str] = "gp-positive-free-location-fixed-shape-posterior/1"

    def __post_init__(self) -> None:
        if self.family != PosteriorFamily.GP or self.fixed_location is not None:
            msg = "free-location GP requires the GP family and no fixed location"
            raise PosteriorBindingError(msg)
        ClassifiedAdditionalPosterior.__post_init__(self)
        if self.prior.covariance[0][1] != self.prior.covariance[1][0]:
            msg = "GP prior covariance must be exactly symmetric"
            raise PosteriorBindingError(msg)

    def _validate_gp(self) -> None:
        shape = self.fixed_shape
        if shape is None or not isfinite(shape) or shape <= -1 or 0 < abs(shape) < float_info.min:
            msg = "GP requires an explicitly fixed nonsingular EVT xi > -1, zero or normal binary64"
            raise PosteriorBindingError(msg)
        # The source validator requires positive exact values and positive
        # censor bounds. Some parameter draws have zero likelihood; this is
        # not grounds to reject the observation or redraw the parameter.

    @property
    def coordinates(self) -> tuple[str, ...]:
        return GP_FREE_LOCATION_COORDINATES

    def kernel(self, values: tuple[float, ...]) -> DistributionKernel:
        if len(values) != 2 or not all(isfinite(v) for v in values) or self.fixed_shape is None:
            msg = "free-location GP needs finite log-location/log-scale and fixed EVT xi"
            raise PosteriorBindingError(msg)
        return FreeLocationGPKernel(values[0], values[1], self.fixed_shape)

    def predictive_moment_exists(self, order: float) -> bool:
        """Classify positive raw predictive moments, not integration precision."""
        if not isfinite(order) or order <= 0 or self.fixed_shape is None:
            msg = "predictive moment order must be positive and finite"
            raise PosteriorBindingError(msg)
        return Fraction(order) * Fraction(self.fixed_shape) < 1


def execute_additional_posterior(
    model: ClassifiedAdditionalPosterior,
    *,
    sampling: ExplicitSamplingControls,
    settings_sha256: str | None = None,
) -> IndependentSamplingResult:
    """Use the explicitly selected supplied-prior Gaussian proposal (gamma=1).

    The actual sampler still evaluates both prior and proposal log densities.
    No optimized proposal, native default, or output-specific precision is implied.
    """
    proposal = ExplicitNormalProposal(
        coordinates=model.coordinates,
        means=model.prior.means,
        covariance=model.prior.covariance,
        source=f"supplied Gaussian prior proposal; gamma=1; {model.prior.source}",
    )
    result = independent_importance_sample(
        proposal=proposal,
        target=model.target(),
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
    if isinstance(model, ClassifiedFreeLocationGPPosterior) and any(
        result.moments.covariance[i][i] == 0 for i in range(2)
    ):
        msg = "free-location GP posterior coordinate variance is unresolved"
        raise PosteriorBindingError(msg)
    particles = result.particles
    for weight, like, prior, prop in zip(
        particles.weights, particles.log_likelihood, particles.log_prior, particles.log_proposal, strict=True
    ):
        # The two independently evaluated Gaussian factors must resolve the
        # nominal prior-as-proposal identity. Reject unresolved covariance
        # cancellation rather than substituting a unit weight ratio.
        if not isfinite(prior) or abs(prior - prop) > 1e-10:
            msg = "supplied prior/proposal log-density identity is numerically unresolved"
            raise PosteriorBindingError(msg)
        if isfinite(like) and weight == 0:
            msg = "a positive posterior weight was lost numerically"
            raise PosteriorBindingError(msg)
    return result
