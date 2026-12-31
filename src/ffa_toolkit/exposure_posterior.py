"""Explicit posterior bindings for disjoint classified annual-maximum exposure.

This is an internal binding, not a native project reader or an installed schema.
All exposure and source classifications are supplied by the caller.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from math import isfinite
from re import fullmatch
from typing import ClassVar

from ffa_toolkit import __version__
from ffa_toolkit.additional_posterior import ClassifiedAdditionalPosterior
from ffa_toolkit.compatibility import LEGACY_FLIKE_PROFILE
from ffa_toolkit.contracts import (
    CensorGroup,
    DistributionKernel,
    EvidenceStatus,
    ExposureKind,
    ObservationKind,
    ObservationSeries,
    RunProvenance,
)
from ffa_toolkit.distributions import LogCoordinates, Lognormal
from ffa_toolkit.family_posterior import ClassifiedEstimatedScalePosterior, ClassifiedFamilySource, PosteriorFamily
from ffa_toolkit.importance_sampling import (
    ExplicitNormalProposal,
    ExplicitPosteriorTarget,
    ExplicitSamplingControls,
    IndependentSamplingResult,
    independent_importance_sample,
)
from ffa_toolkit.likelihood import (
    HistoricalPeriod,
    LikelihoodResult,
    MarkedHistoricalPeriod,
    PreparedLikelihood,
    prepare_likelihood,
)
from ffa_toolkit.likelihood_integration import (
    _as_shared_kernel,  # pyright: ignore[reportPrivateUsage]  # existing internal bridge
)
from ffa_toolkit.lognormal_posterior import (
    LOG_SD_COORDINATE,
    MEAN_COORDINATE,
    PosteriorBindingError,
    validate_lognormal_prior,
)
from ffa_toolkit.priors import JointGaussianPrior
from ffa_toolkit.regional_prior import RegionalPriorEvidence
from ffa_toolkit.systematic_input import validate_discharge_unit, validate_systematic_row

EXPOSURE_CLASSIFICATION = "caller_asserted_disjoint_classified_annual_maximum_exposure"
METHOD_VERSION = "explicit-classified-exposure-lognormal-posterior/1"
REGIONAL_ESTIMATED_VERSION = "explicit-classified-exposure-regional-estimated-scale-lognormal-posterior/1"
REGIONAL_FIXED_VERSION = "explicit-classified-exposure-regional-lognormal-posterior/1"
ESTIMATED_METHOD_VERSION = "explicit-classified-exposure-estimated-scale-lognormal-posterior/1"


def _validate_group(group: CensorGroup) -> None:
    if group.exposure not in (ExposureKind.SYSTEMATIC, ExposureKind.HISTORICAL):
        msg = "counted exposure must be explicitly classified"
        raise PosteriorBindingError(msg)
    if group.threshold <= 0 or not isfinite(group.threshold):
        msg = "grouped threshold must be strictly positive and finite"
        raise PosteriorBindingError(msg)
    if any(
        type(value) is not int
        for value in (group.start_year, group.end_year, group.count_at_or_below, group.count_above)
    ):
        msg = "grouped exposure requires integer endpoints and both integer counts"
        raise PosteriorBindingError(msg)


def _validate_period(period: HistoricalPeriod) -> None:
    if period.threshold <= 0 or not isfinite(period.threshold):
        msg = "historical perception threshold must be strictly positive and finite"
        raise PosteriorBindingError(msg)
    if any(type(value) is not int for value in (period.start_year, period.end_year, period.unmeasured_exceedances)):
        msg = "historical exposure requires integer endpoints and unmeasured count"
        raise PosteriorBindingError(msg)
    if any(type(year) is not int for year, _ in period.known_exceedances):
        msg = "historical measured exceedances require exact integer year labels"
        raise PosteriorBindingError(msg)


@dataclass(frozen=True, slots=True, kw_only=True)
class ClassifiedLognormalExposure:
    """Typed positive-flow evidence shared by the continuous exposure bindings.

    Retain the historical class name for existing lognormal callers. No guessed
    exposure or native flags are admitted. Each group has a complete count-only period. Each HistoricalPeriod declares
    a complete monitored span, known year-labelled peaks and unmeasured counts.
    Unlisted years outside declared spans supply no inferred exposure. A source
    digest identifies caller-supplied evidence, not independently parsed bytes.
    """

    series: ObservationSeries
    historical_periods: tuple[HistoricalPeriod, ...]
    source: str
    source_sha256: str
    source_classification: str
    marked_periods: tuple[MarkedHistoricalPeriod, ...] = ()
    prepared_likelihood: PreparedLikelihood = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        if (
            self.source_classification != EXPOSURE_CLASSIFICATION
            or not self.source.strip()
            or fullmatch(r"[0-9a-f]{64}", self.source_sha256) is None
            or not self.series.year_definition
            or not self.series.year_definition.strip()
        ):
            msg = "explicit exposure source, SHA-256, classification and year definition are required"
            raise PosteriorBindingError(msg)
        if self.series.source_file_version is not None or self.series.zero_threshold is not None:
            msg = "native source formats and unidentified zero-threshold laws are not admitted"
            raise PosteriorBindingError(msg)
        validate_discharge_unit(self.series.discharge_unit)
        self._validate_records()

    def _validate_records(self) -> None:
        for row in self.series.annual:
            if type(row.year) is not int:
                msg = "annual observations require integer year labels"
                raise PosteriorBindingError(msg)
            validate_systematic_row(row, lognormal=True)
        for group in self.series.groups:
            _validate_group(group)
        for period in self.historical_periods:
            _validate_period(period)
        labels = (
            *(group.source_record for group in self.series.groups),
            *(period.source_record for period in self.historical_periods),
            *(period.source_record for period in self.marked_periods),
        )
        if any(label is None or not label.strip() for label in labels) or len(set(labels)) != len(labels):
            msg = "grouped and historical periods require unique nonempty source-record identities"
            raise PosteriorBindingError(msg)
        if not (
            self.series.groups
            or self.marked_periods
            or self.historical_periods
            or any(row.kind not in (ObservationKind.MISSING, ObservationKind.EXCLUDED) for row in self.series.annual)
        ):
            msg = "posterior binding requires informative classified exposure"
            raise PosteriorBindingError(msg)
        object.__setattr__(
            self,
            "prepared_likelihood",
            prepare_likelihood(
                self.series, historical_periods=self.historical_periods, marked_periods=self.marked_periods
            ),
        )

    def family_likelihood_for(self, model: ClassifiedFamilySource, *, allow_marked: bool = False) -> PreparedLikelihood:
        """Match the complete prepared evidence to the binding before family-specific validation."""
        if self.marked_periods and not allow_marked:
            msg = "marked historical evidence is not admitted for this family binding"
            raise PosteriorBindingError(msg)
        if (
            model.series != self.series
            or model.source != self.source
            or model.source_sha256 != self.source_sha256
            or model.source_classification != self.source_classification
        ):
            msg = "family exposure source identity must match the prepared evidence"
            raise PosteriorBindingError(msg)
        return self.prepared_likelihood

    def evaluate(self, kernel: DistributionKernel) -> LikelihoodResult:
        """Retain the independent likelihood's annual, group and historical terms."""
        return self.prepared_likelihood.evaluate(kernel)


@dataclass(frozen=True, slots=True, kw_only=True)
class ClassifiedExposureLognormalPosterior:
    """Fixed or estimated log-flow SD and an explicit joint Gaussian prior.

    This distinct binding must not be passed to exact/systematic-only precision
    admission. It reuses the existing continuous likelihood and sampler.
    """

    evidence: ClassifiedLognormalExposure
    reference_discharge: float
    fixed_log_sd: float | None
    prior: JointGaussianPrior
    regional_evidence: RegionalPriorEvidence | None = None
    independent_marked_training: bool = False

    def __post_init__(self) -> None:
        LogCoordinates(
            0.0, 0.0 if self.fixed_log_sd is None else self.fixed_log_sd, reference_discharge=self.reference_discharge
        )
        marked_regional = bool(self.evidence.marked_periods) and self.regional_evidence is not None
        if self.independent_marked_training is not marked_regional:
            msg = "regional training for undated historical peaks requires explicit independence"
            raise PosteriorBindingError(msg)
        validate_lognormal_prior(
            self.prior,
            self.regional_evidence,
            reference_discharge=self.reference_discharge,
            discharge_unit=self.evidence.series.discharge_unit,
            coordinates=self.coordinates,
        )

    @property
    def coordinates(self) -> tuple[str, ...]:
        if self.fixed_log_sd is None:
            return (MEAN_COORDINATE, LOG_SD_COORDINATE)
        return (MEAN_COORDINATE,)

    @property
    def method_version(self) -> str:
        if self.independent_marked_training:
            if self.fixed_log_sd is None:
                return "explicit-marked-history-regional-estimated-scale-lognormal-posterior/1"
            return "explicit-marked-history-regional-lognormal-posterior/1"
        if self.regional_evidence is not None:
            if self.fixed_log_sd is None:
                return REGIONAL_ESTIMATED_VERSION
            return REGIONAL_FIXED_VERSION
        if self.evidence.marked_periods:
            if self.fixed_log_sd is None:
                return "explicit-marked-history-estimated-scale-lognormal-posterior/1"
            return "explicit-marked-history-lognormal-posterior/1"
        return METHOD_VERSION if self.fixed_log_sd is not None else ESTIMATED_METHOD_VERSION

    def kernel(self, values: tuple[float, ...]) -> DistributionKernel:
        if len(values) != len(self.coordinates) or any(not isfinite(value) for value in values):
            msg = "classified exposure parameter vector must be finite and match the free coordinates"
            raise PosteriorBindingError(msg)
        log_sd = values[1] if self.fixed_log_sd is None else self.fixed_log_sd
        return _as_shared_kernel(
            Lognormal(LogCoordinates(values[0], log_sd, reference_discharge=self.reference_discharge))
        )

    def evaluate(self, values: tuple[float, ...]) -> LikelihoodResult:
        return self.evidence.evaluate(self.kernel(values))

    def log_likelihood(self, values: tuple[float, ...]) -> float:
        return self.evidence.prepared_likelihood.log_value(self.kernel(values))

    def target(self) -> ExplicitPosteriorTarget:
        return ExplicitPosteriorTarget(
            coordinates=self.coordinates,
            log_likelihood=self.log_likelihood,
            log_prior=self.prior.logpdf,
            source=(
                f"{self.method_version}; {self.evidence.source}; sha256={self.evidence.source_sha256}; "
                f"{self.evidence.source_classification}; unit={self.evidence.series.discharge_unit}; "
                f"year_definition={self.evidence.series.year_definition}; reference={self.reference_discharge}; "
                f"fixed_log_sd={self.fixed_log_sd}; {self.prior.mode.value} prior={self.prior.source}; "
                f"prior means={self.prior.means}; covariance={self.prior.covariance}"
            ),
        )


def execute_exposure_lognormal_posterior(
    model: ClassifiedExposureLognormalPosterior,
    *,
    proposal: ExplicitNormalProposal,
    sampling: ExplicitSamplingControls,
    settings_sha256: str | None = None,
) -> IndependentSamplingResult:
    """Run actual importance sampling using the explicitly supplied proposal."""
    return _execute_exposure_posterior(model, proposal=proposal, sampling=sampling, settings_sha256=settings_sha256)


def _execute_exposure_posterior(
    model: ClassifiedExposureLognormalPosterior | ClassifiedExposureFamilyPosterior,
    *,
    proposal: ExplicitNormalProposal,
    sampling: ExplicitSamplingControls,
    settings_sha256: str | None,
) -> IndependentSamplingResult:
    if settings_sha256 is not None and fullmatch(r"[0-9a-f]{64}", settings_sha256) is None:
        msg = "settings SHA-256 must be a lowercase hexadecimal digest"
        raise PosteriorBindingError(msg)
    return independent_importance_sample(
        proposal=proposal,
        target=model.target(),
        controls=sampling,
        provenance=RunProvenance(
            compatibility_profile=LEGACY_FLIKE_PROFILE.identifier,
            method_id="importance-sampling-reference",
            method_version=model.method_version,
            package_version=__version__,
            evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
            input_sha256=model.evidence.source_sha256,
            settings_sha256=settings_sha256,
        ),
    )


@dataclass(frozen=True, slots=True, kw_only=True)
class ClassifiedExposureFamilyPosterior(ClassifiedEstimatedScalePosterior):
    """Fixed-shape GEV/LP3 using the already validated, prepared exposure evidence.

    Inherit family coordinate, shape/support, prior and quantile-moment admission.
    Keep the exposure identity consistent with the inherited source contract.
    """

    evidence: ClassifiedLognormalExposure
    version: ClassVar[str] = "explicit-classified-exposure-estimated-scale-family-posterior/1"

    @classmethod
    def from_evidence(
        cls,
        evidence: ClassifiedLognormalExposure,
        *,
        family: PosteriorFamily,
        fixed_shape: float,
        reference_discharge: float | None,
        prior: JointGaussianPrior,
    ) -> ClassifiedExposureFamilyPosterior:
        return cls(
            evidence=evidence,
            family=family,
            series=evidence.series,
            source=evidence.source,
            source_sha256=evidence.source_sha256,
            source_classification=evidence.source_classification,
            reference_discharge=reference_discharge,
            fixed_shape=fixed_shape,
            prior=prior,
        )

    def validate_source(self) -> None:
        object.__setattr__(self, "prepared_likelihood", self.evidence.family_likelihood_for(self, allow_marked=True))

    @property
    def method_version(self) -> str:
        if self.evidence.marked_periods:
            return "explicit-marked-history-estimated-scale-family-posterior/1"
        return self.version

    def evaluate(self, values: tuple[float, ...]) -> LikelihoodResult:
        return self.evidence.evaluate(self.kernel(values))


def execute_exposure_family_posterior(
    model: ClassifiedExposureFamilyPosterior,
    *,
    proposal: ExplicitNormalProposal,
    sampling: ExplicitSamplingControls,
    settings_sha256: str | None = None,
) -> IndependentSamplingResult:
    """Use the existing exposure sampler and retain family weight admission."""
    result = _execute_exposure_posterior(model, proposal=proposal, sampling=sampling, settings_sha256=settings_sha256)
    validate_family_exposure_weights(result)
    return result


def validate_family_exposure_weights(result: IndependentSamplingResult) -> None:
    """Apply the same positive-weight admission to rated and unrated family fits."""
    particles = result.particles
    for weight, likelihood, prior in zip(particles.weights, particles.log_likelihood, particles.log_prior, strict=True):
        if not isfinite(prior) or (isfinite(likelihood) and weight == 0.0):
            msg = "a positive Gaussian prior or posterior weight was lost numerically"
            raise PosteriorBindingError(msg)


@dataclass(frozen=True, slots=True, kw_only=True)
class ClassifiedAdditionalExposurePosterior(ClassifiedAdditionalPosterior):
    """Gumbel or fixed-location, fixed-shape GP with counted and dated exposure."""

    evidence: ClassifiedLognormalExposure
    method_version: ClassVar[str] = "explicit-classified-exposure-gumbel-fixed-location-gp-posterior/1"

    def validate_source(self) -> None:
        object.__setattr__(self, "prepared_likelihood", self.evidence.family_likelihood_for(self))
        # The inherited binding checks systematic observations. A zero count
        # below a threshold at or below the GP location is admissible.
        if self.family == PosteriorFamily.GP and self.fixed_location is not None:
            self._check_gp_periods(self.fixed_location)

    def _check_gp_periods(self, location: float) -> None:
        for group in self.series.groups:
            if group.threshold <= location and group.count_at_or_below:
                msg = "GP grouped non-exceedances require a threshold above the fixed location"
                raise PosteriorBindingError(msg)
        for period in self.evidence.historical_periods:
            if any(q <= location for _, q in period.known_exceedances):
                msg = "known GP historical peaks must lie strictly above the fixed location"
                raise PosteriorBindingError(msg)
            years = period.end_year - period.start_year + 1
            if period.threshold <= location and len(period.known_exceedances) + period.unmeasured_exceedances < years:
                msg = "GP historical non-exceedances require a threshold above the fixed location"
                raise PosteriorBindingError(msg)


class ClassifiedMarkedGumbelPosterior(ClassifiedAdditionalExposurePosterior):
    """Gumbel continuous annual maxima with complete detection and independent marks."""

    __slots__ = ()
    method_version = "explicit-marked-history-gumbel-posterior/1"

    def validate_source(self) -> None:
        if self.family != PosteriorFamily.GUMBEL or not self.evidence.marked_periods:
            msg = "marked Gumbel requires a Gumbel model with marked historical evidence"
            raise PosteriorBindingError(msg)
        object.__setattr__(self, "prepared_likelihood", self.evidence.family_likelihood_for(self, allow_marked=True))
