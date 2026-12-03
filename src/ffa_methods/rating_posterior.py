"""Bounded independent lognormal posterior with explicit shared rating epochs.

The systematic source model is admitted once; epoch membership only partitions
its existing rows. No historical, counted, native or zero-mass pairing is inferred.
"""

from dataclasses import dataclass, field, replace
from math import exp, isfinite, log, ulp
from re import fullmatch

from ffa_methods import __version__
from ffa_methods.compatibility import LEGACY_FLIKE_PROFILE
from ffa_methods.contracts import AnnualObservation, DistributionKernel, EvidenceStatus, ObservationKind, RunProvenance
from ffa_methods.importance_sampling import (
    ExplicitNormalProposal,
    ExplicitPosteriorTarget,
    ExplicitSamplingControls,
    IndependentSamplingResult,
    independent_importance_sample,
)
from ffa_methods.lognormal_posterior import ClassifiedLognormalPosterior, PosteriorBindingError
from ffa_methods.rating_errors import (
    JointRatingScenario,
    PreparedSharedRatingLikelihood,
    RatingEpoch,
    prepare_shared_rating_likelihood,
)

MEASUREMENT_LAW = "shared-log-multiplicative-epoch/1"
METHOD_VERSION = "explicit-shared-rating-lognormal-posterior/1"
ESTIMATED_SCALE_METHOD_VERSION = "explicit-shared-rating-lognormal-posterior/2"


@dataclass(frozen=True, slots=True, kw_only=True)
class RatingEpochMembership:
    """Caller-asserted source record identifying the years in exactly one epoch."""

    identifier: str
    source_record: str
    years: tuple[int, ...]

    def __post_init__(self) -> None:
        if (
            not self.identifier.strip()
            or self.identifier != self.identifier.strip()
            or not self.source_record.strip()
            or self.source_record != self.source_record.strip()
            or not self.years
            or any(type(year) is not int or year <= 0 for year in self.years)
            or len(set(self.years)) != len(self.years)
        ):
            msg = "rating epoch requires an identifier, source record and unique positive integer years"
            raise PosteriorBindingError(msg)


@dataclass(frozen=True, slots=True, kw_only=True)
class SharedRatingLognormalPosterior:
    """Fixed or estimated log-SD, supplied Gaussian prior and joint scenario law.

    All rows (including missing/excluded) must be assigned exactly once. Unit,
    year definition, source digest, and observation classification are inherited
    from the already admitted annual model. Scenario provenance is asserted
    by the caller, not verified custody. Offset vectors are dimensionless.
    """

    annual_model: ClassifiedLognormalPosterior
    measurement_law: str
    membership: tuple[RatingEpochMembership, ...]
    scenario_source: str
    scenario_sha256: str
    scenario_ids: tuple[str, ...]
    scenarios: tuple[JointRatingScenario, ...]
    _prepared_likelihood: PreparedSharedRatingLikelihood = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        if self.measurement_law != MEASUREMENT_LAW:
            msg = "unsupported rating measurement law"
            raise PosteriorBindingError(msg)
        if (
            not self.scenario_source.strip()
            or fullmatch(r"[0-9a-f]{64}", self.scenario_sha256) is None
            or len(self.scenario_ids) != len(self.scenarios)
            or any(not label or label != label.strip() for label in self.scenario_ids)
            or len(set(self.scenario_ids)) != len(self.scenario_ids)
        ):
            msg = "joint scenarios require source, SHA-256 and unique explicit scenario identities"
            raise PosteriorBindingError(msg)
        epochs = self._partition()
        prepared = prepare_shared_rating_likelihood(epochs, self.scenarios)
        _validate_transforms(epochs, self.scenarios)
        if self.annual_model.fixed_log_sd is not None:
            _validate_offset_resolution(self.annual_model.fixed_log_sd, self.scenarios)
        object.__setattr__(self, "_prepared_likelihood", prepared)

    def _partition(self) -> tuple[RatingEpoch, ...]:
        series = self.annual_model.series
        if any(type(row.year) is not int for row in series.annual):
            msg = "rating exposure requires integer annual year labels"
            raise PosteriorBindingError(msg)
        labels = tuple(item.source_record for item in self.membership)
        if len(set(labels)) != len(labels):
            msg = "rating membership source records must be unique"
            raise PosteriorBindingError(msg)
        years = tuple(year for item in self.membership for year in item.years)
        if len(set(years)) != len(years) or set(years) != {row.year for row in series.annual}:
            msg = "rating membership must partition every source year exactly once"
            raise PosteriorBindingError(msg)
        rows = {row.year: row for row in series.annual}
        return tuple(
            RatingEpoch(
                identifier=item.identifier,
                series=replace(series, annual=tuple(rows[year] for year in item.years)),
            )
            for item in self.membership
        )

    @property
    def coordinates(self) -> tuple[str, ...]:
        return self.annual_model.coordinates

    @property
    def method_version(self) -> str:
        return ESTIMATED_SCALE_METHOD_VERSION if self.annual_model.fixed_log_sd is None else METHOD_VERSION

    def kernel(self, values: tuple[float, ...]) -> DistributionKernel:
        """Unshifted true-flow kernel for flood-frequency outputs, not measured flow."""
        return self.annual_model.kernel(values)

    def log_likelihood(self, values: tuple[float, ...]) -> float:
        kernel = self.kernel(values)
        if self.annual_model.fixed_log_sd is None:
            _validate_offset_resolution(values[1], self.scenarios)
        return self._prepared_likelihood.log_value(kernel)

    def target(self) -> ExplicitPosteriorTarget:
        return ExplicitPosteriorTarget(
            coordinates=self.coordinates,
            log_likelihood=self.log_likelihood,
            log_prior=self.annual_model.prior.logpdf,
            source=(
                f"{self.method_version}; {self.annual_model.target().source}; "
                f"measurement_law={self.measurement_law}; membership={self.membership}; "
                f"scenario_source={self.scenario_source}; scenario_sha256={self.scenario_sha256}; "
                f"scenario_ids={self.scenario_ids}; joint_scenarios={self.scenarios}; "
                f"prior means={self.annual_model.prior.means}; covariance={self.annual_model.prior.covariance}"
            ),
        )


def _validate_offset_resolution(log_sd: float, scenarios: tuple[JointRatingScenario, ...]) -> None:
    """Refuse microscopic nonzero rating transforms, not small measured flows."""
    # The physical-space transform rounds both exp(-b) and its product with y.
    # Use the existing lognormal central-score resolution criterion (1e-6 SD)
    # as a conservative admission check, not a formal accuracy bound.
    if log_sd < log(2 * ulp(1.0) / 1e-6) and any(
        offset != 0.0 for scenario in scenarios for _, offset in scenario.log_error_by_epoch
    ):
        msg = "rating transformation is unresolved at the conditional log-flow SD and float64 precision"
        raise PosteriorBindingError(msg)


def _validate_transforms(epochs: tuple[RatingEpoch, ...], scenarios: tuple[JointRatingScenario, ...]) -> None:
    """Refuse unrepresentable positive measured-to-true transforms before sampling."""
    for scenario in scenarios:
        offsets = dict(scenario.log_error_by_epoch)
        for epoch in epochs:
            try:
                factor = exp(-offsets[epoch.identifier])
            except OverflowError as exc:
                msg = "rating error transformation exceeds floating point range"
                raise PosteriorBindingError(msg) from exc
            if not isfinite(factor) or factor <= 0:
                msg = "rating error transformation exceeds floating point range"
                raise PosteriorBindingError(msg)
            for row in epoch.series.annual:
                _validate_transformed_row(row, factor)


def _validate_transformed_row(row: AnnualObservation, factor: float) -> None:
    if row.kind in (ObservationKind.MISSING, ObservationKind.EXCLUDED):
        return
    for value in (row.value, row.lower_bound, row.upper_bound):
        if value is not None and (not isfinite(value * factor) or value * factor <= 0):
            msg = "positive measured discharge or bound cannot be represented after rating transformation"
            raise PosteriorBindingError(msg)
    if (
        row.lower_bound is not None
        and row.upper_bound is not None
        and row.lower_bound * factor >= row.upper_bound * factor
    ):
        msg = "rating transformation collapses the positive censor interval"
        raise PosteriorBindingError(msg)


def execute_shared_rating_lognormal_posterior(
    model: SharedRatingLognormalPosterior,
    *,
    proposal: ExplicitNormalProposal,
    sampling: ExplicitSamplingControls,
    settings_sha256: str | None = None,
) -> IndependentSamplingResult:
    """Execute existing sampler; weight gates do not establish output precision."""
    if settings_sha256 is not None and fullmatch(r"[0-9a-f]{64}", settings_sha256) is None:
        msg = "settings SHA-256 must be a lowercase hexadecimal digest"
        raise PosteriorBindingError(msg)
    return independent_importance_sample(
        proposal=proposal,
        target=model.target(),
        controls=sampling,
        provenance=RunProvenance(
            compatibility_profile=LEGACY_FLIKE_PROFILE.identifier,
            method_id="correlated-rating-error",
            method_version=model.method_version,
            package_version=__version__,
            evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
            input_sha256=model.annual_model.source_sha256,
            settings_sha256=settings_sha256,
        ),
    )
