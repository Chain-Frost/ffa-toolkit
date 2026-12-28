"""Bounded independent annual posteriors with explicit shared rating epochs.

The admitted source model is prepared once; epoch membership partitions annual
rows, whole periods and explicitly pooled groups. No native or zero-mass pairing is inferred.
"""

from abc import ABC, abstractmethod
from collections import Counter
from collections.abc import Iterator
from dataclasses import dataclass, field, replace
from math import exp, isfinite, log, ulp
from re import fullmatch
from typing import Generic, TypeVar

from ffa_methods import __version__
from ffa_methods.additional_posterior import ClassifiedAdditionalPosterior
from ffa_methods.compatibility import LEGACY_FLIKE_PROFILE
from ffa_methods.contracts import AnnualObservation, DistributionKernel, EvidenceStatus, ObservationKind, RunProvenance
from ffa_methods.exposure_posterior import (
    ClassifiedExposureFamilyPosterior,
    ClassifiedExposureLognormalPosterior,
    ClassifiedLognormalExposure,
    validate_family_exposure_weights,
)
from ffa_methods.family_posterior import ClassifiedEstimatedScalePosterior, PosteriorFamily
from ffa_methods.importance_sampling import (
    ExplicitNormalProposal,
    ExplicitPosteriorTarget,
    ExplicitSamplingControls,
    IndependentSamplingResult,
    independent_importance_sample,
)
from ffa_methods.likelihood import PreparedPooledCount
from ffa_methods.lognormal_posterior import ClassifiedLognormalPosterior, PosteriorBindingError
from ffa_methods.rating_errors import (
    JointRatingScenario,
    PooledCounts,
    PreparedSharedRatingLikelihood,
    RatingEpoch,
    prepare_shared_rating_likelihood,
)

MEASUREMENT_LAW = "shared-log-multiplicative-epoch/1"
METHOD_VERSION = "explicit-shared-rating-lognormal-posterior/1"
ESTIMATED_SCALE_METHOD_VERSION = "explicit-shared-rating-lognormal-posterior/2"
EXPOSURE_METHOD_VERSION = "explicit-classified-exposure-shared-rating-lognormal-posterior/1"
ESTIMATED_EXPOSURE_METHOD_VERSION = "explicit-classified-exposure-shared-rating-lognormal-posterior/2"
POOLED_EXPOSURE_METHOD_VERSION = "explicit-classified-exposure-shared-rating-lognormal-posterior/3"
ESTIMATED_POOLED_EXPOSURE_METHOD_VERSION = "explicit-classified-exposure-shared-rating-lognormal-posterior/4"
MEASURED_THRESHOLD_FRAME = "measured_discharge"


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


class MeasuredAdditionalSource(ClassifiedAdditionalPosterior):
    """Measured peaks have scenario-dependent GP support in the true-flow frame."""

    __slots__ = ()

    def _validate_gp_observations(self, location: float) -> None:
        # Deferred until every measured row is bound to an epoch below.
        pass

    def log_likelihood(self, values: tuple[float, ...]) -> float:
        del values
        msg = "measured observations require shared rating scenarios"
        raise PosteriorBindingError(msg)


@dataclass(frozen=True, slots=True, kw_only=True)
class MeasuredAdditionalExposureSource(MeasuredAdditionalSource):
    """Bind period identity now, deferring GP support checks to the joint scenarios."""

    evidence: ClassifiedLognormalExposure

    def validate_source(self) -> None:
        object.__setattr__(self, "prepared_likelihood", self.evidence.family_likelihood_for(self))


_Annual = TypeVar("_Annual", ClassifiedLognormalPosterior, ClassifiedEstimatedScalePosterior, MeasuredAdditionalSource)


@dataclass(frozen=True, slots=True, kw_only=True)
class _SharedRatingPosterior(ABC, Generic[_Annual]):
    """Supplied Gaussian prior and joint scenario law.

    All rows (including missing/excluded) must be assigned exactly once. Unit,
    year definition, source digest, and observation classification are inherited
    from the already admitted annual model. Scenario provenance is asserted
    by the caller, not verified custody. Offset vectors are dimensionless.
    """

    annual_model: _Annual
    measurement_law: str
    membership: tuple[RatingEpochMembership, ...]
    scenario_source: str
    scenario_sha256: str
    scenario_ids: tuple[str, ...]
    scenarios: tuple[JointRatingScenario, ...]
    _prepared_likelihood: PreparedSharedRatingLikelihood = field(init=False, repr=False, compare=False)

    def _prepare(self) -> tuple[RatingEpoch, ...]:
        if self.measurement_law != MEASUREMENT_LAW:
            msg = "unsupported rating measurement law"
            raise PosteriorBindingError(msg)
        _validate_scenario_provenance(self.scenario_source, self.scenario_sha256, self.scenario_ids, self.scenarios)
        epochs = self._partition()
        prepared = prepare_shared_rating_likelihood(epochs, self.scenarios)
        _validate_transforms(epochs, self.scenarios)
        object.__setattr__(self, "_prepared_likelihood", prepared)
        return epochs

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
    @abstractmethod
    def method_version(self) -> str: ...

    def kernel(self, values: tuple[float, ...]) -> DistributionKernel:
        """Unshifted true-flow kernel for flood-frequency outputs, not measured flow."""
        return self.annual_model.kernel(values)

    @abstractmethod
    def log_likelihood(self, values: tuple[float, ...]) -> float: ...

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


@dataclass(frozen=True, slots=True, kw_only=True)
class SharedRatingLognormalPosterior(_SharedRatingPosterior[ClassifiedLognormalPosterior]):
    """Lognormal systematic record with fixed or estimated log-SD."""

    def __post_init__(self) -> None:
        self._prepare()
        if self.annual_model.fixed_log_sd is not None:
            _validate_offset_resolution(self.annual_model.fixed_log_sd, self.scenarios)

    @property
    def method_version(self) -> str:
        return ESTIMATED_SCALE_METHOD_VERSION if self.annual_model.fixed_log_sd is None else METHOD_VERSION

    def log_likelihood(self, values: tuple[float, ...]) -> float:
        kernel = self.kernel(values)
        if self.annual_model.fixed_log_sd is None:
            _validate_offset_resolution(values[1], self.scenarios)
        return self._prepared_likelihood.log_value(kernel)


@dataclass(frozen=True, slots=True, kw_only=True)
class SharedRatingFamilyPosterior(_SharedRatingPosterior[ClassifiedEstimatedScalePosterior]):
    """GEV or LP3 with supplied shape and jointly estimated location and log-scale."""

    _minimum_log_scale: float = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        if type(self.annual_model) is not ClassifiedEstimatedScalePosterior:
            msg = "family rating requires free location and log-scale with fixed shape"
            raise PosteriorBindingError(msg)
        epochs = self._prepare()
        minimum = _minimum_rating_log_scale(self.annual_model.family, epochs, self.scenarios)
        object.__setattr__(self, "_minimum_log_scale", minimum)

    @property
    def method_version(self) -> str:
        return f"explicit-shared-rating-{self.annual_model.family.value}-posterior/1"

    def log_likelihood(self, values: tuple[float, ...]) -> float:
        kernel = self.kernel(values)
        if values[1] < self._minimum_log_scale:
            msg = "rating transformation is unresolved at the conditional family scale"
            raise PosteriorBindingError(msg)
        return self._prepared_likelihood.log_value(kernel)


def _gp_constraints(epoch: RatingEpoch) -> Iterator[tuple[float, bool]]:
    """Yield exact peaks and upper bounds requiring positive mass above the GP endpoint."""
    for row in epoch.series.annual:
        if row.kind in (ObservationKind.MISSING, ObservationKind.EXCLUDED):
            continue
        exact = row.kind == ObservationKind.EXACT
        value = row.value if exact else row.upper_bound
        if value is not None:
            yield value, exact
    for group in epoch.series.groups:
        if group.count_at_or_below:
            yield group.threshold, False
    for period in epoch.historical_periods:
        for _, peak in period.known_exceedances:
            yield peak, True
        years = period.end_year - period.start_year + 1
        if len(period.known_exceedances) + period.unmeasured_exceedances < years:
            yield period.threshold, False


def _gp_epoch_supported(epoch: RatingEpoch, offset: float, location: float) -> bool:
    """For a sufficiently broad scale, can this epoch contribute positive mass?"""
    factor = exp(-offset)
    supported = True
    for value, exact in _gp_constraints(epoch):
        q = value * factor
        if (offset and abs(q - location) <= 2 * ulp(q)) or (exact and q == location):
            msg = "GP rating observation is unresolved at the fixed lower endpoint"
            raise PosteriorBindingError(msg)
        supported &= q > location
    return supported


# Measured threshold, required non-exceedances and contributing epoch sizes.
_GpPool = tuple[float, int, tuple[tuple[str, int], ...]]


def _validate_gp_scenarios(
    location: float,
    epochs: tuple[RatingEpoch, ...],
    scenarios: tuple[JointRatingScenario, ...],
    pools: tuple[_GpPool, ...] = (),
) -> None:
    feasible = False
    for scenario in scenarios:
        offsets = dict(scenario.log_error_by_epoch)
        # Check endpoint resolution in every epoch, even for zero-likelihood scenarios.
        supported = [_gp_epoch_supported(e, offsets[e.identifier], location) for e in epochs]
        # Years below a transformed endpoint must be exceedances. Other
        # strata can supply the observed non-exceedances in any allocation.
        for threshold, required, sizes in pools:
            capacity = 0
            for epoch_id, size in sizes:
                offset = offsets[epoch_id]
                q = threshold * exp(-offset)
                if offset and abs(q - location) <= 2 * ulp(q):
                    msg = "GP pooled threshold is unresolved at the fixed lower endpoint"
                    raise PosteriorBindingError(msg)
                if q > location:
                    capacity += size
            supported.append(capacity >= required)
        feasible |= all(supported)
    if not feasible:
        msg = "no joint rating scenario supports all GP observations above the lower endpoint"
        raise PosteriorBindingError(msg)


@dataclass(frozen=True, slots=True, kw_only=True)
class SharedRatingAdditionalPosterior(_SharedRatingPosterior[MeasuredAdditionalSource]):
    """True-flow Gumbel or fixed-location, fixed-shape GP with measured systematic evidence."""

    _minimum_log_scale: float = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        if type(self.annual_model) is not MeasuredAdditionalSource:
            msg = "Gumbel/GP rating requires a measured systematic annual source"
            raise PosteriorBindingError(msg)
        epochs = self._prepare()
        location = self.annual_model.fixed_location
        if location is not None:
            _validate_gp_scenarios(location, epochs, self.scenarios)
        minimum = _minimum_rating_log_scale(self.annual_model.family, epochs, self.scenarios)
        object.__setattr__(self, "_minimum_log_scale", minimum)

    @property
    def method_version(self) -> str:
        return f"explicit-shared-rating-{self.annual_model.family.value}-posterior/1"

    def log_likelihood(self, values: tuple[float, ...]) -> float:
        kernel = self.kernel(values)
        if values[-1] < self._minimum_log_scale:
            msg = "rating transformation is unresolved at the conditional family scale"
            raise PosteriorBindingError(msg)
        return self._prepared_likelihood.log_value(kernel)


def _measured_values(epoch: RatingEpoch) -> Iterator[float]:
    for row in epoch.series.annual:
        if row.kind not in (ObservationKind.MISSING, ObservationKind.EXCLUDED):
            yield from (v for v in (row.value, row.lower_bound, row.upper_bound) if v is not None)
    for group in epoch.series.groups:
        yield group.threshold
    for period in epoch.historical_periods:
        yield period.threshold
        yield from (peak for _, peak in period.known_exceedances)


def _minimum_rating_log_scale(
    family: PosteriorFamily,
    epochs: tuple[RatingEpoch, ...],
    scenarios: tuple[JointRatingScenario, ...],
    pooled_counts: PooledCounts = (),
) -> float:
    # A transformed flow has rounding error from the multiplier and the product.
    # Screen the largest spacing in conditional scale units before using the draw.
    minimum = -float("inf")
    for scenario in scenarios:
        offsets = dict(scenario.log_error_by_epoch)
        for index, epoch in enumerate(epochs):
            offset = offsets[epoch.identifier]
            if not offset:
                continue
            if family == PosteriorFamily.LP3:
                minimum = log(2 * ulp(1.0) / 1e-6)
                continue
            factor = exp(-offset)
            for indices, count in pooled_counts:
                if index in indices:
                    minimum = max(minimum, log(2 * ulp(count.threshold * factor) / 1e-6))
            for flow in _measured_values(epoch):
                minimum = max(minimum, log(2 * ulp(flow * factor) / 1e-6))
    return minimum


def _validate_scenario_provenance(
    source: str, digest: str, identifiers: tuple[str, ...], scenarios: tuple[JointRatingScenario, ...]
) -> None:
    if (
        not source.strip()
        or fullmatch(r"[0-9a-f]{64}", digest) is None
        or len(identifiers) != len(scenarios)
        or any(not label or label != label.strip() for label in identifiers)
        or len(set(identifiers)) != len(identifiers)
    ):
        msg = "joint scenarios require source, SHA-256 and unique explicit scenario identities"
        raise PosteriorBindingError(msg)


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
            for group in epoch.series.groups:
                _validate_positive_transform(group.threshold, factor)
            for period in epoch.historical_periods:
                _validate_positive_transform(period.threshold, factor)
                for _, flow in period.known_exceedances:
                    _validate_positive_transform(flow, factor)
                    if flow * factor <= period.threshold * factor:
                        msg = "rating transformation collapses the known historical exceedance and threshold"
                        raise PosteriorBindingError(msg)


def _validate_positive_transform(value: float, factor: float) -> None:
    if not isfinite(value * factor) or value * factor <= 0:
        msg = "positive measured discharge or bound cannot be represented after rating transformation"
        raise PosteriorBindingError(msg)


def _validate_transformed_row(row: AnnualObservation, factor: float) -> None:
    if row.kind in (ObservationKind.MISSING, ObservationKind.EXCLUDED):
        return
    for value in (row.value, row.lower_bound, row.upper_bound):
        if value is not None:
            _validate_positive_transform(value, factor)
    if (
        row.lower_bound is not None
        and row.upper_bound is not None
        and row.lower_bound * factor >= row.upper_bound * factor
    ):
        msg = "rating transformation collapses the positive censor interval"
        raise PosteriorBindingError(msg)


def execute_shared_rating_posterior(
    model: SharedRatingLognormalPosterior | SharedRatingFamilyPosterior | SharedRatingAdditionalPosterior,
    *,
    proposal: ExplicitNormalProposal,
    sampling: ExplicitSamplingControls,
    settings_sha256: str | None = None,
) -> IndependentSamplingResult:
    """Execute existing sampler; weight gates do not establish output precision."""
    if settings_sha256 is not None and fullmatch(r"[0-9a-f]{64}", settings_sha256) is None:
        msg = "settings SHA-256 must be a lowercase hexadecimal digest"
        raise PosteriorBindingError(msg)
    run = independent_importance_sample(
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
    if isinstance(model, SharedRatingAdditionalPosterior):
        validate_family_exposure_weights(run)
    return run


execute_shared_rating_lognormal_posterior = execute_shared_rating_posterior


@dataclass(frozen=True, slots=True, kw_only=True)
class ExposureRatingEpochMembership:
    """Assign annual rows, whole periods and years belonging to pooled counts."""

    identifier: str
    source_record: str
    annual_years: tuple[int, ...]
    period_source_records: tuple[str, ...]
    pooled_group_years: tuple[int, ...] = field(default=(), repr=False)

    def __post_init__(self) -> None:
        if (
            not self.identifier.strip()
            or self.identifier != self.identifier.strip()
            or not self.source_record.strip()
            or self.source_record != self.source_record.strip()
            or not (self.annual_years or self.period_source_records or self.pooled_group_years)
            or any(type(year) is not int or year <= 0 for year in self.pooled_group_years)
            or any(type(year) is not int or year <= 0 for year in self.annual_years)
            or len(set(self.annual_years)) != len(self.annual_years)
            or any(not label or label != label.strip() for label in self.period_source_records)
            or len(set(self.period_source_records)) != len(self.period_source_records)
        ):
            msg = "rating exposure epoch requires unique, explicit annual, whole-period or pooled membership"
            raise PosteriorBindingError(msg)


_FamilyExposure = ClassifiedExposureFamilyPosterior | MeasuredAdditionalExposureSource
_Exposure = TypeVar("_Exposure", ClassifiedExposureLognormalPosterior, _FamilyExposure)


@dataclass(frozen=True, slots=True, kw_only=True)
class _SharedRatingExposurePosterior(ABC, Generic[_Exposure]):
    """Measured thresholds and explicitly partitioned periods.

    All known magnitudes and detection thresholds are expressed in the measured
    discharge frame. Unallocated grouped counts may span multiple explicit epochs
    for lognormal and fixed-shape GEV and LP3 fits. No true-frame threshold or
    count split is inferred.
    """

    exposure_model: _Exposure
    measurement_law: str
    threshold_frame: str
    membership: tuple[ExposureRatingEpochMembership, ...]
    scenario_source: str
    scenario_sha256: str
    scenario_ids: tuple[str, ...]
    scenarios: tuple[JointRatingScenario, ...]
    _prepared_likelihood: PreparedSharedRatingLikelihood = field(init=False, repr=False, compare=False)

    def _prepare(self) -> tuple[RatingEpoch, ...]:
        if self.measurement_law != MEASUREMENT_LAW or self.threshold_frame != MEASURED_THRESHOLD_FRAME:
            msg = "combined exposure requires the explicit epoch law and measured-discharge threshold frame"
            raise PosteriorBindingError(msg)
        _validate_scenario_provenance(self.scenario_source, self.scenario_sha256, self.scenario_ids, self.scenarios)
        epochs, pooled = self._partition()
        prepared = prepare_shared_rating_likelihood(epochs, self.scenarios)
        _validate_transforms(epochs, self.scenarios)
        if pooled:
            for scenario in self.scenarios:
                offsets = dict(scenario.log_error_by_epoch)
                for indices, count in pooled:
                    for index in indices:
                        _validate_positive_transform(count.threshold, exp(-offsets[epochs[index].identifier]))
            prepared = replace(prepared, pooled_counts=pooled)
        object.__setattr__(self, "_prepared_likelihood", prepared)
        return epochs

    @property
    def multi_epoch_pool(self) -> bool:
        return any(len(indices) > 2 for indices, _ in self._prepared_likelihood.pooled_counts)

    def _pooled_counts(self, whole: set[str]) -> PooledCounts:
        """Check every year once before reducing membership to stratum sizes."""
        group_years = [(year, i) for i, epoch in enumerate(self.membership) for year in epoch.pooled_group_years]
        if not group_years:
            return ()
        owners = dict(group_years)
        if len(owners) != len(group_years):
            msg = "pooled group years must be assigned exactly once"
            raise PosteriorBindingError(msg)
        result: list[tuple[tuple[int, ...], PreparedPooledCount]] = []
        for group in self.exposure_model.evidence.series.groups:
            if group.source_record in whole:
                continue
            if (
                group.start_year is None
                or group.end_year is None
                or group.end_year - group.start_year + 1 > len(owners)
            ):
                msg = "incomplete pooled group years"
                raise PosteriorBindingError(msg)
            try:
                sizes = Counter(owners.pop(y) for y in range(group.start_year, group.end_year + 1))
            except KeyError as exc:
                msg = "incomplete pooled group years"
                raise PosteriorBindingError(msg) from exc
            if len(sizes) < 2:
                msg = "each pooled group must span at least two rating epochs"
                raise PosteriorBindingError(msg)
            first, second, *rest = sizes.values()
            result.append((tuple(sizes), PreparedPooledCount.prepare(group, first, second, *rest)))
        if owners:
            msg = "pooled group years cannot overlap whole periods or include other years"
            raise PosteriorBindingError(msg)
        return tuple(result)

    def _partition(self) -> tuple[tuple[RatingEpoch, ...], PooledCounts]:
        evidence = self.exposure_model.evidence
        if evidence.marked_periods:
            msg = "shared rating does not admit undated historical peaks"
            raise PosteriorBindingError(msg)
        series = evidence.series
        labels = tuple(item.source_record for item in self.membership)
        years = tuple(year for item in self.membership for year in item.annual_years)
        periods = tuple(label for item in self.membership for label in item.period_source_records)
        rows = {row.year: row for row in series.annual}
        groups = {group.source_record: group for group in series.groups}
        history = {period.source_record: period for period in evidence.historical_periods}
        if len(set(labels)) != len(labels):
            msg = "rating membership source records must be unique"
            raise PosteriorBindingError(msg)
        if len(set(years)) != len(years) or set(years) != set(rows):
            msg = "rating membership must partition every source year exactly once"
            raise PosteriorBindingError(msg)
        whole = set(periods)
        pooled = self._pooled_counts(whole)
        if (
            len(whole) != len(periods)
            or not set(history) <= whole <= set(groups) | set(history)
            or len(whole) + len(pooled) != len(groups) + len(history)
        ):
            msg = "rating membership must partition every complete period source identity exactly once"
            raise PosteriorBindingError(msg)
        epochs = tuple(
            RatingEpoch(
                identifier=item.identifier,
                series=replace(
                    series,
                    annual=tuple(rows[year] for year in item.annual_years),
                    groups=tuple(groups[label] for label in item.period_source_records if label in groups),
                ),
                historical_periods=tuple(history[label] for label in item.period_source_records if label in history),
            )
            for item in self.membership
        )
        return epochs, pooled

    @property
    def coordinates(self) -> tuple[str, ...]:
        return self.exposure_model.coordinates

    @property
    @abstractmethod
    def method_version(self) -> str: ...

    def kernel(self, values: tuple[float, ...]) -> DistributionKernel:
        """Return the unshifted true-flow distribution, not a measured-flow prediction."""
        return self.exposure_model.kernel(values)

    @abstractmethod
    def log_likelihood(self, values: tuple[float, ...]) -> float: ...

    def target(self) -> ExplicitPosteriorTarget:
        pooled = tuple(
            (item.identifier, item.pooled_group_years) for item in self.membership if item.pooled_group_years
        )
        partition = f"; pooled_group_years={pooled}" if pooled else ""
        return ExplicitPosteriorTarget(
            coordinates=self.coordinates,
            log_likelihood=self.log_likelihood,
            log_prior=self.exposure_model.prior.logpdf,
            source=(
                f"{self.method_version}; {self.exposure_model.target().source}; "
                f"measurement_law={self.measurement_law}; threshold_frame={self.threshold_frame}; "
                f"membership={self.membership}{partition}; scenario_source={self.scenario_source}; "
                f"scenario_sha256={self.scenario_sha256}; scenario_ids={self.scenario_ids}; "
                f"joint_scenarios={self.scenarios}"
            ),
        )


@dataclass(frozen=True, slots=True, kw_only=True)
class SharedRatingExposureLognormalPosterior(_SharedRatingExposurePosterior[ClassifiedExposureLognormalPosterior]):
    """Complete classified exposure with fixed or estimated log-SD."""

    independent_regional_training: bool = False

    def __post_init__(self) -> None:
        if self.independent_regional_training is not (self.exposure_model.regional_evidence is not None):
            msg = "regional exposure priors require explicit independence from local rating calibration"
            raise PosteriorBindingError(msg)
        self._prepare()
        if self.exposure_model.fixed_log_sd is not None:
            _validate_offset_resolution(self.exposure_model.fixed_log_sd, self.scenarios)

    @property
    def method_version(self) -> str:
        if self.independent_regional_training or self.multi_epoch_pool:
            scale = "estimated" if self.exposure_model.fixed_log_sd is None else "fixed"
            prior = "regional" if self.independent_regional_training else "supplied"
            grouping = "pooled" if self._prepared_likelihood.pooled_counts else "whole"
            return f"explicit-{prior}-{grouping}-shared-rating-{scale}-lognormal-posterior/1"
        if self._prepared_likelihood.pooled_counts:
            if self.exposure_model.fixed_log_sd is None:
                return ESTIMATED_POOLED_EXPOSURE_METHOD_VERSION
            return POOLED_EXPOSURE_METHOD_VERSION
        if self.exposure_model.fixed_log_sd is None:
            return ESTIMATED_EXPOSURE_METHOD_VERSION
        return EXPOSURE_METHOD_VERSION

    def log_likelihood(self, values: tuple[float, ...]) -> float:
        kernel = self.kernel(values)
        if self.exposure_model.fixed_log_sd is None:
            _validate_offset_resolution(values[1], self.scenarios)
        return self._prepared_likelihood.log_value(kernel)


@dataclass(frozen=True, slots=True, kw_only=True)
class SharedRatingExposureFamilyPosterior(_SharedRatingExposurePosterior[_FamilyExposure]):
    """Estimated-scale measured exposure with whole periods or pooled counts."""

    _minimum_log_scale: float = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        epochs = self._prepare()
        model = self.exposure_model
        if isinstance(model, MeasuredAdditionalExposureSource) and model.fixed_location is not None:
            owners = {year: epoch.identifier for epoch in self.membership for year in epoch.pooled_group_years}
            pools: list[_GpPool] = []
            for group in model.evidence.series.groups:
                if group.start_year in owners and group.end_year is not None:
                    if group.count_at_or_below is None:
                        msg = "GP pooled support requires complete non-exceedance counts"
                        raise PosteriorBindingError(msg)
                    sizes = Counter(owners[y] for y in range(group.start_year, group.end_year + 1))
                    pools.append((group.threshold, group.count_at_or_below, tuple(sizes.items())))
            _validate_gp_scenarios(model.fixed_location, epochs, self.scenarios, tuple(pools))
        minimum = _minimum_rating_log_scale(
            model.family, epochs, self.scenarios, self._prepared_likelihood.pooled_counts
        )
        object.__setattr__(self, "_minimum_log_scale", minimum)

    @property
    def method_version(self) -> str:
        group = "pooled-group" if self._prepared_likelihood.pooled_counts else "classified-exposure"
        return f"explicit-{group}-shared-rating-{self.exposure_model.family.value}-posterior/1"

    def log_likelihood(self, values: tuple[float, ...]) -> float:
        kernel = self.kernel(values)
        if values[-1] < self._minimum_log_scale:
            msg = "rating transformation is unresolved at the conditional family scale"
            raise PosteriorBindingError(msg)
        return self._prepared_likelihood.log_value(kernel)


def execute_shared_rating_exposure_posterior(
    model: SharedRatingExposureLognormalPosterior | SharedRatingExposureFamilyPosterior,
    *,
    proposal: ExplicitNormalProposal,
    sampling: ExplicitSamplingControls,
    settings_sha256: str | None = None,
) -> IndependentSamplingResult:
    """Execute the actual sampler for explicitly measured-frame disjoint exposure."""
    if settings_sha256 is not None and fullmatch(r"[0-9a-f]{64}", settings_sha256) is None:
        msg = "settings SHA-256 must be a lowercase hexadecimal digest"
        raise PosteriorBindingError(msg)
    result = independent_importance_sample(
        proposal=proposal,
        target=model.target(),
        controls=sampling,
        provenance=RunProvenance(
            compatibility_profile=LEGACY_FLIKE_PROFILE.identifier,
            method_id="correlated-rating-error",
            method_version=model.method_version,
            package_version=__version__,
            evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
            input_sha256=model.exposure_model.evidence.source_sha256,
            settings_sha256=settings_sha256,
        ),
    )
    if isinstance(model, SharedRatingExposureFamilyPosterior):
        validate_family_exposure_weights(result)
    return result


execute_shared_rating_exposure_lognormal_posterior = execute_shared_rating_exposure_posterior
