"""Byte-pinned, explicit annual exposure input; no native flags or inferred years."""

import json
from dataclasses import dataclass, replace
from decimal import Decimal, InvalidOperation
from hashlib import sha256
from re import fullmatch
from typing import Self, cast

from ffa_toolkit import report_schema
from ffa_toolkit.contracts import AnnualObservation, CensorGroup, ExposureKind, ObservationKind, ObservationSeries
from ffa_toolkit.depth_input import (
    DEPTH_FIELDS,
    DepthInput,
    InputConversion,
    convert_input,
    read_depth_input,
    require_positive_depth,
)
from ffa_toolkit.discharge_units import discharge_exponent
from ffa_toolkit.exposure_posterior import EXPOSURE_CLASSIFICATION, ClassifiedLognormalExposure
from ffa_toolkit.legacy.models import CensorGroup as PlotGroup
from ffa_toolkit.legacy.models import ExposureKind as PlotExposureKind
from ffa_toolkit.legacy.models import ExposurePeriod, Observation
from ffa_toolkit.legacy.models import ObservationKind as PlotObservationKind
from ffa_toolkit.likelihood import HistoricalPeriod, exposure_intervals
from ffa_toolkit.report_schema import PlotEligibilityError
from ffa_toolkit.threshold_positions import (
    CensorRankBounds,
    ThresholdPosition,
    ThresholdRiskSet,
    multiple_threshold_positions,
    single_threshold_positions,
    systematic_censor_rank_bounds,
)

EXPOSURE_SOURCE_SCHEMA = "ffa-classified-exposure/1"
EXPOSURE_SETTINGS_SCHEMA = report_schema.EXPOSURE_SETTINGS_SCHEMA
EXPOSURE_SOURCE_FORMAT = "classified_exposure_json"
EXPOSURE_ESTIMATOR = "classified_exposure_lognormal_bayesian"


def _unique_object(pairs: list[tuple[str, object]]) -> dict[str, object]:
    result: dict[str, object] = {}
    for key, value in pairs:
        if key in result:
            msg = f"duplicate exposure source key: {key}"
            raise ValueError(msg)
        result[key] = value
    return result


def _reject_constant(value: str) -> object:
    msg = f"nonstandard exposure source constant: {value}"
    raise ValueError(msg)


def _object(value: object, fields: str, *, optional: str | None = None) -> dict[str, object]:
    if not isinstance(value, dict):
        msg = "classified exposure source requires JSON objects"
        raise TypeError(msg)
    result = cast(dict[str, object], value)
    if set(result) - {optional} != set(fields.split()):
        msg = f"exposure source keys must match exactly: {fields}"
        raise ValueError(msg)
    return result


def _text(value: object) -> str:
    if not isinstance(value, str) or not value.strip() or any(ord(c) < 32 or ord(c) == 127 for c in value):
        msg = "exposure source text must be nonempty and contain no control characters"
        raise ValueError(msg)
    return value


def _items(value: object) -> list[object]:
    if not isinstance(value, list):
        msg = "exposure source memberships and records must be explicit arrays"
        raise TypeError(msg)
    return cast(list[object], value)


def _integer(value: object) -> int:
    if type(value) is not int:
        msg = "exposure years and counts must be integers, not booleans"
        raise ValueError(msg)
    return value


def _year(value: object) -> int:
    year = _integer(value)
    if not 1 <= year <= 9999:
        msg = "exposure year must be in 1..9999"
        raise ValueError(msg)
    return year


def _years(value: object) -> frozenset[int]:
    years = [_year(item) for item in _items(value)]
    if len(set(years)) != len(years):
        msg = "exposure membership contains duplicate years"
        raise ValueError(msg)
    return frozenset(years)


def _span(values: dict[str, object]) -> tuple[int, int, frozenset[int]]:
    start, end = _year(values["start_year"]), _year(values["end_year"])
    if end < start:
        msg = "exposure period endpoints are reversed"
        raise ValueError(msg)
    return start, end, frozenset(range(start, end + 1))


def _decimal(value: object, shift: InputConversion = 0) -> Decimal:
    if (
        not isinstance(value, str)
        or fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", value) is None
    ):
        msg = "discharge values and thresholds must be explicit decimal strings"
        raise ValueError(msg)
    try:
        number = Decimal(value)
        return convert_input(number, shift)
    except (InvalidOperation, OverflowError) as exc:
        msg = "discharge decimal is not representable"
        raise ValueError(msg) from exc


def _optional_decimal(value: object, shift: InputConversion = 0) -> Decimal | None:
    return None if value is None else _decimal(value, shift)


def _binary(value: Decimal | None) -> float | None:
    return None if value is None else float(value)


def _threshold(value: object, shift: InputConversion = 0) -> Decimal:
    threshold = _decimal(value, shift)
    if isinstance(shift, DepthInput):
        require_positive_depth(threshold)
    if threshold <= 0:
        msg = "explicit lognormal thresholds must be positive; zero-threshold laws are not admitted"
        raise ValueError(msg)
    return threshold


@dataclass(frozen=True, slots=True)
class SourceObservation:
    identity: str
    exposure: ExposureKind
    year: int
    kind: ObservationKind
    value: Decimal | None
    lower: Decimal | None = None
    upper: Decimal | None = None
    reason: str | None = None

    def annual(self) -> AnnualObservation:
        return AnnualObservation(
            year=self.year,
            kind=self.kind,
            exposure=self.exposure,
            value=_binary(self.value),
            lower_bound=_binary(self.lower),
            upper_bound=_binary(self.upper),
        )

    def plot_observation(self) -> Observation:
        return Observation(
            year=self.year,
            kind=PlotObservationKind(self.kind.value),
            value=self.value,
            source=self.identity,
            lower=self.lower,
            upper=self.upper,
            reason=self.reason,
        )


@dataclass(frozen=True, slots=True)
class CountedMembership:
    identity: str
    exposure: ExposureKind
    threshold: Decimal
    years: frozenset[int]
    below: int
    above: int

    def __post_init__(self) -> None:
        if min(self.below, self.above) < 0 or self.below + self.above != len(self.years):
            msg = "counted membership must account for every declared year"
            raise ValueError(msg)
        if self.exposure not in (ExposureKind.SYSTEMATIC, ExposureKind.HISTORICAL):
            msg = "counted membership requires explicit systematic or historical classification"
            raise ValueError(msg)


@dataclass(frozen=True, slots=True)
class ExposureSource:
    evidence: ClassifiedLognormalExposure
    term_identities: tuple[str, ...]
    observations: tuple[SourceObservation, ...]
    memberships: tuple[CountedMembership, ...]
    positions: tuple[ThresholdPosition, ...] | None
    declared_year_count: int
    informative_year_count: int
    risk_sets: tuple[ThresholdRiskSet, ...] = ()
    censor_rank_bounds: tuple[CensorRankBounds, ...] = ()
    source_discharge_unit: str | None = None
    depth_input: DepthInput | None = None

    @property
    def unit_metadata(self) -> dict[str, str]:
        if self.depth_input is not None:
            return self.depth_input.metadata()
        return {} if self.source_discharge_unit is None else {"source_discharge_unit": self.source_discharge_unit}

    @property
    def has_historical_positions(self) -> bool:
        """Require measured peaks and an explicitly audited historical threshold declaration."""
        return bool(self.positions and self.memberships) and all(
            group.exposure == ExposureKind.HISTORICAL for group in self.memberships
        )

    def require_family_plot(self) -> None:
        """Both preflight and report replay must see an explicit, admissible source declaration."""
        if not (self.has_historical_positions or self.censor_rank_bounds):
            msg = (
                "Family exposure plots require a matching known-year historical threshold declaration "
                "or systematic censor rank bounds"
            )
            raise PlotEligibilityError(msg)

    def for_additional_plot(self, fixed_location: float | None) -> Self:
        """Apply GP support to the display only, keeping the original bounds and ranks."""
        self.require_family_plot()
        if fixed_location is None:  # Gumbel has no finite lower bound.
            return self
        if any(float(m.threshold) <= fixed_location for m in self.memberships):
            msg = "GP plotting thresholds must lie strictly above the fixed location"
            raise PlotEligibilityError(msg)
        for row in self.observations:
            if row.kind in (ObservationKind.MISSING, ObservationKind.EXCLUDED):
                continue
            if any(q is not None and float(q) <= fixed_location for q in (row.value, row.lower, row.upper)):
                msg = "GP plotted observations and supplied censor bounds must lie strictly above the fixed location"
                raise PlotEligibilityError(msg)
        # Every supplied informative value exceeds m. Moving the common lower
        # display limit from zero to m preserves all endpoint orderings and ties.
        endpoint = Decimal(str(fixed_location))
        return replace(
            self,
            censor_rank_bounds=tuple(
                replace(bound, discharge_lower=endpoint)
                if bound.observation.kind == PlotObservationKind.LEFT_CENSORED
                else bound
                for bound in self.censor_rank_bounds
            ),
        )


def _validate_decimal_bounds(row: SourceObservation) -> None:
    if row.lower is not None and row.upper is not None and row.lower >= row.upper:
        msg = "source censor bounds must be strictly ordered at decimal precision"
        raise ValueError(msg)
    if row.value is not None and (
        (row.lower is not None and row.value < row.lower) or (row.upper is not None and row.value > row.upper)
    ):
        msg = "source retained discharge conflicts with its decimal censor bounds"
        raise ValueError(msg)
    if row.kind == ObservationKind.EXCLUDED and not row.reason:
        msg = "excluded source observations require an explicit reason"
        raise ValueError(msg)


def _annual(value: object, shift: InputConversion = 0) -> SourceObservation:
    v = _object(value, "id year kind value lower upper reason")
    row = SourceObservation(
        identity=_text(v["id"]),
        exposure=ExposureKind.SYSTEMATIC,
        year=_year(v["year"]),
        kind=ObservationKind(_text(v["kind"])),
        value=_optional_decimal(v["value"], shift),
        lower=_optional_decimal(v["lower"], shift),
        upper=_optional_decimal(v["upper"], shift),
        reason=None if v["reason"] is None else _text(v["reason"]),
    )
    if isinstance(shift, DepthInput) and row.kind not in (ObservationKind.MISSING, ObservationKind.EXCLUDED):
        for depth in (row.value, row.lower, row.upper):
            if depth is not None:
                require_positive_depth(depth)
    _validate_decimal_bounds(row)
    return row


def _group(value: object, shift: InputConversion = 0) -> tuple[CensorGroup, CountedMembership]:
    v = _object(value, "id exposure start_year end_year threshold count_at_or_below count_above")
    start, end, years = _span(v)
    membership = CountedMembership(
        _text(v["id"]),
        ExposureKind(_text(v["exposure"])),
        _threshold(v["threshold"], shift),
        years,
        _integer(v["count_at_or_below"]),
        _integer(v["count_above"]),
    )
    return (
        CensorGroup(
            threshold=float(membership.threshold),
            exposure=membership.exposure,
            count_at_or_below=membership.below,
            count_above=membership.above,
            start_year=start,
            end_year=end,
            source_record=membership.identity,
        ),
        membership,
    )


def _known(value: object, threshold: Decimal, shift: InputConversion = 0) -> SourceObservation:
    v = _object(value, "id year value")
    discharge = _decimal(v["value"], shift)
    if discharge <= threshold:
        msg = "known historical discharge must exceed its exact decimal threshold"
        raise ValueError(msg)
    return SourceObservation(
        _text(v["id"]), ExposureKind.HISTORICAL, _year(v["year"]), ObservationKind.EXACT, discharge
    )


def _history(
    value: object, shift: InputConversion = 0
) -> tuple[HistoricalPeriod, CountedMembership, tuple[SourceObservation, ...]]:
    v = _object(
        value,
        "id start_year end_year threshold known_exceedances remaining_years count_at_or_below count_above",
    )
    start, end, years = _span(v)
    threshold = _threshold(v["threshold"], shift)
    known = tuple(_known(item, threshold, shift) for item in _items(v["known_exceedances"]))
    measured = frozenset(row.year for row in known)
    remaining = _years(v["remaining_years"])
    if len(measured) != len(known) or measured & remaining or measured | remaining != years:
        msg = "historical measured and exchangeable memberships must be disjoint and complete"
        raise ValueError(msg)
    membership = CountedMembership(
        _text(v["id"]),
        ExposureKind.HISTORICAL,
        threshold,
        remaining,
        _integer(v["count_at_or_below"]),
        _integer(v["count_above"]),
    )
    peaks: list[tuple[int, float]] = []
    for row in known:
        if row.value is None:
            msg = "known historical peak has no measured discharge"
            raise ValueError(msg)
        peaks.append((row.year, float(row.value)))
    return (
        HistoricalPeriod(
            start_year=start,
            end_year=end,
            threshold=float(threshold),
            known_exceedances=tuple(peaks),
            unmeasured_exceedances=membership.above,
            source_record=membership.identity,
        ),
        membership,
        known,
    )


def _plot_rows(
    observations: tuple[SourceObservation, ...],
    gauged: frozenset[int],
    monitored: frozenset[int],
    kind: ExposureKind,
) -> tuple[Observation, ...]:
    rows: list[Observation] = []
    for row in observations:
        if row.year in gauged:
            valid = row.exposure == ExposureKind.SYSTEMATIC and row.kind == ObservationKind.EXACT
        else:
            valid = (
                row.year in monitored
                and row.exposure == kind
                and row.kind
                in (
                    ObservationKind.EXACT,
                    ObservationKind.LEFT_CENSORED,
                )
            )
        if not valid:
            msg = "single-threshold plotting requires admitted measured or threshold-classified observations"
            raise ValueError(msg)
        rows.append(row.plot_observation())
    return tuple(rows)


def _plot_groups(
    memberships: tuple[CountedMembership, ...],
    monitored: frozenset[int],
    kind: ExposureKind,
    threshold: Decimal,
    count_bounds: bool,
) -> tuple[PlotGroup, ...]:
    groups: list[PlotGroup] = []
    for membership in memberships:
        if (
            membership.exposure != kind
            or membership.threshold != threshold
            or not membership.years <= monitored
            or (membership.above and not count_bounds)
        ):
            msg = "single-threshold plotting requires common-threshold non-exceedance counts and measured exceedances"
            raise ValueError(msg)
        if membership.years:
            groups.append(PlotGroup("monitored", membership.below, membership.above, threshold, membership.years))
    return tuple(groups)


def _multiple_positions(
    declaration: object,
    observations: tuple[SourceObservation, ...],
    memberships: tuple[CountedMembership, ...],
    periods: tuple[HistoricalPeriod, ...],
) -> tuple[tuple[ThresholdPosition, ...], tuple[ThresholdRiskSet, ...]]:
    fields = _object(declaration, "method monitored_period_ids gauged_years")
    count_bounds = fields["method"] == "historical_count_rank_bounds"
    if not count_bounds and fields["method"] != "historical_multiple_thresholds":
        msg = "unknown classified exposure plotting method"
        raise ValueError(msg)
    declared = [_text(item) for item in _items(fields["monitored_period_ids"])]
    if sorted(declared) != sorted(member.identity for member in memberships):
        msg = "plotting must name every monitored period or group exactly once"
        raise ValueError(msg)
    gauged = _years(fields["gauged_years"])
    if gauged != frozenset(row.year for row in observations if row.exposure == ExposureKind.SYSTEMATIC):
        msg = "fully gauged plotting years must match the explicit systematic observations"
        raise ValueError(msg)
    counted = tuple(member for member in memberships if member.above)
    if count_bounds and not counted:
        msg = "multiple-threshold historical count rank bounds require count-only exceedances"
        raise ValueError(msg)
    highest = max((member.threshold for member in memberships), default=None)
    if count_bounds and any(member.threshold != highest for member in counted):
        msg = "multiple-threshold count-only exceedances must belong to surveillance at the highest declared threshold"
        raise ValueError(msg)
    historical_years = {p.source_record: range(p.start_year, p.end_year + 1) for p in periods}
    monitored: dict[int, Decimal] = {}
    for member in memberships:
        if member.exposure != ExposureKind.HISTORICAL:
            msg = "multiple-threshold plotting requires historical surveillance memberships"
            raise ValueError(msg)
        if member.above and not count_bounds:
            msg = "historical surveillance requires a measured, year-labelled value for every exceedance"
            raise ValueError(msg)
        years = historical_years.get(member.identity, member.years)
        monitored.update((year, member.threshold) for year in years)
    return multiple_threshold_positions(
        gauged,
        monitored,
        tuple(row.plot_observation() for row in observations),
        top_band_count=sum(member.above for member in counted),
    )


def _plot_positions(
    value: object,
    observations: tuple[SourceObservation, ...],
    memberships: tuple[CountedMembership, ...],
    shift: InputConversion,
) -> tuple[ThresholdPosition, ...] | None:
    if value is None:
        return None
    count_bounds = (
        isinstance(value, dict) and cast(dict[str, object], value).get("method") == "historical_count_rank_bounds"
    )
    fields = "monitored_kind threshold monitored_years gauged_years"
    v = _object(cast(object, value), fields + " method" if count_bounds else fields)
    kind = ExposureKind(_text(v["monitored_kind"]))
    threshold = _threshold(v["threshold"], shift)
    monitored, gauged = _years(v["monitored_years"]), _years(v["gauged_years"])
    if kind not in (ExposureKind.SYSTEMATIC, ExposureKind.HISTORICAL):
        msg = "single-threshold monitored classification must be systematic or historical"
        raise ValueError(msg)
    measured_period = ExposurePeriod("monitored", PlotExposureKind(kind.value), monitored, threshold)
    gauged_period = ExposurePeriod("gauged", PlotExposureKind.SYSTEMATIC, gauged) if gauged else None
    return single_threshold_positions(
        gauged_period,
        measured_period,
        _plot_rows(observations, gauged, monitored, kind),
        _plot_groups(memberships, monitored, kind, threshold, count_bounds),
        count_bounds=count_bounds,
    )


def _source_declarations(
    raw: bytes, *, allow_depth: bool, discharge_advisory: bool
) -> tuple[dict[str, object], str, str | None, DepthInput | None]:
    raw_source: object = json.loads(
        raw.decode("utf-8"), object_pairs_hook=_unique_object, parse_constant=_reject_constant
    )
    if not isinstance(raw_source, dict):
        msg = "classified exposure source requires a JSON object"
        raise TypeError(msg)
    v = cast(dict[str, object], raw_source)
    depth = read_depth_input(v)
    if depth is not None and (not allow_depth or discharge_advisory):
        msg = "this discharge workflow or advisory cannot be used with depth or elevation inputs"
        raise ValueError(msg)
    fields = "schema_version source source_classification year_definition annual groups historical_periods plotting"
    _object(
        {key: value for key, value in v.items() if key not in DEPTH_FIELDS},
        fields if depth else f"{fields} discharge_unit",
        optional=None if depth else "source_discharge_unit",
    )
    if v["schema_version"] != EXPOSURE_SOURCE_SCHEMA or v["source_classification"] != EXPOSURE_CLASSIFICATION:
        msg = "explicit classified exposure source schema and caller assertion are required"
        raise ValueError(msg)
    unit = "m" if depth else _text(v["discharge_unit"])
    source_unit = _text(v["source_discharge_unit"]) if "source_discharge_unit" in v else None
    return v, unit, source_unit, depth


def parse_exposure_source(
    raw: bytes,
    expected_sha256: str,
    *,
    unbounded_left: bool = False,
    allow_depth: bool = True,
    discharge_advisory: bool = False,
) -> ExposureSource:
    """Validate the actual source bytes, classification, counts and optional plotting admission."""
    digest = sha256(raw).hexdigest()
    if digest != expected_sha256:
        msg = "classified exposure source bytes do not match the declared SHA-256"
        raise ValueError(msg)
    v, unit, source_unit, depth = _source_declarations(
        raw, allow_depth=allow_depth, discharge_advisory=discharge_advisory
    )
    shift = depth if depth is not None else discharge_exponent(source_unit, unit) if source_unit is not None else 0
    annual = tuple(_annual(item, shift) for item in _items(v["annual"]))
    grouped = tuple(_group(item, shift) for item in _items(v["groups"]))
    historical = tuple(_history(item, shift) for item in _items(v["historical_periods"]))
    observations = (*annual, *(row for _, _, known in historical for row in known))
    memberships = (*(membership for _, membership in grouped), *(membership for _, membership, _ in historical))
    identities = (*(row.identity for row in observations), *(membership.identity for membership in memberships))
    if len(set(identities)) != len(identities):
        msg = "all source record identities must be unique, including historical peaks and counted periods"
        raise ValueError(msg)
    evidence = ClassifiedLognormalExposure(
        series=ObservationSeries(
            discharge_unit=unit,
            year_definition=_text(v["year_definition"]),
            annual=tuple(row.annual() for row in annual),
            groups=tuple(group for group, _ in grouped),
        ),
        historical_periods=tuple(period for period, _, _ in historical),
        source=_text(v["source"]),
        source_sha256=digest,
        source_classification=EXPOSURE_CLASSIFICATION,
    )
    intervals = exposure_intervals(evidence.series, evidence.historical_periods)
    declared = sum(end - start + 1 for start, end in intervals)
    omitted = sum(row.kind in (ObservationKind.MISSING, ObservationKind.EXCLUDED) for row in annual)
    plotting = v["plotting"]
    risks: tuple[ThresholdRiskSet, ...] = ()
    censor_bounds: tuple[CensorRankBounds, ...] = ()
    informative_only = plotting == {"method": "systematic_censor_rank_bounds", "rank_population": "informative_years"}
    if informative_only or plotting == {"method": "systematic_censor_rank_bounds"}:
        if memberships:
            msg = "systematic censor rank bounds do not admit grouped or historical exposure"
            raise ValueError(msg)
        censor_bounds = systematic_censor_rank_bounds(
            tuple(row.plot_observation() for row in annual),
            informative_only=informative_only,
            unbounded_left=unbounded_left,
        )
        positions = None
    elif isinstance(plotting, dict) and "method" in plotting:
        declaration = cast(dict[str, object], plotting)
        method = declaration["method"]
        if method == "systematic_censor_rank_bounds":
            msg = "systematic_censor_rank_bounds admits only the optional rank_population set to informative_years"
            raise ValueError(msg)
        if method == "historical_count_rank_bounds" and "monitored_period_ids" not in declaration:
            positions = _plot_positions(declaration, observations, memberships, shift)
        else:
            positions, risks = _multiple_positions(declaration, observations, memberships, evidence.historical_periods)
    else:
        positions = _plot_positions(v["plotting"], observations, memberships, shift)
    return ExposureSource(
        evidence,
        (*(row.identity for row in annual), *(membership.identity for membership in memberships)),
        observations,
        memberships,
        positions,
        declared,
        declared - omitted,
        risks,
        censor_bounds,
        source_unit,
        depth,
    )
