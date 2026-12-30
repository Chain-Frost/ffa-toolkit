"""Threshold plotting positions for explicitly accounted historical and gauged years."""

from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from decimal import Decimal
from fractions import Fraction

from ffa_methods.legacy.models import (
    CensorGroup,
    ExposureKind,
    ExposurePeriod,
    Observation,
    ObservationKind,
    audit_exposure,
)


@dataclass(frozen=True, slots=True)
class ThresholdPosition:
    observation: Observation
    above_threshold: bool
    stratum_rank: int
    aep: Fraction
    band: str | None = None
    rank_max: int | None = None
    aep_max: Fraction | None = None

    @property
    def stratum(self) -> str:
        return self.band or ("above" if self.above_threshold else "below")


@dataclass(frozen=True, slots=True)
class ThresholdRiskSet:
    threshold: Decimal
    eligible: frozenset[int]
    higher: frozenset[int]
    exceedances: frozenset[int]
    cumulative_aep: Fraction
    count_only_exceedances: int = 0


def multiple_threshold_positions(
    gauged: frozenset[int],
    monitored: dict[int, Decimal],
    observations: tuple[Observation, ...],
    *,
    top_band_count: int = 0,
) -> tuple[tuple[ThresholdPosition, ...], tuple[ThresholdRiskSet, ...]]:
    """Bulletin 17C App. 5 for complete historical surveillance and fully gauged years.

    The source adapter accounts for every non-event and checks each measured historical
    exceedance against its own threshold. Top-band counts must be known only from
    exposure at the highest threshold, leaving every lower risk set unaffected.
    Equality at any boundary is unadmitted.
    """
    thresholds = sorted(set(monitored.values()), reverse=True)
    if len(thresholds) < 2 or not gauged or gauged.intersection(monitored):
        msg = "multiple-threshold positions require distinct historical thresholds and disjoint fully gauged years"
        raise ValueError(msg)
    peaks: list[tuple[Decimal, Observation]] = []
    for row in observations:
        if row.kind != ObservationKind.EXACT or row.value is None or row.value <= 0 or row.value in thresholds:
            msg = "multiple-threshold positions require measured positive peaks distinct from every threshold"
            raise ValueError(msg)
        peaks.append((row.value, row))

    positions: list[ThresholdPosition] = []
    risks: list[ThresholdRiskSet] = []
    previous = Fraction(0)
    upper: Decimal | None = None
    for threshold in thresholds:
        eligible = gauged.union(year for year, floor in monitored.items() if floor <= threshold)
        higher = frozenset(row.year for q, row in peaks if upper is not None and q > upper and row.year in eligible)
        denominator = len(eligible - higher)
        if not denominator:
            msg = "empty conditional risk set at a declared threshold"
            raise ValueError(msg)
        band = [(q, row) for q, row in peaks if q > threshold and (upper is None or q < upper)]
        events = frozenset(row.year for _, row in band)
        unknown = top_band_count if upper is None else 0
        if unknown and not events:
            msg = "multiple-threshold historical count rank bounds require a measured peak above the highest threshold"
            raise ValueError(msg)
        mass = (1 - previous) * Fraction(len(events) + unknown, denominator)
        label = f"Q > {threshold}" if upper is None else f"{threshold} < Q < {upper}"
        positions.extend(_rank_band(band, previous, mass, above=True, label=label, unknown=unknown))
        previous += mass
        risks.append(ThresholdRiskSet(threshold, eligible, higher, events, previous, unknown))
        upper = threshold
    lowest = thresholds[-1]
    below = [(q, row) for q, row in peaks if q < lowest]
    positions.extend(_rank_band(below, previous, 1 - previous, above=False, label=f"Q < {lowest}"))
    return tuple(positions), tuple(risks)


def single_threshold_positions(
    systematic: ExposurePeriod | None,
    monitored: ExposurePeriod,
    observations: tuple[Observation, ...],
    groups: tuple[CensorGroup, ...] = (),
    *,
    count_bounds: bool = False,
) -> tuple[ThresholdPosition, ...]:
    """Apply Stedinger et al. (1993) 18.6.11-12 with a=2/5; return only measured peaks."""
    threshold = monitored.perception_threshold
    if threshold is None or threshold <= 0:
        msg = "the monitored period needs one declared positive detection or perception threshold"
        raise ValueError(msg)
    if systematic is not None and (
        systematic.kind != ExposureKind.SYSTEMATIC or systematic.perception_threshold is not None
    ):
        msg = "the additional fully gauged period must have no detection threshold"
        raise ValueError(msg)
    periods = (monitored,) if systematic is None else (systematic, monitored)
    audit = audit_exposure(periods, observations, groups)
    if not audit.ready_for_likelihood:
        msg = "unresolved exposure or group membership"
        raise ValueError(msg)
    if any(
        g.exposure_id != monitored.identifier or g.threshold != threshold or (g.above_count and not count_bounds)
        for g in groups
    ):
        msg = "only year-accounted non-exceedance groups at the declared threshold are supported"
        raise ValueError(msg)

    above: list[tuple[Decimal, Observation]] = []
    below: list[tuple[Decimal, Observation]] = []
    for observation in observations:
        gauged = observation.year not in monitored.years
        if not gauged and observation.kind == ObservationKind.LEFT_CENSORED and observation.upper == threshold:
            continue
        value = observation.value
        if observation.kind != ObservationKind.EXACT or value is None or value <= 0 or value == threshold:
            msg = f"year {observation.year} lacks an admissible positive exact peak or threshold classification"
            raise ValueError(msg)
        if not gauged and value < threshold:
            msg = "a below-threshold measurement from the monitored period is outside the single-threshold sampling specification"
            raise ValueError(msg)
        (above if value > threshold else below).append((value, observation))

    unknown = sum(g.above_count for g in groups)
    if count_bounds and (not unknown or not above or monitored.kind != ExposureKind.HISTORICAL):
        msg = "historical count rank bounds require both measured and count-only exceedances"
        raise ValueError(msg)
    p = Fraction(len(above) + unknown, len(audit.covered_years))
    return (*_rank_band(above, Fraction(0), p, above=True, unknown=unknown), *_rank_band(below, p, 1 - p, above=False))


def _rank_band(
    peaks: list[tuple[Decimal, Observation]],
    offset: Fraction,
    mass: Fraction,
    *,
    above: bool,
    label: str | None = None,
    unknown: int = 0,
) -> tuple[ThresholdPosition, ...]:
    ordered = sorted(peaks, key=lambda item: (item[0].copy_negate(), item[1].year))
    positions: list[ThresholdPosition] = []
    for rank, (_, observation) in enumerate(ordered, start=1):
        # Cunnane's (rank - 2/5) / (count + 1/5), in exact arithmetic.
        denominator = 5 * (len(ordered) + unknown) + 1
        minimum = offset + mass * Fraction(5 * rank - 2, denominator)
        # All unmeasured exceedances can fall on either side of this measured peak.
        maximum = minimum + mass * Fraction(5 * unknown, denominator) if unknown else None
        positions.append(
            ThresholdPosition(observation, above, rank, minimum, label, rank + unknown if unknown else None, maximum)
        )
    return tuple(positions)


@dataclass(frozen=True, slots=True)
class CensorRankBounds:
    """Closed-envelope rank bounds, not estimated exceedance probabilities."""

    observation: Observation
    discharge_lower: Decimal | None
    discharge_upper: Decimal | None
    rank_min: int
    rank_max: int
    count: int

    @property
    def aep_min(self) -> Fraction:
        return Fraction(5 * self.rank_min - 2, 5 * self.count + 1)

    @property
    def aep_max(self) -> Fraction:
        return Fraction(5 * self.rank_max - 2, 5 * self.count + 1)


def _systematic_bounds(row: Observation, *, unbounded_left: bool) -> tuple[Decimal | None, Decimal | None]:
    if row.kind == ObservationKind.EXACT and row.value is not None and row.value > 0:
        return row.value, row.value
    if row.kind == ObservationKind.LEFT_CENSORED and row.upper is not None and row.upper > 0:
        # LN and LP3 have a common zero lower display limit. A GEV
        # location-dependent endpoint cannot supply a source bound.
        return (None if unbounded_left else Decimal(0)), row.upper
    if (
        row.kind in (ObservationKind.RIGHT_CENSORED, ObservationKind.INTERVAL_CENSORED)
        and row.lower is not None
        and row.lower > 0
    ):
        return row.lower, row.upper
    msg = "systematic censor rank bounds require positive exact observations or positive censor bounds"
    raise ValueError(msg)


def systematic_censor_rank_bounds(
    observations: tuple[Observation, ...], *, informative_only: bool = False, unbounded_left: bool = False
) -> tuple[CensorRankBounds, ...]:
    """Bound descending Cunnane ranks over closed envelopes of the declared rank population.

    Treat censor endpoints as closed for a conservative graphical envelope. At equal
    discharge use ascending year, as for complete exact records. Use the common
    lower display limit of zero only for positive-support families. Unbounded
    endpoints enter ordering through sentinels and never become measurements.
    """
    years = {row.year for row in observations}
    if not years or len(years) != len(observations) or max(years) - min(years) + 1 != len(years):
        msg = "systematic censor rank bounds require complete consecutive distinct annual years"
        raise ValueError(msg)
    # Account for every calendar slot before removing explicitly uninformative years.
    omitted = {ObservationKind.MISSING, ObservationKind.EXCLUDED}
    incomplete = any(row.kind in omitted for row in observations)
    if incomplete and not informative_only:
        msg = "missing or excluded years require an explicit informative_years rank population"
        raise ValueError(msg)
    observations = tuple(row for row in observations if row.kind not in omitted)
    n = len(observations)
    kinds = {row.kind for row in observations}
    if ObservationKind.EXACT not in kinds:
        msg = "systematic censor rank bounds require a positive exact observation"
        raise ValueError(msg)
    if not incomplete and kinds == {ObservationKind.EXACT}:
        msg = "systematic censor rank bounds require both exact and censored observations"
        raise ValueError(msg)
    bounds = tuple(_systematic_bounds(row, unbounded_left=unbounded_left) for row in observations)
    infinity = Decimal("Infinity")
    # Lexicographically larger keys precede smaller keys in the descending order.
    lowers = sorted(
        (-infinity if lower is None else lower, -row.year) for row, (lower, _) in zip(observations, bounds, strict=True)
    )
    uppers = sorted(
        (infinity if upper is None else upper, -row.year) for row, (_, upper) in zip(observations, bounds, strict=True)
    )
    return tuple(
        CensorRankBounds(
            row,
            lower,
            upper,
            1 + n - bisect_right(lowers, (infinity if upper is None else upper, -row.year)),
            n - bisect_left(uppers, (-infinity if lower is None else lower, -row.year)),
            n,
        )
        for row, (lower, upper) in zip(observations, bounds, strict=True)
    )
