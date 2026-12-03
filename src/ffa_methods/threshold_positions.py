"""Threshold plotting positions for explicitly accounted historical and gauged years."""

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


def multiple_threshold_positions(
    gauged: frozenset[int],
    monitored: dict[int, Decimal],
    observations: tuple[Observation, ...],
) -> tuple[tuple[ThresholdPosition, ...], tuple[ThresholdRiskSet, ...]]:
    """Bulletin 17C App. 5 for complete historical surveillance and fully gauged years.

    The source adapter accounts for every non-event and checks each measured historical
    exceedance against its own threshold. Equality at any boundary is unadmitted.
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
        mass = (1 - previous) * Fraction(len(events), denominator)
        label = f"Q > {threshold}" if upper is None else f"{threshold} < Q < {upper}"
        positions.extend(_rank_band(band, previous, mass, above=True, label=label))
        previous += mass
        risks.append(ThresholdRiskSet(threshold, eligible, higher, events, previous))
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
    if any(g.exposure_id != monitored.identifier or g.threshold != threshold or g.above_count for g in groups):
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

    p = Fraction(len(above), len(audit.covered_years))
    return (*_rank_band(above, Fraction(0), p, above=True), *_rank_band(below, p, 1 - p, above=False))


def _rank_band(
    peaks: list[tuple[Decimal, Observation]], offset: Fraction, mass: Fraction, *, above: bool, label: str | None = None
) -> tuple[ThresholdPosition, ...]:
    ordered = sorted(peaks, key=lambda item: (item[0].copy_negate(), item[1].year))
    positions: list[ThresholdPosition] = []
    for rank, (_, observation) in enumerate(ordered, start=1):
        # Cunnane's (rank - 2/5) / (count + 1/5), in exact arithmetic.
        conditional = Fraction(5 * rank - 2, 5 * len(ordered) + 1)
        positions.append(ThresholdPosition(observation, above, rank, offset + mass * conditional, label))
    return tuple(positions)
