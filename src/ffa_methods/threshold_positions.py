"""Single-threshold plotting positions for explicitly accounted historical and gauged years."""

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
    return (*_stratum_positions(above, p, above=True), *_stratum_positions(below, p, above=False))


def _stratum_positions(
    peaks: list[tuple[Decimal, Observation]], threshold_aep: Fraction, *, above: bool
) -> tuple[ThresholdPosition, ...]:
    offset, mass = (Fraction(0), threshold_aep) if above else (threshold_aep, 1 - threshold_aep)
    ordered = sorted(peaks, key=lambda item: (item[0].copy_negate(), item[1].year))
    positions: list[ThresholdPosition] = []
    for rank, (_, observation) in enumerate(ordered, start=1):
        # Cunnane's (rank - 2/5) / (count + 1/5), in exact arithmetic.
        conditional = Fraction(5 * rank - 2, 5 * len(ordered) + 1)
        positions.append(ThresholdPosition(observation, above, rank, offset + mass * conditional))
    return tuple(positions)
