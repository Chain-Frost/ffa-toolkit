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
    systematic: ExposurePeriod,
    historical: ExposurePeriod,
    observations: tuple[Observation, ...],
    groups: tuple[CensorGroup, ...] = (),
) -> tuple[ThresholdPosition, ...]:
    """Apply Stedinger et al. (1993) 18.6.11-12 with a=2/5; return only measured peaks."""
    threshold = historical.perception_threshold
    if (
        systematic.kind != ExposureKind.SYSTEMATIC
        or historical.kind != ExposureKind.HISTORICAL
        or threshold is None
        or threshold <= 0
        or systematic.perception_threshold is not None
    ):
        msg = "require complete gauged exposure and a historical period with one positive perception threshold"
        raise ValueError(msg)
    audit = audit_exposure((systematic, historical), observations, groups)
    if not audit.ready_for_likelihood:
        msg = "unresolved exposure or group membership"
        raise ValueError(msg)
    if any(g.exposure_id != historical.identifier or g.threshold != threshold or g.above_count for g in groups):
        msg = "only year-accounted historical non-exceedance groups at the declared threshold are supported"
        raise ValueError(msg)

    above: list[tuple[Decimal, Observation]] = []
    below: list[tuple[Decimal, Observation]] = []
    for observation in observations:
        gauged = observation.year in systematic.years
        if not gauged and observation.kind == ObservationKind.LEFT_CENSORED and observation.upper == threshold:
            continue
        value = observation.value
        if observation.kind != ObservationKind.EXACT or value is None or value <= 0 or value == threshold:
            msg = f"year {observation.year} lacks an admissible positive exact peak or threshold classification"
            raise ValueError(msg)
        if not gauged and value < threshold:
            msg = "a below-threshold historical measurement is outside the single-threshold sampling specification"
            raise ValueError(msg)
        (above if value > threshold else below).append((value, observation))

    p = Fraction(len(above), len(audit.covered_years))
    positions: list[ThresholdPosition] = []
    for is_above, stratum, offset, mass in ((True, above, Fraction(0), p), (False, below, p, 1 - p)):
        ordered = sorted(stratum, key=lambda item: (item[0].copy_negate(), item[1].year))
        for rank, (_, observation) in enumerate(ordered, start=1):
            # Cunnane's (rank - 2/5) / (count + 1/5), in exact arithmetic.
            conditional = Fraction(5 * rank - 2, 5 * len(ordered) + 1)
            positions.append(ThresholdPosition(observation, is_above, rank, offset + mass * conditional))
    return tuple(positions)
