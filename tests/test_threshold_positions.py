"""Independent rational checks for complete single-threshold exposure."""

from dataclasses import replace
from decimal import Decimal
from fractions import Fraction

import pytest

from ffa_methods.legacy.models import CensorGroup, ExposureKind, ExposurePeriod, Observation, ObservationKind
from ffa_methods.threshold_positions import single_threshold_positions

GAUGE = ExposurePeriod("g", ExposureKind.SYSTEMATIC, frozenset(range(2000, 2004)))
HISTORY = ExposurePeriod("h", ExposureKind.HISTORICAL, frozenset(range(1994, 2000)), Decimal(10))
QUIET = CensorGroup("h", 5, 0, Decimal(10), frozenset(range(1994, 1999)))
PEAKS = tuple(
    Observation(y, ObservationKind.EXACT, Decimal(q), "synthetic")
    for y, q in ((2000, 13), (2001, 8), (2002, 6), (2003, 3), (1999, 15))
)


def test_two_strata_and_equivalent_labelled_non_exceedances() -> None:
    positions = single_threshold_positions(GAUGE, HISTORY, PEAKS, (QUIET,))
    assert [row.observation.year for row in positions] == [1999, 2000, 2001, 2002, 2003]
    assert [row.stratum_rank for row in positions] == [1, 2, 1, 2, 3]
    assert [row.aep for row in positions] == [
        Fraction(3, 55),
        Fraction(8, 55),
        Fraction(7, 20),
        Fraction(3, 5),
        Fraction(17, 20),
    ]
    bounds = tuple(
        Observation(year, ObservationKind.LEFT_CENSORED, None, "synthetic", upper=Decimal(10))
        for year in range(1994, 1999)
    )
    assert single_threshold_positions(GAUGE, HISTORY, (*bounds, *reversed(PEAKS))) == positions


def test_all_above_reduces_to_ordinary_ranks_with_source_ties() -> None:
    historical = replace(HISTORY, years=frozenset({1999}), perception_threshold=Decimal(1))
    peaks = (*PEAKS[:-1], replace(PEAKS[-1], value=Decimal(13)))
    rows = single_threshold_positions(GAUGE, historical, peaks)
    assert [row.aep for row in rows] == [Fraction(i, 26) for i in (3, 8, 13, 18, 23)]
    assert [row.observation.year for row in rows[:2]] == [1999, 2000]


@pytest.mark.parametrize(
    "group",
    [
        replace(QUIET, years=None),
        replace(QUIET, threshold=Decimal(9)),
        replace(QUIET, below_count=4, above_count=1),
        replace(QUIET, years=frozenset(range(1995, 2000))),
    ],
)
def test_require_accounted_non_exceedances(group: CensorGroup) -> None:
    with pytest.raises(ValueError, match=r"unresolved exposure|non-exceedance groups|overlap"):
        single_threshold_positions(GAUGE, HISTORY, PEAKS, (group,))


@pytest.mark.parametrize(
    ("kind", "value", "lo", "hi"),
    [
        (ObservationKind.EXACT, Decimal(10), None, None),
        (ObservationKind.MISSING, None, None, None),
        (ObservationKind.RIGHT_CENSORED, None, Decimal(11), None),
        (ObservationKind.INTERVAL_CENSORED, None, Decimal(8), Decimal(12)),
        (ObservationKind.LEFT_CENSORED, None, None, Decimal(10)),
    ],
)
def test_incomplete_or_ambiguous_gauged_peak(
    kind: ObservationKind, value: Decimal | None, lo: Decimal | None, hi: Decimal | None
) -> None:
    obs = replace(PEAKS[0], kind=kind, value=value, lower=lo, upper=hi)
    with pytest.raises(ValueError, match="year 2000 lacks"):
        single_threshold_positions(GAUGE, HISTORY, (obs, *PEAKS[1:]), (QUIET,))


def test_constant_detection_threshold_uses_all_four_systematic_years() -> None:
    monitored = replace(GAUGE, perception_threshold=Decimal(10))
    exact = (PEAKS[0], replace(PEAKS[1], value=Decimal(12)))
    bounds = tuple(
        replace(row, kind=ObservationKind.LEFT_CENSORED, upper=Decimal(10), value=None) for row in PEAKS[2:4]
    )
    rows = single_threshold_positions(None, monitored, (*exact, *bounds))
    assert [(row.observation.year, row.aep) for row in rows] == [(2000, Fraction(3, 22)), (2001, Fraction(4, 11))]
    with pytest.raises(ValueError, match="declared positive detection"):
        single_threshold_positions(None, GAUGE, (*exact, *bounds))
