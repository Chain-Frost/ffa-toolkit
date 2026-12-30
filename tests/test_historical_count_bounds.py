"""Count-only historical exceedances contribute to both risk and rank denominators."""

import csv
import json
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import isclose, log10
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.cli import main
from ffa_methods.exposure_inputs import ExposureSource, parse_exposure_source

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"


def _source(*, method: bool = True, count: int = 1) -> bytes:
    source = json.loads((EXAMPLES / "classified-exposure.json").read_bytes())
    source["groups"][0].update(count_at_or_below=2 - count, count_above=count)
    if method:
        source["plotting"]["method"] = "historical_count_rank_bounds"
    return json.dumps(source).encode()


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def _fit_both(tmp_path: Path, raw: bytes, settings_filename: str) -> Path:
    path = tmp_path / "data.json"
    path.write_bytes(raw)
    settings = json.loads((EXAMPLES / settings_filename).read_bytes())
    settings["source_sha256"] = sha256(raw).hexdigest()
    config = tmp_path / "settings.json"
    config.write_text(json.dumps(settings), encoding="utf-8")
    plain, plot = tmp_path / "plain", tmp_path / "plot"
    for folder in plain, plot:
        args = ["fit", "--ams", str(path), "--settings", str(config), "--output", str(folder)]
        assert main(args + (["--frequency-report"] if folder == plot else [])) == 0
    for file in plain.iterdir():
        assert file.read_bytes() == (plot / file.name).read_bytes()
    return plot


def test_historical_rank_bounds(tmp_path: Path) -> None:
    plot = _fit_both(tmp_path, _source(), "classified-exposure-settings.json")
    ranges = _rows(plot / "historical-rank-bounds.csv")
    # Three exceedances among ten years. Insert the unknown peak before, between or after 15 and 13.
    assert [(r["year"], r["rank_min"], r["rank_max"], r["AEP_min"], r["AEP_max"]) for r in ranges] == [
        ("1991", "1", "2", "9/160", "3/20"),
        ("2000", "2", "3", "3/20", "39/160"),
    ]
    for field, aep in (("svg_x_at_AEP_min", 9 / 160), ("svg_x_at_AEP_max", 3 / 20)):
        assert isclose(float(ranges[0][field]), 110 - 425 * log10(aep), abs_tol=1e-10, rel_tol=0)
    exact = _rows(plot / "exposure-positions.csv")
    assert [(r["year"], r["AEP_numerator"], r["AEP_denominator"]) for r in exact] == [
        ("2001", "69", "160"),
        ("2002", "13", "20"),
        ("2003", "139", "160"),
    ]
    assert [r["year"] for r in _rows(plot / "frequency-coordinates.csv") if r["series"] == "observed"] == [
        "2001",
        "2002",
        "2003",
    ]
    assert (plot / "frequency.svg").read_text(encoding="utf-8").count('data-series="historical-rank-bound"') == 2
    assert "2 measured and 1 count-only" in (plot / "report.html").read_text(encoding="utf-8")


@pytest.mark.parametrize("raw", [_source(method=False), _source(count=0), _source().replace(b'"10.00"', b'"11.00"', 1)])
def test_incomplete_or_undeclared_positions_fail(raw: bytes) -> None:
    with pytest.raises(ValueError, match=r"single-threshold plotting|historical count rank bounds"):
        parse_exposure_source(raw, sha256(raw).hexdigest())


def _records(document: dict[str, object], key: str) -> list[dict[str, object]]:
    return cast(list[dict[str, object]], document[key])


def _multiple_document() -> dict[str, object]:
    document = cast(dict[str, object], json.loads((EXAMPLES / "classified-multiple-thresholds.json").read_bytes()))
    cast(dict[str, object], document["plotting"])["method"] = "historical_count_rank_bounds"
    _records(document, "historical_periods")[0].update(count_at_or_below=2, count_above=1)
    return document


def _parse_document(document: dict[str, object]) -> ExposureSource:
    raw = json.dumps(document).encode()
    return parse_exposure_source(raw, sha256(raw).hexdigest())


def test_multiple_threshold_rank_bounds_enumerate_all_placements() -> None:
    document = _multiple_document()
    document["groups"] = [
        {
            "id": "high-group",
            "exposure": "historical",
            "start_year": 1980,
            "end_year": 1981,
            "threshold": "20",
            "count_at_or_below": 1,
            "count_above": 1,
        },
        {
            "id": "lowest",
            "exposure": "historical",
            "start_year": 1985,
            "end_year": 1986,
            "threshold": "8",
            "count_at_or_below": 2,
            "count_above": 0,
        },
    ]
    cast(dict[str, object], document["plotting"])["monitored_period_ids"] = ["lowest", "low", "high-group", "high"]
    parsed = _parse_document(document)

    measured = {1991: 30, 1994: 25, 1995: 15, 2000: 22, 2001: 12, 2002: 5}
    floors = {
        **dict.fromkeys((1980, 1981, *range(1990, 1994)), 20),
        **dict.fromkeys(range(1994, 1997), 10),
        **dict.fromkeys((1985, 1986), 8),
        **dict.fromkeys(range(2000, 2003), 0),
    }
    possible: defaultdict[int, set[tuple[int, Fraction]]] = defaultdict(set)
    # Enumerate each possible anonymous year and one representative magnitude in
    # every interval the three measured top-band peaks partition above 20.
    survival_by_floor: dict[int, set[Fraction]] = defaultdict(set)
    for period_year, group_year, first, second in product(
        (1990, 1992, 1993), (1980, 1981), (21, 23, 27, 32), (21, 23, 27, 32)
    ):
        peaks = measured | {period_year: first, group_year: second}
        survival = Fraction(1)
        for floor, ceiling in ((20, 33), (10, 20), (8, 10), (0, 8)):
            risk = {year for year, detection in floors.items() if detection <= floor and peaks.get(year, 0) < ceiling}
            ordered = sorted((year for year in risk if peaks.get(year, 0) > floor), key=lambda year: -peaks[year])
            surviving = survival * Fraction(len(risk) - len(ordered), len(risk))
            for index, year in enumerate(ordered, start=1):
                if year in measured:
                    plotting = (Fraction(index) - Fraction(2, 5)) / (len(ordered) + Fraction(1, 5))
                    possible[year].add((index, 1 - survival + (survival - surviving) * plotting))
            survival_by_floor[floor].add(surviving)
            survival = surviving

    assert parsed.positions is not None
    assert {p.observation.year for p in parsed.positions} == measured.keys()
    for position in parsed.positions:
        ranks = sorted(possible[position.observation.year])
        assert (position.stratum_rank, position.aep) == ranks[0]
        if len(ranks) > 1:
            assert (position.rank_max, position.aep_max) == ranks[-1]
            assert [rank for rank, _ in ranks] == list(range(ranks[0][0], ranks[-1][0] + 1))
        else:
            assert position.rank_max is position.aep_max is None

    high, low, lowest = parsed.risk_sets
    assert [risk.count_only_exceedances for risk in parsed.risk_sets] == [2, 0, 0]
    assert high.eligible == floors.keys()
    assert high.exceedances == {1991, 1994, 2000}
    assert low.higher == {1994, 2000}
    assert lowest.higher == {2000, 2001}
    assert lowest.exceedances == frozenset()
    assert [risk.cumulative_aep for risk in parsed.risk_sets] == [
        1 - next(iter(survival_by_floor[floor])) for floor in (20, 10, 8)
    ]
    assert all(len(values) == 1 for values in survival_by_floor.values())


def test_multiple_threshold_rank_bounds_report(tmp_path: Path) -> None:
    raw = json.dumps(_multiple_document()).encode()
    plot = _fit_both(tmp_path, raw, "classified-multiple-thresholds-settings.json")
    ranges = _rows(plot / "historical-rank-bounds.csv")
    assert [(r["year"], r["stratum"], r["rank_min"], r["rank_max"], r["AEP_min"], r["AEP_max"]) for r in ranges] == [
        ("1991", "Q > 20.00", "1", "2", "2/35", "16/105"),
        ("1994", "Q > 20.00", "2", "3", "16/105", "26/105"),
        ("2000", "Q > 20.00", "3", "4", "26/105", "12/35"),
    ]
    for row in ranges:
        for limit in ("min", "max"):
            x = 110 - 425 * log10(float(Fraction(row[f"AEP_{limit}"])))
            assert isclose(float(row[f"svg_x_at_AEP_{limit}"]), x, rel_tol=0, abs_tol=1e-10)
    assert [
        (r["year"], Fraction(int(r["AEP_numerator"]), int(r["AEP_denominator"])))
        for r in _rows(plot / "exposure-positions.csv")
    ] == [
        ("1995", Fraction(53, 110)),
        ("2001", Fraction(34, 55)),
        ("2002", Fraction(17, 20)),
    ]
    assert [r["year"] for r in _rows(plot / "frequency-coordinates.csv") if r["series"] == "observed"] == [
        "1995",
        "2001",
        "2002",
    ]
    svg = (plot / "frequency.svg").read_text(encoding="utf-8")
    assert svg.count('data-series="historical-rank-bound"') == 3
    for row in ranges:
        assert f"M{row['svg_x_at_AEP_min']} {row['svg_y']} H{row['svg_x_at_AEP_max']}" in svg
    html = (plot / "report.html").read_text(encoding="utf-8")
    assert "Highest threshold 20.00 m3/s. Above it, 3 measured and 1 count-only" in html
    assert "<th>New count-only exceedances</th>" in html
    assert "<td>4</td><td>1995, 2001</td><td>0</td><td>7/10</td>" in html


@pytest.mark.parametrize(
    ("case", "message"),
    [
        ("lower count", "highest declared threshold"),
        ("no count", "require count-only exceedances"),
        ("no opt-in", "measured, year-labelled"),
        ("missing period", "name every monitored period"),
        ("overlap", "overlapping annual, grouped or historical exposure"),
        ("tie", "distinct from every threshold"),
        ("annual censor", "require measured positive peaks"),
        ("no measured high", "require a measured peak above the highest threshold"),
        ("no lower risk", "empty conditional risk set"),
    ],
)
def test_multiple_threshold_rank_bounds_refuse_unidentified_cases(case: str, message: str) -> None:
    document = _multiple_document()
    plot = cast(dict[str, object], document["plotting"])
    high, low = _records(document, "historical_periods")
    first = _records(document, "annual")[0]
    if case == "lower count":
        low.update(count_at_or_below=0, count_above=1)
    elif case == "no count":
        high.update(count_at_or_below=3, count_above=0)
    elif case == "no opt-in":
        plot["method"] = "historical_multiple_thresholds"
    elif case == "missing period":
        plot["monitored_period_ids"] = ["high"]
    elif case == "overlap":
        _records(document, "annual")[0]["year"] = 1993
    elif case == "tie":
        first["value"] = "20.000"
    elif case == "annual censor":
        first.update(kind="right_censored", value=None, lower="21")
    elif case == "no measured high":
        high["threshold"] = "31"
        high.update(known_exceedances=[], remaining_years=[1990, 1991, 1992, 1993], count_at_or_below=3)
    elif case == "no lower risk":
        low.update(
            end_year=1994,
            remaining_years=[],
            known_exceedances=_records(low, "known_exceedances")[:1],
            count_at_or_below=0,
        )
        document["annual"] = _records(document, "annual")[:1]
        plot["gauged_years"] = [2000]
    with pytest.raises(ValueError, match=message):
        _parse_document(document)
