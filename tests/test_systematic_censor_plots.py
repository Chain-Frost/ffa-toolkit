"""Independent rank witnesses and installed-path censor-report regressions."""

import csv
import json
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import ceil, isclose, log10
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.cli import main
from ffa_methods.exposure_inputs import ExposureSource, parse_exposure_source
from ffa_methods.legacy.models import Observation, ObservationKind
from ffa_methods.threshold_positions import systematic_censor_rank_bounds

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"
SOURCE = EXAMPLES / "classified-censor-ranks.json"
SETTINGS = EXAMPLES / "classified-censor-ranks-settings.json"
EXPECTED = ((6, 6), (2, 4), (3, 5), (1, 3), (1, 5), (1, 5))
AEP_BOUNDS = (
    ("28/31", "28/31"),
    ("8/31", "18/31"),
    ("13/31", "23/31"),
    ("3/31", "13/31"),
    ("3/31", "23/31"),
    ("3/31", "23/31"),
)


def _parse(raw: bytes) -> ExposureSource:
    return parse_exposure_source(raw, sha256(raw).hexdigest())


def _document() -> dict[str, object]:
    return cast(dict[str, object], json.loads(SOURCE.read_bytes()))


def _annual(document: dict[str, object]) -> list[dict[str, object]]:
    return cast(list[dict[str, object]], document["annual"])


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def test_one_right_censored_largest_flood() -> None:
    records = (
        Observation(2000, ObservationKind.EXACT, Decimal(6), "six"),
        Observation(2001, ObservationKind.EXACT, Decimal(8), "eight"),
        Observation(2002, ObservationKind.RIGHT_CENSORED, None, "right", lower=Decimal(10)),
    )
    bounds = systematic_censor_rank_bounds(records)
    assert [(p.rank_min, p.rank_max) for p in bounds] == [(3, 3), (2, 2), (1, 1)]
    assert [p.aep_min for p in bounds] == [Fraction(13, 16), Fraction(1, 2), Fraction(3, 16)]
    assert bounds[-1].observation.value is None
    assert bounds[-1].discharge_upper is None


def test_overlapping_bounds_against_independent_enumeration() -> None:
    source = _parse(SOURCE.read_bytes())
    assert source.positions is None
    assert not source.risk_sets
    assert source.declared_year_count == source.informative_year_count == 6
    choices = ((6,), (8,), (8,), (10, 11, 12, 13), (7, 8, 10, 11, 12), (8, 10, 11))
    orders = [
        [index for index, _ in sorted(enumerate(values), key=lambda pair: (-pair[1], pair[0]))]
        for values in product(*choices)
    ]
    assert len(orders) == 60
    ranks = [[order.index(i) + 1 for order in orders] for i in range(6)]
    assert tuple((min(r), max(r)) for r in ranks) == EXPECTED
    assert tuple((p.rank_min, p.rank_max) for p in source.censor_rank_bounds) == EXPECTED
    assert tuple((str(p.aep_min), str(p.aep_max)) for p in source.censor_rank_bounds) == AEP_BOUNDS
    assert all(p.count == 6 for p in source.censor_rank_bounds)
    reversed_rows = systematic_censor_rank_bounds(tuple(p.observation for p in reversed(source.censor_rank_bounds)))
    assert reversed_rows == tuple(reversed(source.censor_rank_bounds))


def test_decimal_ordering_before_binary_plot_conversion() -> None:
    records = (
        Observation(2000, ObservationKind.EXACT, Decimal("8.000000000000000001"), "larger"),
        Observation(2001, ObservationKind.EXACT, Decimal("8.000000000000000002"), "largest"),
        Observation(2002, ObservationKind.RIGHT_CENSORED, None, "right", lower=Decimal(10)),
    )
    assert float(records[0].value or 0) == float(records[1].value or 0)
    assert [p.rank_min for p in systematic_censor_rank_bounds(records)] == [3, 2, 1]


@pytest.mark.parametrize(
    ("case", "message"),
    [
        ("gap", "complete consecutive distinct annual years"),
        ("missing", "explicit informative_years"),
        ("excluded", "explicit informative_years"),
        ("retained_left", "Left-censored observations need only an upper bound"),
        ("population", "rank_population set to informative_years"),
        ("group", "do not admit grouped or historical exposure"),
        ("historical", "do not admit grouped or historical exposure"),
        ("retained", "Right-censored observations need only a lower bound"),
        ("zero", "exact lognormal maxima must be strictly positive"),
    ],
)
def test_systematic_censor_rank_admission_refuses_other_exposure(case: str, message: str) -> None:
    doc = _document()
    rows = _annual(doc)
    if case == "gap":
        rows.pop(1)
    elif case == "missing":
        rows[0].update(kind="missing", value=None)
    elif case == "excluded":
        rows[0].update(kind="excluded", reason="synthetic exclusion")
    elif case == "population":
        doc["plotting"] = {"method": "systematic_censor_rank_bounds", "rank_population": "all"}
    elif case == "retained_left":
        rows[0].update(kind="left_censored", upper="6")
    elif case in ("group", "historical"):
        historical = cast(dict[str, object], json.loads((EXAMPLES / "classified-exposure.json").read_bytes()))
        key = "groups" if case == "group" else "historical_periods"
        doc[key] = historical[key]
    elif case == "retained":
        rows[3]["value"] = "11"
    else:
        rows[0]["value"] = "0"
    with pytest.raises(ValueError, match=message):
        _parse(json.dumps(doc).encode("utf-8"))


def _check_coordinate(actual: str, expected: float) -> None:
    assert isclose(float(actual), expected, rel_tol=1e-6, abs_tol=1e-12)


def _check_coordinates(plotted: Path) -> None:
    bounds = _read_csv(plotted / "censor-rank-bounds.csv")
    coordinates = _read_csv(plotted / "frequency-coordinates.csv")
    assert tuple((r["AEP_min"], r["AEP_max"]) for r in bounds) == AEP_BOUNDS
    assert [r["source_id"] for r in bounds] == [f"annual-{year}" for year in range(2000, 2006)]
    assert [r["observed_discharge"] for r in bounds] == ["6.00", "8.00", "8.00", "", "", ""]
    assert [r["censor_lower"] for r in bounds] == ["", "", "", "10.00", "7.00", "8.00"]
    assert [r["censor_upper"] for r in bounds] == ["", "", "", "", "12.00", "11.00"]
    assert bounds[3]["svg_y_upper"] == ""
    assert [r["year"] for r in coordinates if r["series"] == "observed"] == ["2000"]
    magnitude = max(12.0, *(float(r["discharge"]) for r in coordinates))
    decades = ceil(-log10(min(float(Fraction(3, 31)), *(float(r["AEP"]) for r in coordinates))))
    for r in bounds:
        aep_min, aep_max = Fraction(r["AEP_min"]), Fraction(r["AEP_max"])
        assert Fraction(r["F_min"]) == 1 - aep_max
        assert Fraction(r["F_max"]) == 1 - aep_min
        assert r["unit"] == "m3/s"
        _check_coordinate(r["svg_x_at_AEP_min"], 110 - 850 * log10(float(aep_min)) / decades)
        _check_coordinate(r["svg_x_at_AEP_max"], 110 - 850 * log10(float(aep_max)) / decades)
        lower = float(r["observed_discharge"] or r["censor_lower"])
        _check_coordinate(r["svg_y_lower"], 445 - 390 * lower / (1.1 * magnitude))
        if r["svg_y_upper"]:
            upper = float(r["observed_discharge"] or r["censor_upper"])
            _check_coordinate(r["svg_y_upper"], 445 - 390 * upper / (1.1 * magnitude))


def _check_rendered_rows(plotted: Path) -> None:
    coordinates = _read_csv(plotted / "frequency-coordinates.csv")
    result = cast(dict[str, object], json.loads((plotted / "results.json").read_bytes()))
    canonical = cast(list[dict[str, object]], result["results"])
    for row in coordinates[1:]:
        numerical = canonical[int(row["result_row"]) - 1]
        assert row["meaning"] == numerical["meaning"]
        assert float(row["discharge"]) == numerical["value"]
        assert float(row["AEP"]) == numerical["input_annual_exceedance_probability"]
        assert row["precision_state"] == numerical["precision_state"] == "not_assessed"
    svg = (plotted / "frequency.svg").read_text(encoding="utf-8")
    html = (plotted / "report.html").read_text(encoding="utf-8")
    assert svg.count('data-series="observed"') == 1
    assert svg.count('data-series="censor-rank-bound"') == 5
    assert "Pointwise posterior quantile interval (mass=0.9)" in svg
    assert "Up arrows: no upper discharge bound" in svg
    assert "6 fully accounted consecutive years" in html
    assert "not jointly feasible regions" in html
    for row in _read_csv(plotted / "censor-rank-bounds.csv")[1:]:
        assert f'data-year="{row["year"]}"' in svg
        assert f"M{row['svg_x_at_AEP_min']} {row['svg_y_lower']} H{row['svg_x_at_AEP_max']}" in svg


@pytest.mark.parametrize("estimated", [False, True])
def test_systematic_censor_report_keeps_numerical_and_snapshot_identity(tmp_path: Path, estimated: bool) -> None:
    settings = SETTINGS
    if estimated:
        template = EXAMPLES / "classified-exposure-estimated-settings.json"
        config = cast(dict[str, object], json.loads(template.read_bytes()))
        config["source_sha256"] = sha256(SOURCE.read_bytes()).hexdigest()
        cast(dict[str, object], config["sampling"])["draw_count"] = 8000
        settings = tmp_path / "estimated.json"
        settings.write_text(json.dumps(config), encoding="utf-8")
    plain, plotted = tmp_path / "plain", tmp_path / "plotted"
    args = ["fit", "--ams", str(SOURCE), "--settings", str(settings), "--output"]
    assert main([*args, str(plain)]) == 0
    assert main([*args, str(plotted), "--frequency-report"]) == 0
    for path in plain.iterdir():
        assert path.read_bytes() == (plotted / path.name).read_bytes()
    assert (plotted / "source-exposure.json").read_bytes() == SOURCE.read_bytes()
    assert (plotted / "source-settings.json").read_bytes() == settings.read_bytes()
    _check_coordinates(plotted)
    _check_rendered_rows(plotted)


def test_systematic_censor_plot_requires_declaration_and_never_publishes_partial_report(tmp_path: Path) -> None:
    doc = _document()
    doc["plotting"] = None
    source = tmp_path / "source.json"
    source.write_bytes(json.dumps(doc).encode("utf-8"))
    config = cast(dict[str, object], json.loads(SETTINGS.read_bytes()))
    config["source_sha256"] = sha256(source.read_bytes()).hexdigest()
    settings = tmp_path / "settings.json"
    settings.write_text(json.dumps(config), encoding="utf-8")
    plain, refused = tmp_path / "plain", tmp_path / "refused"
    args = ["fit", "--ams", str(source), "--settings", str(settings), "--output"]
    assert main([*args, str(plain)]) == 0
    with pytest.raises(SystemExit) as error:
        main([*args, str(refused), "--frequency-report"])
    assert error.value.code == 2
    assert not refused.exists()


INFORMATIVE = EXAMPLES / "classified-informative-ranks.json"
INFORMATIVE_SETTINGS = EXAMPLES / "classified-informative-ranks-settings.json"


def test_left_censor_closed_bounds_with_earlier_and_later_ties() -> None:
    records = (
        Observation(2000, ObservationKind.EXACT, Decimal(8), "earlier"),
        Observation(2001, ObservationKind.LEFT_CENSORED, None, "left", upper=Decimal(8)),
        Observation(2002, ObservationKind.EXACT, Decimal(8), "later"),
    )
    bounds = systematic_censor_rank_bounds(records)
    assert [(p.rank_min, p.rank_max) for p in bounds] == [(1, 1), (2, 3), (2, 3)]
    assert bounds[1].discharge_lower == 0
    assert bounds[1].observation.lower is None
    assert bounds[1].observation.value is None
    assert bounds[1].aep_min == Fraction(1, 2)
    assert bounds[1].aep_max == Fraction(13, 16)


def test_informative_population_preserves_chronology_and_exact_subset() -> None:
    doc = cast(dict[str, object], json.loads(INFORMATIVE.read_bytes()))
    rows = _annual(doc)
    rows[4].update(kind="exact", value="5", upper=None)
    rows[5].update(kind="exact", value="12", lower=None)
    source = _parse(json.dumps(doc).encode())
    assert [p.rank_min for p in source.censor_rank_bounds] == [3, 2, 4, 1]
    assert all(p.rank_min == p.rank_max and p.count == 4 for p in source.censor_rank_bounds)
    rows.pop(2)
    with pytest.raises(ValueError, match="complete consecutive distinct annual years"):
        _parse(json.dumps(doc).encode())


def test_informative_population_preserves_audit_and_coordinates(tmp_path: Path) -> None:
    source = _parse(INFORMATIVE.read_bytes())
    assert (source.declared_year_count, source.informative_year_count) == (6, 4)
    plain, plotted = tmp_path / "plain", tmp_path / "plot"
    args = ["fit", "--ams", str(INFORMATIVE), "--settings", str(INFORMATIVE_SETTINGS), "--output"]
    assert main([*args, str(plain)]) == 0
    assert main([*args, str(plotted), "--frequency-report"]) == 0
    for path in plain.iterdir():
        assert path.read_bytes() == (plotted / path.name).read_bytes()
    assert (plotted / "source-exposure.json").read_bytes() == INFORMATIVE.read_bytes()
    ranks = _read_csv(plotted / "censor-rank-bounds.csv")
    assert [r["source_index"] for r in ranks] == ["1", "2", "3", "4", "5", "6"]
    assert [r["year"] for r in ranks] == [str(year) for year in range(2000, 2006)]
    # Independent order witnesses: (right, 8, 6, left) or (right, 8, left, 6).
    assert [(r["AEP_min"], r["AEP_max"]) for r in ranks] == [
        ("", ""),
        ("13/21", "6/7"),
        ("", ""),
        ("8/21", "8/21"),
        ("13/21", "6/7"),
        ("1/7", "1/7"),
    ]
    assert ranks[0]["kind"] == "missing"
    assert ranks[2]["kind"] == "excluded"
    assert ranks[2]["observed_discharge"] == "999.00"
    for omitted in (ranks[0], ranks[2]):
        assert not any(v for k, v in omitted.items() if k.startswith(("rank_", "F_", "svg_")))
    left = ranks[4]
    assert left["observed_discharge"] == left["censor_lower"] == ""
    assert left["censor_upper"] == "8.00"
    assert (left["F_min"], left["F_max"]) == ("1/7", "8/21")
    assert float(left["svg_y_lower"]) == 445
    coords = _read_csv(plotted / "frequency-coordinates.csv")
    assert [(r["source_index"], r["year"]) for r in coords if r["series"] == "observed"] == [("4", "2003")]
    # The excluded 999 must not expand the y axis.
    magnitude = max(10.0, *(float(r["discharge"]) for r in coords))
    _check_coordinate(left["svg_y_upper"], 445 - 390 * 8 / (1.1 * magnitude))
    svg = (plotted / "frequency.svg").read_text(encoding="utf-8")
    assert "Ranks conditional on 4 of 6 years" in svg
    assert 'data-year="2004"' in svg
    assert 'data-year="2002"' not in svg
    html = (plotted / "report.html").read_text(encoding="utf-8")
    assert "n = 4 informative years" in html
    assert "No zero flow is inferred" in html
