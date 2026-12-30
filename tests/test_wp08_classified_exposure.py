"""Byte-verified installed exposure, independent reference and plotting acceptance regressions."""

import csv
import json
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from math import exp, isclose, log, sqrt
from pathlib import Path
from statistics import NormalDist
from typing import cast
from unittest.mock import patch

import pytest

from ffa_methods.cli import main
from ffa_methods.comparison import compare_reports
from ffa_methods.exposure_inputs import ExposureSource, parse_exposure_source
from ffa_methods.exposure_posterior import ClassifiedExposureLognormalPosterior
from ffa_methods.inspection import inspect_source
from ffa_methods.lognormal_posterior import MEAN_COORDINATE
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"
MULTIPLE = EXAMPLES / "classified-multiple-thresholds.json"
SOURCE = EXAMPLES / "classified-exposure.json"
SETTINGS = EXAMPLES / "classified-exposure-settings.json"


def _document() -> dict[str, object]:
    return cast(dict[str, object], json.loads(SOURCE.read_bytes()))


def _records(document: dict[str, object], key: str) -> list[dict[str, object]]:
    return cast(list[dict[str, object]], document[key])


def _parse(document: dict[str, object]) -> ExposureSource:
    raw = json.dumps(document).encode("utf-8")
    return parse_exposure_source(raw, sha256(raw).hexdigest())


def test_multiple_threshold_risk_sets_and_independent_ranks() -> None:
    settings = json.loads((EXAMPLES / "classified-multiple-thresholds-settings.json").read_bytes())
    source = parse_exposure_source(MULTIPLE.read_bytes(), settings["source_sha256"])
    high, low = source.risk_sets
    all_years = frozenset((*range(1990, 1997), 2000, 2001, 2002))
    assert high.eligible == all_years
    assert not high.higher
    assert high.exceedances == {1991, 1994, 2000}
    assert high.cumulative_aep == Fraction(3, 10)
    assert low.eligible == {1994, 1995, 1996, 2000, 2001, 2002}
    assert low.higher == {1994, 2000}
    assert low.eligible - low.higher == {1995, 1996, 2001, 2002}
    assert low.exceedances == {1995, 2001}
    assert low.cumulative_aep == Fraction(13, 20)
    assert source.positions is not None
    assert [(p.observation.source, str(p.observation.value), p.stratum_rank, p.aep) for p in source.positions] == [
        ("historical-1991", "30.00", 1, Fraction(9, 160)),
        ("historical-1994", "25.00", 2, Fraction(3, 20)),
        ("gauged-2000", "22.00", 3, Fraction(39, 160)),
        ("historical-1995", "15.00", 1, Fraction(87, 220)),
        ("gauged-2001", "12.00", 2, Fraction(61, 110)),
        ("gauged-2002", "5.00", 1, Fraction(33, 40)),
    ]


@pytest.mark.parametrize("case", ["missing-period", "missing-year", "unknown-year", "count", "equality", "right"])
def test_multiple_threshold_refuses_unresolved_membership_or_order(case: str) -> None:
    document = cast(dict[str, object], json.loads(MULTIPLE.read_bytes()))
    plot = cast(dict[str, object], document["plotting"])
    high = _records(document, "historical_periods")[0]
    gauged = _records(document, "annual")[0]
    if case == "missing-period":
        plot["monitored_period_ids"] = ["low"]
    elif case == "missing-year":
        plot["gauged_years"] = [2000, 2002]
    elif case == "unknown-year":
        _records(high, "known_exceedances")[0]["year"] = None
    elif case == "count":
        high.update(count_at_or_below=2, count_above=1)
    elif case == "equality":
        gauged["value"] = "10.000"
    else:
        gauged.update(kind="right_censored", value=None, lower="15.00")
    with pytest.raises((TypeError, ValueError)):
        _parse(document)


def test_multiple_threshold_empty_band_and_empty_denominator() -> None:
    document = cast(dict[str, object], json.loads(MULTIPLE.read_bytes()))
    high, low = _records(document, "historical_periods")
    high["threshold"] = "100.00"
    high.update(known_exceedances=[], remaining_years=[1990, 1991, 1992, 1993], count_at_or_below=4)
    assert _parse(document).risk_sets[0].cumulative_aep == 0
    high["threshold"] = "20.00"
    low.update(
        end_year=1994, remaining_years=[], known_exceedances=_records(low, "known_exceedances")[:1], count_at_or_below=0
    )
    document["annual"] = _records(document, "annual")[:1]
    cast(dict[str, object], document["plotting"])["gauged_years"] = [2000]
    with pytest.raises(ValueError, match="empty conditional risk set"):
        _parse(document)


def test_third_threshold_subtracts_eligible_floods_from_both_higher_bands() -> None:
    document = cast(dict[str, object], json.loads(MULTIPLE.read_bytes()))
    group = {
        "id": "lowest",
        "exposure": "historical",
        "start_year": 1985,
        "end_year": 1986,
        "threshold": "8",
        "count_at_or_below": 2,
        "count_above": 0,
    }
    document["groups"] = [group]
    cast(dict[str, object], document["plotting"])["monitored_period_ids"] = ["low", "lowest", "high"]
    _records(document, "annual")[2]["value"] = "9.00"
    parsed = _parse(document)
    assert [risk.cumulative_aep for risk in parsed.risk_sets] == [Fraction(1, 4), Fraction(1, 2), Fraction(2, 3)]
    last = parsed.risk_sets[-1]
    assert last.eligible == {1985, 1986, 2000, 2001, 2002}
    assert last.higher == {2000, 2001}
    assert parsed.positions is not None
    assert parsed.positions[-1].aep == Fraction(7, 12)


def _model(source: ExposureSource, reference: float = 10.0) -> ClassifiedExposureLognormalPosterior:
    return ClassifiedExposureLognormalPosterior(
        evidence=source.evidence,
        reference_discharge=reference,
        fixed_log_sd=0.0,
        prior=JointGaussianPrior(
            coordinates=(MEAN_COORDINATE,),
            means=(0.0,),
            covariance=((1.0,),),
            source="independent synthetic supplied Gaussian",
            mode=LegacyPriorMode.SUPPLIED,
        ),
    )


def test_byte_pinned_source_and_exact_single_threshold_positions() -> None:
    raw = SOURCE.read_bytes()
    config = cast(dict[str, object], json.loads(SETTINGS.read_bytes()))
    digest = cast(str, config["source_sha256"])
    parsed = parse_exposure_source(raw, digest)
    assert parsed.evidence.source_sha256 == sha256(raw).hexdigest() == digest
    assert parsed.declared_year_count == parsed.informative_year_count == 10
    assert parsed.positions is not None
    assert [p.aep for p in parsed.positions] == [
        Fraction(3, 55),
        Fraction(8, 55),
        Fraction(7, 20),
        Fraction(3, 5),
        Fraction(17, 20),
    ]
    assert [p.observation.source for p in parsed.positions] == [
        "historical-1991",
        "gauged-2000",
        "gauged-2001",
        "gauged-2002",
        "gauged-2003",
    ]
    assert str(parsed.positions[0].observation.value) == "15.00"
    with pytest.raises(ValueError, match="SHA-256"):
        parse_exposure_source(raw + b" ", digest)


@pytest.mark.parametrize(
    ("key", "value", "message"),
    [
        ("count_above", True, "integers"),
        ("count_at_or_below", 1, "every declared year"),
        ("threshold", "0", "positive"),
        ("threshold", 10.0, "decimal strings"),
        ("id", "gauged-2000", "identities"),
    ],
)
def test_counted_source_refuses_invalid_membership(key: str, value: object, message: str) -> None:
    document = _document()
    _records(document, "groups")[0][key] = value
    with pytest.raises(ValueError, match=message):
        _parse(document)


def test_overlap_and_historical_membership_refused() -> None:
    document = _document()
    group = _records(document, "groups")[0]
    group.update(start_year=1993, end_year=1994)
    with pytest.raises(ValueError, match="overlapping"):
        _parse(document)
    document = _document()
    _records(document, "historical_periods")[0]["remaining_years"] = [1990, 1991, 1993]
    with pytest.raises(ValueError, match="disjoint and complete"):
        _parse(document)


@pytest.mark.parametrize(
    ("changes", "message"),
    [
        ({"remaining_years": [1990, 1992, 1992, 1993]}, "duplicate years"),
        ({"count_at_or_below": 3, "count_above": 1}, "account for every declared year"),
        ({"known_exceedances": [{"id": "historical-1991", "year": 1991, "value": "10.00"}]}, "decimal threshold"),
    ],
)
def test_historical_period_requires_unique_years_valid_counts_and_strict_exceedances(
    changes: dict[str, object], message: str
) -> None:
    document = _document()
    document["plotting"] = None
    _records(document, "historical_periods")[0].update(changes)
    with pytest.raises(ValueError, match=message):
        _parse(document)


@pytest.mark.parametrize(
    ("kind", "value", "lower", "upper", "message"),
    [
        ("interval_censored", None, "10.0000000000000001", "10", "strictly ordered at decimal precision"),
        ("left_censored", "10.0000000000000001", None, "10", "retained discharge conflicts"),
    ],
)
def test_censor_validation_precedes_float_rounding(
    kind: str, value: str | None, lower: str | None, upper: str, message: str
) -> None:
    document = _document()
    document["plotting"] = None
    _records(document, "annual")[0].update(kind=kind, value=value, lower=lower, upper=upper)
    with pytest.raises(ValueError, match=message):
        _parse(document)


def test_unknown_source_keys_and_duplicate_json_refused() -> None:
    document = _document()
    _records(document, "annual")[0]["source_flag"] = 6
    with pytest.raises(ValueError, match="keys must match"):
        _parse(document)
    raw = SOURCE.read_bytes().replace(b'"year":2000', b'"year":2000,"year":2000', 1)
    with pytest.raises(ValueError, match="duplicate"):
        parse_exposure_source(raw, sha256(raw).hexdigest())


def test_unmeasured_exceedances_admitted_to_likelihood_not_plotting() -> None:
    document = _document()
    history = _records(document, "historical_periods")[0]
    history.update(count_at_or_below=2, count_above=1)
    with pytest.raises(ValueError, match="measured exceedances"):
        _parse(document)
    document["plotting"] = None
    source = _parse(document)
    assert source.positions is None
    assert source.evidence.historical_periods[0].unmeasured_exceedances == 1
    assert source.declared_year_count == 10


def test_missing_excluded_rows_retained_without_likelihood() -> None:
    document = _document()
    document["plotting"] = None
    rows = _records(document, "annual")
    rows.extend(
        (
            {
                "id": "missing",
                "year": 2004,
                "kind": "missing",
                "value": None,
                "lower": None,
                "upper": None,
                "reason": None,
            },
            {
                "id": "excluded",
                "year": 2005,
                "kind": "excluded",
                "value": "0.000",
                "lower": None,
                "upper": None,
                "reason": "synthetic exclusion",
            },
        )
    )
    source = _parse(document)
    assert source.declared_year_count == 12
    assert source.informative_year_count == 10
    assert str(source.observations[5].value) == "0.000"
    terms = _model(source).evaluate((0.1,)).terms
    assert [term.included for term in terms[4:6]] == [False, False]
    assert [term.log_value for term in terms[4:6]] == [0.0, 0.0]
    assert source.term_identities[4:6] == ("missing", "excluded")


def test_systematic_threshold_plot_and_decimal_rank_before_float_conversion() -> None:
    document = _document()
    rows = _records(document, "annual")
    rows[0]["value"] = "13.00000000000000001"
    rows[1]["value"] = "13.00000000000000002"
    for row in rows[2:]:
        row.update(kind="left_censored", value=None, upper="10.00")
    document.update(
        groups=[],
        historical_periods=[],
        plotting={
            "monitored_kind": "systematic",
            "threshold": "10.00",
            "monitored_years": [2000, 2001, 2002, 2003],
            "gauged_years": [],
        },
    )
    parsed = _parse(document)
    assert parsed.positions is not None
    assert [p.observation.year for p in parsed.positions] == [2001, 2000]
    assert [p.aep for p in parsed.positions] == [Fraction(3, 22), Fraction(4, 11)]
    first, second = parsed.positions
    assert first.observation.value is not None
    assert second.observation.value is not None
    assert first.observation.value > second.observation.value
    assert float(first.observation.value) == float(second.observation.value)


def _litres_document() -> dict[str, object]:
    converted = _document()
    converted["discharge_unit"] = "L/s"
    for row in _records(converted, "annual"):
        row["value"] = str(Decimal(cast(str, row["value"])) * 1000)
    for group in _records(converted, "groups"):
        group["threshold"] = "10000.00"
    history = _records(converted, "historical_periods")[0]
    history["threshold"] = "10000.00"
    _records(history, "known_exceedances")[0]["value"] = "15000.00"
    cast(dict[str, object], converted["plotting"])["threshold"] = "10000.00"
    return converted


def test_labelled_count_equivalence_and_unit_jacobian() -> None:
    document = _document()
    document["plotting"] = None
    _records(document, "groups")[0].update(exposure="systematic", count_at_or_below=1, count_above=1)
    counted = _model(_parse(document))
    labelled = _document()
    labelled.update(groups=[], plotting=None)
    for year, kind, lower, upper in ((1994, "right_censored", "10.00", None), (1995, "left_censored", None, "10.00")):
        _records(labelled, "annual").append(
            {
                "id": f"label-{year}",
                "year": year,
                "kind": kind,
                "value": None,
                "lower": lower,
                "upper": upper,
                "reason": None,
            }
        )
    other = _model(_parse(labelled))
    for mu in (-0.8, 0.0, 0.7):
        assert isclose(counted.log_likelihood((mu,)) - other.log_likelihood((mu,)), log(2), abs_tol=1e-12)

    converted = _litres_document()
    original = _parse(_document())
    scaled = _parse(converted)
    assert original.positions is not None
    assert scaled.positions is not None
    assert [p.aep for p in original.positions] == [p.aep for p in scaled.positions]
    for mu in (-0.8, 0.0, 0.7):
        normal = NormalDist(mu, 1)
        reference = 5 * log(normal.cdf(0.0)) + sum(log(normal.pdf(log(q / 10)) / q) for q in (13, 8, 6, 3, 15))
        assert isclose(_model(original).log_likelihood((mu,)), reference, abs_tol=1e-12)
        assert isclose(_model(scaled, 10000).log_likelihood((mu,)), reference - 5 * log(1000), abs_tol=1e-12)


def test_explicit_source_scale_preserves_fit_and_plotted_flows(tmp_path: Path) -> None:
    document = _litres_document()
    document.update(source_discharge_unit="L/s", discharge_unit="m3/s")
    source = tmp_path / "litres.json"
    source.write_bytes(json.dumps(document).encode())
    digest = sha256(source.read_bytes()).hexdigest()
    inspection = inspect_source(source.read_bytes())
    assert inspection["source_discharge_unit"] == "L/s"
    assert inspection["discharge_unit"] == "m3/s"
    assert [period["threshold"] for period in _records(inspection, "periods")] == [10, 10]
    config = cast(dict[str, object], json.loads(SETTINGS.read_bytes()))
    config["source_sha256"] = digest
    settings = tmp_path / "settings.json"
    settings.write_bytes(json.dumps(config).encode())
    original, converted = tmp_path / "canonical", tmp_path / "converted"
    for data, options, output in ((SOURCE, SETTINGS, original), (source, settings, converted)):
        args = ["--ams", str(data), "--settings", str(options), "--frequency-report"]
        assert main(["validate", *args]) == 0
        assert main(["fit", *args, "--output", str(output)]) == 0
    assert (converted / "source-exposure.json").read_bytes() == source.read_bytes()
    assert (converted / "source-settings.json").read_bytes() == settings.read_bytes()
    expected = cast(dict[str, object], json.loads((original / "results.json").read_bytes()))
    actual = cast(dict[str, object], json.loads((converted / "results.json").read_bytes()))
    recorded = cast(dict[str, object], actual["settings"])
    assert recorded["source_sha256"] == digest
    assert recorded["source_discharge_unit"] == "L/s"
    assert recorded["discharge_unit"] == "m3/s"
    for field in ("parameters", "results", "diagnostics"):
        assert actual[field] == expected[field]
    with (converted / "exposure-positions.csv").open(encoding="utf-8", newline="") as stream:
        positions = list(csv.DictReader(stream))
        assert [Decimal(row["effective_decimal_discharge"]) for row in positions] == [15, 13, 8, 6, 3]
        assert {row["unit"] for row in positions} == {"m3/s"}
    for directory in (original, converted):
        with (directory / "frequency-coordinates.csv").open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream))
        assert [float(row["discharge"]) for row in rows[:5]] == [15, 13, 8, 6, 3]

    assert _records(compare_reports([converted, converted]), "reports")[0]["snapshot_status"] == "verified"
    recorded["source_discharge_unit"] = "m3/s"
    for change in ("changed", "missing"):
        if change == "missing":
            del recorded["source_discharge_unit"]
        (converted / "results.json").write_text(json.dumps(actual), encoding="utf-8")
        with pytest.raises(ValueError, match="source_discharge_unit"):
            compare_reports([converted, converted])


@pytest.mark.parametrize("label", ["AEP", "ey", " ARI ", "%", "dimensionless"])
def test_frequency_labels_are_not_discharge_units(label: str) -> None:
    with pytest.raises(ValueError, match="physical flow unit"):
        _parse({**_document(), "discharge_unit": label})


@pytest.mark.parametrize("unit", ["m3/s", "m³/s", "m^3/s", "cumec", "cumecs"])
def test_explicit_reverse_scale_preserves_decimal_ranks_and_censor_bounds(unit: str) -> None:
    document = _document()
    document.update(
        source_discharge_unit=unit,
        discharge_unit="L/s",
        groups=[],
        historical_periods=[],
        plotting={"method": "systematic_censor_rank_bounds"},
    )
    first, second, left, interval = _records(document, "annual")
    first["value"] = "13.000000000000000000000000000001"
    second["value"] = "13.000000000000000000000000000002"
    left.update(kind="left_censored", value=None, upper="7")
    interval.update(kind="interval_censored", value=None, lower="8", upper="12")
    source = _parse(document)
    assert source.observations[0].value == Decimal("13000.000000000000000000000000001")
    assert source.observations[1].value == Decimal("13000.000000000000000000000000002")
    annual = source.evidence.series.annual
    assert annual[2].upper_bound == 7000
    assert (annual[3].lower_bound, annual[3].upper_bound) == (8000, 12000)
    assert [(row.rank_min, row.rank_max) for row in source.censor_rank_bounds[:2]] == [(2, 2), (1, 1)]


@pytest.mark.parametrize("unit", [None, "", "mm", "AEP", "mL/s", "ML/s", 1000])
def test_explicit_source_unit_must_name_a_supported_flow_scale(unit: object) -> None:
    with pytest.raises((TypeError, ValueError)):
        _parse({**_document(), "source_discharge_unit": unit})


def test_source_scale_requires_an_effective_flow_unit() -> None:
    document = _document()
    document["source_discharge_unit"] = "L/s"
    del document["discharge_unit"]
    with pytest.raises(ValueError, match="discharge_unit"):
        _parse(document)
    document["discharge_unit"] = "years"
    with pytest.raises(ValueError, match=r"unit|flow"):
        _parse(document)


@pytest.mark.parametrize(("source", "effective", "value"), [("L/s", "m^3/s", "5e-324"), ("m3/s", "L/s", "1e308")])
def test_converted_discharges_must_remain_representable(source: str, effective: str, value: str) -> None:
    document = _document()
    document.update(source_discharge_unit=source, discharge_unit=effective, plotting=None)
    _records(document, "annual")[0]["value"] = value
    with pytest.raises(ValueError, match=r"representable|finite|range"):
        _parse(document)


def test_installed_numeric_and_frequency_bundle(tmp_path: Path) -> None:
    plain, plotted = tmp_path / "plain", tmp_path / "plot"
    args = ["fit", "--ams", str(SOURCE), "--settings", str(SETTINGS), "--output"]
    assert main([*args, str(plain)]) == 0
    assert main([*args, str(plotted), "--frequency-report"]) == 0
    for path in plain.iterdir():
        assert path.read_bytes() == (plotted / path.name).read_bytes()
    assert (plain / "source-exposure.json").read_bytes() == SOURCE.read_bytes()
    assert (plain / "source-settings.json").read_bytes() == SETTINGS.read_bytes()
    document = cast(dict[str, object], json.loads((plain / "results.json").read_text(encoding="utf-8")))
    canonical = _records(document, "results")
    parameters = _records(document, "parameters")
    recorded = cast(dict[str, object], document["settings"])
    requested = cast(dict[str, object], json.loads(SETTINGS.read_bytes()))["outputs"]
    outputs = cast(dict[str, object], requested)
    assert "outputs" not in recorded
    for key in ("non_exceedance_probabilities", "discharges"):
        values = cast(list[float], outputs[key])
        assert recorded[key] == json.dumps([float(value) for value in values], separators=(",", ":"))
    assert recorded["interval_mass"] == outputs["interval_mass"]
    assert [d["name"] for d in _records(document, "diagnostics")] == [
        "importance_draw_count",
        "importance_effective_sample_size",
        "importance_largest_weight",
        "importance_zero_weight_count",
    ]
    aep = next(row for row in canonical if row["meaning"] == "expected_annual_exceedance_probability")
    assert isclose(
        cast(float, parameters[0]["mean"]),
        -0.6057014075048656,
        rel_tol=0,
        abs_tol=6 * sqrt(0.16587273200710628 / 1600),
    )
    assert isclose(
        cast(float, aep["value"]),
        0.2835482191623322,
        rel_tol=0,
        abs_tol=6 * sqrt(0.017342495239835436 / 1600),
    )
    assert all(row["precision_state"] == "not_assessed" for row in canonical)
    with (plotted / "exposure-positions.csv").open(encoding="utf-8", newline="") as stream:
        positions = list(csv.DictReader(stream))
    assert [Fraction(int(p["AEP_numerator"]), int(p["AEP_denominator"])) for p in positions] == [
        Fraction(3, 55),
        Fraction(8, 55),
        Fraction(7, 20),
        Fraction(3, 5),
        Fraction(17, 20),
    ]
    assert positions[0]["source_id"] == "historical-1991"
    assert positions[0]["original_decimal_discharge"] == "15.00"
    with (plotted / "frequency-coordinates.csv").open(encoding="utf-8", newline="") as stream:
        coordinates = list(csv.DictReader(stream))
    assert len(coordinates) == 5 + 18
    svg = (plotted / "frequency.svg").read_text(encoding="utf-8")
    html = (plotted / "report.html").read_text(encoding="utf-8")
    assert svg.count('data-series="observed"') == 5
    assert "Observed single-threshold positions" in svg
    assert "10 declared years" in html
    assert "5 measured peak markers" in html
    for plotted_row, position in zip(coordinates[:5], positions, strict=True):
        assert plotted_row["source_index"] == position["source_index"]
        assert plotted_row["stratum_rank"] == position["stratum_rank"]
        assert float(plotted_row["AEP"]) == float(
            Fraction(int(position["AEP_numerator"]), int(position["AEP_denominator"]))
        )
        assert f'cx="{plotted_row["svg_x"]}" cy="{plotted_row["svg_y"]}"' in svg
    for row in coordinates[5:]:
        source = canonical[int(row["result_row"]) - 1]
        assert row["meaning"] == source["meaning"]
        assert float(row["discharge"]) == source["value"]
        assert float(row["AEP"]) == source["input_annual_exceedance_probability"]
        assert row["precision_state"] == source["precision_state"] == "not_assessed"


def test_estimated_scale_installed_plot_and_numeric_identity(tmp_path: Path) -> None:
    settings = EXAMPLES / "classified-exposure-estimated-settings.json"
    plain, plotted = tmp_path / "estimated-plain", tmp_path / "estimated-plot"
    args = ["fit", "--ams", str(SOURCE), "--settings", str(settings), "--output"]
    assert main([*args, str(plain)]) == 0
    assert main([*args, str(plotted), "--frequency-report"]) == 0
    for path in plain.iterdir():
        assert path.read_bytes() == (plotted / path.name).read_bytes()
    assert (plain / "source-exposure.json").read_bytes() == SOURCE.read_bytes()
    assert (plain / "source-settings.json").read_bytes() == settings.read_bytes()
    document = cast(dict[str, object], json.loads((plain / "results.json").read_text(encoding="utf-8")))
    parameters = _records(document, "parameters")
    rows = _records(document, "results")
    aep = next(row for row in rows if row["meaning"] == "expected_annual_exceedance_probability")
    observed = (cast(float, parameters[0]["mean"]), cast(float, parameters[1]["mean"]), cast(float, aep["value"]))
    for actual, expected, variance in zip(
        observed,
        (-0.5048360632167747, -0.29919208549717746, 0.2587808893583806),
        (0.15241915901800762, 0.2605825550267011, 0.03143004602824103),
        strict=True,
    ):
        assert isclose(actual, expected, rel_tol=0, abs_tol=6 * sqrt(variance / 3200))
    assert all(row["precision_state"] == "not_assessed" for row in rows)
    means = [row for row in rows if row["meaning"] == "posterior_mean_quantile"]
    assert [row["input_non_exceedance_probability"] for row in means] == [0.2, 0.5]
    assert (plotted / "exposure-positions.csv").is_file()
    svg = (plotted / "frequency.svg").read_text(encoding="utf-8")
    assert svg.count('data-series="observed"') == 5
    assert "estimated log SD" in svg


@pytest.mark.parametrize("case", ["prior", "proposal", "precision"])
def test_estimated_scale_installed_refuses_unadmitted_settings(tmp_path: Path, case: str) -> None:
    template = EXAMPLES / "classified-exposure-estimated-settings.json"
    document = cast(dict[str, object], json.loads(template.read_bytes()))
    if case == "precision":
        document["precision"] = {"mode": "fixed_budget_reference/1"}
    else:
        cast(dict[str, object], document[case])["coordinates"] = ["lognormal.mean_loge_flow"]
    settings = tmp_path / "settings.json"
    settings.write_text(json.dumps(document), encoding="utf-8")
    output = tmp_path / "refused"
    with pytest.raises(SystemExit) as error:
        main(["fit", "--ams", str(SOURCE), "--settings", str(settings), "--output", str(output)])
    assert error.value.code == 2
    assert not output.exists()


def test_estimated_scale_mixed_source_and_plot_refusal(tmp_path: Path) -> None:
    def flow(log_flow: float) -> str:
        return str(2 * exp(log_flow))

    document = _document()
    document.update(
        plotting=None,
        annual=[
            {
                "id": identity,
                "year": year,
                "kind": kind,
                "value": value,
                "lower": lower,
                "upper": upper,
                "reason": reason,
            }
            for identity, year, kind, value, lower, upper, reason in (
                ("exact", 2000, "exact", flow(0.2), None, None, None),
                ("left", 2001, "left_censored", None, None, flow(-0.1), None),
                ("right", 2002, "right_censored", None, flow(0.4), None, None),
                ("interval", 2003, "interval_censored", None, flow(-0.6), flow(0.6), None),
                ("missing", 2004, "missing", None, None, None, None),
                ("excluded", 2005, "excluded", "0.000", None, None, "synthetic exclusion"),
            )
        ],
        groups=[
            {
                "id": "group",
                "exposure": "systematic",
                "start_year": 1990,
                "end_year": 1992,
                "threshold": flow(0.1),
                "count_at_or_below": 2,
                "count_above": 1,
            }
        ],
        historical_periods=[
            {
                "id": "historical",
                "start_year": 1980,
                "end_year": 1983,
                "threshold": flow(0.2),
                "known_exceedances": [{"id": "known", "year": 1981, "value": flow(0.9)}],
                "remaining_years": [1980, 1982, 1983],
                "count_at_or_below": 2,
                "count_above": 1,
            }
        ],
    )
    raw = json.dumps(document).encode("utf-8")
    source = tmp_path / "mixed.json"
    source.write_bytes(raw)
    parsed = parse_exposure_source(raw, sha256(raw).hexdigest())
    assert parsed.declared_year_count == 13
    assert parsed.informative_year_count == 11
    assert parsed.positions is None
    assert parsed.term_identities == (
        "exact",
        "left",
        "right",
        "interval",
        "missing",
        "excluded",
        "group",
        "historical",
    )
    template = EXAMPLES / "classified-exposure-estimated-settings.json"
    config = cast(dict[str, object], json.loads(template.read_bytes()))
    config.update(
        source_sha256=sha256(raw).hexdigest(),
        reference_discharge=2.0,
        outputs={"non_exceedance_probabilities": [0.5], "discharges": [float(flow(0.5))], "interval_mass": 0.9},
    )
    settings = tmp_path / "mixed-settings.json"
    settings.write_text(json.dumps(config), encoding="utf-8")
    plain, refused = tmp_path / "mixed", tmp_path / "refused-plot"
    args = ["fit", "--ams", str(source), "--settings", str(settings), "--output"]
    assert main([*args, str(plain)]) == 0
    assert (plain / "source-exposure.json").read_bytes() == raw
    assert (plain / "source-settings.json").read_bytes() == settings.read_bytes()
    result = cast(dict[str, object], json.loads((plain / "results.json").read_bytes()))
    aep = next(row for row in _records(result, "results") if row["meaning"] == "expected_annual_exceedance_probability")
    assert isclose(
        cast(float, aep["value"]), 0.3162600861855383, rel_tol=0, abs_tol=6 * sqrt(0.018581515924789318 / 3200)
    )
    with patch("ffa_methods.bayesian_exposure_workflow.execute_exposure_lognormal_posterior") as sampler:
        with pytest.raises(SystemExit) as error:
            main([*args, str(refused), "--frequency-report"])
        sampler.assert_not_called()
    assert error.value.code == 2
    assert not refused.exists()
