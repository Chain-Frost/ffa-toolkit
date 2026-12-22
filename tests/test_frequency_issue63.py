"""Exact-record regional and scale-only reports reuse the existing numerical outputs."""

import csv
import json
from dataclasses import replace
from hashlib import sha256
from html import escape
from math import ceil, isclose, log10
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.cli import main
from ffa_methods.contracts import AnalysisResult
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.frequency_quantiles import BAYESIAN_SERIES, POSTERIOR_LIMIT, bayesian_quantile_rows
from ffa_methods.reporting import report_document, write_report_bundle

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"


def _example(kind: str) -> tuple[Path, Path]:
    if kind == "regional":
        return EXAMPLES / "bayesian-regional-exact-ams.csv", EXAMPLES / "bayesian-regional-exact-settings.json"
    return EXAMPLES / "bayesian-fixed-shape-ams.csv", EXAMPLES / f"bayesian-scale-only-{kind}.json"


def _rows(document: dict[str, object]) -> list[dict[str, object]]:
    return cast(list[dict[str, object]], document["results"])


def _check_pixel_coordinates(rows: list[dict[str, str]], svg: str) -> None:
    # Independently apply the published -log10(AEP) axis and linear discharge axis.
    decades = max(1, ceil(-log10(min(float(row["AEP"]) for row in rows))))
    low = min(0.0, *(float(row["discharge"]) for row in rows))
    high = max(float(row["discharge"]) for row in rows)
    for row in rows:
        x = 110 + 850 * (-log10(float(row["AEP"])) / decades)
        y = 445 - 390 * ((float(row["discharge"]) - low) / (high - low))
        assert isclose(float(row["svg_x"]), x, rel_tol=0.0, abs_tol=1e-10)
        assert isclose(float(row["svg_y"]), y, rel_tol=0.0, abs_tol=1e-10)
        assert f'cx="{row["svg_x"]}" cy="{row["svg_y"]}"' in svg


def _check_model_rows(model: list[dict[str, str]], canonical: list[dict[str, object]], svg: str, kind: str) -> None:
    meanings = {meaning.value for meaning in (*BAYESIAN_SERIES, POSTERIOR_LIMIT)}
    expected_indices = [i for i, row in enumerate(canonical, start=1) if row["meaning"] in meanings]
    assert sorted(int(row["result_row"]) for row in model) == expected_indices
    for row in model:
        point = canonical[int(row["result_row"]) - 1]
        assert row["meaning"] == point["meaning"]
        assert float(row["discharge"]) == point["value"]
        assert float(row["F"]) == point["input_non_exceedance_probability"]
        assert float(row["AEP"]) == point["input_annual_exceedance_probability"]
        assert row["unit"] == point["unit"]
        assert row["precision_state"] == point["precision_state"] == "not_assessed"
        assert f'data-result-row="{row["result_row"]}"' in svg
        if row["meaning"] == POSTERIOR_LIMIT.value:
            assert float(row["reported_probability_level"]) == point["reported_probability_level"] == 0.9
            assert row["probability_limit_side"] == point["probability_limit_side"]
            assert row["probability_limit_construction"] == point["probability_limit_construction"]
    means = [float(row["F"]) for row in model if row["meaning"] == "posterior_mean_quantile"]
    assert means == ([0.2, 0.9] if kind == "gev" else [0.2])
    assert svg.count('data-interval="posterior_quantile"') == 2


@pytest.mark.parametrize("kind", ["regional", "gev", "lp3"])
def test_issue63_frequency_report_identity(tmp_path: Path, kind: str) -> None:
    ams, settings = _example(kind)
    plain, plotted = tmp_path / "plain", tmp_path / "plotted"
    args = ["fit", "--ams", str(ams), "--settings", str(settings), "--output"]
    assert main([*args, str(plain)]) == 0
    assert main([*args, str(plotted), "--frequency-report"]) == 0
    for path in plain.iterdir():
        assert path.read_bytes() == (plotted / path.name).read_bytes()
    assert (plotted / "source-ams.csv").read_bytes() == ams.read_bytes()
    assert (plotted / "source-settings.json").read_bytes() == settings.read_bytes()
    assert {p.name for p in plotted.iterdir()} - {p.name for p in plain.iterdir()} == {
        "frequency.svg",
        "frequency-coordinates.csv",
        "report.html",
    }
    doc = cast(dict[str, object], json.loads((plotted / "results.json").read_bytes()))
    with (plotted / "frequency-coordinates.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    observed = rows[:3]
    assert [int(row["year"]) for row in observed] == ([2002, 2001, 2000] if kind == "regional" else [2002, 2000, 2001])
    assert [int(row["source_index"]) for row in observed] == ([3, 2, 1] if kind == "regional" else [3, 1, 2])
    assert [float(row["discharge"]) for row in observed] == ([2.0, 1.2, 0.8] if kind == "regional" else [3.5, 3.2, 3.2])
    assert [int(row["descending_rank"]) for row in observed] == [1, 2, 3]
    for row, aep in zip(observed, (3 / 16, 1 / 2, 13 / 16), strict=True):
        assert isclose(float(row["AEP"]), aep, rel_tol=1e-15)
        assert isclose(float(row["F"]), 1 - aep, rel_tol=1e-15)
    svg = (plotted / "frequency.svg").read_text(encoding="utf-8")
    html = (plotted / "report.html").read_text(encoding="utf-8")
    _check_model_rows(rows[3:], _rows(doc), svg, kind)
    _check_pixel_coordinates(rows, svg)
    assert svg.strip() in html
    assert escape((plain / "report.txt").read_text(encoding="utf-8")) in html
    assert "All plotted numerical precision states are unassessed" in svg
    assert "not predictive intervals" in html
    assert "<td>Pointwise posterior quantile limit</td>" in html
    assert f"<td>{POSTERIOR_LIMIT.value}</td>" not in html
    label = {
        "regional": "supplied regional prior, estimated log SD",
        "gev": "fixed location=3.0, fixed EVT xi=-0.2, estimated log-scale",
        "lp3": "fixed log-flow mean=0.5, fixed log-flow skew=1.0, estimated log-scale",
    }[kind]
    assert label in svg
    if kind != "gev":
        assert "Undefined posterior means are omitted" in svg
        assert 'data-series="posterior_mean_quantile" d=' not in svg
    if kind == "regional":
        _check_regional_custody(doc, settings, ams, html)


def _check_regional_custody(doc: dict[str, object], settings: Path, ams: Path, html: str) -> None:
    config = cast(dict[str, object], json.loads(settings.read_bytes()))
    recorded = cast(dict[str, object], doc["settings"])
    assert config["source_sha256"] == sha256(ams.read_bytes()).hexdigest()
    assert json.loads(cast(str, recorded["regional_prior_source"])) == config["prior"]
    assert json.loads(cast(str, recorded["prior_means"])) == [0.0, 0.0]
    assert json.loads(cast(str, recorded["prior_covariance"])) == [[0.16, 0.024], [0.024, 0.0144]]
    assert recorded["reference_discharge"] == 1.0
    assert "Regional prior training-gauge disjointness and provenance are caller assertions" in html


@pytest.fixture(scope="module", params=["regional", "gev", "lp3"])
def case(request: pytest.FixtureRequest) -> tuple[str, AnalysisResult, dict[str, object]]:
    kind = cast(str, request.param)
    ams, settings = _example(kind)
    result, recorded = calculate_from_bytes(ams.read_bytes(), settings.read_bytes())
    return kind, result, recorded


def test_issue63_plot_refuses_identity_mismatch(case: tuple[str, AnalysisResult, dict[str, object]]) -> None:
    kind, result, settings = case
    canonical = _rows(report_document(result, settings=settings))
    changes: list[dict[str, object]] = [
        {"source_format": "classified_systematic_csv"},
        {"source_classification": "historical"},
        {"schema_version": "ffa-shared-rating-lognormal-bayesian/1"},
        {"estimator": "gumbel_bayesian"},
    ]
    if kind == "regional":
        changes.extend(
            [
                {"prior_mode": "supplied"},
                {"source_sha256": "0" * 64},
                {"fixed_log_sd": 0.0},
                {"schema_version": "ffa-lognormal-bayesian/1"},
            ]
        )
    else:
        changes.extend(
            [
                {"fixed_location": None},
                {"fixed_shape": True},
                {"fixed_log_scale": 0.0},
                {"estimator": "lp3_bayesian" if kind == "gev" else "gev_bayesian"},
                {"schema_version": "ffa-fixed-shape-bayesian/1"},
            ]
        )
    for change in changes:
        with pytest.raises(ValueError, match="plot"):
            bayesian_quantile_rows(result, settings={**settings, **change}, unit="m3/s", numerical_rows=canonical)
    wrong = replace(result, provenance=replace(result.provenance, method_version="wrong/1"))
    with pytest.raises(ValueError, match="exact systematic"):
        bayesian_quantile_rows(wrong, settings=settings, unit="m3/s", numerical_rows=canonical)


def test_issue63_plot_refuses_bad_rows(case: tuple[str, AnalysisResult, dict[str, object]]) -> None:
    _, result, settings = case
    canonical = _rows(report_document(result, settings=settings))
    admitted = bayesian_quantile_rows(result, settings=settings, unit="m3/s", numerical_rows=canonical)
    index = admitted[0].index - 1
    for changes, message in (
        ({"value": -123.0}, "canonical numerical report row"),
        ({"precision_state": "assessed"}, "precision must remain unassessed"),
    ):
        altered = [dict(row) for row in canonical]
        altered[index].update(changes)
        with pytest.raises(ValueError, match=message):
            bayesian_quantile_rows(result, settings=settings, unit="m3/s", numerical_rows=altered)
    missing = replace(result, values=(*result.values[:index], *result.values[index + 1 :]))
    with pytest.raises(ValueError, match="incomplete or duplicate"):
        bayesian_quantile_rows(
            missing, settings=settings, unit="m3/s", numerical_rows=[*canonical[:index], *canonical[index + 1 :]]
        )
    duplicate = replace(result, values=(*result.values, result.values[index]))
    with pytest.raises(ValueError, match="incomplete or duplicate"):
        bayesian_quantile_rows(duplicate, settings=settings, unit="m3/s", numerical_rows=[*canonical, canonical[index]])


@pytest.mark.parametrize("kind", ["regional", "gev", "lp3"])
def test_issue63_refused_classified_plot_is_not_published(tmp_path: Path, kind: str) -> None:
    if kind == "regional":
        ams, settings = EXAMPLES / "bayesian-censored-ams.csv", EXAMPLES / "bayesian-regional-settings.json"
    else:
        _, example = _example(kind)
        ams, settings = tmp_path / "classified.csv", tmp_path / "settings.json"
        ams.write_bytes(
            b"Year,Kind,Value,Lower,Upper\n2000,exact,3.2,,\n2001,exact,3.2,,\n2002,exact,3.5,,\n"
            b"2003,left_censored,,,3.4\n"
        )
        config = cast(dict[str, object], json.loads(example.read_bytes()))
        config["source_format"] = "classified_systematic_csv"
        settings.write_text(json.dumps(config), encoding="utf-8")
    plain, refused = tmp_path / "plain", tmp_path / "refused"
    args = ["fit", "--ams", str(ams), "--settings", str(settings), "--output"]
    assert main([*args, str(plain)]) == 0
    with pytest.raises(SystemExit) as exc:
        main([*args, str(refused), "--frequency-report"])
    assert exc.value.code == 2
    assert not refused.exists()
    assert not list(tmp_path.glob(".refused-*"))


def test_scale_only_plot_refuses_missing_year(tmp_path: Path) -> None:
    source, settings = _example("gev")
    ams = tmp_path / "gap.csv"
    ams.write_bytes(source.read_bytes().replace(b"2002,", b"2003,"))
    plain, refused = tmp_path / "plain", tmp_path / "refused"
    args = ["fit", "--ams", str(ams), "--settings", str(settings), "--output"]
    assert main([*args, str(plain)]) == 0
    with pytest.raises(SystemExit) as exc:
        main([*args, str(refused), "--frequency-report"])
    assert exc.value.code == 2
    assert not refused.exists()
    assert not list(tmp_path.glob(".refused-*"))


def test_scale_only_plot_retains_signed_quantiles(tmp_path: Path) -> None:
    ams, example = _example("gev")
    config = cast(dict[str, object], json.loads(example.read_bytes()))
    # Exercise a negative quantile at a probability the predictive inversion can resolve.
    cast(dict[str, object], config["outputs"])["non_exceedance_probabilities"] = [1e-4, 0.9]
    settings = tmp_path / "settings.json"
    settings.write_text(json.dumps(config), encoding="utf-8")
    plotted = tmp_path / "signed"
    args = ["fit", "--ams", str(ams), "--settings", str(settings), "--output", str(plotted)]
    assert main([*args, "--frequency-report"]) == 0
    svg = (plotted / "frequency.svg").read_text(encoding="utf-8")
    with (plotted / "frequency-coordinates.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert any(float(row["discharge"]) < 0.0 for row in rows if row["result_row"])
    assert "Negative model discharges are nonphysical" in svg
    _check_pixel_coordinates(rows, svg)


@pytest.mark.parametrize(
    ("source", "config", "field", "value"),
    [
        ("ordinary-ams.csv", "bayesian-fixed-location-shape-lp3.json", "reference_discharge", 1.0),
        ("ordinary-ams.csv", "bayesian-shape-only-gev.json", "fixed_log_scale", 0.5),
        ("classified-exposure.json", "classified-exposure-regional-fixed-settings.json", "regional_prior_source", "{}"),
    ],
)
def test_plot_rejects_changed_assumption(tmp_path: Path, source: str, config: str, field: str, value: object) -> None:
    raw, original = (EXAMPLES / source).read_bytes(), (EXAMPLES / config).read_bytes()
    result, settings = calculate_from_bytes(raw, original)
    dest = tmp_path / "invalid"
    with pytest.raises(ValueError, match="plot"):
        write_report_bundle(
            result, dest, settings=settings | {field: value}, source_inputs=(raw, original), frequency_report=True
        )
    assert not dest.exists()
