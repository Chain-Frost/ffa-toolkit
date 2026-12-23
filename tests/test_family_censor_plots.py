"""Systematic rank bounds for classified GEV, LP3, Gumbel and fixed GP exposure."""

import csv
import json
from hashlib import sha256
from math import isclose, log10
from pathlib import Path
from typing import cast
from unittest.mock import patch

import pytest

from ffa_methods.bayesian_workflow import calculate_bayesian
from ffa_methods.cli import main
from ffa_methods.reporting import write_report_bundle

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
SOURCE = EXAMPLES / "classified-informative-ranks.json"


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def _check_observations(folder: Path, family: str, coordinates: list[dict[str, str]]) -> None:
    source = _rows(folder / "censor-rank-bounds.csv")
    # The right-censored value outranks both readings. The left-censor can
    # straddle 6 but cannot beat the earlier exact 8, even in a tie.
    assert [(r["AEP_min"], r["AEP_max"]) for r in source] == [
        ("", ""),
        ("13/21", "6/7"),
        ("", ""),
        ("8/21", "8/21"),
        ("13/21", "6/7"),
        ("1/7", "1/7"),
    ]
    assert [r["source_id"] for r in source] == [f"annual-{y}" for y in range(2000, 2006)]
    assert source[2]["observed_discharge"] == "999.00"
    for omitted in source[0], source[2]:
        assert all(not v for k, v in omitted.items() if k.startswith(("rank_", "AEP_", "F_", "svg_")))
    exact = [row for row in coordinates if row["series"] == "observed"]
    assert [(r["source_index"], r["year"], r["descending_rank"]) for r in exact] == [("4", "2003", "2")]
    left, right = source[4:]
    assert left["observed_discharge"] == left["censor_lower"] == right["censor_upper"] == right["svg_y_upper"] == ""
    assert left["censor_upper"] == "8.00"
    assert right["censor_lower"] == "10.00"
    assert isclose(float(left["svg_x_at_AEP_min"]), 110 - 850 * log10(13 / 21), abs_tol=1e-10)
    assert isclose(float(left["svg_x_at_AEP_max"]), 110 - 850 * log10(6 / 7), abs_tol=1e-10)
    magnitude = max(10.0, *(float(r["discharge"]) for r in coordinates))
    inset = 0.1 if family in ("gev", "gumbel") else 0.0
    expected_y = 445 - 390 * (8 / magnitude + inset) / (1.1 + inset)
    assert isclose(float(left["svg_y_upper"]), expected_y, abs_tol=1e-10)
    svg = (folder / "frequency.svg").read_text(encoding="utf-8")
    html = (folder / "report.html").read_text(encoding="utf-8")
    assert "Ranks conditional on 4 of 6 years" in svg
    assert "n = 4 informative years" in html
    assert svg.count('data-series="censor-rank-bound"') == 3
    assert f"V{float(right['svg_y_lower']) - 18}" in svg
    if family in ("gev", "gumbel"):
        label = (
            "Systematic GEV Bayesian fit, fixed EVT xi=0.12"
            if family == "gev"
            else "Gumbel Bayesian fit, estimated location and log-scale"
        )
        assert label in svg
        assert left["svg_y_lower"] == ""
        assert f"V{float(left['svg_y_upper']) + 18}" in svg
        assert "Down arrows indicate no supplied lower bound" in html
        assert "lies above zero" not in html
    elif family == "gp":
        assert "GP Bayesian annual maxima (not POT), fixed location=1.0, EVT xi=0.2" in svg
        assert isclose(float(left["svg_y_lower"]), 445 - 390 / (1.1 * magnitude), abs_tol=1e-10)
        assert "lies above the fixed GP location 1.0 m3/s" in html
    else:
        assert "Systematic Log-Pearson III Bayesian fit, fixed log-flow skew=0.2" in svg
        assert float(left["svg_y_lower"]) == 445
        assert "No zero flow is inferred" in html


@pytest.mark.parametrize("family", ["gev", "lp3", "gp", "gumbel"])
def test_family_rank_envelopes_preserve_source_and_numerical_results(tmp_path: Path, family: str) -> None:
    source = SOURCE.read_bytes()
    config = (EXAMPLES / f"classified-informative-ranks-{family}.json").read_bytes()
    result, settings = calculate_bayesian(source, config, json.loads(config), frequency_report=True)
    if family in ("gev", "lp3"):
        assert settings["systematic_censor_rank_plot_admitted"] is True
        assert settings["single_threshold_plot_admitted"] is False
    plain, plotted = tmp_path / "plain", tmp_path / "plot"
    for path in plain, plotted:
        write_report_bundle(
            result, path, settings=settings, source_inputs=(source, config), frequency_report=path == plotted
        )
    for file in plain.iterdir():
        assert file.read_bytes() == (plotted / file.name).read_bytes()
    assert (plotted / "source-exposure.json").read_bytes() == source
    assert (plotted / "source-settings.json").read_bytes() == config
    assert not (plotted / "exposure-positions.csv").exists()
    coordinates = _rows(plotted / "frequency-coordinates.csv")
    _check_observations(plotted, family, coordinates)
    canonical = cast(list[dict[str, object]], json.loads((plotted / "results.json").read_bytes())["results"])
    model = [r for r in coordinates if r["series"] != "observed"]
    assert len(model) == (11 if family == "lp3" else 12)
    means = [float(r["F"]) for r in model if r["meaning"] == "posterior_mean_quantile"]
    assert means == ([0.5] if family == "lp3" else [0.5, 0.9])
    for row in model:
        numerical = canonical[int(row["result_row"]) - 1]
        assert row["meaning"] == numerical["meaning"]
        assert float(row["discharge"]) == numerical["value"]
        assert float(row["AEP"]) == numerical["input_annual_exceedance_probability"]
        assert row["precision_state"] == numerical["precision_state"] == "not_assessed"
    for overrides in (
        {"fixed_shape": 0.45},
        {"reference_discharge": 2.0},
        *(
            ({"systematic_censor_rank_plot_admitted": False}, {"single_threshold_plot_admitted": True})
            if family in ("gev", "lp3")
            else ({"fixed_location": 2.0},)
        ),
        {"informative_year_count": 6},
        {"source": "unrelated source"},
    ):
        with pytest.raises(ValueError, match="historical or systematic"):
            write_report_bundle(
                result,
                tmp_path / "bad",
                settings={**settings, **overrides},
                source_inputs=(source, config),
                frequency_report=True,
            )
        assert not (tmp_path / "bad").exists()


@pytest.mark.parametrize("family", ["gev", "lp3", "gumbel", "gp"])
def test_complete_censor_intervals_bound_ties(tmp_path: Path, family: str) -> None:
    source = EXAMPLES / "classified-censor-ranks.json"
    template = EXAMPLES / f"classified-history-{family}-single.json"
    if family in ("gp", "gumbel"):
        template = EXAMPLES / f"classified-exposure-{family}-settings.json"
    config = cast(dict[str, object], json.loads(template.read_bytes()))
    config["source_sha256"] = sha256(source.read_bytes()).hexdigest()
    # Exercise moving upper endpoints and signed outputs without altering the rank population.
    if family in ("gev", "gp"):
        config["fixed_shape"] = -0.2
    if family in ("gev", "gumbel"):
        cast(dict[str, object], config["outputs"])["non_exceedance_probabilities"] = [
            0.01,
            0.5,
            0.9,
        ]
    settings = tmp_path / "settings.json"
    settings.write_text(json.dumps(config), encoding="utf-8")
    target = tmp_path / "plot"
    assert (
        main(["fit", "--ams", str(source), "--settings", str(settings), "--output", str(target), "--frequency-report"])
        == 0
    )
    rows = _rows(target / "censor-rank-bounds.csv")
    assert [(int(r["rank_min"]), int(r["rank_max"])) for r in rows] == [(6, 6), (2, 4), (3, 5), (1, 3), (1, 5), (1, 5)]
    assert rows[-1]["censor_lower"] == "8.00"
    assert rows[-1]["censor_upper"] == "11.00"
    if family in ("gev", "gumbel"):
        svg = (target / "frequency.svg").read_text(encoding="utf-8")
        assert "Negative model discharges are nonphysical." in svg
        assert any(float(r["discharge"]) < 0 for r in _rows(target / "frequency-coordinates.csv"))


@pytest.mark.parametrize("family", ["gev", "lp3", "gp", "gumbel"])
def test_invalid_family_graphics_refused_before_sampling(family: str) -> None:
    template = EXAMPLES / f"classified-informative-ranks-{family}.json"
    settings = cast(dict[str, object], json.loads(template.read_bytes()))
    executor = (
        "bayesian_systematic_workflow.execute_additional_posterior"
        if family in ("gp", "gumbel")
        else "bayesian_exposure_workflow.execute_exposure_family_posterior"
    )
    with patch(f"ffa_methods.{executor}", side_effect=AssertionError("sampled")) as sampler:
        for plot, error in (
            (None, "known-year historical"),
            ({"method": "systematic_censor_rank_bounds"}, "informative_years"),
        ):
            doc = cast(dict[str, object], json.loads(SOURCE.read_bytes()))
            doc["plotting"] = plot
            raw = json.dumps(doc).encode()
            values = {**settings, "source_sha256": sha256(raw).hexdigest()}
            with pytest.raises(ValueError, match=error):
                calculate_bayesian(raw, json.dumps(values).encode(), values, frequency_report=True)
        cast(dict[str, object], settings["outputs"])["non_exceedance_probabilities"] = []
        with pytest.raises(ValueError, match="design quantile"):
            calculate_bayesian(SOURCE.read_bytes(), json.dumps(settings).encode(), settings, frequency_report=True)
        sampler.assert_not_called()


@pytest.mark.parametrize("limit", ["0.99", "1.00"])
def test_gp_plot_refuses_uninformative_lower_censor_and_threshold_before_sampling(limit: str) -> None:
    # These sources can enter a likelihood. None of the annual maxima
    # can be below the proposed surveillance threshold or lower censor.
    censor = json.loads(SOURCE.read_bytes())
    censor["annual"][-1]["lower"] = limit
    history = json.loads((EXAMPLES / "classified-exposure.json").read_bytes())
    history["groups"] = []
    history["historical_periods"][0].update(
        start_year=1991, end_year=1991, threshold=limit, count_at_or_below=0, remaining_years=[]
    )
    history["plotting"].update(monitored_years=[1991], threshold=limit)
    config: dict[str, object] = json.loads((EXAMPLES / "classified-exposure-gp-settings.json").read_bytes())
    with patch(
        "ffa_methods.bayesian_systematic_workflow.execute_additional_posterior", side_effect=AssertionError("sampled")
    ):
        for doc, reason in ((history, "GP plotting thresholds"), (censor, "supplied censor bounds")):
            raw = json.dumps(doc).encode()
            values = {**config, "source_sha256": sha256(raw).hexdigest()}
            with pytest.raises(ValueError, match=reason):
                calculate_bayesian(raw, json.dumps(values).encode(), values, frequency_report=True)


def test_unresolved_gumbel_tail_creates_no_partial_plot(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    source = EXAMPLES / "classified-censor-ranks.json"
    settings = json.loads((EXAMPLES / "classified-exposure-gumbel-settings.json").read_bytes())
    settings["source_sha256"] = sha256(source.read_bytes()).hexdigest()
    settings["outputs"]["non_exceedance_probabilities"] = [0.001, 0.5, 0.9]
    path, destination = tmp_path / "settings.json", tmp_path / "plot"
    path.write_bytes(json.dumps(settings).encode())
    with pytest.raises(SystemExit) as stop:
        main(["fit", "--ams", str(source), "--settings", str(path), "--output", str(destination), "--frequency-report"])
    assert stop.value.code == 2
    assert "unresolved interior family probability" in capsys.readouterr().err
    assert not destination.exists()
