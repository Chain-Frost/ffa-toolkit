"""Systematic rank bounds for fixed-shape, estimated-scale GEV and LP3."""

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
    inset = 0.1 if family == "gev" else 0.0
    expected_y = 445 - 390 * (8 / magnitude + inset) / (1.1 + inset)
    assert isclose(float(left["svg_y_upper"]), expected_y, abs_tol=1e-10)
    svg = (folder / "frequency.svg").read_text(encoding="utf-8")
    html = (folder / "report.html").read_text(encoding="utf-8")
    assert "Ranks conditional on 4 of 6 years" in svg
    assert "n = 4 informative years" in html
    assert svg.count('data-series="censor-rank-bound"') == 3
    assert f"V{float(right['svg_y_lower']) - 18}" in svg
    if family == "gev":
        assert "Systematic GEV Bayesian fit, fixed EVT xi=0.12" in svg
        assert left["svg_y_lower"] == ""
        assert f"V{float(left['svg_y_upper']) + 18}" in svg
        assert "Down arrows indicate no supplied lower bound" in html
        assert "lies above zero" not in html
    else:
        assert "Systematic Log-Pearson III Bayesian fit, fixed log-flow skew=0.2" in svg
        assert float(left["svg_y_lower"]) == 445
        assert "No zero flow is inferred" in html


@pytest.mark.parametrize("family", ["gev", "lp3"])
def test_family_rank_envelopes_preserve_source_and_numerical_results(tmp_path: Path, family: str) -> None:
    source = SOURCE.read_bytes()
    config = (EXAMPLES / f"classified-informative-ranks-{family}.json").read_bytes()
    result, settings = calculate_bayesian(source, config, json.loads(config), frequency_report=True)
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
    assert len(model) == (12 if family == "gev" else 11)
    means = [float(r["F"]) for r in model if r["meaning"] == "posterior_mean_quantile"]
    assert means == ([0.5, 0.9] if family == "gev" else [0.5])
    for row in model:
        numerical = canonical[int(row["result_row"]) - 1]
        assert row["meaning"] == numerical["meaning"]
        assert float(row["discharge"]) == numerical["value"]
        assert float(row["AEP"]) == numerical["input_annual_exceedance_probability"]
        assert row["precision_state"] == numerical["precision_state"] == "not_assessed"
    for overrides in (
        {"fixed_shape": 0.45},
        {"reference_discharge": 2.0},
        {"systematic_censor_rank_plot_admitted": False},
        {"single_threshold_plot_admitted": True},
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


@pytest.mark.parametrize("family", ["gev", "lp3"])
def test_complete_censor_intervals_bound_ties(tmp_path: Path, family: str) -> None:
    source = EXAMPLES / "classified-censor-ranks.json"
    template = EXAMPLES / f"classified-history-{family}-single.json"
    config = cast(dict[str, object], json.loads(template.read_bytes()))
    config["source_sha256"] = sha256(source.read_bytes()).hexdigest()
    # Exercise a signed GEV output without altering the observed rank population.
    if family == "gev":
        config["fixed_shape"] = -0.2
        cast(dict[str, object], config["outputs"])["non_exceedance_probabilities"] = [0.01, 0.5, 0.9]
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
    if family == "gev":
        svg = (target / "frequency.svg").read_text(encoding="utf-8")
        assert "Negative model discharges are nonphysical." in svg
        assert any(float(r["discharge"]) < 0 for r in _rows(target / "frequency-coordinates.csv"))


@pytest.mark.parametrize("family", ["gev", "lp3"])
def test_invalid_family_graphics_refused_before_sampling(family: str) -> None:
    template = EXAMPLES / f"classified-informative-ranks-{family}.json"
    settings = cast(dict[str, object], json.loads(template.read_bytes()))
    with patch(
        "ffa_methods.bayesian_workflow.execute_exposure_family_posterior", side_effect=AssertionError("sampled")
    ) as sampler:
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
