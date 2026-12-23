"""Preflight uses real binders and never optimizes, samples or fits a posterior."""

import json
from hashlib import sha256
from pathlib import Path
from typing import Never
from unittest.mock import patch

import pytest

from ffa_methods import (
    bayesian_exposure_workflow,
    bayesian_rating_workflow,
    bayesian_systematic_workflow,
    bayesian_threshold_workflow,
    systematic_input,
)
from ffa_methods.cli import main
from ffa_methods.deterministic_workflow import calculate_from_bytes, validate_from_bytes
from ffa_methods.report_schema import PlotEligibilityError

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"


@pytest.fixture(autouse=True)
def forbid_inference(monkeypatch: pytest.MonkeyPatch) -> None:
    def unexpected(*_args: object, **_kwargs: object) -> Never:
        pytest.fail("preflight invoked posterior inference")

    operations = {
        bayesian_systematic_workflow: (
            "build_curvature_proposal",
            "independent_importance_sample",
            "execute_shape_posterior",
            "execute_additional_posterior",
            "execute_estimated_scale_posterior",
            "execute_fixed_family_posterior",
        ),
        bayesian_exposure_workflow: ("execute_exposure_lognormal_posterior", "execute_exposure_family_posterior"),
        bayesian_rating_workflow: ("execute_shared_rating_posterior", "execute_shared_rating_exposure_posterior"),
        bayesian_threshold_workflow: ("execute_zero_threshold_posterior",),
    }
    for module, executors in operations.items():
        for operation in executors:
            monkeypatch.setattr(module, operation, unexpected)
    monkeypatch.setattr(bayesian_systematic_workflow.FlatLognormalPosterior, "fit", unexpected)


@pytest.mark.parametrize(
    ("source", "settings", "declared", "informative"),
    [
        ("bayesian-fixed-ams.csv", "bayesian-fixed-settings", 3, 3),
        ("bayesian-flat-ams.csv", "bayesian-flat-estimated", 5, 5),
        ("bayesian-shape-ams.csv", "bayesian-shape-settings", 7, 5),
        ("bayesian-additional-ams.csv", "bayesian-gumbel-settings", 7, 5),
        ("bayesian-fixed-shape-ams.csv", "bayesian-fixed-shape-gev-estimated", 3, 3),
        ("bayesian-fixed-shape-ams.csv", "bayesian-fixed-shape-gev-fixed", 3, 3),
        ("classified-exposure.json", "classified-exposure-settings", 10, 10),
        ("classified-exposure-gev.json", "classified-exposure-gev-settings", 13, 11),
        ("bayesian-shared-rating-ams.csv", "bayesian-shared-rating-settings", 3, 3),
        ("classified-exposure-shared-rating.json", "classified-exposure-shared-rating-pooled", 8, 7),
        ("bayesian-positive-threshold-ams.csv", "bayesian-positive-threshold-ln-settings", 7, 5),
        ("marked-history.json", "marked-history-estimated-settings", 7, 7),
    ],
)
def test_preflight_counts(source: str, settings: str, declared: int, informative: int) -> None:
    raw = (EXAMPLES / source).read_bytes()
    config = (EXAMPLES / f"{settings}.json").read_bytes()
    assert validate_from_bytes(raw, config) == (declared, informative)


@pytest.mark.parametrize(
    ("example", "section", "field", "value", "reason"),
    [
        ("fixed", "proposal", "gamma", 0, "positive finite"),
        ("fixed", "proposal", "scales", [1, 2], "matching scales"),
        ("shape", "proposal", "gamma", 0.5, "innovation variance"),
        ("gumbel", "sampling", "draw_count", 1, "draw count"),
        ("fixed", "outputs", "non_exceedance_probabilities", [1], "requested domain"),
    ],
)
def test_preflight_rejects_unusable_controls(
    example: str, section: str, field: str, value: object, reason: str
) -> None:
    source = "additional" if example == "gumbel" else example
    raw = (EXAMPLES / f"bayesian-{source}-ams.csv").read_bytes()
    settings = json.loads((EXAMPLES / f"bayesian-{example}-settings.json").read_bytes())
    settings[section][field] = value
    with pytest.raises(ValueError, match=reason):
        validate_from_bytes(raw, json.dumps(settings).encode())


def test_preflight_rejects_improper_flat_prior_without_fitting() -> None:
    raw = b"Year,AMS\n2000,2\n2001,2\n2002,2\n2003,2\n"
    settings = json.loads((EXAMPLES / "bayesian-flat-estimated.json").read_bytes())
    settings["source_sha256"] = sha256(raw).hexdigest()
    with pytest.raises(ValueError, match="improper"):
        validate_from_bytes(raw, json.dumps(settings).encode())


def test_preflight_exposure_requires_quantiles_only_when_plotting() -> None:
    raw = (EXAMPLES / "classified-exposure.json").read_bytes()
    settings = json.loads((EXAMPLES / "classified-exposure-settings.json").read_bytes())
    settings["outputs"]["non_exceedance_probabilities"] = []
    settings["outputs"]["discharges"] = [1]
    config = json.dumps(settings).encode()
    assert validate_from_bytes(raw, config) == (10, 10)
    with pytest.raises(PlotEligibilityError, match="requires requested quantiles"):
        validate_from_bytes(raw, config, frequency_report=True)


@pytest.mark.parametrize("unit", ["years", "probability"])
def test_shape_rejects_nonphysical_discharge_units(unit: str) -> None:
    values: dict[str, object] = json.loads((EXAMPLES / "bayesian-gev-plot.json").read_bytes())
    values["discharge_unit"] = unit
    with pytest.raises(ValueError, match="physical flow unit"):
        validate_from_bytes((EXAMPLES / "ordinary-ams.csv").read_bytes(), json.dumps(values).encode())


@pytest.mark.parametrize("unit", [" years ", " YEARS ", " probability ", " Probability "])
@pytest.mark.parametrize(
    ("source", "config"),
    [
        ("ordinary-ams.csv", "ordinary-settings"),
        ("fixed-gev-ams.csv", "fixed-gev-settings"),
        ("bayesian-fixed-ams.csv", "bayesian-fixed-settings"),
        ("bayesian-flat-ams.csv", "bayesian-flat-fixed"),
        ("bayesian-positive-threshold-ams.csv", "bayesian-positive-threshold-ln-settings"),
    ],
)
def test_reserved_units_are_refused_before_fitting(source: str, config: str, unit: str) -> None:
    raw = (EXAMPLES / source).read_bytes()
    values: dict[str, object] = json.loads((EXAMPLES / f"{config}.json").read_bytes())
    values["discharge_unit"] = unit
    with pytest.raises(ValueError, match=r"physical (flow|discharge) unit"):
        validate_from_bytes(raw, json.dumps(values).encode())


def test_gapped_exact_record_is_plot_ineligible_without_sampling() -> None:
    raw = b"Year,AMS\n2000,2\n2001,3\n2003,4\n"
    settings = (EXAMPLES / "bayesian-fixed-settings.json").read_bytes()
    assert validate_from_bytes(raw, settings) == (3, 3)
    for command in (validate_from_bytes, calculate_from_bytes):
        with (
            patch.object(systematic_input, "parse_ams_csv", wraps=systematic_input.parse_ams_csv) as parse,
            pytest.raises(PlotEligibilityError, match="requires consecutive systematic years"),
        ):
            command(raw, settings, frequency_report=True)
        parse.assert_called_once_with(raw)


def test_invalid_exact_record_has_an_input_error_even_with_a_plot() -> None:
    raw = b"Year,AMS\n2000,2\n2001,0\n2002,4\n"
    settings = (EXAMPLES / "bayesian-fixed-settings.json").read_bytes()
    for command in (validate_from_bytes, calculate_from_bytes):
        with pytest.raises(ValueError, match="requires strictly positive annual maxima") as caught:
            command(raw, settings, frequency_report=True)
        assert not isinstance(caught.value, PlotEligibilityError)


@pytest.mark.parametrize("command", ["validate", "fit"])
def test_malformed_classified_source_takes_precedence_over_plot_refusal(
    command: str, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # A valid classified record would be admitted for fitting and refused for plotting.
    source = tmp_path / "invalid.csv"
    source.write_bytes(b"Year,Kind,Value,Lower,Upper\n2000,missing,10,,\n")
    settings = EXAMPLES / "bayesian-censored-settings.json"
    report = tmp_path / "report"
    args = [command, "--ams", str(source), "--settings", str(settings), "--format", "json"]
    if command == "fit":
        args += ["--output", str(report)]
    assert main(args) == 2
    plain = json.loads(capsys.readouterr().out)
    assert main([*args, "--frequency-report"]) == 2
    plotted = json.loads(capsys.readouterr().out)
    assert plotted["error"] == plain["error"]
    assert plotted["error"]["code"] == ("invalid_inputs" if command == "validate" else "fit_refused")
    assert "missing observations cannot carry a recorded value" in plotted["error"]["message"]
    assert not report.exists()


@pytest.mark.parametrize(
    ("source", "template"),
    [
        ("ordinary-ams.csv", "ordinary-settings.json"),
        ("selected-h-ams.csv", "selected-h-settings.json"),
        ("bayesian-fixed-ams.csv", "bayesian-fixed-settings.json"),
        ("classified-exposure.json", "classified-exposure-settings.json"),
        ("classified-exposure.json", "classified-history-gev-single.json"),
        ("classified-exposure.json", "classified-exposure-gumbel-settings.json"),
    ],
)
def test_svg_unit_refusal_matches_fit_and_preflight(
    source: str, template: str, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    unit = "m3/s\ufffe"
    values: dict[str, object] = json.loads((EXAMPLES / template).read_bytes())
    data = (EXAMPLES / source).read_bytes()
    if source.endswith(".json"):
        exposure: dict[str, object] = json.loads(data)
        exposure["discharge_unit"] = unit
        data = json.dumps(exposure).encode()
        values["source_sha256"] = sha256(data).hexdigest()
    else:
        values["discharge_unit"] = unit
    ams, settings, report = tmp_path / source, tmp_path / template, tmp_path / "report"
    ams.write_bytes(data)
    settings.write_text(json.dumps(values), encoding="utf-8")
    args = ["--ams", str(ams), "--settings", str(settings), "--format", "json"]
    assert main(["validate", *args]) == 0
    assert json.loads(capsys.readouterr().out)["ok"] is True
    with (
        patch("ffa_methods.deterministic_workflow.fit_gumbel_lmoments") as ordinary_fit,
        patch("ffa_methods.deterministic_workflow.evaluate_candidate_h") as selected_fit,
    ):
        assert main(["validate", *args, "--frequency-report"]) == 2
        validation = json.loads(capsys.readouterr().out)
        assert main(["fit", *args, "--frequency-report", "--output", str(report)]) == 2
        fit = json.loads(capsys.readouterr().out)
        ordinary_fit.assert_not_called()
        selected_fit.assert_not_called()
    assert validation["error"] == fit["error"]
    assert fit["error"]["code"] == "plot_unsupported"
    assert fit["error"]["message"] == "discharge unit contains a character forbidden in SVG XML"
    assert not report.exists()
