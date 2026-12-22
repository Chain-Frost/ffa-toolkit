"""Preflight uses real binders and never optimizes, samples or fits a posterior."""

import json
from hashlib import sha256
from pathlib import Path
from typing import Never

import pytest

from ffa_methods import bayesian_workflow
from ffa_methods.deterministic_workflow import validate_from_bytes

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"


@pytest.fixture(autouse=True)
def forbid_inference(monkeypatch: pytest.MonkeyPatch) -> None:
    def unexpected(*_args: object, **_kwargs: object) -> Never:
        pytest.fail("preflight invoked posterior inference")

    for operation in (
        "build_curvature_proposal",
        "independent_importance_sample",
        "execute_shape_posterior",
        "execute_additional_posterior",
        "execute_estimated_scale_posterior",
        "execute_fixed_family_posterior",
        "execute_exposure_lognormal_posterior",
        "execute_exposure_family_posterior",
        "execute_shared_rating_posterior",
        "execute_shared_rating_exposure_posterior",
        "execute_zero_threshold_posterior",
    ):
        monkeypatch.setattr(bayesian_workflow, operation, unexpected)
    monkeypatch.setattr(bayesian_workflow.FlatLognormalPosterior, "fit", unexpected)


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
    with pytest.raises(ValueError, match="requires requested quantiles"):
        validate_from_bytes(raw, config, frequency_report=True)


@pytest.mark.parametrize("unit", ["years", "probability"])
def test_shape_rejects_nonphysical_discharge_units(unit: str) -> None:
    values: dict[str, object] = json.loads((EXAMPLES / "bayesian-gev-plot.json").read_bytes())
    values["discharge_unit"] = unit
    with pytest.raises(ValueError, match="physical flow unit"):
        validate_from_bytes((EXAMPLES / "ordinary-ams.csv").read_bytes(), json.dumps(values).encode())
