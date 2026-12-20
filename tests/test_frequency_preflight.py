"""Unsupported report requests should never invoke a Bayesian fit."""

import json
from pathlib import Path
from typing import Never, cast

import pytest

from ffa_methods import deterministic_workflow

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"


@pytest.mark.parametrize(
    ("settings", "reason"),
    [
        ("bayesian-regional-settings", "requires exact systematic"),
        ("bayesian-shape-settings", "requires exact systematic"),
        ("bayesian-censored-settings", "requires exact systematic"),
        ("bayesian-gp-settings", "requires exact systematic"),
        ("bayesian-flat-estimated", "analytic flat-prior"),
        ("marked-history-settings", "undated historical"),
        ("bayesian-zero-threshold-lp3-settings", "zero-threshold"),
        ("bayesian-positive-threshold-ln-settings", "positive-threshold"),
        ("bayesian-shared-rating-settings", "measured observations"),
        ("bayesian-shared-rating-gev", "measured observations"),
        ("classified-exposure-shared-rating-settings", "combined measured-exposure"),
        ("classified-exposure-shared-rating-lp3", "combined measured-exposure"),
    ],
)
def test_reject_unsupported_schema_before_fit(settings: str, reason: str, monkeypatch: pytest.MonkeyPatch) -> None:
    def unexpected_fit(*_args: object, **_kwargs: object) -> Never:
        pytest.fail("unsupported plot invoked the fit")

    monkeypatch.setattr(deterministic_workflow, "calculate_bayesian", unexpected_fit)
    raw = (EXAMPLES / f"{settings}.json").read_bytes()
    with pytest.raises(ValueError, match=reason):
        deterministic_workflow.calculate_from_bytes(b"", raw, frequency_report=True)


@pytest.mark.parametrize("case", ["gap", "classified", "no-quantiles"])
def test_scale_only_plot_refusal_skips_sampling(case: str, monkeypatch: pytest.MonkeyPatch) -> None:
    def unexpected_fit(*_args: object, **_kwargs: object) -> Never:
        pytest.fail("unsupported scale-only plot invoked the fit")

    monkeypatch.setattr(deterministic_workflow, "calculate_bayesian", unexpected_fit)
    data = (EXAMPLES / "bayesian-fixed-shape-ams.csv").read_bytes()
    config = cast(dict[str, object], json.loads((EXAMPLES / "bayesian-scale-only-gev.json").read_bytes()))
    if case == "gap":
        data = data.replace(b"2002,", b"2003,")
        reason = "consecutive systematic years"
    elif case == "classified":
        config["source_format"] = "classified_systematic_csv"
        reason = "requires exact systematic"
    else:
        cast(dict[str, object], config["outputs"])["non_exceedance_probabilities"] = []
        reason = "requested quantiles"
    with pytest.raises(ValueError, match=reason):
        deterministic_workflow.calculate_from_bytes(data, json.dumps(config).encode(), frequency_report=True)
