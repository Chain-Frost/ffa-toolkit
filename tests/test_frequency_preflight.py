"""Unsupported report requests should never invoke a Bayesian fit."""

import json
from hashlib import sha256
from pathlib import Path
from typing import Never, cast

import pytest

from ffa_methods import deterministic_workflow
from ffa_methods.guidance import read_example_entries
from ffa_methods.report_schema import PlotEligibilityError

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"


@pytest.fixture(autouse=True)
def forbid_execution(monkeypatch: pytest.MonkeyPatch) -> None:
    """Allow shared input preparation but fail before any prepared fit can execute."""

    def unexpected_fit(*_args: object, **_kwargs: object) -> Never:
        pytest.fail("unsupported plot invoked the fit")

    monkeypatch.setattr("ffa_methods.bayesian_workflow.FitContext", unexpected_fit)


@pytest.mark.parametrize(
    ("settings", "reason"),
    [
        ("bayesian-regional-settings", "requires exact systematic"),
        ("bayesian-shape-settings", "requires exact systematic"),
        ("bayesian-censored-settings", "requires exact systematic"),
        ("bayesian-gp-settings", "requires exact systematic"),
        ("marked-history-settings", "undated historical"),
        ("bayesian-zero-threshold-lp3-settings", "zero-threshold"),
        ("bayesian-positive-threshold-ln-settings", "positive-threshold"),
        ("bayesian-shared-rating-settings", "measured observations"),
        ("bayesian-shared-rating-gev", "measured observations"),
        ("classified-exposure-shared-rating-settings", "combined measured-exposure"),
        ("classified-exposure-shared-rating-lp3", "combined measured-exposure"),
    ],
)
def test_reject_unsupported_schema_before_fit(settings: str, reason: str) -> None:
    template = f"{settings}.json"
    binding = read_example_entries()[template]
    assert binding is not None
    source = (EXAMPLES / binding[0]).read_bytes()
    raw = (EXAMPLES / template).read_bytes()
    with pytest.raises(PlotEligibilityError, match=reason):
        deterministic_workflow.calculate_from_bytes(source, raw, frequency_report=True)


@pytest.mark.parametrize("settings", ["bayesian-scale-only-gev", "bayesian-flat-fixed", "bayesian-flat-estimated"])
@pytest.mark.parametrize("case", ["gap", "classified", "no-quantiles"])
def test_invalid_exact_plot_skips_fit(settings: str, case: str) -> None:
    source = "bayesian-flat-ams.csv" if "flat" in settings else "bayesian-fixed-shape-ams.csv"
    data = (EXAMPLES / source).read_bytes()
    config = cast(dict[str, object], json.loads((EXAMPLES / f"{settings}.json").read_bytes()))
    if case == "gap":
        data = data.replace(b"2002,", b"2010,")
        reason = "consecutive systematic years"
    elif case == "classified":
        config["source_format"] = "classified_systematic_csv"
        data = b"Year,Kind,Value,Lower,Upper\n2000,exact,3.2,,\n2001,exact,3.2,,\n2002,exact,3.5,,\n"
        reason = "requires exact systematic"
    else:
        cast(dict[str, object], config["outputs"])["non_exceedance_probabilities"] = []
        reason = "requested quantiles"
    if "source_sha256" in config:
        config["source_sha256"] = sha256(data).hexdigest()
    error = ValueError if case == "classified" and "flat" in settings else PlotEligibilityError
    with pytest.raises(error, match=reason):
        deterministic_workflow.calculate_from_bytes(data, json.dumps(config).encode(), frequency_report=True)
