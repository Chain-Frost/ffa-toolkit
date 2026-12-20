"""Unsupported report requests should never invoke a Bayesian fit."""

from pathlib import Path
from typing import Never

import pytest

from ffa_methods import deterministic_workflow

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"


@pytest.mark.parametrize(
    ("settings", "reason"),
    [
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
