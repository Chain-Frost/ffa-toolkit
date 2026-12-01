"""Installed withdrawal of deterministic certificate controls; historical tests remain in Git history."""

import json
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.cli import main
from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"


def _settings() -> dict[str, object]:
    return cast(dict[str, object], json.loads((EXAMPLES / "bayesian-precision-settings.json").read_bytes()))


@pytest.mark.parametrize(
    "route",
    [
        "fixed_scale_censored",
        "fixed_scale_censored_inverse",
        "fixed_scale_censored_period_inverse",
        "fixed_scale_censored_full",
        "estimated_scale",
        "estimated_scale_predictive_inverse",
        "estimated_scale_inverse",
        "estimated_scale_period_inverse",
    ],
)
def test_withdrawn_reference_routes_fail_before_calculation(route: str) -> None:
    config = _settings()
    precision = cast(dict[str, object], config["precision"])
    cast(dict[str, object], precision["reference_controls"])["route"] = route
    with pytest.raises(ValueError, match="fixed_budget_reference/1 precision mode has been withdrawn"):
        calculate_from_bytes((EXAMPLES / "bayesian-precision-ams.csv").read_bytes(), json.dumps(config).encode())


def test_withdrawn_reference_cli_does_not_publish(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    output = tmp_path / "report"
    assert main(
        [
            "fit",
            "--ams",
            str(EXAMPLES / "bayesian-precision-ams.csv"),
            "--settings",
            str(EXAMPLES / "bayesian-precision-settings.json"),
            "--output",
            str(output),
        ]
    ) == 2
    assert not output.exists()
    assert "fixed_budget_reference/1 precision mode has been withdrawn" in capsys.readouterr().err


def test_explicit_unassessed_mode_preserves_ordinary_censored_fit() -> None:
    config = _settings()
    config["precision"] = {"mode": "not_assessed"}
    result, settings = calculate_from_bytes(
        (EXAMPLES / "bayesian-precision-ams.csv").read_bytes(), json.dumps(config).encode()
    )
    assert result.precision_audit is None
    assert settings["precision_status"] == "not_assessed"
    meanings = {point.meaning for point in result.values}
    assert ResultMeaning.EXPECTED_AEP in meanings
    assert ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE in meanings
    assert ResultMeaning.POSTERIOR_MEAN_QUANTILE not in meanings
    assert any("diverges" in warning for warning in result.warnings)
