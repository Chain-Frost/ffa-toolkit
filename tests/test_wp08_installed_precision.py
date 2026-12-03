"""Installed withdrawal of deterministic certificate controls; historical tests remain in Git history."""

import json
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.cli import main
from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
WITHDRAWN_REFERENCE = Path(__file__).resolve().parent / "fixtures/withdrawn-reference"


def _settings() -> dict[str, object]:
    return cast(dict[str, object], json.loads((WITHDRAWN_REFERENCE / "bayesian-precision-settings.json").read_bytes()))


def test_withdrawn_reference_mode_rejected_for_fixed_scale() -> None:
    config = cast(dict[str, object], json.loads((EXAMPLES / "bayesian-fixed-settings.json").read_bytes()))
    precision = cast(dict[str, object], _settings()["precision"])
    cast(dict[str, object], precision["reference_controls"])["route"] = "fixed_scale_censored"
    config["precision"] = precision
    with pytest.raises(ValueError, match="fixed_budget_reference/1 precision mode has been withdrawn"):
        calculate_from_bytes((EXAMPLES / "bayesian-fixed-ams.csv").read_bytes(), json.dumps(config).encode())


def test_withdrawn_reference_cli_does_not_publish(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    output = tmp_path / "report"
    with pytest.raises(SystemExit) as caught:
        main(
            [
                "fit",
                "--ams",
                str(WITHDRAWN_REFERENCE / "bayesian-precision-ams.csv"),
                "--settings",
                str(WITHDRAWN_REFERENCE / "bayesian-precision-settings.json"),
                "--output",
                str(output),
            ]
        )
    assert caught.value.code == 2
    assert not output.exists()
    assert "fixed_budget_reference/1 precision mode has been withdrawn" in capsys.readouterr().err


def test_explicit_unassessed_mode_preserves_ordinary_censored_fit() -> None:
    config = _settings()
    config["precision"] = {"mode": "not_assessed"}
    result, settings = calculate_from_bytes(
        (WITHDRAWN_REFERENCE / "bayesian-precision-ams.csv").read_bytes(), json.dumps(config).encode()
    )
    assert result.precision_audit is None
    assert settings["precision_status"] == "not_assessed"
    meanings = {point.meaning for point in result.values}
    assert ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY in meanings
    assert ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE in meanings
    assert ResultMeaning.POSTERIOR_MEAN_QUANTILE not in meanings
    assert any("diverges" in warning for warning in result.warnings)
