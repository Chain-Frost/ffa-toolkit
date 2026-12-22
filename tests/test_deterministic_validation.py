"""Validation must check inputs without fitting, calibrating or resampling."""

import json
from pathlib import Path
from typing import Never, cast

import pytest

from ffa_methods import deterministic_workflow as workflow

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"


@pytest.mark.parametrize(
    ("settings", "source", "years"),
    [
        ("fixed-gev", "fixed-gev", 10),
        ("selected-h", "selected-h", 50),
        ("ordinary", "ordinary", 3),
        ("ordinary-gp-free", "ordinary", 3),
        ("ordinary-gp-fixed", "ordinary", 3),
        ("ordinary-lp3", "ordinary", 3),
        ("ordinary-ln2", "ordinary", 3),
    ],
)
def test_validate_precedes_estimation(settings: str, source: str, years: int, monkeypatch: pytest.MonkeyPatch) -> None:
    def unexpected(*_args: object, **_kwargs: object) -> Never:
        pytest.fail("validation invoked a fit or a simulation")

    for operation in ("fit_gev_lh", "evaluate_candidate_h", "_ordinary_fit", "parametric_bootstrap"):
        monkeypatch.setattr(workflow, operation, unexpected)
    inputs = (EXAMPLES / f"{source}-ams.csv").read_bytes()
    config = (EXAMPLES / f"{settings}-settings.json").read_bytes()
    assert workflow.validate_from_bytes(inputs, config, frequency_report=True) == (years, years)


@pytest.mark.parametrize(
    ("settings", "data", "reason"),
    [
        ("fixed-gev", b"2000,2\n2001,2\n2002,2\n", "nonconstant"),
        ("fixed-gev", b"2000,1\n2001,2\n", "at least 3"),
        ("selected-h", b"2000,1\n2001,2\n", "20 to 60"),
        ("ordinary-gp-free", b"2000,1\n2001,2\n", "at least 3"),
        ("ordinary-gp-fixed", b"2000,0.1\n2001,2\n", "lower support"),
        ("ordinary-ln2", b"2000,1\n2002,2\n", "consecutive systematic"),
        ("ordinary-lp3", b"2000,1\n2001,2\n", "at least 3"),
        ("ordinary", b"2000,1\n2001,1\n", "positive second"),
    ],
)
def test_validation_rejects_inadmissible_records(settings: str, data: bytes, reason: str) -> None:
    config = (EXAMPLES / f"{settings}-settings.json").read_bytes()
    with pytest.raises(ValueError, match=reason):
        workflow.validate_from_bytes(b"Year,AMS\n" + data, config)


def test_validate_selected_controls_and_bootstrap() -> None:
    inputs = (EXAMPLES / "selected-h-ams.csv").read_bytes()
    config = cast(dict[str, object], json.loads((EXAMPLES / "selected-h-settings.json").read_bytes()))
    with pytest.raises(ValueError, match="positive critical"):
        workflow.validate_from_bytes(inputs, json.dumps({**config, "critical_z": 0}).encode())
    cast(dict[str, object], config["bootstrap"])["seed"] = False
    with pytest.raises(ValueError, match="bootstrap"):
        workflow.validate_from_bytes(inputs, json.dumps(config).encode())
