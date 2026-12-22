"""Record-length screening concerns exposure to a fixed target, independently of the fit."""

import json
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.cli import main
from ffa_methods.deterministic_workflow import RECORD_CAUTION_PREFIX, calculate_from_bytes

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"


def _annual(flows: list[int]) -> bytes:
    # Source order need not be chronological.
    return ("Year,AMS\n" + "".join(f"{1990 + i},{q}\n" for i, q in reversed(list(enumerate(flows))))).encode()


def _ordinary(probabilities: list[float], **extra: object) -> bytes:
    data = cast(dict[str, object], json.loads((EXAMPLES / "ordinary-settings.json").read_bytes()))
    data.update(non_exceedance_probabilities=probabilities, **extra)
    return json.dumps(data).encode()


def test_short_record_fixed_target_and_observed_range(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    ams = tmp_path / "annual.csv"
    ams.write_bytes(_annual(list(range(10, 30))))
    settings = EXAMPLES / "fixed-gev-settings.json"
    args = ["fit", "--ams", str(ams), "--settings", str(settings), "--output"]
    plain = tmp_path / "plain"
    plotted = tmp_path / "plotted"
    assert main([*args, str(plain)]) == 0
    console = capsys.readouterr().err
    assert console.count(RECORD_CAUTION_PREFIX) == 1
    assert "20 informative years (1990-2009)" in console
    assert "1% AEP" in console
    assert "extrapolate" in console
    assert main([*args, str(plotted), "--frequency-report"]) == 0
    for name in ("report.txt", "results.json", "results.csv"):
        assert (plain / name).read_bytes() == (plotted / name).read_bytes()
    for name in ("report.txt", "results.json", "report.html"):
        text = (plotted / name).read_text(encoding="utf-8")
        assert "81.79%" in text
        assert "fixed population quantile" in text
        assert "independent stationary" in text


def test_expectation_below_one_even_within_observed_range() -> None:
    flows = [*range(10, 29), 200]
    fit, _ = calculate_from_bytes(_annual(flows), _ordinary([0.5, 0.99]))
    assert all(min(flows) < p.value < max(flows) for p in fit.values)
    notice = next(w for w in fit.warnings if w.startswith(RECORD_CAUTION_PREFIX))
    assert "1% AEP" in notice
    assert "extrapolate" not in notice


def test_one_expected_exceedance_and_upper_limit_outside_range_do_not_trigger_caution() -> None:
    bootstrap = {
        "replications": 48,
        "seed": 42,
        "confidence": 0.8,
        "maximum_failure_fraction": 0.0,
        "endpoint_tolerance": 100.0,
    }
    ams = _annual(list(range(1, 11)))
    fit, _ = calculate_from_bytes(ams, _ordinary([0.9], bootstrap=bootstrap))
    assert fit.values[0].value < 10 < fit.values[-1].value
    assert not any(w.startswith(RECORD_CAUTION_PREFIX) for w in fit.warnings)


def test_very_rare_design_retains_interior_probability() -> None:
    fit, _ = calculate_from_bytes(_annual(list(range(10, 30))), _ordinary([0.9999999999999999]))
    message = next(w for w in fit.warnings if "F^n" in w)
    assert "at least 99.99%" in message
    assert "F=0.9999999999999999" in message


def test_low_extrapolation_is_distinct_from_sparse_upper_tail() -> None:
    fit, _ = calculate_from_bytes(_annual(list(range(10, 30))), _ordinary([0.001, 0.5]))
    assert fit.values[0].value < 10
    notice = next(w for w in fit.warnings if w.startswith(RECORD_CAUTION_PREFIX))
    assert "extrapolate" in notice
    assert "fewer than one" not in notice
