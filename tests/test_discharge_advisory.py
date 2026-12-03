"""Practical low-discharge advisories never mutate admitted values or fitted estimands."""

import json
from dataclasses import replace
from hashlib import sha256
from math import isclose
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.cli import main
from ffa_methods.contracts import AnnualObservation, ExposureKind, ObservationKind, ResultMeaning, ResultPoint
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.discharge_advisory import (
    WARNING_PREFIX,
    apply_discharge_advisories,
    default_warning_threshold,
    exact_annual_discharges,
    pop_warning_threshold,
)
from tests.test_wp08_cli_and_reports import sample_result


@pytest.mark.parametrize(
    ("unit", "threshold"),
    [("m3/s", 0.001), ("m³/s", 0.001), ("m^3/s", 0.001), ("L/s", 1.0), ("ML/day", 0.0864)],
)
def test_threshold_is_physical_and_strict(unit: str, threshold: float) -> None:
    assert default_warning_threshold(unit) == threshold
    result = replace(sample_result(), values=())
    warned, settings = apply_discharge_advisories(
        result, {"discharge_unit": unit}, ((1, threshold / 2), (2, threshold), (3, threshold * 2))
    )
    assert settings["low_discharge_warning_threshold"] == threshold
    assert settings["low_discharge_warning_threshold_source"] == "default_0.001_m3_s"
    assert len(warned.warnings) == len(result.warnings) + 1
    assert "1 exact annual observations" in warned.warnings[-1]
    assert "year 1." in warned.warnings[-1]
    assert replace(warned, warnings=result.warnings) == result


def test_cubic_feet_threshold_and_unrecognized_units() -> None:
    threshold = default_warning_threshold("cfs")
    assert threshold is not None
    assert isclose(threshold * 0.3048**3, 0.001, rel_tol=1e-15)
    assert default_warning_threshold("mL/day") is None
    result = replace(sample_result(), values=())
    unknown, settings = apply_discharge_advisories(result, {"discharge_unit": "custom"}, ((2000, 0.1),))
    assert settings["low_discharge_warning_threshold"] is None
    assert "threshold not assessed" in unknown.warnings[-1]
    explicit, settings = apply_discharge_advisories(
        result, {"discharge_unit": "custom"}, ((2000, 0.1),), threshold=0.2
    )
    assert settings["low_discharge_warning_threshold"] == 0.2
    assert settings["low_discharge_warning_threshold_source"] == "explicit"
    assert "year 2000." in explicit.warnings[-1]


@pytest.mark.parametrize("value", [None, True, "0.001", 0, -1, float("inf"), float("nan")])
def test_threshold_override_refuses_invalid_values(value: object) -> None:
    with pytest.raises((TypeError, ValueError), match="positive finite"):
        pop_warning_threshold({"low_discharge_warning_threshold": value})


def test_aggregated_observation_and_result_warnings_preserve_classifications() -> None:
    rows = (
        AnnualObservation(year=2000, kind=ObservationKind.EXACT, exposure=ExposureKind.SYSTEMATIC, value=0.0002),
        AnnualObservation(year=2001, kind=ObservationKind.EXACT, exposure=ExposureKind.HISTORICAL, value=0.0001),
        AnnualObservation(year=2002, kind=ObservationKind.EXACT, exposure=ExposureKind.SYSTEMATIC, value=0.0),
        AnnualObservation(year=2003, kind=ObservationKind.EXCLUDED, exposure=ExposureKind.SYSTEMATIC, value=0.0001),
        AnnualObservation(year=2004, kind=ObservationKind.MISSING, exposure=ExposureKind.SYSTEMATIC),
        AnnualObservation(
            year=2005, kind=ObservationKind.LEFT_CENSORED, exposure=ExposureKind.SYSTEMATIC, upper_bound=0.0001
        ),
    )
    result = replace(
        sample_result(),
        values=tuple(
            ResultPoint(meaning=meaning, value=value, unit="m3/s")
            for meaning, value in (
                (ResultMeaning.DETERMINISTIC_FITTED_QUANTILE, 0.0003),
                (ResultMeaning.QUANTILE_BOOTSTRAP_LIMIT, 0.0004),
                (ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE, 0.001),
                (ResultMeaning.DETERMINISTIC_FITTED_QUANTILE, -0.0001),
                (ResultMeaning.DETERMINISTIC_FITTED_QUANTILE, 0.0),
                (ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY, 0.0001),
                (ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT, 0.0001),
            )
        ),
    )
    warned, _ = apply_discharge_advisories(result, {"discharge_unit": "m3/s"}, exact_annual_discharges(rows))
    observed, calculated = warned.warnings[-2:]
    assert "2 exact annual observations" in observed
    assert "minimum 0.0001" in observed
    assert "year 2000, year 2001." in observed
    assert "2 calculated discharge results" in calculated
    assert "minimum 0.0003" in calculated
    assert "result row 1" in calculated
    assert "result row 2" in calculated
    assert replace(warned, warnings=result.warnings) == result


def test_large_advisory_has_one_bounded_summary() -> None:
    result = replace(sample_result(), values=())
    warned, _ = apply_discharge_advisories(
        result, {"discharge_unit": "m3/s"}, ((year, 0.0001) for year in range(2000, 2020))
    )
    assert len(warned.warnings) == len(result.warnings) + 1
    assert "20 exact annual observations" in warned.warnings[-1]
    assert "and 12 more" in warned.warnings[-1]


def test_ordinary_cli_advisories_are_in_console_and_reports(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    fixture = Path(__file__).resolve().parents[1] / "docs/examples/ordinary-settings.json"
    settings = cast(dict[str, object], json.loads(fixture.read_bytes()))
    raw = b"Year,AMS\n2000,0.0002\n2001,0.001\n2002,0.002\n"
    encoded = json.dumps(settings).encode("utf-8")
    observed, _ = calculate_from_bytes(raw, encoded)
    overridden, report_settings = calculate_from_bytes(
        raw, json.dumps({**settings, "low_discharge_warning_threshold": 0.00001}).encode("utf-8")
    )
    assert observed.values == overridden.values
    assert observed.parameters == overridden.parameters
    assert observed.diagnostics == overridden.diagnostics
    assert not any(w.startswith(WARNING_PREFIX) for w in overridden.warnings)
    assert report_settings["low_discharge_warning_threshold"] == 0.00001
    ams = tmp_path / "ams.csv"
    config = tmp_path / "settings.json"
    output = tmp_path / "report"
    ams.write_bytes(raw)
    config.write_bytes(encoded)
    assert main(["fit", "--ams", str(ams), "--settings", str(config), "--output", str(output)]) == 0
    console = capsys.readouterr().err
    assert console.count(WARNING_PREFIX) == 2
    doc = cast(dict[str, object], json.loads((output / "results.json").read_text(encoding="utf-8")))
    warnings = [w for w in cast(list[str], doc["warnings"]) if w.startswith(WARNING_PREFIX)]
    assert len(warnings) == 2
    assert all(w in console and w in (output / "report.txt").read_text(encoding="utf-8") for w in warnings)
    assert (output / "source-ams.csv").read_bytes() == raw
    assert (output / "source-settings.json").read_bytes() == encoded
    provenance = cast(dict[str, object], doc["provenance"])
    assert provenance["input_sha256"] == sha256(raw).hexdigest()
    assert provenance["settings_sha256"] == sha256(encoded).hexdigest()
