"""Independent CSV conversion checks for exact, classified and threshold workflows."""

import json
from hashlib import sha256
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.cli import main
from ffa_methods.comparison import compare_reports
from ffa_methods.deterministic_workflow import calculate_from_bytes, validate_from_bytes
from ffa_methods.reporting import write_report_bundle

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"


def _fit(data: Path, settings: Path, destination: Path, *, plot: bool) -> dict[str, object]:
    args = ["--ams", str(data), "--settings", str(settings)]
    if plot:
        args.append("--frequency-report")
    assert main(["validate", *args]) == 0
    assert main(["fit", *args, "--output", str(destination)]) == 0
    return cast(dict[str, object], json.loads((destination / "results.json").read_bytes()))


@pytest.mark.parametrize(
    ("example", "settings_name", "litres", "plot"),
    [
        ("ordinary", "ordinary-settings", "Year,AMS\n2000,1000\n2001,2000\n2002,4000\n", True),
        (
            "bayesian-flat",
            "bayesian-flat-fixed",
            (
                "Year,AMS\n2000,472.3665527410147\n2001,472.3665527410147\n2002,1284.0254166877414\n"
                "2003,3490.3429574618414\n2004,3490.3429574618414\n"
            ),
            True,
        ),
        (
            "bayesian-censored",
            "bayesian-censored-settings",
            (
                "Year,Kind,Value,Lower,Upper\n2000,exact,670.3200460356393,,\n2001,exact,1648.7212707001282,,\n"
                "2002,left_censored,,,818.7307530779818\n2003,right_censored,,1105.1709180756477,\n"
            ),
            False,
        ),
        (
            "bayesian-positive-threshold",
            "bayesian-positive-threshold-ln-settings",
            (
                "Year,Kind,Value,Lower,Upper\n2000,at_or_below_zero_threshold,500,,\n2001,exact,1284.0254166877414,,\n"
                "2002,exact,2117.000016612675,,\n2003,exact,3490.3429574618414,,\n"
                "2004,at_or_below_zero_threshold,1000,,\n2005,missing,,,\n2006,excluded,0,,\n"
            ),
            False,
        ),
    ],
    ids=["ordinary", "flat-prior", "censored", "positive-threshold"],
)
def test_csv_source_scale_equivalence(
    tmp_path: Path, example: str, settings_name: str, litres: str, plot: bool
) -> None:
    original = EXAMPLES / f"{example}-ams.csv"
    config = EXAMPLES / f"{settings_name}.json"
    baseline = tmp_path / "baseline"
    expected = _fit(original, config, baseline, plot=plot)
    data, settings = tmp_path / "litres.csv", tmp_path / "settings.json"
    raw = litres.replace("\n", "\r\n").encode()
    data.write_bytes(raw)
    model: dict[str, object] = json.loads(config.read_bytes())
    model["source_discharge_unit"] = "L/s"
    if "source_sha256" in model:
        with pytest.raises((TypeError, ValueError)):
            validate_from_bytes(raw, json.dumps(model).encode())
        model["source_sha256"] = sha256(raw).hexdigest()
    settings.write_bytes(json.dumps(model).encode())
    converted = tmp_path / "converted"
    actual = _fit(data, settings, converted, plot=plot)
    for field in ("parameters", "results", "diagnostics"):
        assert actual[field] == expected[field]
    recorded = cast(dict[str, object], actual["settings"])
    assert recorded["source_discharge_unit"] == "L/s"
    assert recorded["discharge_unit"] == "m3/s"
    provenance = cast(dict[str, object], actual["provenance"])
    assert provenance["input_sha256"] == sha256(raw).hexdigest()
    assert provenance["settings_sha256"] == sha256(settings.read_bytes()).hexdigest()
    snapshot, options = converted / "source-ams.csv", converted / "source-settings.json"
    assert snapshot.read_bytes() == raw
    assert options.read_bytes() == settings.read_bytes()
    if plot:
        coordinates = "frequency-coordinates.csv"
        assert (converted / coordinates).read_bytes() == (baseline / coordinates).read_bytes()
        replay = tmp_path / "replay"
        assert _fit(snapshot, options, replay, plot=True) == actual
        for file in converted.iterdir():
            assert file.read_bytes() == (replay / file.name).read_bytes()


def test_unified_reverse_conversion_preserves_effective_gp_location() -> None:
    model: dict[str, object] = json.loads((EXAMPLES / "ordinary-gp-fixed-settings.json").read_bytes())
    model["discharge_unit"] = "L/s"
    expected, _ = calculate_from_bytes((EXAMPLES / "ordinary-ams.csv").read_bytes(), json.dumps(model).encode())
    model["source_discharge_unit"] = "m³/s"
    unified = {
        "schema_version": "ffa-fit/2",
        "workflow": model.pop("schema_version"),
        "outputs": {"non_exceedance_probabilities": model.pop("non_exceedance_probabilities")},
        "model": model,
    }
    data = b"Year,AMS\n2000,0.001\n2001,0.002\n2002,0.004\n"
    raw = json.dumps(unified).encode()
    assert validate_from_bytes(data, raw) == (3, 3)
    actual, _ = calculate_from_bytes(data, raw)
    assert actual.parameters == expected.parameters
    assert actual.values == expected.values


@pytest.mark.parametrize(
    ("source", "effective", "first"),
    [
        (None, "m3/s", "1"),
        ("", "m3/s", "1"),
        ("m", "m3/s", "1"),
        ("m3/s", "m AHD", "1"),
        ("L/s", None, "1"),
        ("L/s", "m3/s", "5e-324"),
        ("m3/s", "L/s", "1e308"),
    ],
)
def test_invalid_scale_or_unrepresentable_peak_refused(source: object, effective: object, first: str) -> None:
    model: dict[str, object] = json.loads((EXAMPLES / "ordinary-settings.json").read_bytes())
    model["source_discharge_unit"] = source
    if effective is None:
        del model["discharge_unit"]
    else:
        model["discharge_unit"] = effective
    data = f"Year,AMS\n2000,{first}\n2001,2\n2002,4\n".encode()
    raw = json.dumps(model).encode()
    with pytest.raises((TypeError, ValueError)):
        validate_from_bytes(data, raw)
    with pytest.raises((TypeError, ValueError)):
        calculate_from_bytes(data, raw)


def test_comparison_checks_csv_scale_and_original_declarations(tmp_path: Path) -> None:
    data = EXAMPLES / "ordinary-ams.csv"
    config = EXAMPLES / "ordinary-settings.json"
    settings = tmp_path / "settings.json"
    native, converted, alias = tmp_path / "native", tmp_path / "converted", tmp_path / "alias"
    _fit(data, config, native, plot=False)
    model: dict[str, object] = json.loads(config.read_bytes())
    for unit, output in (("L/s", converted), ("l/s", alias)):
        model["source_discharge_unit"] = unit
        settings.write_bytes(json.dumps(model).encode())
        _fit(data, settings, output, plot=False)
    comparison = compare_reports([converted, alias])
    rows = cast(list[dict[str, object]], comparison["rows"])
    assert all(row["differences_from_first"] == [0, 0] for row in rows)
    with pytest.raises(ValueError, match=r"unit|scale"):
        compare_reports([native, converted])

    # Compare each tampered bundle with itself to exercise snapshot checks independently of alignment.
    for directory, replacement in ((native, "m3/s"), (converted, "l/s"), (alias, None)):
        path = directory / "results.json"
        report: dict[str, object] = json.loads(path.read_bytes())
        recorded = cast(dict[str, object], report["settings"])
        if replacement is None:
            del recorded["source_discharge_unit"]
        else:
            recorded["source_discharge_unit"] = replacement
        path.write_bytes(json.dumps(report).encode())
        with pytest.raises(ValueError, match="snapshot"):
            compare_reports([directory, directory])


def test_plot_rejects_relabelled_csv_scale(tmp_path: Path) -> None:
    raw = (EXAMPLES / "ordinary-ams.csv").read_bytes()
    config = (EXAMPLES / "ordinary-settings.json").read_bytes()
    result, settings = calculate_from_bytes(raw, config)
    settings["source_discharge_unit"] = "L/s"
    with pytest.raises(ValueError, match="CSV plot discharge units"):
        write_report_bundle(
            result, tmp_path / "wrong", settings=settings, source_inputs=(raw, config), frequency_report=True
        )
    assert not (tmp_path / "wrong").exists()
