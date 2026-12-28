"""Equivalent depth representations through the installed fit and report paths."""

import csv
import json
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.cli import main
from ffa_methods.comparison import compare_reports
from ffa_methods.deterministic_workflow import calculate_from_bytes, validate_from_bytes
from ffa_methods.exposure_inputs import parse_exposure_source

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"


def _read(name: str) -> dict[str, object]:
    return cast(dict[str, object], json.loads((EXAMPLES / name).read_bytes()))


def _bytes(data: dict[str, object]) -> bytes:
    return (json.dumps(data, indent=2) + "\n").encode()


def _fit(
    base: Path, source: bytes, settings: bytes, name: str, *, exposure: bool = False
) -> tuple[Path, dict[str, object]]:
    given_source = base / f"{name}-input.{'json' if exposure else 'csv'}"
    given_settings = base / f"{name}-settings.json"
    output = base / name
    given_source.write_bytes(source)
    given_settings.write_bytes(settings)
    args = ["--ams", str(given_source), "--settings", str(given_settings), "--frequency-report"]
    assert main(["validate", *args]) == 0
    assert main(["fit", *args, "--output", str(output)]) == 0
    document = cast(dict[str, object], json.loads((output / "results.json").read_bytes()))
    assert document["quantity"] == "depth"
    assert document["depth_unit"] == "m"
    assert "Depth (m)" in (output / "frequency.svg").read_text(encoding="utf-8")
    html = (output / "report.html").read_text(encoding="utf-8")
    assert "Depth (m)" in html
    assert "Probability-at-flow" not in html
    assert "No zero flow" not in html
    assert "low-discharge advisory" not in (output / "report.txt").read_text(encoding="utf-8").lower()
    with (output / "results.csv").open(encoding="utf-8", newline="") as file:
        rows = list(csv.DictReader(file))
        assert rows
        assert all(row["quantity"] == "depth" for row in rows)
    return output, document


def _replay(output: Path, source: bytes, settings: bytes, *, exposure: bool = False) -> None:
    saved = output / ("source-exposure.json" if exposure else "source-ams.csv")
    config = output / "source-settings.json"
    assert saved.read_bytes() == source
    assert config.read_bytes() == settings
    replay = output.with_name("replay")
    assert (
        main(
            [
                "fit",
                "--ams",
                str(saved),
                "--settings",
                str(config),
                "--output",
                str(replay),
                "--frequency-report",
            ]
        )
        == 0
    )
    for item in output.iterdir():
        assert item.read_bytes() == (replay / item.name).read_bytes()
    assert compare_reports([output, replay])["quantity"] == "depth"


def _csv_values(raw: bytes, *, scale: Decimal, offset: Decimal = Decimal(0)) -> bytes:
    rows = raw.decode().splitlines()
    effective = [rows[0]]
    for line in rows[1:]:
        year, value = line.split(",")
        effective.append(f"{year},{(Decimal(value) + offset) * scale}")
    return ("\r\n".join(effective) + "\r\n").encode()


def test_depth_scale_and_elevation_datum_offset_are_invariant(tmp_path: Path) -> None:
    direct = (EXAMPLES / "depth-annual.csv").read_bytes()
    config = _read("depth-annual-settings.json")
    output, expected = _fit(tmp_path, direct, _bytes(config), "metres")
    expected_coordinates = (output / "frequency-coordinates.csv").read_bytes()
    source = (EXAMPLES / "elevation-annual.csv").read_bytes()
    negative_elevation = _csv_values(source, scale=Decimal(1000), offset=Decimal(-125))
    elev = _read("elevation-annual-settings.json")
    negative_settings = {
        **elev,
        "source_length_unit": "mm",
        "reference_elevation": {"value": "-25", "unit": "m", "datum": "AHD"},
    }
    last = tmp_path
    for name, raw, settings in (
        ("millimetres", _csv_values(direct, scale=Decimal(1000)), {**config, "source_length_unit": "mm"}),
        ("elevation", source, elev),
        ("shifted_elevation", negative_elevation, negative_settings),
    ):
        last, result = _fit(tmp_path, raw, _bytes(settings), name)
        for key in ("results", "parameters", "diagnostics"):
            assert result[key] == expected[key]
        assert (last / "frequency-coordinates.csv").read_bytes() == expected_coordinates
    _replay(last, negative_elevation, _bytes(negative_settings))


def test_classified_thresholds_and_history_use_effective_depths(tmp_path: Path) -> None:
    baseline = _read("classified-exposure.json")
    baseline.pop("discharge_unit")
    baseline.update(quantity="depth", source_length_unit="m")
    config = _read("elevation-classified-exposure-settings.json")
    direct = _bytes(baseline)
    source = (EXAMPLES / "elevation-classified-exposure.json").read_bytes()
    truth, expected = _fit(
        tmp_path, direct, _bytes({**config, "source_sha256": sha256(direct).hexdigest()}), "direct", exposure=True
    )
    settings = _bytes(config)
    report, actual = _fit(tmp_path, source, settings, "historical", exposure=True)
    for key in ("results", "parameters", "diagnostics"):
        assert actual[key] == expected[key]
    positions = "frequency-coordinates.csv"
    assert (truth / positions).read_bytes() == (report / positions).read_bytes()
    bound = parse_exposure_source(source, sha256(source).hexdigest())
    assert bound.depth_input is not None
    assert bound.declared_year_count == bound.informative_year_count == 10
    assert bound.evidence.series.groups[0].threshold == bound.evidence.historical_periods[0].threshold == 10
    assert bound.evidence.historical_periods[0].known_exceedances == ((1991, 15),)
    assert "effective_decimal_depth" in (report / "exposure-positions.csv").read_text(encoding="utf-8")
    _replay(report, source, settings, exposure=True)


def test_elevation_conversion_precedes_classified_csv_likelihood() -> None:
    settings = _read("bayesian-censored-settings.json")
    settings.pop("discharge_unit")
    settings.update(quantity="depth", source_length_unit="m")
    depth = b"Year,Kind,Value,Lower,Upper\n2000,exact,0.7,,\n2001,exact,1.7,,\n2002,left_censored,,,0.8\n2003,right_censored,,1.1,\n2004,missing,,,\n2005,excluded,0,,\n"
    elevation = b"Year,Kind,Value,Lower,Upper\n2000,exact,-19300,,\n2001,exact,-18300,,\n2002,left_censored,,,-19200\n2003,right_censored,,-18900,\n2004,missing,,,\n2005,excluded,-20000,,\n"
    elevation_settings = {
        **settings,
        "quantity": "elevation",
        "source_length_unit": "mm",
        "vertical_datum": "local",
        "reference_elevation": {"value": "-20", "unit": "m", "datum": "local"},
    }
    assert validate_from_bytes(elevation, _bytes(elevation_settings)) == (6, 4)
    expected, _ = calculate_from_bytes(depth, _bytes(settings))
    actual, _ = calculate_from_bytes(elevation, _bytes(elevation_settings))
    assert actual.values == expected.values
    assert actual.parameters == expected.parameters


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ({"reference_elevation": None}, "fixed reference_elevation"),
        ({"vertical_datum": ""}, "vertical_datum"),
        ({"vertical_datum": "different datum"}, "same vertical datum"),
        ({"source_length_unit": "m3/s"}, "m or mm"),
        ({"source_discharge_unit": "m3/s"}, "incompatible"),
        ({"discharge_unit": "m3/s"}, "incompatible"),
        ({"low_discharge_warning_threshold": 1}, "discharge workflow or advisory"),
        ({"quantity": "depth"}, "cannot declare an elevation reference"),
        ({"quantity": "discharge"}, "require explicit quantity"),
    ],
)
def test_invalid_depth_declarations(change: dict[str, object], message: str) -> None:
    config = {**_read("elevation-annual-settings.json"), **change}
    with pytest.raises((TypeError, ValueError), match=message):
        validate_from_bytes((EXAMPLES / "elevation-annual.csv").read_bytes(), _bytes(config))


@pytest.mark.parametrize(
    ("token", "message"),
    [("100.0", "zero depth"), ("99.9", "negative depth"), ("", "missing.*strictly positive")],
)
def test_zero_negative_and_missing_are_distinct(token: str, message: str) -> None:
    config = _read("elevation-annual-settings.json")
    config.update(estimator="lognormal_lmoments", reference_discharge=1)
    source = f"Year,AMS\n2000,{token}\n2001,101\n2002,102\n".encode()
    with pytest.raises(ValueError, match=message):
        validate_from_bytes(source, _bytes(config))


def test_comparison_refuses_discharge_and_depth_for_the_same_source(tmp_path: Path) -> None:
    source = (EXAMPLES / "depth-annual.csv").read_bytes()
    config = _read("depth-annual-settings.json")
    depth, _ = _fit(tmp_path, source, _bytes(config), "depth")
    source_path = depth / "source-ams.csv"
    settings_path = tmp_path / "discharge-settings.json"
    config.pop("source_length_unit")
    config.update(quantity="discharge", discharge_unit="m3/s")
    settings_path.write_bytes(_bytes(config))
    discharge = tmp_path / "discharge"
    assert main(["fit", "--ams", str(source_path), "--settings", str(settings_path), "--output", str(discharge)]) == 0
    with pytest.raises(ValueError, match="same source quantity"):
        compare_reports([depth, discharge])


def test_elevation_classified_censor_rank_plot(tmp_path: Path) -> None:
    source = _read("classified-censor-ranks.json")
    source.pop("discharge_unit")
    source.update(
        quantity="elevation",
        source_length_unit="m",
        vertical_datum="local",
        reference_elevation={"value": "-20", "unit": "m", "datum": "local"},
    )
    for row in cast(list[dict[str, str | None]], source["annual"]):
        for key in ("value", "lower", "upper"):
            if (depth := row[key]) is not None:
                row[key] = str(Decimal(depth) - 20)
    raw = _bytes(source)
    config = _read("classified-censor-ranks-settings.json")
    config["source_sha256"] = sha256(raw).hexdigest()
    bundle, _ = _fit(tmp_path, raw, _bytes(config), "ranks", exposure=True)
    with (bundle / "censor-rank-bounds.csv").open(encoding="utf-8", newline="") as file:
        observed = {row["source_id"]: row for row in csv.DictReader(file)}
    assert Decimal(observed["annual-2000"]["observed_depth"]) == 6
    assert Decimal(observed["annual-2004"]["censor_lower"]) == 7
    assert Decimal(observed["annual-2004"]["censor_upper"]) == 12


def test_depth_rejects_regional_prior_and_discharge_advisory() -> None:
    source = (EXAMPLES / "elevation-classified-exposure.json").read_bytes()
    settings = _read("classified-exposure-regional-fixed-settings.json")
    settings["source_sha256"] = sha256(source).hexdigest()
    with pytest.raises(ValueError, match="discharge workflow or advisory"):
        validate_from_bytes(source, _bytes(settings))
    settings = _read("elevation-classified-exposure-settings.json")
    settings["low_discharge_warning_threshold"] = 0.001
    with pytest.raises(ValueError, match="discharge workflow or advisory"):
        validate_from_bytes(source, _bytes(settings))


@pytest.mark.parametrize(
    ("source", "settings"),
    [
        ("depth-annual.csv", "depth-annual-settings.json"),
        ("elevation-classified-exposure.json", "elevation-classified-exposure-settings.json"),
    ],
)
def test_validation_reports_effective_quantity(source: str, settings: str, capsys: pytest.CaptureFixture[str]) -> None:
    args = ["--ams", str(EXAMPLES / source), "--settings", str(EXAMPLES / settings), "--format", "json"]
    assert main(["validate", *args]) == 0
    receipt = json.loads(capsys.readouterr().out)
    assert receipt["quantity"] == "depth"
    assert receipt["depth_unit"] == "m"


@pytest.mark.parametrize("quantity", ["discharge", "depth", "elevation"])
def test_exposure_has_one_quantity_declaration(quantity: str) -> None:
    source = (EXAMPLES / "elevation-classified-exposure.json").read_bytes()
    settings = _read("elevation-classified-exposure-settings.json")
    settings["quantity"] = quantity
    with pytest.raises(ValueError, match="only in the classified exposure source"):
        validate_from_bytes(source, _bytes(settings))


@pytest.mark.parametrize("unit", ["m", "mm", "metres"])
def test_length_label_cannot_substitute_for_quantity(unit: str) -> None:
    settings = _read("ordinary-settings.json")
    settings["discharge_unit"] = unit
    source = (EXAMPLES / "elevation-annual.csv").read_bytes()
    with pytest.raises(ValueError, match="length unit"):
        validate_from_bytes(source, _bytes(settings))
    exposure = _read("classified-exposure.json")
    exposure["discharge_unit"] = unit
    raw = _bytes(exposure)
    with pytest.raises(ValueError, match="length unit"):
        parse_exposure_source(raw, sha256(raw).hexdigest())
