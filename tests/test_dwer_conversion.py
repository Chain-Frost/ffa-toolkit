"""Synthetic cross-tab and admitted downstream input checks for #189."""

import csv
import json
from datetime import date, datetime, timedelta
from hashlib import sha256
from pathlib import Path
from typing import cast

import pytest
from openpyxl import Workbook

from ffa_methods.cli import main
from ffa_methods.dwer_conversion import MANIFEST, Selection, WaterYear, convert_dwer

HEADER = (
    "Site Ref",
    "Collected Date",
    "Discharge (m³/s) MEAN",
    "Quality",
    "Discharge (m³/s) MAX",
    "Quality",
    "Discharge (m³/s) MIN",
    "Quality",
    "Stage (m) MAX",
    "Quality",
    "Daily volume",
    "Quality",
)
_TestCell = str | date | int | float | None
EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"


def _record(station: _TestCell, day: _TestCell, flow: _TestCell, quality: _TestCell = "17") -> tuple[_TestCell, ...]:
    return station, day, 9000, "mean", flow, quality, 7000, "min", 8000, "stage", 6000, "volume"


def _xlsx(path: Path, rows: list[tuple[_TestCell, ...]], *, matching_second_sheet: bool = False) -> None:
    book = Workbook()
    derived = book.worksheets[0]
    derived.title = "Sheet1"
    derived.append(HEADER if matching_second_sheet else ("Pivot", "Annual summary"))
    derived.append(_record("001", date(1975, 12, 12), 99999))
    sheet = book.create_sheet("DR export")
    sheet.append(())
    sheet.append(HEADER)
    for row in rows:
        sheet.append(row)
    book.save(path)
    book.close()


def _csv(path: Path, rows: list[tuple[_TestCell, ...]], header: tuple[str, ...] = HEADER) -> None:
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def _document(path: Path) -> dict[str, object]:
    return cast(dict[str, object], json.loads(path.read_bytes()))


def _stations(path: Path) -> dict[str, dict[str, object]]:
    entries = cast(list[dict[str, object]], _document(path / MANIFEST)["stations"])
    return {cast(str, item["station_id"]): item for item in entries}


def test_workbook_sites_water_year_precision_and_leap_date(tmp_path: Path) -> None:
    source = tmp_path / "daily.xlsx"
    peak = "657.580000000000000001"
    _xlsx(
        source,
        [
            _record("001", datetime(1976, 2, 29, 3), peak, "opaque B"),
            _record("001", date(1975, 12, 10), peak, "01"),
            _record("001", date(1975, 12, 10), peak, "01"),
            _record("001", date(1975, 5, 31), "0"),
            _record("001", date(1974, 12, 5), "0"),
            _record("002", date(1975, 12, 31), None),
            _record("012", date(1975, 8, 1), "12.34"),
            _record("001", date(1975, 7, 1), "510"),
            (),
        ],
    )
    original = source.read_bytes()
    names = tmp_path / "names.json"
    names.write_text('{"001": "MtSamson"}', encoding="utf-8")
    out = tmp_path / "july"
    summary = convert_dwer(source, out, WaterYear(7, "end"), station_names=names)
    assert source.read_bytes() == original
    assert summary["stations_selected"] == 3
    assert summary["stations_exported"] == 2
    assert summary["years_exported"] == 3
    assert summary["years_zero"] == 1
    assert summary["years_missing"] == 1
    assert (out / "AMS_001_MtSamson.csv").read_bytes() == f"Year,AMS\n1975,0\n1976,{peak}\n".encode()
    assert (out / "AMS_012.csv").read_bytes() == b"Year,AMS\n1976,12.34\n"
    assert not (out / "AMS_002.csv").exists()
    manifest = _document(out / MANIFEST)
    metadata = cast(dict[str, object], manifest["source"])
    assert metadata == {
        "filename": "daily.xlsx",
        "sha256": sha256(original).hexdigest(),
        "worksheet": "DR export",
        "header_row": 2,
        "columns": {"site": 1, "date": 2, "maximum": 5, "quality": 6},
        "nonblank_rows": 8,
    }
    stations = _stations(out)
    assert stations["002"]["ams_csv"] is None
    zero, flood = cast(list[dict[str, object]], stations["001"]["years"])
    assert zero["year"] == 1975
    assert zero["partial_start"] is True
    assert zero["expected_days"] == 365
    assert zero["zero_discharge_days"] == 2
    assert flood["partial_end"] is True
    assert flood["expected_days"] == 366
    assert flood["valid_discharge_days"] == 3
    assert flood["gap_days"] == 363
    assert flood["duplicate_rows"] == 1
    assert flood["peak_observations"] == [
        {"date": "1975-12-10", "quality_code": "01", "row_numbers": [4, 5]},
        {"date": "1976-02-29", "quality_code": "opaque B", "row_numbers": [3]},
    ]
    qa = _document(out / "QA_001_MtSamson.json")
    assert qa["source_sha256"] == sha256((out / "AMS_001_MtSamson.csv").read_bytes()).hexdigest()
    assert qa["water_year_start"] == "07-01"
    assert all("peak_date" not in year for year in cast(list[dict[str, object]], qa["years"]))

    calendar = tmp_path / "calendar"
    convert_dwer(source, calendar, WaterYear(1, "end"), selection=Selection(("001",), 1975, 1976))
    assert (calendar / "AMS_001.csv").read_bytes() == f"Year,AMS\n1975,{peak}\n1976,{peak}\n".encode()
    october = tmp_path / "october"
    convert_dwer(source, october, WaterYear(10, "start"), selection=Selection(("001",), 1974, 1975))
    assert (october / "AMS_001.csv").read_bytes() == f"Year,AMS\n1974,510\n1975,{peak}\n".encode()


def test_missing_and_conflicting_records_are_traceable(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    source = tmp_path / "daily.csv"
    _csv(
        source,
        [
            _record("01", "1974-12-31", "70", "X"),
            _record("01", "1974-12-31", "71", "X"),
            _record("01", "1974-12-30", "80", "X"),
            _record("01", "1974-12-30", "80", "Y"),
            _record("01", "1974-12-29", "3", "uninterpreted"),
            _record("01", "1974-12-28", "not recorded"),
            _record("01", "1974-12-27", "NaN"),
            _record("01", "1974-12-26", "-1"),
            _record("01", "1974-12-25", "Infinity"),
            _record("01", "1974-12-24", None),
            _record("01", "1974-12-23", "1", "bad\nquality"),
            _record("01", "01/02/1976", "99"),
            _record("01", "1975-02-29", "99"),
            _record("01", "1976-01-01", "0"),
            _record("01", "1977-01-01", "100"),
            _record(None, "1974-12-22", "120"),
        ],
    )
    out = tmp_path / "output"
    summary = convert_dwer(source, out, WaterYear(1, "start"), selection=Selection(("01",), 1974, 1976))
    assert (out / "AMS_01.csv").read_bytes() == b"Year,AMS\n1974,3\n1976,0\n"
    station = _stations(out)["01"]
    assert station["outside_year_rows"] == [16]
    old, missing, _ = cast(list[dict[str, object]], station["years"])
    assert old["conflict_days"] == 2
    assert old["blank_discharge_days"] == 1
    assert old["invalid_discharge_days"] == 4
    assert old["invalid_quality_days"] == 1
    assert old["valid_discharge_days"] == 2
    assert old["observed_days"] == 9
    assert old["status"] == "incomplete"
    assert missing["status"] == "missing"
    assert missing["peak_discharge"] is None
    assert missing["gap_days"] == 365
    assert missing["missing_discharge_periods"] == [{"start": "1975-01-01", "end": "1975-12-31"}]
    conflicts = cast(list[dict[str, object]], station["duplicate_days"])
    assert [item["row_numbers"] for item in conflicts] == [[4, 5], [2, 3]]
    assert all(item["status"] == "unresolved" for item in conflicts)
    issues = cast(list[dict[str, object]], _document(out / MANIFEST)["issues"])
    assert {item["row"]: item["code"] for item in issues} == {
        7: "invalid_discharge",
        8: "invalid_discharge",
        9: "invalid_discharge",
        10: "invalid_discharge",
        12: "invalid_quality",
        13: "invalid_date",
        14: "invalid_date",
        17: "invalid_site",
    }
    assert summary["unresolved_row_count"] == 3
    assert summary["conflict_days"] == 2
    assert (
        main(
            [
                "validate",
                "--ams",
                str(out / "AMS_01.csv"),
                "--settings",
                str(EXAMPLES / "fixed-gev-settings.json"),
                "--format",
                "json",
            ]
        )
        == 2
    )
    assert "1976" in json.loads(capsys.readouterr().out)["error"]["message"]


def test_workbook_requires_explicit_ambiguous_sheet_and_rejects_computed_values(tmp_path: Path) -> None:
    source = tmp_path / "ambiguous.xlsx"
    _xlsx(
        source,
        [_record("001", date(2024, 1, 1), "=123+1"), _record("001", date(2024, 1, 2), "2")],
        matching_second_sheet=True,
    )
    with pytest.raises(ValueError, match="multiple possible DWER worksheets"):
        convert_dwer(source, tmp_path / "ambiguous", WaterYear(1, "end"))
    out = tmp_path / "explicit"
    convert_dwer(source, out, WaterYear(1, "end"), worksheet="DR export")
    assert (out / "AMS_001.csv").read_bytes() == b"Year,AMS\n2024,2\n"
    assert cast(list[dict[str, object]], _document(out / MANIFEST)["issues"])[0]["raw"] == "=123+1"


def test_excel_numeric_station_with_leading_zero_format(tmp_path: Path) -> None:
    source = tmp_path / "numeric.xlsx"
    book = Workbook()
    sheet = book.worksheets[0]
    sheet.append(HEADER)
    sheet.append(_record(1, date(2024, 1, 1), 2))
    sheet["A2"].number_format = "000"
    book.save(source)
    book.close()
    out = tmp_path / "formatted"
    convert_dwer(source, out, WaterYear(1, "end"))
    assert (out / "AMS_001.csv").read_bytes() == b"Year,AMS\n2024,2\n"


@pytest.mark.parametrize(
    ("header", "message"),
    [
        ((*HEADER, "  site ref "), "duplicate source column"),
        ((*HEADER[:4], "Discharge (ML/d) MAX", *HEADER[5:]), "m³/s units"),
        ((*HEADER[:4], "Discharge (m^3/s) MAX", *HEADER[5:]), "m³/s units"),
        ((*HEADER[:5], "Wrong quality", *HEADER[6:]), "Quality immediately after"),
        ((*HEADER, "Discharge (m3/s) MAX"), "m³/s units"),
    ],
)
def test_rejects_ambiguous_layouts(tmp_path: Path, header: tuple[str, ...], message: str) -> None:
    source = tmp_path / "bad.csv"
    _csv(source, [], header)
    out = tmp_path / "out"
    with pytest.raises(ValueError, match=message):
        convert_dwer(source, out, WaterYear(7, "end"))
    assert not out.exists()


def test_no_overwrite_or_unsafe_station_output(tmp_path: Path) -> None:
    source = tmp_path / "daily.csv"
    _csv(source, [_record("A", "2024-01-01", "2"), _record("a", "2024-05-01", "5")])
    out = tmp_path / "out"
    with pytest.raises(ValueError, match="filename collision"):
        convert_dwer(source, out, WaterYear(1, "end"))
    assert not out.exists()
    out.mkdir()
    with pytest.raises(FileExistsError, match="already exists"):
        convert_dwer(source, out, WaterYear(1, "end"))
    assert not list(out.iterdir())
    names = tmp_path / "names.json"
    names.write_text('{"A": "../escape"}', encoding="utf-8")
    with pytest.raises(ValueError, match="unsafe filename component"):
        convert_dwer(source, tmp_path / "unsafe", WaterYear(1, "end"), station_names=names)


def test_cli_roundtrip_and_explicit_year_rule(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    source = tmp_path / "complete.csv"
    first_day = date(2000, 1, 1)
    days = [first_day + timedelta(days=i) for i in range((date(2010, 1, 1) - first_day).days)]
    _csv(source, [_record("012", day.isoformat(), day.year - 1990) for day in days[::-1]])
    out = tmp_path / "converted"
    command = ["convert-dwer", "--input", str(source), "--output", str(out), "--format", "json"]
    assert main(command) == 2
    assert json.loads(capsys.readouterr().out)["error"]["code"] == "invalid_arguments"
    assert main([*command, "--water-year-start-month", "1", "--year-label", "end"]) == 0
    summary = json.loads(capsys.readouterr().out)
    assert summary["years_exported"] == 10
    assert summary["years_missing"] == summary["years_incomplete"] == summary["warning_count"] == 0
    source_ams = out / "AMS_012.csv"
    assert source_ams.read_bytes() == (EXAMPLES / "fixed-gev-ams.csv").read_bytes().replace(b"\r\n", b"\n")
    args = ["--ams", str(source_ams), "--settings", str(EXAMPLES / "fixed-gev-settings.json")]
    assert main(["validate", *args]) == 0
    assert main(["fit", *args, "--output", str(tmp_path / "fit")]) == 0
    assert (tmp_path / "fit").is_dir()


@pytest.mark.parametrize(
    ("start_month", "label", "years"),
    [(0, "start", (2000, 2001)), (7, "end", (1, 2)), (7, "start", (9998, 9999)), (1, "end", (2001, 2000))],
)
def test_invalid_water_year_configuration(tmp_path: Path, start_month: int, label: str, years: tuple[int, int]) -> None:
    assert (
        main(
            [
                "convert-dwer",
                "--input",
                str(tmp_path / "dwer.csv"),
                "--output",
                str(tmp_path / "out"),
                "--water-year-start-month",
                str(start_month),
                "--year-label",
                label,
                "--first-year",
                str(years[0]),
                "--last-year",
                str(years[1]),
                "--format",
                "json",
            ]
        )
        == 2
    )
