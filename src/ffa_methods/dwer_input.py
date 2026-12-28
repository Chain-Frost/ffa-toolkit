"""Read DWER cross-tab source records without evaluating spreadsheet values."""

import csv
from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field
from datetime import date, datetime
from decimal import Decimal
from io import BytesIO, StringIO
from pathlib import Path
from re import fullmatch
from typing import Protocol, cast
from xml.etree.ElementTree import ParseError
from zipfile import BadZipFile

from defusedxml import DefusedXmlException
from openpyxl import load_workbook
from openpyxl.utils.exceptions import InvalidFileException

from ffa_methods.legacy.project import parse_number

_SITE = "site ref"
_DATE = "collected date"
_MAX_DISCHARGE = {"discharge (m³/s) max", "discharge (m3/s) max"}
_QUALITY = "quality"


class _ExcelCell(Protocol):
    @property
    def value(self) -> object: ...
    @property
    def data_type(self) -> str: ...
    @property
    def number_format(self) -> str | None: ...


class _Worksheet(Protocol):
    @property
    def title(self) -> str: ...
    def reset_dimensions(self) -> None: ...
    def iter_rows(self) -> Iterator[tuple[_ExcelCell, ...]]: ...


class _Workbook(Protocol):
    @property
    def worksheets(self) -> Sequence[_Worksheet]: ...
    def close(self) -> None: ...


_Cell = _ExcelCell | str | None
_Row = Sequence[_Cell]


@dataclass(frozen=True, slots=True)
class Columns:
    site: int
    date: int
    maximum: int
    quality: int


@dataclass(frozen=True, slots=True)
class SourceObservation:
    row: int
    discharge: Decimal | None
    quality: str | None
    invalid_discharge: str | None
    invalid_quality: str | None

    def daily_values(self) -> tuple[Decimal | None, str | None, str | None, str | None]:
        return self.discharge, self.quality, self.invalid_discharge, self.invalid_quality


@dataclass(slots=True)
class SourceRecords:
    worksheet: str | None
    header_row: int
    columns: Columns
    sites: dict[str, dict[date, list[SourceObservation]]] = field(
        default_factory=dict[str, dict[date, list[SourceObservation]]]
    )
    issues: list[dict[str, object]] = field(default_factory=list[dict[str, object]])
    row_count: int = 0


def _value(cell: _Cell) -> object:
    return cell if cell is None or isinstance(cell, str) else cell.value


def _text(value: object) -> str | None:
    return None if value is None else str(value)


def _is_blank(value: object) -> bool:
    return value is None or (isinstance(value, str) and not value.strip())


def _first_record(rows: Iterator[_Row]) -> tuple[int, _Row]:
    for index, row in enumerate(rows, start=1):
        if not all(_is_blank(_value(cell)) for cell in row):
            return index, row
    return 0, ()


def _headers(row: _Row) -> list[str]:
    return [" ".join((_text(_value(cell)) or "").split()).casefold() for cell in row]


def _looks_like_export(headers: list[str]) -> bool:
    return (
        _SITE in headers
        and _DATE in headers
        and any(header.startswith("discharge") and header.endswith(" max") for header in headers)
    )


def _columns(headers: list[str], location: str) -> Columns:
    unique = [header for header in headers if header and header != _QUALITY]
    if len(unique) != len(set(unique)):
        msg = f"{location}: duplicate source column names"
        raise ValueError(msg)
    maximum = [index for index, name in enumerate(headers) if name.startswith("discharge") and name.endswith(" max")]
    if len(maximum) != 1 or headers[maximum[0]] not in _MAX_DISCHARGE:
        msg = f"{location}: expected one Discharge (m³/s) MAX column with unambiguous m³/s units"
        raise ValueError(msg)
    index = maximum[0]
    if index + 1 >= len(headers) or headers[index + 1] != _QUALITY:
        msg = f"{location}: expected Quality immediately after Discharge (m³/s) MAX"
        raise ValueError(msg)
    if _SITE not in headers or _DATE not in headers:
        msg = f"{location}: missing Site Ref or Collected Date column"
        raise ValueError(msg)
    return Columns(headers.index(_SITE), headers.index(_DATE), index, index + 1)


def _cell(row: _Row, index: int) -> _Cell:
    return row[index] if index < len(row) else None


def _can_read(cell: _Cell) -> bool:
    return cell is None or isinstance(cell, str) or cell.data_type not in {"e", "f"}


def _identity(cell: _Cell) -> str | None:
    value = _value(cell)
    if not _can_read(cell) or not isinstance(value, (int, float, str)) or isinstance(value, bool):
        return None
    if isinstance(value, float) and not value.is_integer():
        return None
    if isinstance(value, str):
        return value.strip()
    integer = int(value)
    number_format = None if cell is None or isinstance(cell, str) else cell.number_format
    if number_format is not None and fullmatch(r"0+", number_format):
        return str(integer).zfill(len(number_format))
    return str(integer)


def _quality(cell: _Cell) -> str | None:
    value = _value(cell)
    if _is_blank(value):
        return None
    if isinstance(value, str):
        if not _can_read(cell) or not value.isprintable():
            msg = "quality must be an opaque text or integer code"
            raise ValueError(msg)
        return value
    code = _identity(cell)
    if code is None:
        msg = "quality must be an opaque text or integer code"
        raise ValueError(msg)
    return code


def _date(cell: _Cell) -> date:
    value = _value(cell)
    if _can_read(cell):
        if isinstance(value, datetime):
            return value.date()
        if isinstance(value, date):
            return value
        if isinstance(value, str) and fullmatch(r"[0-9]{4}-[0-9]{2}-[0-9]{2}", value.strip()):
            return date.fromisoformat(value.strip())
    msg = "date must be an Excel date or ISO YYYY-MM-DD"
    raise ValueError(msg)


def _discharge(cell: _Cell) -> Decimal | None:
    value = _value(cell)
    if _is_blank(value):
        return None
    if not _can_read(cell) or not isinstance(value, (int, float, str)) or isinstance(value, bool):
        msg = "discharge must be a finite nonnegative decimal"
        raise ValueError(msg)
    discharge = parse_number(str(value).strip(), context="maximum discharge")
    if discharge < 0:
        msg = "discharge must be nonnegative"
        raise ValueError(msg)
    return discharge


def _read_observation(records: SourceRecords, number: int, row: _Row, station: str, day: date) -> SourceObservation:
    flow_cell = _cell(row, records.columns.maximum)
    quality_cell = _cell(row, records.columns.quality)
    fields = {"row": number, "station_id": station, "date": day.isoformat()}
    invalid_flow = invalid_quality = None
    try:
        flow = _discharge(flow_cell)
    except ValueError as exc:
        flow = None
        invalid_flow = _text(_value(flow_cell))
        records.issues.append({**fields, "code": "invalid_discharge", "raw": invalid_flow, "detail": str(exc)})
    try:
        quality = _quality(quality_cell)
    except ValueError as exc:
        quality = None
        invalid_quality = _text(_value(quality_cell))
        records.issues.append({**fields, "code": "invalid_quality", "raw": invalid_quality, "detail": str(exc)})
    return SourceObservation(number, flow, quality, invalid_flow, invalid_quality)


def _read_rows(rows: Iterator[_Row], *, worksheet: str | None) -> SourceRecords:
    header_row, header = _first_record(rows)
    location = f"worksheet {worksheet!r}" if worksheet is not None else "CSV"
    records = SourceRecords(worksheet, header_row, _columns(_headers(header), location))
    for number, row in enumerate(rows, start=header_row + 1):
        if all(_is_blank(_value(cell)) for cell in row):
            continue
        records.row_count += 1
        station_cell = _cell(row, records.columns.site)
        station = _identity(station_cell)
        if not station or not station.isprintable():
            records.issues.append({"row": number, "code": "invalid_site", "raw": _text(_value(station_cell))})
            continue
        station_dates = records.sites.setdefault(station, {})
        date_cell = _cell(row, records.columns.date)
        try:
            day = _date(date_cell)
        except ValueError as exc:
            records.issues.append(
                {
                    "row": number,
                    "station_id": station,
                    "code": "invalid_date",
                    "raw": _text(_value(date_cell)),
                    "detail": str(exc),
                }
            )
            continue
        station_dates.setdefault(day, []).append(_read_observation(records, number, row, station, day))
    return records


def _select_sheet(workbook: _Workbook, requested: str | None) -> _Worksheet:
    if requested is not None:
        for sheet in workbook.worksheets:
            if sheet.title == requested:
                sheet.reset_dimensions()
                return sheet
        msg = f"worksheet {requested!r} was not found"
        raise ValueError(msg)
    matching: list[_Worksheet] = []
    for sheet in workbook.worksheets:
        sheet.reset_dimensions()
        rows = sheet.iter_rows()
        try:
            _, header = _first_record(rows)
        finally:
            # Stop each worksheet stream after inspecting the header.
            close = getattr(rows, "close", None)
            if close is not None:
                close()
        if _looks_like_export(_headers(header)):
            matching.append(sheet)
    if len(matching) != 1:
        candidates = ", ".join(repr(sheet.title) for sheet in matching)
        msg = (
            f"multiple possible DWER worksheets: {candidates}; select --worksheet explicitly"
            if matching
            else "no worksheet starts with the required DWER Site Ref, Collected Date and Discharge MAX headers"
        )
        raise ValueError(msg)
    return matching[0]


def read_dwer(path: Path, data: bytes, worksheet: str | None) -> SourceRecords:
    """Read the raw export using output-independent logical row numbers."""
    kind = path.suffix.lower()
    try:
        if kind == ".csv":
            if worksheet is not None:
                msg = "--worksheet requires an XLSX input"
                raise ValueError(msg)
            if b"\x00" in data:
                msg = "DWER CSV contains NUL bytes"
                raise ValueError(msg)
            return _read_rows(csv.reader(StringIO(data.decode("utf-8-sig"), newline=""), strict=True), worksheet=None)
        if kind == ".xlsx":
            workbook = cast(_Workbook, load_workbook(BytesIO(data), read_only=True, data_only=False, keep_links=False))
            try:
                sheet = _select_sheet(workbook, worksheet)
                return _read_rows(sheet.iter_rows(), worksheet=sheet.title)
            finally:
                workbook.close()
    except (BadZipFile, DefusedXmlException, InvalidFileException, KeyError, ParseError, SyntaxError, csv.Error) as exc:
        msg = f"malformed DWER {kind} source: {exc}"
        raise ValueError(msg) from exc
    msg = "DWER input must be an .xlsx workbook or a UTF-8 .csv export"
    raise ValueError(msg)
