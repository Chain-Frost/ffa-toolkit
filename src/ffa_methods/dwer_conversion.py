"""Aggregate DWER daily maxima and write an auditable data-preparation bundle."""

import json
from calendar import monthrange
from collections import Counter
from dataclasses import asdict, dataclass, field
from datetime import date
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
from re import fullmatch
from typing import Literal, cast

from ffa_methods.dwer_input import SourceObservation, SourceRecords, read_dwer
from ffa_methods.output_path import validate_output_path

MANIFEST = "dwer-extraction.json"
_DISCHARGE_UNIT = "m3/s"


@dataclass(frozen=True, slots=True)
class WaterYear:
    start_month: int
    label: Literal["start", "end"]

    def __post_init__(self) -> None:
        if not 1 <= self.start_month <= 12 or self.label not in {"start", "end"}:
            msg = "choose a water-year start month (1-12) and a start or end year label"
            raise ValueError(msg)

    @property
    def label_offset(self) -> int:
        return int(self.start_month != 1 and self.label == "end")

    def validate_label(self, year: int) -> None:
        start = year - self.label_offset
        if start < 1 or start + int(self.start_month != 1) > 9999:
            msg = f"water-year label {year} does not define a representable date range"
            raise ValueError(msg)

    def year_for(self, day: date) -> int:
        return day.year - (day.month < self.start_month) + self.label_offset

    def period(self, year: int) -> tuple[date, date]:
        self.validate_label(year)
        start_year = year - self.label_offset
        end_year = start_year + (self.start_month != 1)
        end_month = (self.start_month - 2) % 12 + 1
        return date(start_year, self.start_month, 1), date(end_year, end_month, monthrange(end_year, end_month)[1])


@dataclass(frozen=True, slots=True)
class Selection:
    stations: tuple[str, ...] = ()
    first_year: int | None = None
    last_year: int | None = None

    def validate(self, year_rule: WaterYear) -> None:
        if len(set(self.stations)) != len(self.stations):
            msg = "supply each --station only once"
            raise ValueError(msg)
        for label in (self.first_year, self.last_year):
            if label is not None:
                year_rule.validate_label(label)
        if self.first_year is not None and self.last_year is not None and self.first_year > self.last_year:
            msg = "--first-year must not be greater than --last-year"
            raise ValueError(msg)


_ALL_YEARS = Selection()


@dataclass(frozen=True, slots=True)
class Peak:
    date: str
    row_numbers: tuple[int, ...]
    quality_code: str | None


@dataclass(frozen=True, slots=True)
class Gap:
    start: str
    end: str


@dataclass(slots=True)
class AnnualExtraction:
    year: int
    period_start: str
    period_end: str
    expected_days: int
    observed_days: int
    partial_start: bool
    partial_end: bool
    valid_discharge_days: int = 0
    zero_discharge_days: int = 0
    blank_discharge_days: int = 0
    invalid_discharge_days: int = 0
    invalid_quality_days: int = 0
    conflict_days: int = 0
    duplicate_rows: int = 0
    peak_discharge: str | None = None
    peak_observations: list[Peak] = field(default_factory=list[Peak])
    missing_discharge_periods: list[Gap] = field(default_factory=list[Gap])

    @property
    def status(self) -> str:
        if self.valid_discharge_days == 0:
            return "missing"
        return "complete" if self.valid_discharge_days == self.expected_days else "incomplete"

    def manifest_entry(self) -> dict[str, object]:
        return {
            **asdict(self),
            "status": self.status,
            "gap_days": self.expected_days - self.observed_days,
            "discharge_gap_days": self.expected_days - self.valid_discharge_days,
        }

    def qa_entry(self, station: str) -> dict[str, object]:
        reference = f"{MANIFEST}: station {station}, water year {self.year}"
        result: dict[str, object] = {"year": self.year, "completeness": self.status, "evidence_refs": [reference]}
        if len(self.peak_observations) == 1:
            result["peak_date"] = self.peak_observations[0].date
        if self.missing_discharge_periods:
            result["monitoring_gaps"] = [
                {"start": gap.start, "end": gap.end, "reference": reference} for gap in self.missing_discharge_periods
            ]
        return result


@dataclass(slots=True)
class SiteExtraction:
    station_id: str
    station_name: str | None
    observed_start: date | None
    observed_end: date | None
    years: list[AnnualExtraction]
    duplicate_days: list[dict[str, object]]
    outside_year_rows: list[int]

    def files(self, filenames: tuple[str, str], year_rule: WaterYear) -> dict[str, bytes]:
        ams_name, qa_name = filenames
        values = [f"{year.year},{year.peak_discharge}\n" for year in self.years if year.peak_discharge is not None]
        numeric = f"Year,AMS\n{''.join(values)}".encode("ascii")
        return {
            ams_name: numeric,
            qa_name: _json_bytes(
                {
                    "schema_version": "ffa-ams-qa-evidence/1",
                    "station_id": self.station_id,
                    "discharge_unit": _DISCHARGE_UNIT,
                    "source_sha256": sha256(numeric).hexdigest(),
                    "water_year_start": f"{year_rule.start_month:02d}-01",
                    "water_year_label": year_rule.label,
                    "years": [year.qa_entry(self.station_id) for year in self.years],
                }
            ),
        }

    def manifest_entry(self, filenames: tuple[str, str] | None) -> dict[str, object]:
        return {
            "station_id": self.station_id,
            "station_name": self.station_name,
            "observed_start": self.observed_start.isoformat() if self.observed_start is not None else None,
            "observed_end": self.observed_end.isoformat() if self.observed_end is not None else None,
            "ams_csv": filenames[0] if filenames else None,
            "qa_evidence": filenames[1] if filenames else None,
            "outside_year_rows": self.outside_year_rows,
            "duplicate_days": self.duplicate_days,
            "years": [year.manifest_entry() for year in self.years],
        }


def _json_bytes(value: object) -> bytes:
    return (json.dumps(value, indent=2, allow_nan=False) + "\n").encode("utf-8")


def _number(discharge: Decimal) -> str:
    return "0" if discharge == 0 else str(discharge)


def _gap(start: int, end: int) -> Gap:
    return Gap(date.fromordinal(start).isoformat(), date.fromordinal(end).isoformat())


def _daily_observation(
    annual: AnnualExtraction, day: date, entries: list[SourceObservation], duplicate_days: list[dict[str, object]]
) -> SourceObservation | None:
    first = entries[0]
    if len(entries) > 1:
        conflict = any(item.daily_values() != first.daily_values() for item in entries[1:])
        details: dict[str, object] = {"date": day.isoformat(), "row_numbers": [item.row for item in entries]}
        if conflict:
            annual.conflict_days += 1
            duplicate_days.append(
                {
                    **details,
                    "status": "unresolved",
                    "observations": [
                        {
                            "row": item.row,
                            "discharge": _number(item.discharge) if item.discharge is not None else None,
                            "quality_code": item.quality,
                            "invalid_discharge": item.invalid_discharge,
                            "invalid_quality": item.invalid_quality,
                        }
                        for item in entries
                    ],
                }
            )
            return None
        annual.duplicate_rows += len(entries) - 1
        duplicate_days.append({**details, "status": "collapsed"})
    if first.invalid_quality is not None:
        annual.invalid_quality_days += 1
    if first.invalid_discharge is not None:
        annual.invalid_discharge_days += 1
    elif first.discharge is None:
        annual.blank_discharge_days += 1
    return first


def _extract_year(
    year: int,
    period: tuple[date, date],
    station_period: tuple[date | None, date | None],
    days: list[tuple[date, list[SourceObservation]]],
    duplicate_days: list[dict[str, object]],
) -> AnnualExtraction:
    start, end = period
    observed_start, observed_end = station_period
    result = AnnualExtraction(
        year,
        start.isoformat(),
        end.isoformat(),
        (end - start).days + 1,
        len(days),
        observed_start is not None and start < observed_start <= end,
        observed_end is not None and start <= observed_end < end,
    )
    next_day = start.toordinal()
    maximum: Decimal | None = None
    for day, entries in days:
        record = _daily_observation(result, day, entries, duplicate_days)
        if record is None or record.discharge is None:
            continue
        ordinal = day.toordinal()
        if next_day < ordinal:
            result.missing_discharge_periods.append(_gap(next_day, ordinal - 1))
        next_day = ordinal + 1
        flow = record.discharge
        result.valid_discharge_days += 1
        result.zero_discharge_days += int(flow == 0)
        if maximum is None or flow > maximum:
            maximum = flow
            result.peak_observations.clear()
        if flow == maximum:
            result.peak_observations.append(Peak(day.isoformat(), tuple(item.row for item in entries), record.quality))
    if next_day <= end.toordinal():
        result.missing_discharge_periods.append(_gap(next_day, end.toordinal()))
    if maximum is not None:
        result.peak_discharge = _number(maximum)
    return result


def _extract_station(
    station: str,
    name: str | None,
    records: SourceRecords,
    selection: Selection,
    rule: WaterYear,
) -> SiteExtraction:
    by_year: dict[int, list[tuple[date, list[SourceObservation]]]] = {}
    observed: list[date] = []
    invalid_year_rows: list[int] = []
    for day, entries in sorted(records.sites[station].items()):
        label = rule.year_for(day)
        try:
            rule.validate_label(label)
        except ValueError as exc:
            for entry in entries:
                invalid_year_rows.append(entry.row)
                records.issues.append(
                    {
                        "row": entry.row,
                        "station_id": station,
                        "date": day.isoformat(),
                        "code": "invalid_water_year",
                        "detail": str(exc),
                    }
                )
            continue
        observed.append(day)
        by_year.setdefault(label, []).append((day, entries))
    first = selection.first_year if selection.first_year is not None else min(by_year, default=None)
    last = selection.last_year if selection.last_year is not None else max(by_year, default=None)
    years = range(first, last + 1) if first is not None and last is not None else range(0)
    start, end = (observed[0], observed[-1]) if observed else (None, None)
    duplicates: list[dict[str, object]] = []
    return SiteExtraction(
        station,
        name,
        start,
        end,
        [_extract_year(year, rule.period(year), (start, end), by_year.get(year, []), duplicates) for year in years],
        duplicates,
        sorted(
            invalid_year_rows
            + [obs.row for year, days in by_year.items() if year not in years for _, rows in days for obs in rows]
        ),
    )


def _mapping_pairs(pairs: list[tuple[str, object]]) -> dict[str, object]:
    names = dict(pairs)
    if len(names) != len(pairs):
        msg = "station name mapping contains duplicate keys"
        raise ValueError(msg)
    return names


def _station_names(path: Path | None) -> tuple[dict[str, str], str | None]:
    if path is None:
        return {}, None
    data = path.read_bytes()
    document = cast(object, json.loads(data.decode("utf-8-sig"), object_pairs_hook=_mapping_pairs))
    if not isinstance(document, dict):
        msg = "station names must be a JSON object mapping site IDs to names"
        raise TypeError(msg)
    result: dict[str, str] = {}
    for station, name in cast(dict[str, object], document).items():
        if not isinstance(name, str) or not name:
            msg = f"station name for {station!r} must be nonempty text"
            raise ValueError(msg)
        result[station] = name
    return result, sha256(data).hexdigest()


def _filenames(site: SiteExtraction) -> tuple[str, str]:
    parts = [site.station_id] if site.station_name is None else [site.station_id, site.station_name]
    for part in parts:
        if fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", part) is None:
            msg = f"unsafe filename component {part!r} for site {site.station_id!r}"
            raise ValueError(msg)
    suffix = "_".join(parts)
    ams = f"AMS_{suffix}.csv"
    if len(ams) > 255:
        msg = f"filename for site {site.station_id!r} is longer than 255 characters"
        raise ValueError(msg)
    return ams, f"QA_{suffix}.json"


def _output_files(sites: list[SiteExtraction], rule: WaterYear) -> tuple[dict[str, bytes], list[dict[str, object]]]:
    files: dict[str, bytes] = {}
    used_filenames: set[str] = set()
    station_entries: list[dict[str, object]] = []
    for site in sites:
        names = None
        if any(year.peak_discharge is not None for year in site.years):
            names = _filenames(site)
            for filename in names:
                if filename.casefold() in used_filenames:
                    msg = f"output filename collision: {filename}"
                    raise ValueError(msg)
                used_filenames.add(filename.casefold())
            files.update(site.files(names, rule))
        station_entries.append(site.manifest_entry(names))
    return files, station_entries


def _publish(target: Path, files: dict[str, bytes]) -> None:
    target.mkdir()
    created: list[Path] = []
    succeeded = False
    try:
        for name, content in files.items():
            path = target / name
            with path.open("xb") as stream:
                created.append(path)
                stream.write(content)
        succeeded = True
    finally:
        if not succeeded:
            for path in created:
                path.unlink()
            target.rmdir()


def _summary(sites: list[SiteExtraction], records: SourceRecords) -> dict[str, int]:
    years = [year for site in sites for year in site.years]
    statuses = Counter(year.status for year in years)
    input_issues = Counter(str(issue["code"]) for issue in records.issues)
    duplicate_count = sum(len(site.duplicate_days) for site in sites)
    zero_years = sum(year.peak_discharge == "0" for year in years)
    return {
        "stations_selected": len(sites),
        "stations_exported": sum(any(year.peak_discharge is not None for year in site.years) for site in sites),
        "years_exported": len(years) - statuses["missing"],
        "years_incomplete": statuses["incomplete"],
        "years_partial": sum(year.partial_start or year.partial_end for year in years),
        "years_missing": statuses["missing"],
        "years_zero": zero_years,
        "warning_count": sum(input_issues.values())
        + duplicate_count
        + statuses["incomplete"]
        + statuses["missing"]
        + zero_years,
        "unresolved_row_count": (
            input_issues["invalid_site"] + input_issues["invalid_date"] + input_issues["invalid_water_year"]
        ),
        "conflict_days": sum(year.conflict_days for year in years),
    }


def convert_dwer(
    source: Path,
    target: Path,
    rule: WaterYear,
    *,
    worksheet: str | None = None,
    selection: Selection = _ALL_YEARS,
    station_names: Path | None = None,
) -> dict[str, int]:
    """Write candidate AMS and evidence without an inference admission decision."""
    output = validate_output_path(target)
    selection.validate(rule)
    data = source.read_bytes()
    records = read_dwer(source, data, worksheet)
    names, names_hash = _station_names(station_names)
    unknown_ids = (set(selection.stations) | names.keys()) - records.sites.keys()
    if unknown_ids:
        msg = f"site references absent from DWER input: {', '.join(sorted(unknown_ids))}"
        raise ValueError(msg)
    selected = set(selection.stations or records.sites)
    sites = [_extract_station(site, names.get(site), records, selection, rule) for site in sorted(selected)]
    files, station_entries = _output_files(sites, rule)
    summary = _summary(sites, records)
    if not sites:
        summary["warning_count"] += 1
    files[MANIFEST] = _json_bytes(
        {
            "schema_version": "ffa-dwer-extraction/1",
            "source": {
                "filename": source.name,
                "sha256": sha256(data).hexdigest(),
                "worksheet": records.worksheet,
                "header_row": records.header_row,
                "columns": {key: index + 1 for key, index in asdict(records.columns).items()},
                "nonblank_rows": records.row_count,
            },
            "water_year": asdict(rule),
            "discharge_unit": _DISCHARGE_UNIT,
            "selection": asdict(selection),
            "station_names_sha256": names_hash,
            "unselected_station_rows": sorted(
                item.row
                for station in records.sites.keys() - selected
                for day in records.sites[station].values()
                for item in day
            ),
            "summary": summary,
            "issues": sorted(records.issues, key=lambda issue: cast(int, issue["row"])),
            "stations": station_entries,
        }
    )
    _publish(output, files)
    return summary
