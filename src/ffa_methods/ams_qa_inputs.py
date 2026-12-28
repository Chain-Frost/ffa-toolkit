"""Byte-preserving annual maxima and hydrological evidence input for advisory QA."""

import csv
import json
from dataclasses import dataclass
from datetime import date
from decimal import Decimal
from hashlib import sha256
from io import StringIO
from re import fullmatch
from typing import cast

from ffa_methods.contracts import ObservationKind
from ffa_methods.discharge_units import declared_discharge_shift
from ffa_methods.exposure_inputs import (
    EXPOSURE_SOURCE_SCHEMA,
    _annual,  # pyright: ignore[reportPrivateUsage]
    _decimal,  # pyright: ignore[reportPrivateUsage]
    _items,  # pyright: ignore[reportPrivateUsage]
    _reject_constant,  # pyright: ignore[reportPrivateUsage]
    _text,  # pyright: ignore[reportPrivateUsage]
    _unique_object,  # pyright: ignore[reportPrivateUsage]
    _year,  # pyright: ignore[reportPrivateUsage]
)
from ffa_methods.exposure_posterior import EXPOSURE_CLASSIFICATION
from ffa_methods.legacy.project import parse_integer, parse_number
from ffa_methods.systematic_input import validate_discharge_unit, validate_systematic_row

EVIDENCE_SCHEMA = "ffa-ams-qa-evidence/1"
CENSORED = frozenset({ObservationKind.LEFT_CENSORED, ObservationKind.RIGHT_CENSORED, ObservationKind.INTERVAL_CENSORED})
EXACT_HEADER = ["Year", "AMS"]
CLASSIFIED_HEADER = ["Year", "Kind", "Value", "Lower", "Upper"]


def digest(raw: bytes) -> str:
    return sha256(raw).hexdigest()


def json_bytes(value: object) -> bytes:
    return (
        json.dumps(value, sort_keys=True, indent=2, ensure_ascii=True, allow_nan=False, default=_json_scalar) + "\n"
    ).encode("utf-8")


def _json_scalar(value: object) -> str:
    if isinstance(value, (date, Decimal)):
        return str(value)
    msg = f"unexpected AMS QA report value: {type(value).__name__}"
    raise TypeError(msg)


def json_object(raw: bytes) -> dict[str, object]:
    return fields(
        json.loads(raw.decode("utf-8"), object_pairs_hook=_unique_object, parse_constant=_reject_constant),
        "",
        allow_unknown=True,
    )


def fields(value: object, required: str, optional: str = "", *, allow_unknown: bool = False) -> dict[str, object]:
    if not isinstance(value, dict):
        msg = "AMS QA records must be JSON objects"
        raise TypeError(msg)
    result = cast(dict[str, object], value)
    expected = set(required.split())
    if expected - result.keys() or (not allow_unknown and result.keys() - expected - set(optional.split())):
        msg = f"AMS QA expected required keys [{required}] and optional keys [{optional}]"
        raise ValueError(msg)
    return result


def texts(value: object) -> tuple[str, ...]:
    return tuple(_text(item) for item in _items(value))


def optional_text(data: dict[str, object], key: str) -> str | None:
    return _text(data[key]) if key in data else None


def choice(value: object, allowed: tuple[str, ...]) -> str:
    text = _text(value)
    if text not in allowed:
        msg = f"AMS QA expected one of {', '.join(allowed)}, got {text!r}"
        raise ValueError(msg)
    return text


def _validate_unit(unit: str) -> None:
    validate_discharge_unit(unit)
    if unit.strip().casefold() in {"m", "mm", "cm", "ft", "metre", "meter", "metres", "meters"}:
        msg = "AMS QA requires discharge measurements; a length unit is not admitted"
        raise ValueError(msg)


def iso_date(value: object) -> date:
    text = _text(value)
    if fullmatch(r"[0-9]{4}-[0-9]{2}-[0-9]{2}", text) is None:
        msg = "AMS QA dates must be ISO YYYY-MM-DD"
        raise ValueError(msg)
    return date.fromisoformat(text)


@dataclass(frozen=True, slots=True)
class AnnualRow:
    identity: str
    year: int
    kind: ObservationKind
    value: Decimal | None
    token: str | None
    lower: str | None = None
    upper: str | None = None
    reason: str | None = None
    in_source: bool = True

    def classified(self) -> dict[str, object]:
        return {
            "id": self.identity,
            "year": self.year,
            "kind": self.kind.value,
            "value": self.token,
            "lower": self.lower,
            "upper": self.upper,
            "reason": self.reason,
        }


@dataclass(frozen=True, slots=True)
class AnnualSource:
    format: str
    annual: tuple[AnnualRow, ...]
    unit: str | None = None
    year_definition: str | None = None
    name: str | None = None
    effective_unit: str | None = None
    plotting: object = None


def _classified_row(item: object, shift: int = 0) -> AnnualRow:
    data = fields(item, "id year kind value lower upper reason")
    row = _annual(data, shift)
    if row.kind != ObservationKind.EXACT or row.value is None or row.lower is not None or row.upper is not None:
        validate_systematic_row(row.annual(), allow_threshold_category=True)
    return AnnualRow(
        row.identity,
        row.year,
        row.kind,
        None if data["value"] is None else _decimal(data["value"]),
        cast(str | None, data["value"]),
        cast(str | None, data["lower"]),
        cast(str | None, data["upper"]),
        row.reason,
    )


def _classified_source(raw: bytes) -> AnnualSource:
    data = fields(
        json_object(raw),
        "schema_version source source_classification discharge_unit year_definition annual groups historical_periods plotting",
        "source_discharge_unit",
    )
    if data["schema_version"] != EXPOSURE_SOURCE_SCHEMA or data["source_classification"] != EXPOSURE_CLASSIFICATION:
        msg = "AMS QA requires an explicitly classified exposure source"
        raise ValueError(msg)
    if data["groups"] != [] or data["historical_periods"] != []:
        msg = "AMS QA admits systematic years only; grouped and historical exposure require a different review"
        raise ValueError(msg)
    effective_unit = _text(data["discharge_unit"])
    unit = optional_text(data, "source_discharge_unit") or effective_unit
    _validate_unit(effective_unit)
    _validate_unit(unit)
    shift = declared_discharge_shift(data)
    return AnnualSource(
        "classified_exposure_json",
        tuple(_classified_row(item, shift) for item in _items(data["annual"])),
        unit,
        _text(data["year_definition"]),
        _text(data["source"]),
        effective_unit,
        data["plotting"],
    )


def _csv_row(columns: list[str], index: int, *, classified: bool) -> AnnualRow:
    identity = f"csv-row-{index}"
    if len(columns) != (5 if classified else 2):
        msg = f"AMS QA row {index} has an unexpected number of cells"
        raise ValueError(msg)
    year = _year(parse_integer(columns[0].strip(), context=f"AMS QA row {index}"))
    if classified:
        return _classified_row(
            {
                "id": identity,
                "year": year,
                "kind": columns[1],
                "value": columns[2] or None,
                "lower": columns[3] or None,
                "upper": columns[4] or None,
                "reason": "Source classified this year as excluded." if columns[1] == "excluded" else None,
            }
        )
    token = columns[1]
    if not token.strip():
        return AnnualRow(identity, year, ObservationKind.MISSING, None, None)
    # Use the same numeric grammar as Year,AMS, but classify negative tokens in QA.
    value = parse_number(token.strip(), context=f"AMS QA row {index}")
    return AnnualRow(identity, year, ObservationKind.EXACT, value, token)


def _csv_source(text: str) -> AnnualSource:
    if "\x00" in text:
        msg = "AMS QA CSV contains NUL bytes"
        raise ValueError(msg)
    try:
        reader = csv.reader(StringIO(text, newline=""), strict=True)
        header = next(reader, None)
        if header not in (EXACT_HEADER, CLASSIFIED_HEADER):
            msg = "AMS QA requires Year,AMS or Year,Kind,Value,Lower,Upper CSV"
            raise ValueError(msg)
        classified = header == CLASSIFIED_HEADER
        annual = tuple(_csv_row(columns, index, classified=classified) for index, columns in enumerate(reader, start=1))
    except csv.Error as exc:
        msg = f"malformed AMS QA CSV: {exc}"
        raise ValueError(msg) from exc
    return AnnualSource("classified_systematic_csv" if classified else "year_ams_csv", annual)


def parse_source(raw: bytes) -> AnnualSource:
    text = raw.decode("utf-8-sig")
    source = _classified_source(raw) if text.lstrip().startswith("{") else _csv_source(text)
    if not source.annual and source.format == "classified_exposure_json":
        msg = "AMS QA requires at least one annual source row"
        raise ValueError(msg)
    if len({row.year for row in source.annual}) != len(source.annual):
        msg = "duplicate annual years make the AMS extraction ledger ambiguous"
        raise ValueError(msg)
    if len({row.identity for row in source.annual}) != len(source.annual):
        msg = "AMS QA requires unique annual source row identities"
        raise ValueError(msg)
    return source


@dataclass(frozen=True, slots=True)
class WaterYear:
    start: str
    label: str

    def year_for(self, observed: date) -> int:
        year = observed.year if observed.strftime("%m-%d") >= self.start else observed.year - 1
        return year + int(self.label == "end" and self.start != "01-01")

    @property
    def description(self) -> str:
        return f"Water year starting {self.start}, labelled by {self.label} calendar year"


@dataclass(frozen=True, slots=True)
class MonitoringGap:
    start: date
    end: date
    reference: str

    def __post_init__(self) -> None:
        if self.start > self.end:
            msg = "monitoring gap dates are reversed"
            raise ValueError(msg)


@dataclass(frozen=True, slots=True)
class EvidenceFinding:
    status: str
    reference: str
    detail: str


@dataclass(frozen=True, slots=True)
class VerifiedMaximum:
    discharge: str
    reference: str
    peak_date: date | None


@dataclass(frozen=True, slots=True)
class YearEvidence:
    peak_date: date | None = None
    completeness: str | None = None
    gaps: tuple[MonitoringGap, ...] = ()
    maximum_established: EvidenceFinding | None = None
    quality_flags: tuple[tuple[str, EvidenceFinding], ...] = ()
    checks: tuple[tuple[str, EvidenceFinding], ...] = ()
    evidence_refs: tuple[str, ...] = ()
    event_id: str | None = None
    measurement_basis: str | None = None
    discharge_unit: str | None = None
    value_status: str | None = None
    verified_maximum: VerifiedMaximum | None = None

    def references(self) -> frozenset[str]:
        references = {*self.evidence_refs, *(gap.reference for gap in self.gaps)}
        references.update(finding.reference for _, finding in (*self.quality_flags, *self.checks))
        if self.maximum_established is not None:
            references.add(self.maximum_established.reference)
        if self.verified_maximum is not None:
            references.add(self.verified_maximum.reference)
        return frozenset(references)


@dataclass(frozen=True, slots=True)
class Evidence:
    station: str | None
    unit: str | None
    water_year: WaterYear | None
    years: dict[int, YearEvidence]
    boundary_days: int | None = None
    high_threshold: Decimal | None = None


FINDING_STATUSES = ("verified_problem", "candidate", "clear")
EVIDENCE_CHECKS = (
    "instrument",
    "rating_curve",
    "ams_extraction",
    "boundary_dependency",
    "pilf",
    "extreme_high_peak",
    "non_homogeneity",
)


def _finding(data: dict[str, object]) -> EvidenceFinding:
    return EvidenceFinding(choice(data["status"], FINDING_STATUSES), _text(data["reference"]), _text(data["detail"]))


def _gaps(items: object) -> tuple[MonitoringGap, ...]:
    result: list[MonitoringGap] = []
    for item in _items(items):
        v = fields(item, "start end reference")
        result.append(MonitoringGap(iso_date(v["start"]), iso_date(v["end"]), _text(v["reference"])))
    return tuple(result)


def _quality(items: object) -> tuple[tuple[str, EvidenceFinding], ...]:
    result: list[tuple[str, EvidenceFinding]] = []
    for item in _items(items):
        data = fields(item, "code status reference", "meaning")
        result.append((_text(data["code"]), _finding({**data, "detail": data.get("meaning", data["code"])})))
    return tuple(result)


def _verified_maximum(data: object) -> VerifiedMaximum:
    v = fields(data, "discharge reference", "peak_date")
    if _decimal(v["discharge"]) < 0:
        msg = "a verified annual maximum must be nonnegative"
        raise ValueError(msg)
    return VerifiedMaximum(_text(v["discharge"]), _text(v["reference"]), _optional_date(v, "peak_date"))


def _optional_date(data: dict[str, object], key: str) -> date | None:
    return iso_date(data[key]) if key in data else None


def _option(data: dict[str, object], key: str, *allowed: str) -> str | None:
    return choice(data[key], allowed) if key in data else None


def _year_evidence(data: dict[str, object]) -> YearEvidence:
    status = _option(data, "value_status", "true_zero", "missing_sentinel", "invalid")
    refs = texts(data.get("evidence_refs", []))
    event_id = optional_text(data, "event_id")
    if (status or event_id) and not refs:
        msg = "value status and flood event identifiers require evidence_refs"
        raise ValueError(msg)
    maximum = None
    if "maximum_established" in data:
        assessed = fields(data["maximum_established"], "reference detail")
        maximum = _finding({**assessed, "status": "clear"})
    return YearEvidence(
        peak_date=_optional_date(data, "peak_date"),
        completeness=_option(data, "completeness", "complete", "incomplete", "missing"),
        gaps=_gaps(data.get("monitoring_gaps", [])),
        maximum_established=maximum,
        quality_flags=_quality(data.get("quality_flags", [])),
        checks=tuple(
            (key, _finding(fields(item, "status reference detail")))
            for key, item in fields(data.get("checks", {}), "", " ".join(EVIDENCE_CHECKS)).items()
        ),
        evidence_refs=refs,
        event_id=event_id,
        measurement_basis=_option(data, "measurement_basis", "instantaneous", "daily_mean", "averaged", "unknown"),
        discharge_unit=optional_text(data, "discharge_unit"),
        value_status=status,
        verified_maximum=_verified_maximum(data["verified_maximum"]) if "verified_maximum" in data else None,
    )


def _water_year(data: dict[str, object]) -> WaterYear | None:
    label = _option(data, "water_year_label", "start", "end")
    start = optional_text(data, "water_year_start")
    if label is None and start is None:
        return None
    if label is None or start is None or fullmatch(r"[0-9]{2}-[0-9]{2}", start) is None:
        msg = "water year requires both an MM-DD start and the year label convention"
        raise ValueError(msg)
    # A start date must work in both leap and common years.
    date.fromisoformat(f"2001-{start}")
    return WaterYear(start, label)


def _evidence_years(value: object) -> dict[int, YearEvidence]:
    years: dict[int, YearEvidence] = {}
    for item in _items(value):
        data = fields(
            item,
            "year",
            "peak_date completeness monitoring_gaps maximum_established quality_flags checks evidence_refs "
            "event_id measurement_basis discharge_unit value_status verified_maximum",
        )
        year = _year(data["year"])
        if year in years:
            msg = "duplicate AMS QA evidence year"
            raise ValueError(msg)
        years[year] = _year_evidence(data)
    return years


def _thresholds(data: dict[str, object], unit: str | None) -> tuple[int | None, Decimal | None]:
    days = data.get("boundary_candidate_days")
    if days is not None and (type(days) is not int or not 1 <= days <= 366):
        msg = "boundary_candidate_days must be an integer in 1..366"
        raise ValueError(msg)
    high = _decimal(data["high_peak_threshold"]) if "high_peak_threshold" in data else None
    if high is not None and (unit is None or high <= 0):
        msg = "high_peak_threshold requires a positive decimal and declared discharge_unit"
        raise ValueError(msg)
    return days, high


def parse_evidence(raw: bytes | None, source_sha256: str, source_unit: str | None) -> Evidence:
    if raw is None:
        return Evidence(None, source_unit, None, {})
    data = fields(
        json_object(raw),
        "schema_version station_id years",
        "source_sha256 discharge_unit water_year_start water_year_label boundary_candidate_days high_peak_threshold",
    )
    if data["schema_version"] != EVIDENCE_SCHEMA or data.get("source_sha256", source_sha256) != source_sha256:
        msg = "AMS QA evidence schema or source SHA-256 does not match"
        raise ValueError(msg)
    unit = optional_text(data, "discharge_unit") or source_unit
    if unit is not None:
        _validate_unit(unit)
    if source_unit is not None and unit != source_unit:
        msg = "AMS QA evidence discharge_unit must match the source measurement unit"
        raise ValueError(msg)
    days, high = _thresholds(data, unit)
    return Evidence(_text(data["station_id"]), unit, _water_year(data), _evidence_years(data["years"]), days, high)
