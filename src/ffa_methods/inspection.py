"""Describe supplied annual evidence without inferring a hydrological or reporting model."""

import csv
import json
from collections import Counter
from dataclasses import dataclass, field
from hashlib import sha256
from io import StringIO
from itertools import pairwise
from typing import cast

from ffa_methods.contracts import AnnualObservation, ObservationKind
from ffa_methods.depth_input import DepthInput
from ffa_methods.exposure_inputs import EXPOSURE_SOURCE_FORMAT, EXPOSURE_SOURCE_SCHEMA, parse_exposure_source
from ffa_methods.legacy.models import ObservationKind as CSVKind
from ffa_methods.legacy.project import parse_ams_csv
from ffa_methods.likelihood import exposure_intervals
from ffa_methods.marked_history import MARKED_FORMAT, parse_marked_records
from ffa_methods.report_schema import ARR_THRESHOLD_SCHEMA, MARKED_HISTORY_SCHEMA, WORKFLOWS, WorkflowSpec
from ffa_methods.systematic_input import parse_classified_rows, positive_exact_discharge, validate_systematic_row


@dataclass(frozen=True, slots=True)
class _Record:
    source_format: str
    intervals: tuple[tuple[int, int], ...]
    annual_counts: Counter[str]
    candidates: list[str]
    unit: str | None = None
    year_definition: str | None = None
    periods: list[dict[str, object]] = field(default_factory=list[dict[str, object]])
    warnings: list[str] = field(default_factory=list[str])
    source_unit: str | None = None
    depth_input: DepthInput | None = None


def _systematic(spec: WorkflowSpec) -> bool:
    return not spec.exposure and spec.method == "bayesian" and spec.route != "arr_threshold"


def _exact_record(raw: bytes) -> _Record:
    rows = parse_ams_csv(raw)
    intervals = tuple(sorted((row.year, row.year) for row in rows))
    counts = Counter(row.kind.value for row in rows)
    warnings: list[str] = []
    candidates: list[str] = []
    if counts[CSVKind.REPORTED_ZERO]:
        warnings.append("A recorded zero requires explicit classification. No threshold has been inferred.")
    if counts[CSVKind.MISSING]:
        warnings.append(
            "The exact CSV fit requires a value for every row. Retain missing years in a classified source."
        )
    try:
        flows = [
            positive_exact_discharge(row.value) for row in rows if row.kind == CSVKind.EXACT and row.value is not None
        ]
    except ValueError:
        flows = []
        warnings.append("An exact flow is outside the positive binary64 range.")
    if not warnings:
        count = len(rows)
        complete = intervals[-1][1] - intervals[0][0] + 1 == count
        variable = min(flows) != max(flows)
        routes: set[str] = set()
        if complete and variable:
            routes.add("ordinary")
            if count >= 3:
                routes.add("fixed_gev")
            if 20 <= count <= 60:
                routes.add("selected_gev")
        candidates = [spec.schema for spec in WORKFLOWS if _systematic(spec) or spec.route in routes]
    return _Record("year_ams_csv", intervals, counts, candidates, warnings=warnings)


def _threshold_candidates(rows: tuple[AnnualObservation, ...]) -> list[str]:
    if any(row.lower_bound is not None or row.upper_bound is not None for row in rows):
        return []
    threshold_floor = max(
        (row.value for row in rows if row.kind == ObservationKind.AT_OR_BELOW_ZERO_THRESHOLD and row.value is not None),
        default=0.0,
    )
    exact = [row.value for row in rows if row.kind == ObservationKind.EXACT and row.value is not None]
    if not exact or threshold_floor >= min(exact):
        return []
    return [
        s.schema
        for s in WORKFLOWS
        if s.route == "arr_threshold" and (s.schema != ARR_THRESHOLD_SCHEMA or threshold_floor == 0)
    ]


def _classified_record(raw: bytes) -> _Record:
    rows = parse_classified_rows(raw, retain_excluded_value=True, allow_threshold_zero=True)
    if not rows:
        msg = "classified CSV requires at least one annual row"
        raise ValueError(msg)
    intervals = tuple(sorted((row.year, row.year) for row in rows))
    if len(set(intervals)) != len(intervals):
        msg = "duplicate classified annual year"
        raise ValueError(msg)
    counts = Counter(row.kind.value for row in rows)
    for row in rows:
        validate_systematic_row(row, allow_threshold_category=True)
    warnings: list[str] = []
    candidates: list[str] = []
    if counts[ObservationKind.AT_OR_BELOW_ZERO_THRESHOLD]:
        candidates = _threshold_candidates(rows)
        warnings.append("Threshold categories require an explicit adopted threshold in settings.")
    elif len(rows) > counts[ObservationKind.MISSING] + counts[ObservationKind.EXCLUDED]:
        restricted = any(
            row.kind == ObservationKind.EXCLUDED and row.value is not None and row.value <= 0 for row in rows
        )
        candidates = [
            s.schema
            for s in WORKFLOWS
            if _systematic(s) and s.route != "flat_lognormal" and not (restricted and s.distributions == ("ln",))
        ]
        if threshold_options := _threshold_candidates(rows):
            candidates.extend(threshold_options)
            warnings.append(
                "Without threshold-category years, ARR fits require an explicit threshold and fixed category probability."
            )
    return _Record("classified_systematic_csv", intervals, counts, candidates, warnings=warnings)


def _exposure_record(raw: bytes, digest: str) -> _Record:
    source = parse_exposure_source(raw, digest)
    evidence = source.evidence
    series = evidence.series
    periods: list[dict[str, object]] = [
        {
            "type": "group",
            "exposure": group.exposure.value,
            "start_year": group.start_year,
            "end_year": group.end_year,
            "threshold": group.threshold,
            "count_above": group.count_above,
            "count_at_or_below": group.count_at_or_below,
        }
        for group in series.groups
    ]
    for period in evidence.historical_periods:
        above = len(period.known_exceedances) + period.unmeasured_exceedances
        periods.append(
            {
                "type": "historical",
                "start_year": period.start_year,
                "end_year": period.end_year,
                "threshold": period.threshold,
                "dated_peak_count": len(period.known_exceedances),
                "count_above": above,
                "count_at_or_below": period.end_year - period.start_year + 1 - above,
            }
        )
    return _Record(
        EXPOSURE_SOURCE_FORMAT,
        evidence.prepared_likelihood.intervals,
        Counter(row.kind.value for row in series.annual),
        [
            s.schema
            for s in WORKFLOWS
            if s.exposure and s.schema != MARKED_HISTORY_SCHEMA and (source.depth_input is None or s.supports_depth)
        ],
        series.discharge_unit,
        series.year_definition,
        periods,
        source_unit=source.source_discharge_unit,
        depth_input=source.depth_input,
    )


def _marked_record(raw: bytes) -> _Record:
    records = parse_marked_records(raw)
    periods: list[dict[str, object]] = [
        {
            "type": "marked_history",
            "start_year": p.start_year,
            "end_year": p.end_year,
            "threshold": p.threshold,
            "dated_peak_count": len(p.dated),
            "undated_peak_count": len(p.undated),
            "count_only": p.count_only,
            "count_above": sum(p.mark_counts),
            "count_at_or_below": p.end_year - p.start_year + 1 - sum(p.mark_counts),
        }
        for p in records.periods
    ]
    return _Record(
        MARKED_FORMAT,
        exposure_intervals(records.series, records.periods),
        Counter(row.kind.value for row in records.series.annual),
        [MARKED_HISTORY_SCHEMA],
        records.series.discharge_unit,
        records.series.year_definition,
        periods,
        ["Undated peaks retain their eligible years. The independent reporting law must be supplied separately."],
        source_unit=records.source_discharge_unit,
    )


def _read(raw: bytes, digest: str) -> _Record:
    text = raw.decode("utf-8-sig")
    if text.lstrip().startswith("{"):
        # Dispatch only. The source parser checks original bytes, keys and declarations.
        data = cast(dict[str, object], json.loads(text))
        schema = data.get("schema_version")
        if schema == EXPOSURE_SOURCE_SCHEMA:
            return _exposure_record(raw, digest)
        if schema == "ffa-marked-history/1":
            return _marked_record(raw)
        msg = "expected a classified exposure or marked history JSON source"
        raise ValueError(msg)
    try:
        header = next(csv.reader(StringIO(text, newline=""), strict=True), None)
    except csv.Error as exc:
        msg = "invalid annual CSV header"
        raise ValueError(msg) from exc
    if header == ["Year", "AMS"]:
        return _exact_record(raw)
    if header == ["Year", "Kind", "Value", "Lower", "Upper"]:
        return _classified_record(raw)
    msg = "expected annual CSV (Year,AMS or Year,Kind,Value,Lower,Upper) or exposure JSON"
    raise ValueError(msg)


def inspect_source(raw: bytes) -> dict[str, object]:
    """Describe declared exposure only. Workflow candidates are a structural screen."""
    digest = sha256(raw).hexdigest()
    record = _read(raw, digest)
    gaps = [[a + 1, b - 1] for (_, a), (b, _) in pairwise(record.intervals) if b > a + 1]
    declared = sum(end - start + 1 for start, end in record.intervals)
    counts = record.annual_counts
    omitted = counts[ObservationKind.MISSING] + counts[ObservationKind.EXCLUDED]
    warnings = list(record.warnings)
    if record.unit is None:
        warnings.append("CSV does not declare discharge units or year definition. Supply both in settings.")
    if gaps:
        warnings.append("Unrepresented years contribute no inferred exposure.")
    if not record.candidates:
        warnings.append("No candidate fits were identified for these source bytes.")
    warnings.append(
        "Candidates require explicit settings and validation. No fit or native qualification was performed."
    )
    return {
        "schema_version": "ffa-inspection/1",
        "source_format": record.source_format,
        "source_sha256": digest,
        **(
            {"depth_unit": record.unit, **record.depth_input.metadata()}
            if record.depth_input
            else {"discharge_unit": record.unit}
        ),
        **({"source_discharge_unit": record.source_unit} if record.source_unit else {}),
        "year_definition": record.year_definition,
        "year_range": [record.intervals[0][0], record.intervals[-1][1]],
        "gap_ranges": gaps,
        "declared_year_count": declared,
        "informative_year_count": None if counts[CSVKind.REPORTED_ZERO] else declared - omitted,
        "annual_counts": dict(counts),
        "periods": record.periods,
        "candidate_workflows": record.candidates,
        "warnings": warnings,
    }


def render_inspection(report: dict[str, object]) -> str:
    """Render the same counts, source metadata and warnings as the structured report."""
    lines: list[str] = []
    for key, value in report.items():
        label = key.replace("_", " ").capitalize()
        if key in {"warnings", "candidate_workflows", "periods"}:
            items = cast(list[object], value)
            lines.append(f"{label} ({len(items)})")
            lines.extend(f"  {item if isinstance(item, str) else json.dumps(item)}" for item in items)
        else:
            display = json.dumps(value) if isinstance(value, (list, dict)) else value
            lines.append(f"{label}    {display if display is not None else 'unknown'}")
    return "\n".join(lines)
