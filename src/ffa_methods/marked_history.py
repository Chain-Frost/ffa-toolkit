"""Complete measured historical exposure with explicit, year-independent reporting marks."""

import json
from dataclasses import dataclass
from decimal import Decimal
from hashlib import sha256

from ffa_methods.contracts import ObservationKind, ObservationSeries
from ffa_methods.discharge_units import discharge_exponent, reject_length_unit
from ffa_methods.exposure_inputs import (
    ExposureSource,
    SourceObservation,
    _annual,  # pyright: ignore[reportPrivateUsage]
    _decimal,  # pyright: ignore[reportPrivateUsage]
    _integer,  # pyright: ignore[reportPrivateUsage]
    _items,  # pyright: ignore[reportPrivateUsage]
    _known,  # pyright: ignore[reportPrivateUsage]
    _object,  # pyright: ignore[reportPrivateUsage]
    _reject_constant,  # pyright: ignore[reportPrivateUsage]
    _span,  # pyright: ignore[reportPrivateUsage]
    _text,  # pyright: ignore[reportPrivateUsage]
    _threshold,  # pyright: ignore[reportPrivateUsage]
    _unique_object,  # pyright: ignore[reportPrivateUsage]
    _years,  # pyright: ignore[reportPrivateUsage]
)
from ffa_methods.exposure_posterior import EXPOSURE_CLASSIFICATION, ClassifiedLognormalExposure
from ffa_methods.likelihood import MarkedHistoricalPeriod, MarkedObservations, exposure_intervals
from ffa_methods.report_schema import compact_json
from ffa_methods.systematic_input import validate_discharge_unit, validate_systematic_row

MARKED_ESTIMATOR = "marked_history_lognormal_bayesian"
MARKED_FORMAT = "marked_history_json"
MARKED_LAW_WARNING = (
    "All monitored exceedances are detected. Undated peaks are integrated over eligible years "
    "under supplied independent reporting probabilities."
)


@dataclass(frozen=True, slots=True, kw_only=True)
class MarkedSource(ExposureSource):
    """Keep undated identities outside the year-labelled annual observations."""

    undated: tuple[tuple[str, float], ...]
    report_fields: dict[str, str]


def _undated(value: object, shift: int) -> tuple[str, Decimal]:
    row = _object(value, "id value")
    return _text(row["id"]), _decimal(row["value"], shift)


@dataclass(frozen=True, slots=True)
class _Period:
    report: dict[str, object]
    evidence: MarkedObservations
    dated: tuple[SourceObservation, ...]
    undated: tuple[tuple[str, float], ...]


def _parse_period(value: object, threshold: Decimal, shift: int) -> _Period:
    v = _object(value, "id start_year end_year dated undated eligible_years count_only count_at_or_below")
    start, end, years = _span(v)
    dated = tuple(_known(item, threshold, shift) for item in _items(v["dated"]))
    eligible = _years(v["eligible_years"])
    if eligible != years - {row.year for row in dated}:
        msg = "eligible years must be exactly the monitored years without dated peaks"
        raise ValueError(msg)
    measured = tuple(_undated(item, shift) for item in _items(v["undated"]))
    undated = tuple((identity, float(flow)) for identity, flow in measured)
    if shift:
        # Retain exact decimal peaks in the report without changing the source.
        v = v.copy()
        v["dated"] = [{"id": row.identity, "year": row.year, "value": str(row.value)} for row in dated]
        v["undated"] = [{"id": identity, "value": str(flow)} for identity, flow in measured]
    count = _integer(v["count_only"])
    if _integer(v["count_at_or_below"]) + count + len(undated) != len(eligible):
        msg = "undated peaks and both counts must account for every eligible year"
        raise ValueError(msg)
    evidence = MarkedObservations(
        source_record=_text(v["id"]),
        start_year=start,
        end_year=end,
        threshold=float(threshold),
        dated=tuple((row.year, float(row.value)) for row in dated if row.value is not None),
        undated=tuple(flow for _, flow in undated),
        count_only=count,
    )
    return _Period(v, evidence, dated, undated)


@dataclass(frozen=True, slots=True)
class MarkedRecords:
    """Structurally validated source records without imputed years or reporting probabilities."""

    fields: dict[str, object]
    historical_threshold: str
    period_reports: tuple[dict[str, object], ...]
    source_discharge_unit: str | None
    series: ObservationSeries
    periods: tuple[MarkedObservations, ...]
    observations: tuple[SourceObservation, ...]
    terms: tuple[str, ...]
    undated: tuple[tuple[str, float], ...]


def parse_marked_records(raw: bytes) -> MarkedRecords:
    """Read the measured record even when no reporting law has been supplied."""
    v = _object(
        json.loads(raw.decode("utf-8"), object_pairs_hook=_unique_object, parse_constant=_reject_constant),
        "schema_version source source_classification discharge_unit year_definition annual detection threshold periods plotting",
        optional="source_discharge_unit",
    )
    if (
        v["schema_version"] != "ffa-marked-history/1"
        or v["source_classification"] != EXPOSURE_CLASSIFICATION
        or v["detection"] != "complete_above_constant_measured_threshold"
        or v["plotting"] is not None
    ):
        msg = "marked history requires complete measured detection, disjoint classification and null plotting"
        raise ValueError(msg)
    unit = _text(v["discharge_unit"])
    validate_discharge_unit(unit)
    reject_length_unit(unit)
    source_unit = _text(v["source_discharge_unit"]) if "source_discharge_unit" in v else None
    shift = discharge_exponent(source_unit, unit) if source_unit is not None else 0
    annual = tuple(_annual(item, shift) for item in _items(v["annual"]))
    threshold = _threshold(v["threshold"], shift)
    periods = tuple(_parse_period(item, threshold, shift) for item in _items(v["periods"]))
    undated = tuple(peak for period in periods for peak in period.undated)
    if not undated:
        msg = "marked history requires at least one undated measured peak"
        raise ValueError(msg)
    known = tuple(row for period in periods for row in period.dated)
    terms = (*(row.identity for row in annual), *(period.evidence.source_record for period in periods))
    identities = (*terms, *(row.identity for row in known), *(name for name, _ in undated))
    if any(name.strip() != name for name in identities) or len(set(identities)) != len(identities):
        msg = "all marked history source identities must be unique and trimmed"
        raise ValueError(msg)
    _text(v["source"])
    series = ObservationSeries(
        discharge_unit=unit,
        year_definition=_text(v["year_definition"]),
        annual=tuple(row.annual() for row in annual),
    )
    for row in series.annual:
        validate_systematic_row(row, lognormal=True)
    measured = tuple(period.evidence for period in periods)
    exposure_intervals(series, measured)
    return MarkedRecords(
        fields=v,
        historical_threshold=str(threshold) if shift else _text(v["threshold"]),
        period_reports=tuple(p.report for p in periods),
        source_discharge_unit=source_unit,
        series=series,
        periods=measured,
        observations=(*annual, *known),
        terms=terms,
        undated=undated,
    )


def parse_marked_source(raw: bytes, digest: str, reporting: object) -> MarkedSource:
    """Bind all observed marks to one independently supplied reporting law."""
    if sha256(raw).hexdigest() != digest:
        msg = "marked historical source bytes do not match the declared SHA-256"
        raise ValueError(msg)
    records = parse_marked_records(raw)
    v = records.fields
    law = _object(reporting, "law source discharge_unit year_definition dated undated count_only")
    if (
        law["law"] != "independent_of_year_and_magnitude_given_exceedance"
        or law["discharge_unit"] != v["discharge_unit"]
        or law["year_definition"] != v["year_definition"]
    ):
        msg = "independent reporting marks require matching discharge units and year definition"
        raise ValueError(msg)
    _text(law["source"])
    probabilities = (float(_decimal(law["dated"])), float(_decimal(law["undated"])), float(_decimal(law["count_only"])))
    evidence = ClassifiedLognormalExposure(
        series=records.series,
        historical_periods=(),
        marked_periods=tuple(
            MarkedHistoricalPeriod(
                source_record=period.source_record,
                start_year=period.start_year,
                end_year=period.end_year,
                threshold=period.threshold,
                dated=period.dated,
                undated=period.undated,
                count_only=period.count_only,
                reporting_probabilities=probabilities,
            )
            for period in records.periods
        ),
        source=_text(v["source"]),
        source_sha256=digest,
        source_classification=EXPOSURE_CLASSIFICATION,
    )
    declared = sum(end - start + 1 for start, end in evidence.prepared_likelihood.intervals)
    skipped = sum(row.kind in (ObservationKind.MISSING, ObservationKind.EXCLUDED) for row in records.series.annual)
    return MarkedSource(
        evidence=evidence,
        source_discharge_unit=records.source_discharge_unit,
        term_identities=records.terms,
        observations=records.observations,
        memberships=(),
        positions=None,
        declared_year_count=declared,
        informative_year_count=declared - skipped,
        undated=records.undated,
        report_fields={
            "reporting": compact_json(law),
            "detection": _text(v["detection"]),
            "historical_threshold": records.historical_threshold,
            "marked_periods": compact_json(records.period_reports),
        },
    )
