"""Review annual maxima and record separately approved dispositions."""

import csv
from collections import Counter
from dataclasses import asdict, dataclass
from io import StringIO
from itertools import pairwise
from pathlib import Path
from typing import cast

from ryan_core.functions.csv_safety import safe_cell

from ffa_toolkit.ams_qa_checks import ACTIONABLE_STATUSES, Finding, boundary_findings, check_year
from ffa_toolkit.ams_qa_inputs import (
    CENSORED,
    AnnualRow,
    AnnualSource,
    Evidence,
    YearEvidence,
    choice,
    digest,
    fields,
    json_bytes,
    json_object,
    parse_evidence,
    parse_source,
    texts,
)
from ffa_toolkit.contracts import ObservationKind
from ffa_toolkit.exposure_inputs import (
    EXPOSURE_SOURCE_SCHEMA,
    _decimal,  # pyright: ignore[reportPrivateUsage]
    _items,  # pyright: ignore[reportPrivateUsage]
    _text,  # pyright: ignore[reportPrivateUsage]
    _year,  # pyright: ignore[reportPrivateUsage]
    parse_exposure_source,
)
from ffa_toolkit.exposure_posterior import EXPOSURE_CLASSIFICATION
from ffa_toolkit.output_path import publish_bundle, validate_output_path

REVIEW_SCHEMA = "ffa-ams-qa-register/1"
DECISION_SCHEMA = "ffa-ams-qa-decision/1"
ADOPTION_SCHEMA = "ffa-ams-qa-adoption/1"
DISPOSITIONS = ("retain", "correct", "exclude", "missing", "censor")
SOURCE_SNAPSHOT = "source.snapshot"
EVIDENCE_SNAPSHOT = "evidence.json"
REVIEW_REPORT = "review.json"
ADOPTION_REPORT = "adoption.json"


@dataclass(frozen=True, slots=True)
class ReviewedRow:
    original: AnnualRow
    evidence: YearEvidence
    checks: tuple[Finding, ...]

    @property
    def unresolved(self) -> tuple[Finding, ...]:
        return tuple(check for check in self.checks if check.status in ACTIONABLE_STATUSES)

    def entry(self) -> dict[str, object]:
        return {
            **self.original.classified(),
            "in_source": self.original.in_source,
            "peak_date": self.evidence.peak_date,
            "evidence": asdict(self.evidence),
            "checks": [check.register_entry() for check in self.checks],
            "unresolved_reason_codes": [check.code for check in self.unresolved],
            "proposed_disposition": _proposed_disposition(self.original, self.unresolved),
            "final_disposition": None,
        }


@dataclass(frozen=True, slots=True)
class Review:
    source: AnnualSource
    evidence: Evidence
    source_sha256: str
    evidence_sha256: str | None
    annual: tuple[ReviewedRow, ...]

    def rows(self) -> list[dict[str, object]]:
        return [{**row.entry(), **self.labels()} for row in self.annual]

    def labels(self) -> dict[str, str | None]:
        return {
            "source": self.source.name,
            "station_id": self.evidence.station,
            "discharge_unit": self.evidence.unit,
        }

    def year_definition_conflict(self) -> bool:
        definition = self.source.year_definition
        water_year = self.evidence.water_year
        return (
            definition is not None
            and definition.strip().casefold() == "calendar year"
            and water_year is not None
            and water_year.start != "01-01"
        )

    def report(self) -> bytes:
        years = sorted(row.original.year for row in self.annual)
        return json_bytes(
            {
                "schema_version": REVIEW_SCHEMA,
                "source_sha256": self.source_sha256,
                "evidence_sha256": self.evidence_sha256,
                "source_format": self.source.format,
                **self.labels(),
                "effective_discharge_unit": self.source.effective_unit or self.evidence.unit,
                "source_year_definition": self.source.year_definition,
                "year_definition_conflict": self.year_definition_conflict(),
                "evidence_water_year": None if self.evidence.water_year is None else asdict(self.evidence.water_year),
                "boundary_candidate_days": self.evidence.boundary_days,
                "high_peak_threshold": self.evidence.high_threshold,
                "counts": _counts(tuple(row.original for row in self.annual)),
                "unlisted_year_ranges": [[a + 1, b - 1] for a, b in pairwise(years) if b > a + 1],
                "unresolved_flag_count": sum(len(row.unresolved) for row in self.annual),
                "annual": self.rows(),
                "status": "advisory_review",
            }
        )


def _proposed_disposition(row: AnnualRow, unresolved: tuple[Finding, ...]) -> str | None:
    if unresolved:
        return None
    if row.kind in CENSORED:
        return "censor"
    if row.kind == ObservationKind.MISSING:
        return "missing"
    if row.kind == ObservationKind.EXCLUDED:
        return "exclude"
    return None


def _counts(rows: tuple[AnnualRow, ...], corrected: int = 0) -> dict[str, int]:
    counts = Counter(row.kind for row in rows)
    positive = sum(row.kind == ObservationKind.EXACT and row.value is not None and row.value > 0 for row in rows)
    zero = sum(row.kind == ObservationKind.EXACT and row.value == 0 for row in rows)
    censored = sum(counts[kind] for kind in CENSORED)
    return {
        "declared": len(rows),
        "source_declared": sum(row.in_source for row in rows),
        "exact_positive": positive,
        "exact_zero": zero,
        "exact_negative": counts[ObservationKind.EXACT] - positive - zero,
        "informative_continuous": positive + censored,
        "missing": counts[ObservationKind.MISSING],
        "excluded": counts[ObservationKind.EXCLUDED],
        "censored": censored,
        "threshold_category": counts[ObservationKind.AT_OR_BELOW_ZERO_THRESHOLD],
        "corrected": corrected,
    }


def _declared_rows(source: AnnualSource, evidence: Evidence) -> tuple[AnnualRow, ...]:
    existing = {row.year for row in source.annual}
    added: list[AnnualRow] = []
    for year, item in sorted(evidence.years.items()):
        if year in existing:
            continue
        if item.completeness not in {"missing", "incomplete"} or item.peak_date is not None:
            msg = f"AMS QA evidence year {year} lacks a source row or an explicit unobserved declaration"
            raise ValueError(msg)
        record_id = f"evidence-year-{year}"
        added.append(AnnualRow(record_id, year, ObservationKind.MISSING, None, None, in_source=False))
    combined = (*source.annual, *added)
    if len({row.identity for row in combined}) != len(combined):
        msg = "an evidence-only annual identity duplicates a source record identity"
        raise ValueError(msg)
    return combined


def calculate_review(raw_source: bytes, raw_evidence: bytes | None) -> Review:
    source = parse_source(raw_source)
    source_sha = digest(raw_source)
    evidence = parse_evidence(raw_evidence, source_sha, source.unit)
    boundary = boundary_findings(evidence)
    reviewed: list[ReviewedRow] = []
    for row in _declared_rows(source, evidence):
        meta = evidence.years.get(row.year, YearEvidence())
        reviewed.append(ReviewedRow(row, meta, check_year(row, meta, evidence, boundary.get(row.year))))
    if not reviewed:
        msg = "AMS QA requires at least one source or explicitly unobserved evidence year"
        raise ValueError(msg)
    return Review(source, evidence, source_sha, None if raw_evidence is None else digest(raw_evidence), tuple(reviewed))


@dataclass(frozen=True, slots=True)
class Decision:
    identity: str
    year: int
    disposition: str
    justification: str
    refs: tuple[str, ...]
    correction: str | None


def _decisions(value: object) -> dict[int, Decision]:
    decisions: dict[int, Decision] = {}
    for item in _items(value):
        data = fields(item, "source_row_id year disposition justification evidence_refs", "corrected_discharge")
        year = _year(data["year"])
        if year in decisions:
            msg = f"duplicate AMS QA decision for year {year}"
            raise ValueError(msg)
        disposition = choice(data["disposition"], DISPOSITIONS)
        correction = _text(data["corrected_discharge"]) if "corrected_discharge" in data else None
        if (disposition == "correct") != (correction is not None):
            msg = f"year {year}: corrected_discharge is required only for correct"
            raise ValueError(msg)
        decisions[year] = Decision(
            _text(data["source_row_id"]),
            year,
            disposition,
            _text(data["justification"]),
            texts(data["evidence_refs"]),
            correction,
        )
    if not decisions:
        msg = "at least one explicit AMS QA disposition must be approved"
        raise ValueError(msg)
    return decisions


def _approved(raw_decision: bytes, raw_review: bytes, review: Review) -> tuple[str, dict[int, Decision]]:
    data = fields(
        json_object(raw_decision),
        "schema_version source_sha256 evidence_sha256 review_sha256 approve analyst decisions",
    )
    if (
        data["schema_version"] != DECISION_SCHEMA
        or data["review_sha256"] != digest(raw_review)
        or data["source_sha256"] != review.source_sha256
        or data["evidence_sha256"] != review.evidence_sha256
        or data["approve"] is not True
    ):
        msg = "AMS QA adoption requires literal approval and matching review, source and evidence SHA-256 identities"
        raise ValueError(msg)
    return _text(data["analyst"]), _decisions(data["decisions"])


def _available_references(row: ReviewedRow) -> frozenset[str]:
    return row.evidence.references().union(ref for finding in row.checks for ref in finding.evidence_refs)


def _check_identity_and_references(row: ReviewedRow, decision: Decision) -> None:
    if decision.identity != row.original.identity:
        msg = f"year {decision.year}: decision source_row_id does not match the reviewed row"
        raise ValueError(msg)
    if not set(decision.refs) <= _available_references(row):
        msg = f"year {decision.year}: decision evidence_refs must refer to the reviewed evidence snapshot"
        raise ValueError(msg)


def _correct(row: ReviewedRow, decision: Decision, evidence: Evidence) -> tuple[AnnualRow, str | None]:
    original, maximum = row.original, row.evidence.verified_maximum
    if original.kind not in {ObservationKind.EXACT, ObservationKind.MISSING}:
        msg = f"year {original.year}: existing censor, threshold and exclusion classifications cannot be corrected by AMS QA"
        raise ValueError(msg)
    if maximum is None or maximum.reference not in decision.refs or decision.correction is None:
        msg = f"year {original.year}: correction requires a matching verified_maximum in reviewed evidence"
        raise ValueError(msg)
    value = _decimal(decision.correction)
    if value != _decimal(maximum.discharge) or evidence.unit is None:
        msg = (
            f"year {original.year}: correction must agree with the verified maximum and have a declared discharge unit"
        )
        raise ValueError(msg)
    if maximum.peak_date is not None and (
        evidence.water_year is None or evidence.water_year.year_for(maximum.peak_date) != original.year
    ):
        msg = f"year {original.year}: verified replacement peak date lies outside the declared water year"
        raise ValueError(msg)
    if original.value == value and (maximum.peak_date is None or maximum.peak_date == row.evidence.peak_date):
        msg = f"year {original.year}: correction must change the supported annual value or peak date"
        raise ValueError(msg)
    return (
        AnnualRow(
            original.identity,
            original.year,
            ObservationKind.EXACT,
            value,
            decision.correction,
            reason=decision.justification,
            in_source=original.in_source,
        ),
        maximum.peak_date.isoformat() if maximum.peak_date is not None else None,
    )


def _excluded(row: ReviewedRow, decision: Decision) -> AnnualRow:
    original = row.original
    if original.kind == ObservationKind.EXCLUDED:
        return original
    actionable = {
        ref
        for check in row.unresolved
        if check.code not in {"pilf", "extreme_high_peak"}
        for ref in check.actionable_refs
    }
    if original.kind != ObservationKind.EXACT or not actionable.intersection(decision.refs):
        msg = f"year {original.year}: exclusion requires a reviewed exact value and supporting hydrological evidence"
        raise ValueError(msg)
    if row.evidence.value_status == "missing_sentinel" or row.evidence.completeness == "missing":
        msg = f"year {original.year}: explicitly unobserved years require the missing disposition"
        raise ValueError(msg)
    return AnnualRow(
        original.identity,
        original.year,
        ObservationKind.EXCLUDED,
        original.value,
        original.token,
        reason=decision.justification,
        in_source=original.in_source,
    )


def _missing(row: ReviewedRow, decision: Decision) -> AnnualRow:
    original = row.original
    if original.kind == ObservationKind.MISSING:
        return original
    intended = row.evidence.value_status == "missing_sentinel" or row.evidence.completeness == "missing"
    if (
        original.kind != ObservationKind.EXACT
        or not intended
        or not set(decision.refs).intersection(row.evidence.evidence_refs)
    ):
        msg = f"year {original.year}: missing disposition requires reviewed evidence that the annual maximum was unobserved"
        raise ValueError(msg)
    return AnnualRow(
        original.identity,
        original.year,
        ObservationKind.MISSING,
        None,
        None,
        reason=decision.justification,
        in_source=original.in_source,
    )


def _confirm_retention(row: ReviewedRow, evidence: Evidence) -> None:
    original = row.original
    meta = row.evidence
    if original.kind not in {ObservationKind.EXACT, ObservationKind.AT_OR_BELOW_ZERO_THRESHOLD}:
        msg = f"year {original.year}: use the matching missing, excluded or censor disposition for this existing classification"
        raise ValueError(msg)
    if (
        meta.completeness == "missing"
        or meta.value_status in {"missing_sentinel", "invalid"}
        or (original.value is not None and original.value < 0)
    ):
        msg = f"year {original.year}: retention contradicts the explicitly invalid or missing source value"
        raise ValueError(msg)
    if original.kind == ObservationKind.EXACT and original.value == 0 and meta.value_status != "true_zero":
        msg = f"year {original.year}: retention of exact zero requires supporting true_zero evidence"
        raise ValueError(msg)
    if meta.value_status == "true_zero" and (original.kind != ObservationKind.EXACT or original.value != 0):
        msg = f"year {original.year}: retention contradicts the documented true zero"
        raise ValueError(msg)
    if (
        evidence.water_year is not None
        and meta.peak_date is not None
        and evidence.water_year.year_for(meta.peak_date) != original.year
    ):
        msg = f"year {original.year}: retention contradicts the declared water year"
        raise ValueError(msg)
    if meta.discharge_unit is not None and evidence.unit is not None and meta.discharge_unit != evidence.unit:
        msg = f"year {original.year}: retention contradicts the declared source discharge unit"
        raise ValueError(msg)
    maximum = meta.verified_maximum
    if maximum is not None and (
        original.value != _decimal(maximum.discharge)
        or (maximum.peak_date is not None and meta.peak_date is not None and maximum.peak_date != meta.peak_date)
    ):
        msg = f"year {original.year}: retention contradicts the verified maximum"
        raise ValueError(msg)


def _apply(row: ReviewedRow, decision: Decision | None, evidence: Evidence) -> tuple[AnnualRow, str | None]:
    original_date = row.evidence.peak_date.isoformat() if row.evidence.peak_date is not None else None
    if decision is None:
        return row.original, original_date
    _check_identity_and_references(row, decision)
    if decision.disposition == "correct":
        return _correct(row, decision, evidence)
    if decision.disposition == "exclude":
        return _excluded(row, decision), original_date
    if decision.disposition == "missing":
        return _missing(row, decision), None
    if decision.disposition == "censor":
        if row.original.kind not in CENSORED:
            msg = f"year {row.original.year}: use the existing screen-low-flow and adopt-low-flow workflow for new censoring"
            raise ValueError(msg)
    else:
        _confirm_retention(row, evidence)
    return row.original, original_date


def _source_row(row: AnnualRow) -> dict[str, object]:
    record = row.classified()
    if row.token is not None:
        # The CSV grammar also permits surrounding whitespace and Fortran exponents.
        record["value"] = row.token.strip().replace("D", "E").replace("d", "e")
    return record


def _derive(review: Review, outcome: tuple[AnnualRow, ...], review_sha: str, decision_sha: str) -> bytes:
    source = review.source
    evidence = review.evidence
    year_definition = source.year_definition or (
        None if evidence.water_year is None else evidence.water_year.description
    )
    if evidence.unit is None or year_definition is None:
        msg = "classified derivative requires a declared physical discharge unit and water-year definition"
        raise ValueError(msg)
    if review.year_definition_conflict():
        msg = "the supplied water-year boundary conflicts with the classified calendar-year source"
        raise ValueError(msg)
    source_name = source.name or evidence.station
    if source_name is None:
        msg = "classified derivative requires a source or station identifier"
        raise ValueError(msg)
    document = {
        "schema_version": EXPOSURE_SOURCE_SCHEMA,
        "source": f"{source_name}; QA source SHA-256={review.source_sha256}; review SHA-256={review_sha}; decision SHA-256={decision_sha}",
        "source_classification": EXPOSURE_CLASSIFICATION,
        "year_definition": year_definition,
        "discharge_unit": source.effective_unit or evidence.unit,
        "annual": [_source_row(row) for row in outcome],
        "groups": [],
        "historical_periods": [],
        "plotting": None,
    }
    if source.effective_unit is not None and evidence.unit != source.effective_unit:
        document["source_discharge_unit"] = evidence.unit
    raw = json_bytes(document)
    parse_exposure_source(raw, digest(raw))
    return raw


def _entry(
    row: ReviewedRow, resulting: AnnualRow, resulting_date: str | None, decision: Decision | None, analyst: str
) -> dict[str, object]:
    return {
        **row.entry(),
        "final_disposition": None if decision is None else decision.disposition,
        "approval": None
        if decision is None
        else {"analyst": analyst, "evidence_refs": decision.refs, "justification": decision.justification},
        "approved_peak_date": None if decision is None else resulting_date,
        "resulting_kind": resulting.kind.value,
        "resulting_value": resulting.token,
        "unresolved_reason_codes": [check.code for check in row.unresolved] if decision is None else [],
    }


def _check_shared_events(
    review: Review, outcomes: list[AnnualRow], decisions: dict[int, Decision], *, derive: bool
) -> None:
    """A documented flood cannot survive twice as independent annual evidence."""
    retained: dict[str, int] = {}
    for record, outcome in zip(review.annual, outcomes, strict=True):
        meta = record.evidence
        if outcome.kind in {ObservationKind.MISSING, ObservationKind.EXCLUDED}:
            continue
        decision = decisions.get(outcome.year)
        if not derive and decision is None:
            continue
        event = meta.event_id
        replacement = meta.verified_maximum
        if decision is not None and decision.disposition == "correct" and replacement and replacement.event_id:
            if replacement.event_id != event and meta.peak_date is not None and replacement.peak_date == meta.peak_date:
                msg = "a different flood event cannot be assigned to the original peak date"
                raise ValueError(msg)
            event = replacement.event_id
        if not event:
            continue
        previous = retained.setdefault(event, outcome.year)
        if previous != outcome.year:
            msg = (
                f"years {previous} and {outcome.year} retain the same documented flood event. "
                "Resolve the duplicate with a verified replacement peak or supported exclusion."
            )
            raise ValueError(msg)


def prepare_adoption(
    raw_source: bytes, raw_evidence: bytes | None, raw_review: bytes, raw_decision: bytes, *, derive: bool
) -> tuple[bytes, bytes | None, list[dict[str, object]]]:
    review = calculate_review(raw_source, raw_evidence)
    if raw_review != review.report():
        msg = "AMS QA review differs from replay of the source and evidence snapshots"
        raise ValueError(msg)
    analyst, decisions = _approved(raw_decision, raw_review, review)
    if decisions.keys() - {row.original.year for row in review.annual}:
        msg = "AMS QA decisions contain an unreviewed year"
        raise ValueError(msg)
    outcomes: list[AnnualRow] = []
    entries: list[dict[str, object]] = []
    for row in review.annual:
        decision = decisions.get(row.original.year)
        outcome, peak_date = _apply(row, decision, review.evidence)
        outcomes.append(outcome)
        entries.append({**_entry(row, outcome, peak_date, decision, analyst), **review.labels()})
    _check_shared_events(review, outcomes, decisions, derive=derive)
    review_sha, decision_sha = digest(raw_review), digest(raw_decision)
    derived = _derive(review, tuple(outcomes), review_sha, decision_sha) if derive else None
    report = json_bytes(
        {
            "schema_version": ADOPTION_SCHEMA,
            "source_sha256": review.source_sha256,
            "evidence_sha256": review.evidence_sha256,
            "review_sha256": review_sha,
            "decision_sha256": decision_sha,
            "source_plotting_omitted": derive and review.source.plotting is not None,
            "likelihood_source_sha256": None if derived is None else digest(derived),
            **review.labels(),
            "analyst": analyst,
            "original_counts": _counts(tuple(row.original for row in review.annual)),
            "approved_counts": _counts(tuple(outcomes), sum(d.disposition == "correct" for d in decisions.values())),
            "unresolved_flag_count": sum(
                len(row.unresolved) for row in review.annual if row.original.year not in decisions
            ),
            "annual": entries,
            "status": "approved_ams_review",
        }
    )
    return report, derived, entries


def _csv_cell(column: str, value: object) -> object:
    if isinstance(value, (list, tuple, dict)):
        data = cast(list[object] | tuple[object, ...] | dict[str, object], value)
        return json_bytes(data).decode("utf-8").strip().replace("\n", " ")
    if column in {"station_id", "source", "discharge_unit", "id"}:
        return safe_cell(value)
    return value


def _table(rows: list[dict[str, object]], *, adoption: bool) -> bytes:
    stream = StringIO(newline="")
    columns = (
        "station_id",
        "source",
        "discharge_unit",
        "year",
        "id",
        "peak_date",
        "kind",
        "value",
        "lower",
        "upper",
        "monitoring_gaps",
        "completeness",
        "unresolved_reason_codes",
        "proposed_disposition",
        "final_disposition",
    )
    if adoption:
        columns += ("approved_peak_date", "resulting_kind", "resulting_value", "approval")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(columns)
    for row in sorted(rows, key=lambda item: _year(item["year"])):
        evidence = fields(row["evidence"], "", allow_unknown=True)
        writer.writerow(
            _csv_cell(col, row.get(col, evidence.get("gaps" if col == "monitoring_gaps" else col))) for col in columns
        )
    return stream.getvalue().encode("utf-8")


def _snapshots(raw_source: bytes, raw_evidence: bytes | None) -> dict[str, bytes]:
    return {
        SOURCE_SNAPSHOT: raw_source,
        **({EVIDENCE_SNAPSHOT: raw_evidence} if raw_evidence is not None else {}),
    }


def write_review_bundle(raw_source: bytes, raw_evidence: bytes | None, output: Path) -> str:
    validate_output_path(output)
    review = calculate_review(raw_source, raw_evidence)
    report = review.report()
    publish_bundle(
        output,
        {
            **_snapshots(raw_source, raw_evidence),
            REVIEW_REPORT: report,
            "review.csv": _table(review.rows(), adoption=False),
        },
    )
    return digest(report)


def write_adoption_bundle(review: Path, raw_decision: bytes, output: Path, *, derive: bool) -> str:
    validate_output_path(output)
    raw_source = (review / SOURCE_SNAPSHOT).read_bytes()
    try:
        raw_evidence = (review / EVIDENCE_SNAPSHOT).read_bytes()
    except FileNotFoundError:
        raw_evidence = None
    raw_review = (review / REVIEW_REPORT).read_bytes()
    report, derived, rows = prepare_adoption(raw_source, raw_evidence, raw_review, raw_decision, derive=derive)
    publish_bundle(
        output,
        {
            **_snapshots(raw_source, raw_evidence),
            REVIEW_REPORT: raw_review,
            "decision.json": raw_decision,
            ADOPTION_REPORT: report,
            "adoption.csv": _table(rows, adoption=True),
            **({"likelihood-source.json": derived} if derived is not None else {}),
        },
    )
    return digest(report)
