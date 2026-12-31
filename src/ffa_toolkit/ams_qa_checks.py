"""Explicit hydrological evidence checks for the annual maxima review."""

from collections import Counter
from dataclasses import dataclass
from itertools import pairwise

from ffa_toolkit.ams_qa_inputs import AnnualRow, Evidence, EvidenceFinding, YearEvidence
from ffa_toolkit.contracts import ObservationKind
from ffa_toolkit.legacy.project import parse_number

RESOLUTION = {
    "incomplete_water_year": "Check flood season coverage and corroborate events during monitoring gaps. Establish the annual maximum before retaining or correcting.",
    "instrument": "Check original observations, instrument or telemetry logs, and quality-code definitions. Verify any replacement independently.",
    "rating_curve": "Check original stage, rating epochs, calibration and extrapolation. Consider admitted rating uncertainty for genuine floods.",
    "boundary_dependency": "Check hydrographs and flood event identity. If the same event is confirmed, assess the next-largest independent peak in the affected year.",
    "ams_extraction": "Reconcile source year labels, time-series basis, discharge units and the maximum of admissible observations.",
    "zero_negative_missing": "Verify whether the year's maximum is genuine zero, unobserved, or an invalid measurement. Apply only an admitted zero/censor workflow.",
    "pilf": "Review the existing ffa screen-low-flow output and use ffa adopt-low-flow for separately approved censoring.",
    "extreme_high_peak": "Check stage, rating, hydrograph, rainfall, historical and nearby-gauge evidence. Retain genuine extreme floods.",
    "non_homogeneity": "Review regulation, catchment changes, gauge relocation, rating and datum epochs before defining a representative analysis period.",
}
STATUS_ORDER = {"not_assessed": 0, "clear": 1, "candidate": 2, "verified_problem": 3}
ACTIONABLE_STATUSES = frozenset({"candidate", "verified_problem"})


@dataclass(frozen=True, slots=True)
class Finding:
    code: str
    status: str
    detail: str
    evidence_refs: tuple[str, ...] = ()
    actionable_refs: tuple[str, ...] = ()

    def register_entry(self) -> dict[str, object]:
        return {
            "reason_code": self.code,
            "status": self.status,
            "detail": self.detail,
            "evidence_refs": self.evidence_refs,
            "actionable_evidence_refs": self.actionable_refs,
            "resolution": RESOLUTION[self.code],
        }


def _reported(code: str, finding: EvidenceFinding) -> Finding:
    status = "candidate" if code == "pilf" and finding.status == "verified_problem" else finding.status
    return Finding(code, status, finding.detail, (finding.reference,))


def _completeness(row: AnnualRow, meta: YearEvidence) -> Finding | None:
    code = "incomplete_water_year"
    if meta.completeness == "complete" and meta.gaps:
        return Finding(
            code,
            "candidate",
            "Complete coverage was declared alongside monitoring gaps.",
            tuple(sorted(meta.references())),
        )
    if row.kind == ObservationKind.MISSING or meta.completeness == "missing":
        return Finding(
            code,
            "verified_problem",
            "The source or supporting evidence records a missing annual maximum.",
            meta.evidence_refs,
        )
    if meta.completeness == "incomplete" or meta.gaps:
        if meta.maximum_established is not None:
            maximum = _reported(code, meta.maximum_established)
            if meta.peak_date is not None and any(gap.start <= meta.peak_date <= gap.end for gap in meta.gaps):
                return Finding(
                    code,
                    "candidate",
                    "The established maximum falls within a declared monitoring gap. Check the independent reconstruction.",
                    tuple(sorted(meta.references())),
                )
            return maximum
        return Finding(
            code,
            "candidate",
            "Gaps or incomplete coverage are documented. The annual maximum has not been independently established.",
            tuple(sorted(meta.references())),
        )
    if meta.completeness == "complete":
        return Finding(code, "clear", "Complete coverage is declared in the supplied evidence.", meta.evidence_refs)
    return None


def _value(row: AnnualRow, meta: YearEvidence) -> Finding | None:
    code = "zero_negative_missing"
    if meta.value_status == "true_zero":
        if row.kind == ObservationKind.EXACT and row.value == 0:
            return Finding(
                code, "clear", "Supporting evidence verifies a genuine zero annual maximum.", meta.evidence_refs
            )
        return Finding(
            code,
            "candidate",
            "Declared true-zero evidence conflicts with the source annual value or category.",
            meta.evidence_refs,
        )
    if meta.value_status in {"missing_sentinel", "invalid"}:
        return Finding(
            code,
            "verified_problem",
            f"Evidence identifies the source value as {meta.value_status}.",
            meta.evidence_refs,
        )
    if row.value is not None and row.value < 0:
        return Finding(
            code,
            "verified_problem",
            "The source contains a negative discharge token. Verify a sentinel or invalid observation.",
            meta.evidence_refs,
        )
    if row.kind == ObservationKind.MISSING:
        return Finding(code, "clear", "The source explicitly records this year as unobserved.", meta.evidence_refs)
    if row.kind == ObservationKind.EXACT and row.value == 0:
        return Finding(
            code,
            "candidate",
            "The recorded zero requires confirmation of genuine zero flow or a missing sentinel.",
            meta.evidence_refs,
        )
    if row.value is not None and row.value > 0:
        return Finding(
            code,
            "clear",
            "A positive recorded value is present. Physical low-discharge advice is available at fit time.",
        )
    return None


def _extraction(row: AnnualRow, meta: YearEvidence, evidence: Evidence) -> list[Finding]:
    code = "ams_extraction"
    checks: list[Finding] = []
    if meta.peak_date is not None and evidence.water_year is not None:
        expected = evidence.water_year.year_for(meta.peak_date)
        if expected != row.year:
            checks.append(
                Finding(
                    code,
                    "verified_problem",
                    f"The peak date lies in declared water year {expected}, not {row.year}.",
                    meta.evidence_refs,
                )
            )
        else:
            checks.append(
                Finding(
                    code,
                    "clear",
                    "The peak date is consistent with the declared water-year boundary.",
                    meta.evidence_refs,
                )
            )
    if meta.measurement_basis in {"daily_mean", "averaged"}:
        checks.append(
            Finding(
                code,
                "candidate",
                "A time-averaged value is recorded. Check the intended instantaneous AMS basis.",
                meta.evidence_refs,
            )
        )
    if meta.discharge_unit is not None and evidence.unit is not None and meta.discharge_unit != evidence.unit:
        checks.append(
            Finding(
                code,
                "verified_problem",
                "The supplied record unit differs from the AMS source unit.",
                meta.evidence_refs,
            )
        )
    if meta.verified_maximum is not None:
        maximum = meta.verified_maximum
        value = parse_number(maximum.discharge, context="verified annual maximum")
        if row.value != value or (
            maximum.peak_date is not None and meta.peak_date is not None and maximum.peak_date != meta.peak_date
        ):
            checks.append(
                Finding(
                    code,
                    "verified_problem",
                    "The source value or date differs from the independently verified annual maximum.",
                    (maximum.reference,),
                )
            )
        else:
            checks.append(
                Finding(
                    code, "clear", "The source value agrees with the verified annual maximum.", (maximum.reference,)
                )
            )
    return checks


def boundary_findings(evidence: Evidence) -> dict[int, Finding]:
    """Check explicit event identities independently of date-based boundary screening."""
    counts = Counter(meta.event_id for meta in evidence.years.values() if meta.event_id)
    findings = {
        year: Finding(
            "boundary_dependency",
            "verified_problem",
            f"The documented flood event {meta.event_id} occurs in {counts[meta.event_id]} annual records.",
            meta.evidence_refs,
        )
        for year, meta in evidence.years.items()
        if meta.event_id and counts[meta.event_id] > 1
    }
    if evidence.water_year is None:
        return findings
    dated = [(year, meta) for year, meta in sorted(evidence.years.items()) if meta.peak_date is not None]
    for (y1, left), (y2, right) in pairwise(dated):
        item = _boundary_pair(evidence, y1, y2, left, right)
        if item is not None:
            for year in (y1, y2):
                if year not in findings or STATUS_ORDER[item.status] > STATUS_ORDER[findings[year].status]:
                    findings[year] = item
    return findings


def _boundary_pair(evidence: Evidence, y1: int, y2: int, left: YearEvidence, right: YearEvidence) -> Finding | None:
    start, end = left.peak_date, right.peak_date
    water_year = evidence.water_year
    if start is None or end is None or water_year is None:
        return None
    if y2 != y1 + 1 or water_year.year_for(start) != y1 or water_year.year_for(end) != y2:
        return None
    code = "boundary_dependency"
    refs = tuple(sorted({*left.evidence_refs, *right.evidence_refs}))
    days = (end - start).days
    if evidence.boundary_days is not None and days <= evidence.boundary_days:
        return Finding(
            code, "candidate", f"Peak dates in {y1} and {y2} are {days} days apart across the declared boundary.", refs
        )
    return None


def _high_peak(row: AnnualRow, meta: YearEvidence, evidence: Evidence) -> Finding | None:
    if row.kind != ObservationKind.EXACT or row.value is None or evidence.high_threshold is None:
        return None
    if meta.discharge_unit is not None and meta.discharge_unit != evidence.unit:
        return None
    code = "extreme_high_peak"
    if row.value >= evidence.high_threshold:
        return Finding(
            code,
            "candidate",
            f"The source value meets the declared advisory threshold of {evidence.high_threshold} {evidence.unit}.",
        )
    return Finding(code, "clear", "The source value falls below the declared advisory high-peak threshold.")


def check_year(row: AnnualRow, meta: YearEvidence, evidence: Evidence, boundary: Finding | None) -> tuple[Finding, ...]:
    findings = [
        *_extraction(row, meta, evidence),
        *(_reported(code, check) for code, check in meta.checks),
        *(_reported("instrument", flag) for _, flag in meta.quality_flags),
    ]
    findings.extend(
        item
        for item in (_completeness(row, meta), _value(row, meta), boundary, _high_peak(row, meta, evidence))
        if item is not None
    )
    result: list[Finding] = []
    for code in RESOLUTION:
        checks = [finding for finding in findings if finding.code == code]
        if not checks:
            result.append(Finding(code, "not_assessed", "Insufficient applicable evidence for this check."))
            continue
        # Keep all applicable details and references, including apparently conflicting evidence.
        strongest = max(checks, key=lambda item: STATUS_ORDER[item.status])
        result.append(
            Finding(
                code,
                strongest.status,
                " ".join(item.detail for item in checks),
                tuple(sorted({ref for item in checks for ref in item.evidence_refs})),
                tuple(
                    sorted({ref for item in checks if item.status in ACTIONABLE_STATUSES for ref in item.evidence_refs})
                ),
            )
        )
    return tuple(result)
