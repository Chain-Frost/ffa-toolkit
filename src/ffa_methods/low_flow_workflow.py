"""Installed advisory MGBT screening and separately approved paired-censor source preparation."""

import json
import shutil
import tempfile
from dataclasses import asdict, dataclass
from hashlib import sha256
from importlib.metadata import version
from itertools import groupby
from pathlib import Path
from platform import python_version
from typing import cast

from ffa_methods import __version__
from ffa_methods.contracts import ObservationKind, ObservationSeries
from ffa_methods.depth_input import read_depth_input
from ffa_methods.discharge_units import declared_discharge_shift, discharge_exponent
from ffa_methods.exposure_inputs import (
    EXPOSURE_SOURCE_SCHEMA,
    SourceObservation,
    _annual,  # pyright: ignore[reportPrivateUsage]
    _decimal,  # pyright: ignore[reportPrivateUsage]
    _integer,  # pyright: ignore[reportPrivateUsage]
    _items,  # pyright: ignore[reportPrivateUsage]
    _object,  # pyright: ignore[reportPrivateUsage]
    _reject_constant,  # pyright: ignore[reportPrivateUsage]
    _text,  # pyright: ignore[reportPrivateUsage]
    _unique_object,  # pyright: ignore[reportPrivateUsage]
    _year,  # pyright: ignore[reportPrivateUsage]
    parse_exposure_source,
)
from ffa_methods.exposure_posterior import EXPOSURE_CLASSIFICATION
from ffa_methods.likelihood import exposure_intervals
from ffa_methods.low_flow import MgbAnnualAudit, audit_mgb_annual_candidates, propose_arr_mgb_censoring
from ffa_methods.low_flow_integration import PairedCensorLikelihoodView, paired_censor_likelihood_view
from ffa_methods.mgbt_pvalues import calculate_usgs_mgbt_1_0_7
from ffa_methods.output_path import validate_output_path
from ffa_methods.systematic_input import validate_discharge_unit

SCREEN_SCHEMA = "ffa-low-flow-screen/1"
DECISION_SCHEMA = "ffa-low-flow-decision/1"
METHOD = "usgs-mgbt-1.0.7-mgbt17c"
SOURCE_FIELDS = "schema_version source source_classification discharge_unit year_definition annual groups historical_periods plotting"
ROW_FIELDS = "id year kind value lower upper reason"


def _load(raw: bytes, fields: str, *, optional: str | None = None, discharge_only: bool = False) -> dict[str, object]:
    value: object = json.loads(raw.decode("utf-8"), object_pairs_hook=_unique_object, parse_constant=_reject_constant)
    if discharge_only and isinstance(value, dict) and read_depth_input(cast(dict[str, object], value)) is not None:
        msg = "low-flow screening and adoption require discharge data"
        raise ValueError(msg)
    return _object(cast(object, value), fields, optional=optional)


def _json(value: object) -> bytes:
    return (json.dumps(value, allow_nan=False, sort_keys=True, indent=2, ensure_ascii=True) + "\n").encode("utf-8")


def _digest(raw: bytes) -> str:
    return sha256(raw).hexdigest()


@dataclass(frozen=True, slots=True)
class Screening:
    source: dict[str, object]
    observations: tuple[SourceObservation, ...]
    audit: MgbAnnualAudit
    report: bytes


def _screening_settings(raw_source: bytes, raw_settings: bytes) -> dict[str, object]:
    settings = _load(raw_settings, "schema_version source_sha256 method screened_years candidate_count")
    if settings["schema_version"] != SCREEN_SCHEMA or settings["method"] != METHOD:
        msg = "explicit pinned USGS MGBT17c screening settings are required"
        raise ValueError(msg)
    if settings["source_sha256"] != _digest(raw_source):
        msg = "screening source SHA-256 mismatch"
        raise ValueError(msg)
    return settings


def _unit_metadata(source: dict[str, object]) -> dict[str, str]:
    if "source_discharge_unit" not in source:
        return {}
    return {key: _text(source[key]) for key in ("source_discharge_unit", "discharge_unit")}


def _screening_source(raw_source: bytes) -> tuple[dict[str, object], tuple[SourceObservation, ...], ObservationSeries]:
    source = _load(raw_source, SOURCE_FIELDS, optional="source_discharge_unit", discharge_only=True)
    if source["schema_version"] != EXPOSURE_SOURCE_SCHEMA or source["source_classification"] != EXPOSURE_CLASSIFICATION:
        msg = "explicit classified exposure source is required; native flags are not interpreted"
        raise ValueError(msg)
    if source["groups"] != [] or source["historical_periods"] != [] or source["plotting"] is not None:
        msg = "this screening route admits systematic annual records only; grouped/historical/plot settings are unsupported"
        raise ValueError(msg)
    _text(source["source"])
    unit = _text(source["discharge_unit"])
    validate_discharge_unit(unit, message="discharge_unit must identify a physical flow unit")
    shift = declared_discharge_shift(source)
    observations = tuple(_annual(item, shift) for item in _items(source["annual"]))
    if len({row.identity for row in observations}) != len(observations):
        msg = "duplicate source record identity"
        raise ValueError(msg)
    for row in observations:
        if row.lower is not None or row.upper is not None:
            msg = "screening source must not contain already censored bounds"
            raise ValueError(msg)
        if row.kind == ObservationKind.EXACT and row.value is not None and row.value >= 0:
            continue
        if row.kind == ObservationKind.EXCLUDED or (row.kind == ObservationKind.MISSING and row.value is None):
            continue
        msg = "screening admits nonnegative exact, excluded or explicitly missing annual observations"
        raise ValueError(msg)
    series = ObservationSeries(
        discharge_unit=unit,
        year_definition=_text(source["year_definition"]),
        annual=tuple(row.annual() for row in observations),
    )
    exposure_intervals(series)
    return source, observations, series


def _screening_cohort(
    series: ObservationSeries, settings: dict[str, object]
) -> tuple[tuple[int, ...], list[float], int | None]:
    years = tuple(_year(item) for item in _items(settings["screened_years"]))
    by_year = {row.year: row for row in series.annual}
    if not years or len(set(years)) != len(years):
        msg = "screened years must be unique and nonempty"
        raise ValueError(msg)
    flows: list[float] = []
    for year in years:
        row = by_year.get(year)
        if row is None or row.kind != ObservationKind.EXACT or row.value is None:
            msg = f"screened year {year} is not an explicitly measured exact year"
            raise ValueError(msg)
        flows.append(row.value)
    count = None if settings["candidate_count"] is None else _integer(settings["candidate_count"])
    return years, flows, count


def calculate_screening(raw_source: bytes, raw_settings: bytes) -> Screening:
    """Screen an explicit systematic cohort without invoking a likelihood or modifying source."""
    settings = _screening_settings(raw_source, raw_settings)
    source, observations, series = _screening_source(raw_source)
    years, flows, count = _screening_cohort(series, settings)
    reference = calculate_usgs_mgbt_1_0_7(flows, discharge_unit=series.discharge_unit, candidate_count=count)
    audit = audit_mgb_annual_candidates(series, screened_years=years, decision=reference.decision)
    ordered_years = tuple(years[index] for index in reference.statistics.ordered_positions)
    ties: list[list[int]] = []
    for _, positions in groupby(reference.statistics.ordered_positions, key=lambda i: flows[i]):
        tied = [years[index] for index in positions]
        if len(tied) > 1:
            ties.append(tied)
    report = _json(
        {
            "schema_version": "ffa-low-flow-screen-report/1",
            "source_sha256": _digest(raw_source),
            "settings_sha256": _digest(raw_settings),
            "method": METHOD,
            "source_revision": reference.source_revision,
            "package_version": __version__,
            "numerical_environment": {
                "python": python_version(),
                "numpy": version("numpy"),
                "scipy": version("scipy"),
            },
            "source": source,
            **_unit_metadata(source),
            "screened_years": years,
            "ordered_years": ordered_years,
            "binary64_tied_years": ties,
            "candidate_years": audit.candidate_low_outlier_years,
            "unscreened_exact_years": [
                row.year for row in observations if row.kind == ObservationKind.EXACT and row.year not in years
            ],
            "existing_excluded_years": audit.existing_excluded_years,
            "missing_years": [row.year for row in observations if row.kind == ObservationKind.MISSING],
            "zero_years": [row.year for row in observations if row.value == 0],
            "exact_zero_years": [
                row.year for row in observations if row.kind == ObservationKind.EXACT and row.value == 0
            ],
            "statistics": asdict(reference.statistics),
            "decision": asdict(reference.decision),
            "absolute_error_estimates": reference.absolute_error_estimates,
            "status": "advisory_only",
            "limitations": [
                "Pinned independent USGS comparator, not Flike settings or native qualification.",
                "Threshold is the first retained flow, not an adopted censor threshold.",
                "Statistic log floor is not a change to source flows or a zero-probability model.",
                "Rank p-values and quadrature error estimates are not flood probabilities or uncertainty intervals.",
                "No source observation has been excluded or censored by this report.",
            ],
        }
    )
    return Screening(source, observations, audit, report)


def _approved_years_and_threshold(screening: Screening, decision: dict[str, object]) -> tuple[tuple[int, ...], float]:
    audit = screening.audit
    years = tuple(_year(item) for item in _items(decision["candidate_years"]))
    if len(set(years)) != len(years) or set(years) != set(audit.candidate_low_outlier_years):
        msg = "approved years must match all selected candidate years exactly"
        raise ValueError(msg)
    exact_years = {row.year for row in screening.observations if row.kind == ObservationKind.EXACT}
    if set(audit.screened_years) != exact_years:
        msg = "paired-censor adoption requires screening the complete exact systematic cohort"
        raise ValueError(msg)
    if any(row.kind == ObservationKind.EXACT and row.value == 0 for row in screening.observations):
        msg = "zero-valued exact observations require an admitted zero law; paired lognormal fitting is unsupported"
        raise ValueError(msg)
    if "source_discharge_unit" in screening.source or "discharge_unit" in decision:
        effective = _text(screening.source["discharge_unit"])
        declared = decision.get("discharge_unit")
        if declared != effective and (not isinstance(declared, str) or discharge_exponent(_text(declared), effective)):
            msg = "decision discharge_unit must match the effective screening unit"
            raise ValueError(msg)
    threshold = _decimal(decision["censor_threshold"])
    selected = set(years)
    low = [row.value for row in screening.observations if row.year in selected and row.value is not None]
    retained = [
        row.value for row in screening.observations if row.year in exact_years - selected and row.value is not None
    ]
    if not low or not retained or not max(low) < threshold < min(retained):
        msg = "censor threshold must lie strictly between selected and retained decimal flows"
        raise ValueError(msg)
    return years, float(threshold)


def _derived_source(
    screening: Screening,
    decision: dict[str, object],
    view: PairedCensorLikelihoodView,
    raw_source: bytes,
    raw_report: bytes,
    raw_decision: bytes,
) -> tuple[bytes, int, int]:
    selected = {link.year for link in view.links}
    # Preserve every original source token and identity; only selected likelihood kinds/bounds change.
    source = dict(screening.source)
    upper = decision["censor_threshold"]
    if "source_discharge_unit" in source:
        # The derived document retains the original measurement scale. The fit parser
        # will convert all of its values and bounds to the effective scale together.
        inverse = -declared_discharge_shift(source)
        upper = str(_decimal(upper, inverse))
    annual: list[dict[str, object]] = []
    for item in _items(source["annual"]):
        row = dict(_object(item, ROW_FIELDS))
        if _year(row["year"]) in selected:
            row.update(kind="left_censored", upper=upper, reason=view.approval_source)
        annual.append(row)
    source["annual"] = annual
    source["source"] = (
        f"{_text(source['source'])}; original SHA-256={_digest(raw_source)}; "
        f"screening SHA-256={_digest(raw_report)}; approval SHA-256={_digest(raw_decision)}"
    )
    derived = _json(source)
    parsed = parse_exposure_source(derived, _digest(derived))
    if parsed.evidence.series != view.likelihood_series:
        msg = "derived source does not reproduce the approved real-year likelihood view"
        raise ValueError(msg)
    if parsed.declared_year_count != len(screening.observations):
        msg = "derived source did not conserve declared annual exposure"
        raise ValueError(msg)
    return derived, parsed.declared_year_count, parsed.informative_year_count


def prepare_approved_source(
    raw_source: bytes, raw_settings: bytes, raw_report: bytes, raw_decision: bytes
) -> tuple[bytes, bytes]:
    """Replay the advisory result, then derive one real-year censor per approved candidate."""
    decision = _load(
        raw_decision,
        "schema_version screening_sha256 treatment approve candidate_years approval_source "
        "censor_threshold threshold_source synthetic_start_year",
        optional="discharge_unit",
    )
    if (
        decision["schema_version"] != DECISION_SCHEMA
        or decision["treatment"] != "paired_censor"
        or decision["approve"] is not True
        or decision["screening_sha256"] != _digest(raw_report)
    ):
        msg = "a matching report hash and explicit paired-censor approval are required"
        raise ValueError(msg)
    screening = calculate_screening(raw_source, raw_settings)
    if raw_report != screening.report:
        msg = "screening report differs from independently replayed source and settings"
        raise ValueError(msg)
    years, threshold = _approved_years_and_threshold(screening, decision)
    audit = screening.audit
    proposal = propose_arr_mgb_censoring(
        audit,
        censor_threshold=threshold,
        threshold_source=_text(decision["threshold_source"]),
        synthetic_start_year=_integer(decision["synthetic_start_year"]),
    )
    view = paired_censor_likelihood_view(proposal, approve=True, approval_source=_text(decision["approval_source"]))
    derived, declared, informative = _derived_source(screening, decision, view, raw_source, raw_report, raw_decision)
    ledger = _json(
        {
            "schema_version": "ffa-low-flow-adoption-report/1",
            "source_sha256": _digest(raw_source),
            "settings_sha256": _digest(raw_settings),
            "screening_sha256": _digest(raw_report),
            "decision_sha256": _digest(raw_decision),
            "likelihood_source_sha256": _digest(derived),
            "approved_years": years,
            "threshold_decimal": decision["censor_threshold"],
            **_unit_metadata(screening.source),
            "approval_source": view.approval_source,
            "threshold_source": proposal.threshold_source,
            "editor_placeholder_group_not_in_likelihood": asdict(proposal.censor_group),
            "real_year_links": [asdict(link) for link in view.links],
            "declared_year_count": declared,
            "informative_year_count": informative,
            "likelihood_group_count": len(view.likelihood_series.groups),
            "status": "approved_derived_source_not_a_fit",
        }
    )
    return derived, ledger


def _publish(destination: Path, files: dict[str, bytes]) -> None:
    target = validate_output_path(destination)
    staging = Path(tempfile.mkdtemp(prefix=f".{target.name}-", dir=target.parent))
    try:
        for name, content in files.items():
            (staging / name).write_bytes(content)
        validate_output_path(destination)
        staging.rename(target)
    finally:
        if staging.exists():
            shutil.rmtree(staging)


def write_screening_bundle(raw_source: bytes, raw_settings: bytes, destination: Path) -> None:
    validate_output_path(destination)
    screening = calculate_screening(raw_source, raw_settings)
    _publish(
        destination,
        {"source.json": raw_source, "screen-settings.json": raw_settings, "screening.json": screening.report},
    )


def write_adoption_bundle(screening_directory: Path, raw_decision: bytes, destination: Path) -> None:
    validate_output_path(destination)
    raw_source = (screening_directory / "source.json").read_bytes()
    raw_settings = (screening_directory / "screen-settings.json").read_bytes()
    raw_report = (screening_directory / "screening.json").read_bytes()
    derived, ledger = prepare_approved_source(raw_source, raw_settings, raw_report, raw_decision)
    _publish(
        destination,
        {
            "source.json": raw_source,
            "screen-settings.json": raw_settings,
            "screening.json": raw_report,
            "decision.json": raw_decision,
            "likelihood-source.json": derived,
            "adoption.json": ledger,
        },
    )
