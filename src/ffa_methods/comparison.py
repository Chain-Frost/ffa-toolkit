"""Align like-for-like results from completed fit reports without refitting or ranking models."""

import json
import re
from collections.abc import Sequence
from dataclasses import dataclass
from hashlib import sha256
from math import isfinite
from pathlib import Path
from typing import Literal, cast

from ffa_methods.contracts import MODELLED_DISCHARGE_MEANINGS, ProbabilityKind, ResultMeaning, ResultPoint
from ffa_methods.depth_input import DepthInput, depth_from_metadata, read_depth_input
from ffa_methods.deterministic_workflow import parse_fit_settings
from ffa_methods.discharge_units import declared_discharge_shift
from ffa_methods.importance_precision import PrecisionState
from ffa_methods.report_schema import WorkflowSpec, settings_text, source_filename, workflow_for
from ffa_methods.reporting import SCHEMA_VERSION, result_record
from ffa_methods.systematic_input import validate_discharge_unit

_Record = dict[str, object]


def _object(value: object, label: str) -> _Record:
    if not isinstance(value, dict):
        msg = f"{label} must be an object"
        raise TypeError(msg)
    return cast(_Record, value)


def _unique(pairs: list[tuple[str, object]]) -> _Record:
    result: _Record = {}
    for key, value in pairs:
        if key in result:
            msg = f"duplicate report key {key!r}"
            raise ValueError(msg)
        result[key] = value
    return result


def _number(value: object) -> float:
    try:
        finite = isinstance(value, (int, float)) and not isinstance(value, bool) and isfinite(value)
    except OverflowError:
        finite = False
    if not finite:
        msg = "comparison requires finite numerical results and coordinates"
        raise ValueError(msg)
    return float(cast(float, value))


def _float(token: str) -> float:
    return _number(float(token))


def _optional(value: object) -> float | None:
    return None if value is None else _number(value)


def _optional_text(value: object) -> str | None:
    return None if value is None else settings_text(value, name="result context")


def _record(row: _Record, method: str, unit: str) -> _Record:
    """Reuse the writer's domain checks and verify redundant F and AEP fields."""
    kind = _optional_text(row.get("input_probability_kind"))
    point = ResultPoint(
        meaning=ResultMeaning(settings_text(row.get("meaning"), name="meaning")),
        value=_number(row.get("value")),
        unit=settings_text(row.get("unit"), name="unit"),
        input_probability_kind=None if kind is None else ProbabilityKind(kind),
        input_probability=_optional(row.get("input_probability")),
        input_discharge=_optional(row.get("input_discharge")),
        input_discharge_unit=_optional_text(row.get("input_discharge_unit")),
        confidence_level=_optional(row.get("reported_probability_level")),
        probability_limit_side=cast(
            Literal["lower", "upper"] | None, _optional_text(row.get("probability_limit_side"))
        ),
        probability_limit_construction=_optional_text(row.get("probability_limit_construction")),
        log10_moment_kind=cast(
            Literal["mean", "standard_deviation", "variance"] | None, _optional_text(row.get("log10_moment_kind"))
        ),
    )
    validated = result_record(point, method_id=method)
    for key in ("input_non_exceedance_probability", "input_annual_exceedance_probability"):
        if _optional(row.get(key)) != validated[key]:
            msg = f"inconsistent {key} in report"
            raise ValueError(msg)
    if point.meaning in MODELLED_DISCHARGE_MEANINGS:
        expected = point.unit
    elif point.meaning == ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT:
        expected = unit if point.unit == f"log10({unit})" else None
    else:
        expected = point.input_discharge_unit
    if expected != unit:
        msg = "result discharge unit differs from report settings"
        raise ValueError(msg)
    return validated


@dataclass(frozen=True, slots=True)
class _Cell:
    value: float
    precision: str | None
    mcse: float | None


# Every coordinate, including interval construction, participates in identity.
_Key = tuple[tuple[str, object], ...]


_PRECISION_STATES = {
    *PrecisionState,
    "indeterminate_primary_estimate_mismatch",
    "approximate_mcse",
    "not_assessed",
}


def _cell(row: _Record, value: float, *, bayesian: bool) -> _Cell:
    deterministic = row["meaning"] in (
        ResultMeaning.DETERMINISTIC_FITTED_QUANTILE,
        ResultMeaning.QUANTILE_BOOTSTRAP_LIMIT,
    )
    if deterministic == bayesian:
        msg = "result meaning conflicts with fit workflow"
        raise ValueError(msg)
    if not bayesian:
        if "precision_state" in row or "approximate_mcse" in row:
            msg = "deterministic fit cannot assert Bayesian precision"
            raise ValueError(msg)
        return _Cell(value, None, None)
    precision = _optional_text(row.get("precision_state"))
    if precision not in _PRECISION_STATES:
        msg = "missing or unknown Bayesian precision state"
        raise ValueError(msg)
    mcse = _optional(row.get("approximate_mcse"))
    allowed = row["meaning"] in (
        ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE,
        ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY,
    )
    if (precision == "approximate_mcse") != (mcse is not None) or (mcse is not None and (mcse <= 0 or not allowed)):
        msg = "inconsistent approximate MCSE in report"
        raise ValueError(msg)
    return _Cell(value, precision, mcse)


def _cells(rows: object, method: str, unit: str, *, bayesian: bool) -> dict[_Key, _Cell]:
    if not isinstance(rows, list) or not rows:
        msg = "comparison requires nonempty numerical results"
        raise ValueError(msg)
    cells: dict[_Key, _Cell] = {}
    for raw in cast(list[object], rows):
        row = _object(raw, "result")
        context = _record(row, method, unit)
        value = cast(float, context.pop("value"))
        del context["interpretation"]
        key = tuple(context.items())
        if key in cells:
            msg = "duplicate result coordinate in report"
            raise ValueError(msg)
        cells[key] = _cell(row, value, bayesian=bayesian)
    return cells


@dataclass(frozen=True, slots=True)
class _Fit:
    source: str
    unit: str
    year: str
    rating: bool
    source_shift: int
    depth_input: DepthInput | None
    metadata: _Record
    cells: dict[_Key, _Cell]


def _digest(provenance: _Record, name: str) -> str:
    value = settings_text(provenance.get(name), name=name)
    if not re.fullmatch("[0-9a-f]{64}", value):
        msg = f"invalid report {name}"
        raise ValueError(msg)
    return value


def _snapshot(path: Path, digest: str) -> bytes | None:
    try:
        raw = path.read_bytes()
    except FileNotFoundError:
        return None
    if sha256(raw).hexdigest() != digest:
        msg = f"{path} does not match the report SHA-256"
        raise ValueError(msg)
    return raw


def _check_snapshot_fields(saved: _Record, report_settings: _Record, fields: Sequence[str], *, label: str) -> None:
    for field in fields:
        if field in saved and (
            field not in report_settings
            or saved[field] != report_settings.get(field)
            or isinstance(saved[field], bool) != isinstance(report_settings.get(field), bool)
        ):
            msg = f"{label} {field} conflicts with report settings"
            raise ValueError(msg)


def _prior_proposal_controls(saved: _Record, recorded: _Record) -> _Record:
    """Recover the source controls for fits which expand their Gaussian inputs."""
    expected: _Record = {}
    if "prior" in saved and "prior" not in recorded:
        prior = _object(saved["prior"], "prior")
        if prior.get("mode") == "regional":
            # Regional means in the fit have already been translated to local coordinates.
            expected["regional_prior_source"] = prior
        else:
            for key in ("source", "coordinates", "means", "covariance"):
                expected[f"prior_{key}"] = prior.get(key)
    if "proposal" in saved and "proposal" not in recorded:
        proposal = _object(saved["proposal"], "proposal")
        if "start" in proposal:
            expected["proposal_gamma"] = proposal.get("gamma")
            expected["proposal_controls"] = {k: v for k, v in proposal.items() if k not in ("start", "gamma")}
            coordinates = _object(saved.get("prior"), "prior").get("coordinates")
            start = proposal["start"]
            if not isinstance(coordinates, list) or not isinstance(start, list):
                msg = "proposal start and prior coordinates must be arrays"
                raise TypeError(msg)
            expected["proposal_start"] = [
                [coordinate, value]
                for coordinate, value in zip(cast(list[object], coordinates), cast(list[object], start), strict=True)
            ]
        else:
            for key in ("source", "means", "covariance"):
                expected[f"proposal_{key}"] = proposal.get(key)
    return expected


def _run_controls(saved: _Record, recorded: _Record) -> _Record:
    expected = _prior_proposal_controls(saved, recorded)
    for key in ("sampling", "prior", "proposal", "precision"):
        if key in saved and key in recorded:
            expected[key] = saved[key]
    if "sampling" in saved and "sampling" not in recorded:
        sampling = _object(saved["sampling"], "sampling")
        for key, name in (
            ("random_seed", "sampling_seed"),
            ("draw_count", "sampling_draw_count"),
            ("minimum_effective_size", "minimum_effective_size"),
            ("maximum_single_weight", "maximum_single_weight"),
        ):
            expected[name] = sampling.get(key)
    if "calibration_seed" in saved:
        expected["calibration_seed"] = str(saved["calibration_seed"])
    if "bootstrap" in saved:
        for key, value in _object(saved["bootstrap"], "bootstrap").items():
            if key == "replications" or recorded.get("bootstrap_status") != "unavailable_without_selected_fit":
                expected[f"bootstrap_{key}"] = str(value) if key == "seed" else value
    return expected


def _check_snapshot_controls(saved: _Record, recorded: _Record) -> None:
    """Match either compact JSON controls or the fields expanded by the report writer."""
    for key, markers in (
        ("bootstrap", ("bootstrap_status", "bootstrap_replications")),
        ("sampling", ("sampling", "sampling_seed")),
        ("prior", ("prior", "prior_source")),
        ("proposal", ("proposal", "proposal_source", "proposal_gamma")),
    ):
        if (key in saved) != any(marker in recorded for marker in markers):
            msg = f"settings snapshot {key} presence conflicts with report settings"
            raise ValueError(msg)
    expected = _run_controls(saved, recorded)
    expanded = recorded.copy()
    for key, item in expected.items():
        if isinstance(item, (list, dict)):
            expanded[key] = json.loads(
                settings_text(recorded.get(key), name=key),
                object_pairs_hook=_unique,
                parse_float=_float,
                parse_constant=_float,
            )
    _check_snapshot_fields(expected, expanded, tuple(expected), label="settings snapshot")


def _check_snapshot_outputs(saved: _Record, report_settings: _Record, spec: WorkflowSpec) -> None:
    if spec.method == "deterministic":
        recorded = settings_text(report_settings.get("non_exceedance_probabilities"), name="recorded probabilities")
        if saved.get("non_exceedance_probabilities") == [_float(token) for token in recorded.split(",")]:
            return
    else:
        if spec.flat_outputs:
            recorded_outputs = {
                **{
                    key: json.loads(settings_text(report_settings.get(key), name=key), parse_float=_float)
                    for key in ("non_exceedance_probabilities", "discharges")
                },
                "interval_mass": report_settings.get("interval_mass"),
            }
        else:
            recorded_outputs = json.loads(
                settings_text(report_settings.get("outputs"), name="recorded outputs"),
                object_pairs_hook=_unique,
                parse_float=_float,
            )
        if saved.get("outputs") == recorded_outputs:
            return
    msg = "settings snapshot output requests conflict with report settings"
    raise ValueError(msg)


def _snapshot_status(
    directory: Path, settings: _Record, spec: WorkflowSpec, source_hash: str, settings_hash: str
) -> str:
    source = _snapshot(directory / source_filename(spec.schema), source_hash)
    original = _snapshot(directory / "source-settings.json", settings_hash)
    if source is not None and spec.exposure:
        exposure = _object(json.loads(source.decode("utf-8-sig"), object_pairs_hook=_unique), "source snapshot")
        if read_depth_input(exposure) != depth_from_metadata(settings):
            msg = "source snapshot depth conversion conflicts with report settings"
            raise ValueError(msg)
        if ("source_discharge_unit" in exposure) != ("source_discharge_unit" in settings):
            msg = "source snapshot source_discharge_unit presence conflicts with report settings"
            raise ValueError(msg)
        _check_snapshot_fields(
            exposure, settings, ("discharge_unit", "source_discharge_unit", "year_definition"), label="source snapshot"
        )
    if original is not None:
        saved = parse_fit_settings(original)
        if not spec.exposure and read_depth_input(saved) != depth_from_metadata(settings):
            msg = "settings snapshot depth conversion conflicts with report settings"
            raise ValueError(msg)
        if not spec.exposure and ("source_discharge_unit" in saved) != ("source_discharge_unit" in settings):
            msg = "settings snapshot source_discharge_unit presence conflicts with report settings"
            raise ValueError(msg)
        if (
            saved.get("schema_version") != spec.schema
            or saved.get("estimator") != settings.get("estimator")
            or spec.fit_family(saved) != spec.fit_family(settings)
        ):
            msg = "settings snapshot workflow, estimator or family conflicts with the report"
            raise ValueError(msg)
        _check_snapshot_fields(
            saved,
            settings,
            (
                "discharge_unit",
                "source_discharge_unit",
                "year_definition",
                "source_sha256",
                "source_format",
                "source_classification",
                "lh_shift",
                "critical_z",
                "reference_discharge",
                "gp_location_mode",
                "gp_location",
                "fixed_location",
                "fixed_log_sd",
                "fixed_log_scale",
                "fixed_shape",
                "fixed_skew",
                "fixed_probability",
                "threshold_discharge",
                "zero_threshold",
            ),
            label="settings snapshot",
        )
        _check_snapshot_controls(saved, settings)
        _check_snapshot_outputs(saved, settings, spec)
    return "verified" if source is not None and original is not None else "unverified"


def _load(path: Path) -> _Fit:
    directory = path.is_dir()
    file = path / "results.json" if directory else path
    data = file.read_bytes()
    report = _object(
        json.loads(data.decode("utf-8-sig"), object_pairs_hook=_unique, parse_float=_float, parse_constant=_float),
        "report",
    )
    if report.get("schema_version") != SCHEMA_VERSION or report.get("formatting_status") != "completed":
        msg = f"{file} must be a completed {SCHEMA_VERSION} report"
        raise ValueError(msg)
    settings = _object(report.get("settings"), "settings")
    spec = workflow_for(settings.get("schema_version"))
    unit = settings_text(settings.get("discharge_unit"), name="discharge unit")
    validate_discharge_unit(unit)
    depth = depth_from_metadata(settings)
    if (report.get("quantity") == "depth") != (depth is not None) or (
        depth is not None and report.get("depth_unit") != unit
    ):
        msg = "report depth metadata conflicts with its analysis settings"
        raise ValueError(msg)
    year = settings_text(settings.get("year_definition"), name="year definition")
    provenance = _object(report.get("provenance"), "provenance")
    method = settings_text(provenance.get("method_id"), name="method ID")
    family = spec.fit_family(settings)
    if method != spec.method_id:
        msg = f"report method ID {method!r} conflicts with workflow {spec.schema}"
        raise ValueError(msg)
    source = _digest(provenance, "input_sha256")
    settings_hash = _digest(provenance, "settings_sha256")
    if "source_sha256" in settings and settings["source_sha256"] != source:
        msg = "source SHA-256 in report settings conflicts with report provenance"
        raise ValueError(msg)
    warnings = report.get("warnings")
    if not isinstance(warnings, list):
        msg = "report warnings must be an array"
        raise TypeError(msg)
    metadata: _Record = {
        "path": str(file),
        "report_sha256": sha256(data).hexdigest(),
        "schema_version": spec.schema,
        "estimator": settings_text(settings.get("estimator"), name="estimator"),
        "family": family,
        "snapshot_status": _snapshot_status(path, settings, spec, source, settings_hash) if directory else "unverified",
        "bootstrap_status": _optional_text(settings.get("bootstrap_status")),
        "provenance": provenance,
        "warnings": [settings_text(item, name="warning") for item in cast(list[object], warnings)],
    }
    return _Fit(
        source,
        unit,
        year,
        spec.route in ("shared_rating", "exposure_rating"),
        declared_discharge_shift(settings),
        depth,
        metadata,
        _cells(report.get("results"), method, unit, bayesian=spec.method == "bayesian"),
    )


def _difference(cell: _Cell | None, first: _Cell | None) -> float | None:
    if cell is None or first is None:
        return None
    return _number(cell.value - first.value)


def _align(key: _Key, fits: Sequence[_Fit]) -> _Record:
    cells = [fit.cells.get(key) for fit in fits]
    count = sum(c is not None for c in cells)
    return {
        **dict(key),
        "match": "complete" if count == len(cells) else "partial" if count > 1 else "unmatched",
        "values": [c.value if c else None for c in cells],
        "differences_from_first": [_difference(c, cells[0]) for c in cells],
        "precision_states": [c.precision if c else None for c in cells],
        "approximate_mcse": [c.mcse if c else None for c in cells],
    }


def compare_reports(paths: Sequence[Path]) -> dict[str, object]:
    """Use report order as column order and the first fit as the arithmetic baseline."""
    if len(paths) < 2:
        msg = "comparison requires at least two fit reports"
        raise ValueError(msg)
    fits = [_load(path) for path in paths]
    first = fits[0]
    for fit in fits[1:]:
        if fit.depth_input != first.depth_input:
            msg = "comparison requires the same source quantity, units and elevation reference"
            raise ValueError(msg)
        if fit.source_shift != first.source_shift:
            msg = "comparison requires the same source discharge scale"
            raise ValueError(msg)
        if (fit.source, fit.unit, fit.year, fit.rating) != (first.source, first.unit, first.year, first.rating):
            msg = "comparison requires the same input SHA-256, discharge unit, year definition and rating frame"
            raise ValueError(msg)
    keys = dict.fromkeys(key for fit in fits for key in fit.cells)
    return {
        "schema_version": "ffa-comparison/1",
        "input_sha256": first.source,
        **({"quantity": "depth", "depth_unit": first.unit} if first.depth_input else {"discharge_unit": first.unit}),
        "year_definition": first.year,
        "reports": [fit.metadata for fit in fits],
        "rows": [_align(key, fits) for key in keys],
    }


def _label(row: _Record, symbol: str) -> str:
    probability = row["input_annual_exceedance_probability"]
    at = (
        f"AEP {100 * cast(float, probability):.10g}%"
        if probability is not None
        else f"{symbol} {row['input_discharge']} {row['input_discharge_unit']}"
    )
    if row["probability_limit_side"]:
        at += f" {row['reported_probability_level']} {row['probability_limit_side']} ({row['probability_limit_construction']})"
    if row["log10_moment_kind"]:
        at += f" {row['log10_moment_kind']}"
    return f"{row['meaning']} [{row['unit']}] at {at}"


def render_comparison(report: dict[str, object]) -> str:
    """Show aligned values and signed changes while leaving model choice to the analyst."""
    depth = report.get("quantity") == "depth"
    unit = f"depth ({report['depth_unit']})" if depth else report["discharge_unit"]
    lines = [f"Input SHA-256 {report['input_sha256']} | {report['year_definition']} | {unit}"]
    reports = cast(list[_Record], report["reports"])
    for index, fit in enumerate(reports, 1):
        family = f" ({fit['family']})" if fit["family"] else ""
        lines.append(f"{index}. {fit['estimator']}{family} | {fit['path']} | snapshots {fit['snapshot_status']}")
    lines.append("Quantity | " + " | ".join(f"Fit {i}" for i in range(1, len(reports) + 1)) + " | Match")
    for row in cast(list[_Record], report["rows"]):
        values = cast(list[float | None], row["values"])
        changes = cast(list[float | None], row["differences_from_first"])
        cells = ["-" if x is None else f"{x:.10g}" for x in values]
        for i, change in enumerate(changes[1:], 1):
            if change is not None:
                cells[i] += f" ({change:+.10g})"
        lines.append(" | ".join([_label(row, "Depth" if depth else "Q"), *cells, str(row["match"])]))
    lines.append(
        "Parentheses show differences from fit 1. Missing results are marked with a dash. Review individual fit warnings."
    )
    lines.append(
        "Snapshot verification checks saved bytes and report metadata. Scientific validity requires separate review."
    )
    return "\n".join(lines)
