"""Internal deterministic, non-qualifying numerical report export for future CLI analysis.

This module formats a completed AnalysisResult; it performs no estimation and must
not be exposed as an independent unverified-input-to-analysis CLI command.
"""

import csv
import json
import shutil
import tempfile
from collections.abc import Mapping
from dataclasses import asdict
from hashlib import sha256
from io import StringIO
from math import isfinite
from pathlib import Path
from platform import python_version
from typing import Literal, TypeAlias, TypedDict, cast

import numpy as np
import scipy

from ffa_methods import __version__
from ffa_methods.compatibility import LEGACY_FLIKE_PROFILE
from ffa_methods.contracts import (
    MODELLED_DISCHARGE_MEANINGS,
    AnalysisResult,
    ParameterSummary,
    ProbabilityKind,
    ResultMeaning,
    ResultPoint,
    RunDiagnostic,
)
from ffa_methods.depth_input import DEPTH_FIELDS, depth_from_metadata, read_depth_input
from ffa_methods.deterministic_workflow import RECORD_CAUTION_PREFIX, SELECTION_FAILURE_PREFIX, parse_fit_settings
from ffa_methods.discharge_advisory import THRESHOLD_SETTING, WARNING_PREFIX, pop_warning_threshold
from ffa_methods.frequency_reporting import render_frequency_files, validate_frequency_schema
from ffa_methods.gev_support import GEVFittedSupport
from ffa_methods.guidance import get_method, references
from ffa_methods.importance_precision import Attempt
from ffa_methods.output_path import validate_output_path
from ffa_methods.report_schema import (
    ADDITIONAL_EXPOSURE_SCHEMA,
    BAYESIAN_SCHEMAS,
    DETERMINISTIC_SCHEMAS,
    EXPOSURE_FAMILY_SCHEMA,
    FIXED_LOCATION_SHAPE_SCHEMA,
    FIXED_SCALE_SHAPE_SCHEMA,
    FLAT_LOGNORMAL_SCHEMA,
    REGIONAL_EXPOSURE_SCHEMA,
    REGIONAL_LOGNORMAL_SCHEMA,
    compact_json,
    normalize_fit_settings,
    source_filename,
    workflow_for,
)

ReportScalar: TypeAlias = str | int | float | bool | None

SCHEMA_VERSION = "ffa-analysis-report/1"
OUTPUT_FILENAMES = ("results.json", "results.csv", "report.txt")

_FORMATTER_NOTICE = (
    "This formatter does not verify numerical correctness, legacy compatibility or engineering suitability."
)
WarningCode: TypeAlias = Literal[
    "analysis_warning",
    "low_discharge_advisory",
    "record_caution",
    "selection_bootstrap_failures",
    "nonphysical_discharge",
    "nonphysical_depth",
    "missing_input_hash",
    "missing_settings_hash",
    "missing_run_settings",
]


class ReportWarning(TypedDict):
    code: WarningCode
    message: str


_ANALYSIS_WARNING_PREFIXES: tuple[tuple[str, WarningCode], ...] = (
    (WARNING_PREFIX, "low_discharge_advisory"),
    (RECORD_CAUTION_PREFIX, "record_caution"),
    (SELECTION_FAILURE_PREFIX, "selection_bootstrap_failures"),
)


RESULT_MEANINGS: dict[ResultMeaning, str] = {
    ResultMeaning.DETERMINISTIC_FITTED_QUANTILE: ("Quantile of the reported GEV L/LH point estimate."),
    ResultMeaning.QUANTILE_BOOTSTRAP_LIMIT: "Pointwise parametric-bootstrap sampling interval endpoint.",
    ResultMeaning.QUANTILE_AT_EXPECTED_PARAMETERS: (
        "Quantile at expected source-coordinate parameters; not the expected quantile."
    ),
    ResultMeaning.POSTERIOR_MEAN_QUANTILE: (
        "Posterior mean of per-parameter quantiles; not the quantile at expected parameters."
    ),
    ResultMeaning.POSTERIOR_MEDIAN_QUANTILE: (
        "Posterior median of per-parameter quantiles; not the mean or predictive quantile."
    ),
    ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE: (
        "Generalized inverse of the posterior-averaged CDF; not the mean of parameter-wise quantiles."
    ),
    ResultMeaning.EXPECTED_NON_EXCEEDANCE_PROBABILITY: (
        "Expected non-exceedance probability F at a given discharge; AEP is 1-F, not F."
    ),
    ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY: (
        "Expected annual exceedance probability E[S(q|theta)] at a fixed discharge."
    ),
    ResultMeaning.RETURN_PERIOD_FROM_EXPECTED_AEP: (
        "Return period 1/E[S(q|theta)]; not posterior mean of per-parameter return periods."
    ),
    ResultMeaning.RETURN_PERIOD_MONTE_CARLO_PROBABILITY_LIMIT: (
        "Pointwise posterior empirical limit of component return periods 1/S(q|theta); "
        "not a confidence interval on the reciprocal of expected AEP."
    ),
    ResultMeaning.QUANTILE_MONTE_CARLO_PROBABILITY_LIMIT: (
        "Quantile Monte Carlo probability limit; side, level and construction must be stated; "
        "not automatically a bootstrap interval or simultaneous band."
    ),
    ResultMeaning.QUANTILE_ANALYTIC_PROBABILITY_LIMIT: (
        "Pointwise posterior design-discharge interval endpoint from an analytic distribution."
    ),
    ResultMeaning.RETURN_PERIOD_ANALYTIC_PROBABILITY_LIMIT: (
        "Pointwise posterior interval endpoint for the component return period 1/S(q|theta)."
    ),
    ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT: (
        "Specified posterior mean, standard deviation or variance of log10(discharge); "
        "distinct from natural-log distribution parameters."
    ),
}


def _text(value: str, *, label: str) -> str:
    if not value.strip() or any(ord(char) < 32 or ord(char) == 127 for char in value):
        msg = f"{label} must be nonempty and contain no control characters"
        raise ValueError(msg)
    return value


def _number(value: float, *, label: str) -> float:
    if not isfinite(value):
        msg = f"{label} must be finite; undefined/infinite numerical results need a typed state"
        raise ValueError(msg)
    return value


def _hash(value: str | None, *, label: str) -> str | None:
    if value is not None and (len(value) != 64 or any(c not in "0123456789abcdef" for c in value)):
        msg = f"{label} must be a lowercase SHA-256 hex digest"
        raise ValueError(msg)
    return value


def _record_probability_context(point: ResultPoint, record: dict[str, object]) -> None:
    """Carry both F and AEP; neither is silently relabelled as the other."""
    if (point.input_probability is None) != (point.input_probability_kind is None):
        msg = "input probability and its F/AEP kind must be provided together"
        raise ValueError(msg)
    if point.input_probability is None:
        return
    probability = _number(point.input_probability, label="input probability")
    if not 0.0 <= probability <= 1.0:
        msg = "input probability must be within [0, 1]"
        raise ValueError(msg)
    kind = point.input_probability_kind
    if kind == ProbabilityKind.NON_EXCEEDANCE:
        f, aep = probability, 1.0 - probability
    elif kind == ProbabilityKind.ANNUAL_EXCEEDANCE:
        f, aep = 1.0 - probability, probability
    else:
        msg = "unrecognised input probability kind"
        raise ValueError(msg)
    record.update(
        input_probability=probability,
        input_probability_kind=kind.value,
        input_non_exceedance_probability=f,
        input_annual_exceedance_probability=aep,
    )


def _record_discharge_and_level(point: ResultPoint, record: dict[str, object]) -> None:
    """Retain input-discharge and probability-limit metadata only when supplied."""
    if point.input_discharge is not None:
        discharge = _number(point.input_discharge, label="input discharge")
        if discharge < 0:
            msg = "input discharge must be nonnegative"
            raise ValueError(msg)
        record["input_discharge"] = discharge
    if point.input_discharge_unit is not None:
        record["input_discharge_unit"] = _text(point.input_discharge_unit, label="input discharge unit")
    if point.confidence_level is not None:
        level = _number(point.confidence_level, label="reported probability level")
        if not 0.0 < level < 1.0:
            msg = "reported probability level must be strictly between 0 and 1"
            raise ValueError(msg)
        record["reported_probability_level"] = level


def _validate_quantile_context(point: ResultPoint) -> None:
    if point.input_probability is None:
        msg = f"{point.meaning.value} requires an input probability with F/AEP kind"
        raise ValueError(msg)
    if point.input_discharge is not None or point.input_discharge_unit is not None:
        msg = "quantile outputs cannot also declare an input discharge"
        raise ValueError(msg)
    if point.unit == "probability":
        msg = "quantile output unit must be a discharge or a specified log10 discharge unit"
        raise ValueError(msg)


def _validate_discharge_context(point: ResultPoint) -> None:
    if point.input_discharge is None or point.input_discharge_unit is None:
        msg = "probability/return-period at discharge requires input discharge and discharge unit"
        raise ValueError(msg)
    if point.input_probability is not None:
        msg = "probability/return-period at discharge must not also specify an input probability"
        raise ValueError(msg)
    if point.meaning in (
        ResultMeaning.EXPECTED_NON_EXCEEDANCE_PROBABILITY,
        ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY,
    ):
        if point.unit != "probability":
            msg = "expected F/AEP must be labelled with unit 'probability'"
            raise ValueError(msg)
    elif point.unit != "years":
        msg = "return-period output requires unit 'years'"
        raise ValueError(msg)


def _validate_point_context(point: ResultPoint) -> None:
    if point.meaning in (
        ResultMeaning.EXPECTED_NON_EXCEEDANCE_PROBABILITY,
        ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY,
        ResultMeaning.RETURN_PERIOD_FROM_EXPECTED_AEP,
        ResultMeaning.RETURN_PERIOD_MONTE_CARLO_PROBABILITY_LIMIT,
        ResultMeaning.RETURN_PERIOD_ANALYTIC_PROBABILITY_LIMIT,
    ):
        _validate_discharge_context(point)
    elif point.meaning in (
        ResultMeaning.QUANTILE_AT_EXPECTED_PARAMETERS,
        ResultMeaning.DETERMINISTIC_FITTED_QUANTILE,
        ResultMeaning.POSTERIOR_MEAN_QUANTILE,
        ResultMeaning.POSTERIOR_MEDIAN_QUANTILE,
        ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE,
        ResultMeaning.QUANTILE_BOOTSTRAP_LIMIT,
        ResultMeaning.QUANTILE_MONTE_CARLO_PROBABILITY_LIMIT,
        ResultMeaning.QUANTILE_ANALYTIC_PROBABILITY_LIMIT,
        ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT,
    ):
        _validate_quantile_context(point)
    else:
        msg = f"unsupported result meaning: {point.meaning}"
        raise ValueError(msg)


def _record_probability_limit(point: ResultPoint, record: dict[str, object]) -> None:
    if point.meaning in (
        ResultMeaning.QUANTILE_BOOTSTRAP_LIMIT,
        ResultMeaning.QUANTILE_MONTE_CARLO_PROBABILITY_LIMIT,
        ResultMeaning.QUANTILE_ANALYTIC_PROBABILITY_LIMIT,
        ResultMeaning.RETURN_PERIOD_MONTE_CARLO_PROBABILITY_LIMIT,
        ResultMeaning.RETURN_PERIOD_ANALYTIC_PROBABILITY_LIMIT,
    ):
        if (
            point.confidence_level is None
            or point.probability_limit_side not in ("lower", "upper")
            or point.probability_limit_construction is None
        ):
            msg = "probability limit requires level, lower/upper side and construction"
            raise ValueError(msg)
        record["probability_limit_side"] = point.probability_limit_side
        record["probability_limit_construction"] = _text(
            point.probability_limit_construction, label="probability limit construction"
        )
    elif (
        point.confidence_level is not None
        or point.probability_limit_side is not None
        or point.probability_limit_construction is not None
    ):
        msg = "probability limit metadata is invalid for a non-limit result"
        raise ValueError(msg)


def _record_log10_moment(point: ResultPoint, record: dict[str, object], value: float) -> None:
    if point.meaning == ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT:
        if point.log10_moment_kind not in ("mean", "standard_deviation", "variance"):
            msg = "log10 quantile posterior moment requires its mean/standard_deviation/variance kind"
            raise ValueError(msg)
        if not point.unit.startswith("log10("):
            msg = "log10 posterior moment requires a labelled log10 discharge unit"
            raise ValueError(msg)
        if point.log10_moment_kind != "mean" and value < 0:
            msg = "log10 posterior standard deviation or variance must be nonnegative"
            raise ValueError(msg)
        record["log10_moment_kind"] = point.log10_moment_kind
    elif point.log10_moment_kind is not None:
        msg = "log10 moment kind is invalid for a non-moment result"
        raise ValueError(msg)


def _result_interpretation(meaning: ResultMeaning, method_id: str) -> str:
    if meaning == ResultMeaning.DETERMINISTIC_FITTED_QUANTILE and method_id == "l-moments":
        return (
            "Quantile of explicitly configured ordinary H=0 L-moment point estimate; "
            "not Bayesian, posterior predictive, bootstrapped or native Flike-qualified."
        )
    return RESULT_MEANINGS[meaning]


def result_record(point: ResultPoint, *, method_id: str) -> dict[str, object]:
    """Reject incomplete quantity labels before any JSON, CSV or prose export."""
    value = _number(point.value, label="result value")
    if (
        point.meaning
        in (
            ResultMeaning.EXPECTED_NON_EXCEEDANCE_PROBABILITY,
            ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY,
        )
        and not 0.0 <= value <= 1.0
    ):
        msg = "expected non-exceedance/exceedance probability must be within [0, 1]"
        raise ValueError(msg)
    if (
        point.meaning
        in (
            ResultMeaning.RETURN_PERIOD_FROM_EXPECTED_AEP,
            ResultMeaning.RETURN_PERIOD_MONTE_CARLO_PROBABILITY_LIMIT,
            ResultMeaning.RETURN_PERIOD_ANALYTIC_PROBABILITY_LIMIT,
        )
        and value < 1.0
    ):
        msg = "annual return period must be at least one year"
        raise ValueError(msg)
    record: dict[str, object] = {
        "meaning": point.meaning.value,
        "interpretation": _result_interpretation(point.meaning, method_id),
        "value": value,
        "unit": _text(point.unit, label="result unit"),
        "input_probability": None,
        "input_probability_kind": None,
        "input_non_exceedance_probability": None,
        "input_annual_exceedance_probability": None,
        "input_discharge": None,
        "input_discharge_unit": None,
        "reported_probability_level": None,
        "probability_limit_side": None,
        "probability_limit_construction": None,
        "log10_moment_kind": None,
    }
    _record_probability_context(point, record)
    _record_discharge_and_level(point, record)
    _validate_point_context(point)
    _record_probability_limit(point, record)
    _record_log10_moment(point, record, value)
    return record


def _serialized_settings(settings: Mapping[str, object]) -> dict[str, object]:
    """Encode only the known structured output settings in their existing report formats."""
    values = dict(settings)
    schema = values.get("schema_version")
    outputs = values.get("outputs")
    if schema in BAYESIAN_SCHEMAS and isinstance(outputs, dict):
        config = cast(dict[str, object], outputs)
        if set(config) != {"non_exceedance_probabilities", "discharges", "interval_mass"}:
            msg = "structured Bayesian outputs must contain exactly the recorded output fields"
            raise ValueError(msg)
        if workflow_for(schema).flat_outputs:
            if config.keys() & values.keys():
                msg = "structured Bayesian outputs conflict with flat report settings"
                raise ValueError(msg)
            del values["outputs"]
            values.update(
                interval_mass=config["interval_mass"],
                non_exceedance_probabilities=compact_json(config["non_exceedance_probabilities"]),
                discharges=compact_json(config["discharges"]),
            )
        else:
            values["outputs"] = compact_json(config)
    probabilities = values.get("non_exceedance_probabilities")
    if schema in DETERMINISTIC_SCHEMAS and isinstance(probabilities, tuple):
        values["non_exceedance_probabilities"] = ",".join(str(p) for p in cast(tuple[float, ...], probabilities))
    return values


def _report_settings(settings: Mapping[str, object]) -> dict[str, ReportScalar]:
    """Check and order explicit run settings without inventing target defaults."""
    settings_data: dict[str, ReportScalar] = {}
    for key, value in sorted(_serialized_settings(settings).items()):
        _text(key, label="setting name")
        if not (value is None or isinstance(value, str | int | float | bool)):
            msg = f"setting {key!r} is not a JSON scalar"
            raise TypeError(msg)
        if isinstance(value, float):
            _number(value, label=f"setting {key!r}")
        if isinstance(value, str):
            _text(value, label=f"setting {key!r}")
        settings_data[key] = value
    return settings_data


def _parameter(parameter: ParameterSummary) -> dict[str, object]:
    """Preserve deterministic point estimates separately from posterior means."""
    if parameter.summary_kind not in ("posterior_mean", "point_estimate"):
        msg = "unrecognised parameter summary kind"
        raise ValueError(msg)
    if parameter.standard_deviation is not None and parameter.standard_deviation < 0:
        msg = "parameter standard deviation cannot be negative"
        raise ValueError(msg)
    if parameter.summary_kind == "point_estimate" and parameter.standard_deviation is not None:
        msg = "point estimate cannot be labelled with a posterior standard deviation"
        raise ValueError(msg)
    value = _number(parameter.mean, label="parameter value")
    return {
        "name": _text(parameter.name, label="parameter name"),
        "coordinate": _text(str(parameter.coordinate), label="parameter coordinate"),
        "summary_kind": parameter.summary_kind,
        "mean": value if parameter.summary_kind == "posterior_mean" else None,
        "point_estimate": value if parameter.summary_kind == "point_estimate" else None,
        "standard_deviation": (
            _number(parameter.standard_deviation, label="parameter standard deviation")
            if parameter.standard_deviation is not None
            else None
        ),
    }


def _diagnostic(diagnostic: RunDiagnostic) -> dict[str, object]:
    """Keep computed diagnostics apart from user-controlled run settings."""
    return {
        "name": _text(diagnostic.name, label="diagnostic name"),
        "value": _number(diagnostic.value, label="diagnostic value"),
        "unit": _text(diagnostic.unit, label="diagnostic unit"),
    }


def _citations(method: dict[str, object]) -> dict[str, str]:
    """Embed original citation register entries for a standalone offline report."""
    keys = method.get("source_keys")
    if not isinstance(keys, list):
        msg = "method does not supply a valid source reference key list"
        raise TypeError(msg)
    raw_keys = cast(list[object], keys)
    if any(not isinstance(key, str) for key in raw_keys):
        msg = "method does not supply a valid source reference key list"
        raise TypeError(msg)
    return {key: references(key) for key in cast(list[str], keys)}


def _nonphysical_quantile_warning(point: ResultPoint, quantity: str) -> str:
    """A signed mathematical quantile is not a feasible physical discharge."""
    return (
        f"Modelled {point.meaning.value} is negative ({point.value:.17g} {point.unit}): "
        f"this is a mathematical distribution output, not a physically possible {quantity}; "
        "review model support and engineering suitability."
    )


def _fitted_support_fields(support: GEVFittedSupport | None, quantity: str) -> dict[str, object]:
    """Serialize the optional fixed-GEV diagnostic without changing other report schemas."""
    if support is None:
        return {}
    return {
        "gev_fitted_support": {
            "kind": support.kind,
            "endpoint_exact": support.endpoint_exact,
            "endpoint_approximate": support.endpoint_approximate,
            "unit": support.unit,
            "observation_count": support.observation_count,
            "outside_count": len(support.outside),
            "at_endpoint_count": len(support.at_endpoint),
            "outside": [{"year": row.year, quantity: row.discharge} for row in support.outside],
            "at_endpoint": [{"year": row.year, quantity: row.discharge} for row in support.at_endpoint],
            "comparison": f"exact rational endpoint of fitted binary64 coordinates and admitted binary64 {'depths' if quantity == 'depth' else 'flows'}",
            "interpretation": (
                "The algebraic L/LH fit is retained. Strictly outside observations have zero exact continuous "
                "density; endpoint equality is distinct and does not certify likelihood admissibility. "
                "This is not the Wang goodness-of-fit statistic or an H-selection rule."
            ),
        }
    }


def _fitted_support_text(support: GEVFittedSupport | None, quantity: str) -> list[str]:
    if support is None:
        return []
    lines = [
        "",
        "FITTED GEV SUPPORT (not an H-selection or likelihood test)",
        f"  Kind: {support.kind}",
        f"  Exact endpoint (rational): {support.endpoint_exact} {support.unit}",
        f"  Approximate endpoint (binary64; None if unavailable): {support.endpoint_approximate} {support.unit}",
        (
            f"  Observations: {support.observation_count}; outside: {len(support.outside)}; "
            f"at endpoint: {len(support.at_endpoint)}"
        ),
    ]
    for status, rows in (("outside", support.outside), ("at_endpoint", support.at_endpoint)):
        lines.extend(f"  {status}: year={row.year}, {quantity}={row.discharge!r} {support.unit}" for row in rows)
    return lines


def _precision_attempt_record(attempt: Attempt) -> dict[str, object]:
    record = cast(dict[str, object], asdict(attempt))
    # Keep the null legacy ledger field for the retained conjugate audit.
    for output in cast(tuple[dict[str, object], ...], record["outputs"]):
        output["reference_interval"] = None
    return record


def _precision_fields(result: AnalysisResult) -> dict[str, object]:
    audit = result.precision_audit
    if audit is None:
        return {}
    if audit.provenance != result.provenance:
        msg = "precision audit provenance does not identify the analysis result"
        raise ValueError(msg)
    ledger: dict[str, object] = {
        "scope": "selected_output_fixed_budget_audit",
        "state_applies_to": "audit primary estimates, not the whole report",
        "state": audit.state.value,
        "states": [state.value for state in audit.states],
        "requests": [asdict(request) for request in audit.requests],
        "plan": {**asdict(audit.plan), "censored_reference_controls": None},
        "admission": (
            None
            if audit.admission is None
            else {
                "mean": audit.admission.mean,
                "variance": audit.admission.variance,
                "log_flow_sd": audit.admission.log_flow_sd,
                "log_reference": audit.admission.log_reference,
                "log_ratio_bound": audit.admission.log_ratio_bound,
            }
        ),
        "proposal_coordinates": audit.proposal.coordinates,
        "proposal_means": audit.proposal.means,
        "proposal_covariance": audit.proposal.covariance,
        "reserved_evaluations": audit.reserved_evaluations,
        "critical_value": audit.critical_value,
        "attempts": [_precision_attempt_record(attempt) for attempt in audit.attempts],
        "replicate_spreads": audit.replicate_spreads,
        "attempted_count": audit.attempted_count,
        "completed_count": audit.completed_count,
        "failed_count": audit.failed_count,
        "not_attempted_count": audit.not_attempted_count,
        "indeterminate_count": audit.indeterminate_count,
    }
    return {"precision_audit": ledger}


def _reported_precision_state(result: AnalysisResult, index: int, value: object) -> str:
    audit = result.precision_audit
    if audit is None:
        return "not_assessed"
    state = audit.states[index].value
    if state == "conditional_pass" and audit.attempts[0].outputs[index].estimate != value:
        return "indeterminate_primary_estimate_mismatch"
    return state


def _precision_labels(
    result: AnalysisResult, points: list[dict[str, object]], parameters: list[dict[str, object]]
) -> None:
    audit = result.precision_audit
    for point, record in zip(result.values, points, strict=True):
        record["precision_state"] = "not_assessed"
        if point.approximate_mcse is not None:
            if (
                audit is not None
                or point.approximate_mcse <= 0
                or point.meaning
                not in (
                    ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE,
                    ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY,
                )
            ):
                msg = "approximate MCSE requires a positive error for an unaudited predictive discharge or expected AEP"
                raise ValueError(msg)
            record["precision_state"] = "approximate_mcse"
            record["approximate_mcse"] = _number(point.approximate_mcse, label="approximate MCSE")
        if audit is None:
            continue
        for index, request in enumerate(audit.requests):
            if (
                request.meaning != point.meaning
                or request.non_exceedance != point.input_probability
                or request.discharge != point.input_discharge
                or request.interval_mass != point.confidence_level
                or request.side != point.probability_limit_side
                or request.log_moment != point.log10_moment_kind
            ):
                continue
            record["precision_state"] = _reported_precision_state(result, index, point.value)
            break
    _parameter_precision_labels(result, parameters)


def _parameter_precision_labels(result: AnalysisResult, parameters: list[dict[str, object]]) -> None:
    audit = result.precision_audit
    for parameter in parameters:
        parameter["mean_precision_state"] = "not_assessed"
    if audit is not None and len(parameters) == 1:
        for index, request in enumerate(audit.requests):
            if request.meaning == "parameter_mean":
                for parameter in parameters:
                    if parameter["coordinate"] == audit.model.coordinates[0]:
                        parameter["mean_precision_state"] = _reported_precision_state(result, index, parameter["mean"])
                break


def report_warnings(result: AnalysisResult, *, settings: Mapping[str, object]) -> tuple[ReportWarning, ...]:
    """Collect fit and replay warnings once for every report and receipt."""
    depth = settings.get("quantity") == "depth"
    quantity = "depth" if depth else "discharge"
    warnings: list[ReportWarning] = []
    for warning in result.warnings:
        code: WarningCode = "analysis_warning"
        for prefix, advisory_code in _ANALYSIS_WARNING_PREFIXES:
            if warning.startswith(prefix):
                code = advisory_code
                break
        message = warning.replace("discharge", "depth").replace("log-flow", "log-depth") if depth else warning
        warnings.append({"code": code, "message": _text(message, label="warning")})
    warnings.extend(
        {
            "code": "nonphysical_depth" if depth else "nonphysical_discharge",
            "message": _nonphysical_quantile_warning(point, quantity),
        }
        for point in result.values
        if point.meaning in MODELLED_DISCHARGE_MEANINGS and point.value < 0
    )
    if result.provenance.input_sha256 is None:
        warnings.append(
            {
                "code": "missing_input_hash",
                "message": "Input SHA-256 is absent: this file does not identify immutable input bytes.",
            }
        )
    if result.provenance.settings_sha256 is None:
        warnings.append(
            {
                "code": "missing_settings_hash",
                "message": "Settings SHA-256 is absent: the exact analysis settings file cannot be replayed.",
            }
        )
    if not settings:
        warnings.append(
            {
                "code": "missing_run_settings",
                "message": "No run settings supplied: this report cannot reproduce the analysis configuration.",
            }
        )
    return tuple({warning["message"]: warning for warning in warnings}.values())


def report_document(
    result: AnalysisResult, *, settings: Mapping[str, object], warnings: tuple[ReportWarning, ...] | None = None
) -> dict[str, object]:
    """Prepare replayable, finite JSON data from an already computed result."""
    provenance = result.provenance
    if provenance.compatibility_profile != LEGACY_FLIKE_PROFILE.identifier:
        msg = "result uses a different or unspecified legacy compatibility profile"
        raise ValueError(msg)
    method_id = _text(provenance.method_id, label="method ID")
    method = get_method(method_id)
    for label, value in (
        ("method version", provenance.method_version),
        ("package version", provenance.package_version),
    ):
        _text(value, label=label)
    if provenance.package_version != __version__:
        msg = "provenance package version does not match the installed package"
        raise ValueError(msg)
    depth = settings.get("quantity") == "depth"
    quantity = "depth" if depth else "discharge"
    settings_data = _report_settings(settings)
    if not result.values and not result.candidate_gev_support:
        msg = "cannot export an analysis with no numerical result points"
        raise ValueError(msg)
    parameters = [_parameter(parameter) for parameter in result.parameters]
    diagnostics = [_diagnostic(diagnostic) for diagnostic in result.diagnostics]
    points = [result_record(point, method_id=method_id) for point in result.values]
    if depth:
        for row in points:
            row["interpretation"] = str(row["interpretation"]).replace("discharge", "depth")
        for diagnostic in diagnostics:
            if diagnostic["unit"] == "m":
                diagnostic["quantity"] = quantity
    if settings_data.get("schema_version") in BAYESIAN_SCHEMAS:
        _precision_labels(result, points, parameters)
    warning_details = report_warnings(result, settings=settings_data) if warnings is None else warnings
    return {
        "schema_version": SCHEMA_VERSION,
        "formatting_status": "completed",
        **({"quantity": quantity, "depth_unit": "m"} if depth else {}),
        "method_qualification": "not_established_by_formatter",
        "legacy_comparison_status": "not_established_by_formatter",
        "compatibility_target": {
            "profile": LEGACY_FLIKE_PROFILE.identifier,
            "legacy_program_version": LEGACY_FLIKE_PROFILE.legacy_program_version,
            "legacy_file_version": LEGACY_FLIKE_PROFILE.legacy_file_version,
        },
        "provenance": {
            "method_id": method_id,
            "method_version": provenance.method_version,
            "package_version": provenance.package_version,
            "runtime_versions": {"python": python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
            "reference_evidence_status": provenance.evidence_status.value,
            "input_sha256": _hash(provenance.input_sha256, label="input hash"),
            "settings_sha256": _hash(provenance.settings_sha256, label="settings hash"),
        },
        "method_guidance": {
            "register_implementation_status": method["implementation_status"],
            "register_qualification_status": method["qualification_status"],
            "source_keys": method.get("source_keys", []),
            "source_location": method.get("source_location"),
            "specification": method.get("documentation"),
            "reference_register": "resources/references.md",
            "reference_entries": _citations(method),
        },
        "settings": settings_data,
        "parameters": parameters,
        "diagnostics": diagnostics,
        "results": points,
        "warnings": [warning["message"] for warning in warning_details],
        "warning_details": list(warning_details),
        "formatter_notice": _FORMATTER_NOTICE,
        **_fitted_support_fields(result.fitted_gev_support, quantity),
        **_precision_fields(result),
        **(
            {
                "candidate_gev_support": {
                    str(h): _fitted_support_fields(s, quantity)["gev_fitted_support"]
                    for h, s in enumerate(result.candidate_gev_support)
                }
            }
            if result.candidate_gev_support
            else {}
        ),
    }


def _display(value: object) -> str:
    """Use compact engineering display precision in prose; JSON/CSV retain full floats."""
    return format(value, ".12g") if isinstance(value, float) else str(value)


def _parameter_text_lines(params: list[dict[str, object]]) -> list[str]:
    """Render deterministic point estimates without an invented posterior mean."""
    if not params:
        return ["  None supplied"]
    lines: list[str] = []
    for parameter in params:
        if parameter["summary_kind"] == "point_estimate":
            lines.append(
                f"  {parameter['name']} [{parameter['coordinate']}] point_estimate={parameter['point_estimate']}"
            )
        else:
            lines.append(
                f"  {parameter['name']} [{parameter['coordinate']}] "
                f"mean={parameter['mean']}, sd={parameter['standard_deviation']}"
                + (
                    f" | mean numerical precision={parameter['mean_precision_state']}"
                    if "mean_precision_state" in parameter
                    else ""
                )
            )
    return lines


def _result_text_lines(points: list[dict[str, object]], quantity: str) -> list[str]:
    lines: list[str] = []
    for point in points:
        components = [
            f"{point['meaning']} = {point['value']} {point['unit']}",
            f"meaning: {point['interpretation']}",
        ]
        if point["input_probability"] is not None:
            components.append(
                f"input {point['input_probability_kind']}={point['input_probability']}; "
                f"F={_display(point['input_non_exceedance_probability'])}; "
                f"AEP={_display(point['input_annual_exceedance_probability'])}"
            )
        if point["input_discharge"] is not None:
            components.append(f"input {quantity}={point['input_discharge']} {point['input_discharge_unit']}")
        if point["reported_probability_level"] is not None:
            components.append(
                f"probability limit: {point['probability_limit_side']} "
                f"at level={point['reported_probability_level']}; "
                f"construction={point['probability_limit_construction']}"
            )
        if point["log10_moment_kind"] is not None:
            components.append(f"log10 moment={point['log10_moment_kind']}")
        if "approximate_mcse" in point:
            components.append(f"approximate numerical MCSE={point['approximate_mcse']} {point['unit']}")
        if "precision_state" in point:
            components.append(f"numerical precision={point['precision_state']}")
        lines.append("  " + " | ".join(components))
    return lines


def render_report_files(result: AnalysisResult, *, settings: Mapping[str, object]) -> dict[str, str]:
    """Return a deterministic JSON, tabular CSV and text presentation of identical values."""
    return _render_report_document(result, report_document(result, settings=settings))


def _render_report_document(result: AnalysisResult, doc: dict[str, object]) -> dict[str, str]:
    settings = cast(dict[str, ReportScalar], doc["settings"])
    typed_points = cast(list[dict[str, object]], doc["results"])
    depth = doc.get("quantity") == "depth"
    quantity = "depth" if depth else "discharge"
    keys: tuple[str, ...] = (
        "meaning",
        "value",
        "unit",
        "input_probability",
        "input_probability_kind",
        "input_non_exceedance_probability",
        "input_annual_exceedance_probability",
        "input_discharge",
        "input_discharge_unit",
        "reported_probability_level",
        "probability_limit_side",
        "probability_limit_construction",
        "log10_moment_kind",
    )
    if settings.get("schema_version") in BAYESIAN_SCHEMAS:
        keys = (*keys, "precision_state")
        if any("approximate_mcse" in row for row in typed_points):
            keys = (*keys, "approximate_mcse")
    stream = StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    support_keys = tuple(key for key in ("gev_fitted_support", "candidate_gev_support") if key in doc)
    support_cells = tuple(json.dumps(doc[key], ensure_ascii=False, allow_nan=False) for key in support_keys)
    writer.writerow(
        (
            "method_id",
            "method_version",
            "method_qualification",
            "legacy_comparison_status",
            "reference_evidence_status",
            *(("quantity",) if depth else ()),
            *(key.replace("discharge", "depth") if depth else key for key in keys),
            *(f"{key}_json" for key in support_keys),
        )
    )
    provenance = cast(dict[str, object], doc["provenance"])
    # A no-pass selected-H run still carries support evidence and has no quantile.
    for point in typed_points or [{}]:
        writer.writerow(
            (
                provenance["method_id"],
                provenance["method_version"],
                doc["method_qualification"],
                doc["legacy_comparison_status"],
                provenance["reference_evidence_status"],
                *((quantity,) if depth else ()),
                *("" if point.get(key) is None else str(point[key]) for key in keys),
                *support_cells,
            )
        )
    method_guidance = cast(dict[str, object], doc["method_guidance"])
    lines = [
        "FFA ANALYSIS RESULT — UNQUALIFIED FORMATTER OUTPUT",
        "This is not a verified legacy Flike comparison or an adopted engineering estimate.",
        str(doc["formatter_notice"]),
        f"Compatibility target: {LEGACY_FLIKE_PROFILE.identifier}",
        f"Method: {provenance['method_id']} (algorithm {provenance['method_version']})",
        f"Package version: {provenance['package_version']}",
        f"Runtime versions: {provenance['runtime_versions']}",
        f"Reference case evidence status: {provenance['reference_evidence_status']} (not a solver qualification)",
        f"Input SHA-256: {provenance['input_sha256'] or 'not supplied'}",
        f"Settings SHA-256: {provenance['settings_sha256'] or 'not supplied'}",
        f"Method source keys: {method_guidance['source_keys']}",
        f"Method source location: {method_guidance['source_location']}",
        "Full citations: packaged resources/references.md; method guidance: ffa explain METHOD_ID",
        *(("Quantity: annual maximum water depth (m)",) if depth else ()),
        "",
        "RUN SETTINGS",
    ]
    for key, value in settings.items():
        label = key.replace("discharge", "depth") if depth else key
        lines.append(f"  {label}: {value!r}")
    lines.extend(("", "PARAMETERS (reported source coordinates)"))
    params = cast(list[dict[str, object]], doc["parameters"])
    lines.extend(_parameter_text_lines(params))
    lines.extend(("", "COMPUTED DIAGNOSTICS (not run settings)"))
    diagnostics = cast(list[dict[str, object]], doc["diagnostics"])
    if not diagnostics:
        lines.append("  None supplied")
    lines.extend(f"  {item['name']}: {item['value']} {item['unit']}" for item in diagnostics)
    lines.extend(_fitted_support_text(result.fitted_gev_support, quantity))
    for shift, candidate_support in enumerate(result.candidate_gev_support):
        lines.append(f"Candidate H={shift}")
        lines.extend(_fitted_support_text(candidate_support, quantity))
    lines.extend(("", "RESULT POINTS"))
    lines.extend(_result_text_lines(typed_points, quantity))
    lines.extend(("", "WARNINGS"))
    warnings = cast(list[str], doc["warnings"])
    lines.extend(f"  - {warning}" for warning in warnings)
    lines.extend(("", "SOURCE REFERENCES (bundled source-register entries)"))
    citations = cast(dict[str, str], method_guidance["reference_entries"])
    lines.extend(citation.rstrip() for citation in citations.values())
    return {
        "results.json": json.dumps(doc, indent=2, sort_keys=True, ensure_ascii=False, allow_nan=False) + "\n",
        "results.csv": stream.getvalue(),
        "report.txt": "\n".join(lines) + "\n",
    }


def _write_source_inputs(
    staging: Path, result: AnalysisResult, source_inputs: tuple[bytes, bytes], *, schema: object
) -> None:
    ams, settings = source_inputs
    if (
        sha256(ams).hexdigest() != result.provenance.input_sha256
        or sha256(settings).hexdigest() != result.provenance.settings_sha256
    ):
        msg = "source snapshot bytes do not match analysis provenance"
        raise ValueError(msg)
    filename = source_filename(schema)
    (staging / filename).write_bytes(ams)
    (staging / "source-settings.json").write_bytes(settings)


_FAMILY_SNAPSHOT_FIELDS = {
    ADDITIONAL_EXPOSURE_SCHEMA: ("source_sha256", "fixed_shape", "fixed_location"),
    EXPOSURE_FAMILY_SCHEMA: ("source_sha256", "fixed_shape"),
    REGIONAL_LOGNORMAL_SCHEMA: ("source_sha256", "fixed_log_sd", "discharge_unit", "year_definition"),
    REGIONAL_EXPOSURE_SCHEMA: ("source_sha256", "fixed_log_sd"),
    FIXED_LOCATION_SHAPE_SCHEMA: ("fixed_location", "discharge_unit", "year_definition"),
    FIXED_SCALE_SHAPE_SCHEMA: ("fixed_location", "fixed_log_scale", "discharge_unit", "year_definition"),
}


def _check_family_plot_snapshot(result: AnalysisResult, settings: Mapping[str, object], raw: bytes) -> None:
    """Keep the plotted family and fixed assumptions bound to the original fit."""
    if sha256(raw).hexdigest() != result.provenance.settings_sha256:
        msg = "family plot settings bytes do not match analysis provenance"
        raise ValueError(msg)
    original: object = json.loads(raw.decode("utf-8-sig"))
    if not isinstance(original, dict):
        msg = "family plot requires original settings"
        raise TypeError(msg)
    saved = normalize_fit_settings(cast(dict[str, object], original))
    schema = settings.get("schema_version")
    depth = read_depth_input(saved)
    if depth is not None:
        saved = {key: value for key, value in saved.items() if key not in DEPTH_FIELDS}
        saved["discharge_unit"] = "m"
    else:
        saved.pop("quantity", None)
    fields = ("schema_version", "estimator", "source_format", "reference_discharge")
    if settings.get("schema_version") == FLAT_LOGNORMAL_SCHEMA:
        # Match the normalized advisory and the two serialized settings from the analytic workflow.
        if (threshold := pop_warning_threshold(saved)) is not None:
            saved[THRESHOLD_SETTING] = threshold
        for key in ("prior", "precision"):
            saved[key] = compact_json(saved.get(key))
        recorded = {key: settings[key] for key in saved if key in settings}
        if compact_json(saved) != compact_json(recorded):
            msg = "analytic plot assumptions must match the original settings"
            raise ValueError(msg)
        return
    if schema in (REGIONAL_LOGNORMAL_SCHEMA, REGIONAL_EXPOSURE_SCHEMA) and settings.get(
        "regional_prior_source"
    ) != compact_json(saved.get("prior")):
        msg = "regional plot prior must match the original settings"
        raise ValueError(msg)
    fields += _FAMILY_SNAPSHOT_FIELDS[str(schema)]
    if any(
        key not in settings or key not in saved or settings[key] != saved[key] or isinstance(settings[key], bool)
        for key in fields
    ):
        msg = "historical or systematic family plot assumptions must match the original settings"
        raise ValueError(msg)


def write_report_bundle(
    result: AnalysisResult,
    destination: Path,
    *,
    settings: Mapping[str, object],
    source_inputs: tuple[bytes, bytes] | None = None,
    frequency_report: bool = False,
    warnings: tuple[ReportWarning, ...] | None = None,
) -> tuple[Path, Path, Path]:
    """Publish a staged bundle without silently overwriting an existing directory.

    A new directory is required. Files are staged beside the final destination, then
    the directory is renamed so consumers do not observe partially generated files.
    """
    document = report_document(result, settings=settings, warnings=warnings)
    files = _render_report_document(result, document)
    if frequency_report:
        validate_frequency_schema(settings.get("schema_version"))
        if source_inputs is None:
            msg = "frequency report requires immutable source inputs"
            raise ValueError(msg)
        if (
            settings.get("schema_version") == FLAT_LOGNORMAL_SCHEMA
            or str(settings.get("schema_version")) in _FAMILY_SNAPSHOT_FIELDS
        ):
            _check_family_plot_snapshot(result, settings, source_inputs[1])
        if "discharge_unit" in settings and not workflow_for(settings.get("schema_version")).exposure:
            saved = parse_fit_settings(source_inputs[1])
            depth = read_depth_input(saved)
            if depth != depth_from_metadata(settings):
                msg = "CSV plot quantity, units and reference must match the original settings"
                raise ValueError(msg)
            if depth is None and any(
                saved.get(key) != settings.get(key) for key in ("source_discharge_unit", "discharge_unit")
            ):
                msg = "CSV plot discharge units must match the original settings"
                raise ValueError(msg)
        # The plotted precision states must be the canonical numerical report states,
        # including any primary-estimate mismatch; do not recompute them in the renderer.
        numerical_rows = cast(list[dict[str, object]], document["results"])
        files.update(
            render_frequency_files(
                result,
                settings=settings,
                raw_ams=source_inputs[0],
                report_text=files["report.txt"],
                numerical_rows=numerical_rows,
            )
        )
    target = validate_output_path(destination)
    staging = Path(tempfile.mkdtemp(prefix=f".{target.name}-", dir=target.parent))
    try:
        for filename, content in files.items():
            (staging / filename).write_text(content, encoding="utf-8", newline="\n")
        if source_inputs is not None:
            _write_source_inputs(staging, result, source_inputs, schema=settings.get("schema_version"))
        validate_output_path(destination)
        staging.rename(target)
    finally:
        if staging.exists():
            shutil.rmtree(staging)
    return (target / OUTPUT_FILENAMES[0], target / OUTPUT_FILENAMES[1], target / OUTPUT_FILENAMES[2])
