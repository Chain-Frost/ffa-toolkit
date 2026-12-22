"""Explicit lognormal Bayesian file-to-report orchestration (independent, not native)."""

import csv
from dataclasses import asdict, dataclass, replace
from functools import partial
from hashlib import sha256
from io import StringIO
from itertools import pairwise
from math import isfinite
from re import fullmatch
from typing import TypedDict, TypeVar, cast

from ffa_methods import __version__, report_schema
from ffa_methods.additional_posterior import (
    GP_COORDINATES,
    GP_FREE_LOCATION_COORDINATES,
    GUMBEL_COORDINATES,
    ClassifiedAdditionalPosterior,
    ClassifiedFreeLocationGPPosterior,
    execute_additional_posterior,
)
from ffa_methods.bayesian_outputs import (
    ImportanceParticles,
    PosteriorMoments,
    ProbabilityOutputs,
    QuantileOutputs,
    probability_outputs,
    quantile_outputs,
    weighted_quantile,
)
from ffa_methods.compatibility import LEGACY_FLIKE_PROFILE
from ffa_methods.contracts import (
    AnalysisResult,
    AnnualObservation,
    EvidenceStatus,
    ExposureKind,
    ObservationKind,
    ObservationSeries,
    ResultMeaning,
    RunDiagnostic,
    RunProvenance,
)
from ffa_methods.discharge_advisory import apply_discharge_advisories, exact_annual_discharges
from ffa_methods.exposure_inputs import (
    EXPOSURE_ESTIMATOR,
    EXPOSURE_SETTINGS_SCHEMA,
    EXPOSURE_SOURCE_FORMAT,
    ExposureSource,
    parse_exposure_source,
)
from ffa_methods.exposure_posterior import (
    ClassifiedAdditionalExposurePosterior,
    ClassifiedExposureFamilyPosterior,
    ClassifiedExposureLognormalPosterior,
    execute_exposure_family_posterior,
    execute_exposure_lognormal_posterior,
)
from ffa_methods.family_posterior import (
    GEV_LOCATION,
    GEV_LOG_SCALE,
    LP3_LOG_SD,
    LP3_MEAN,
    ClassifiedEstimatedScalePosterior,
    ClassifiedFixedFamilyPosterior,
    ClassifiedFixedLocationPosterior,
    PosteriorFamily,
    exact_family_series,
    execute_estimated_scale_posterior,
    execute_fixed_family_posterior,
)
from ffa_methods.flat_lognormal import FLAT_LOCATION, FLAT_LOCATION_LOG_SD, FlatLognormalPosterior
from ffa_methods.importance_precision import PrecisionPlan, PrecisionRequest, audit_lognormal_precision
from ffa_methods.importance_proposal import CurvatureControls, build_curvature_proposal
from ffa_methods.importance_sampling import (
    ExplicitNormalProposal,
    ExplicitSamplingControls,
    independent_importance_sample,
)
from ffa_methods.likelihood import LikelihoodResult
from ffa_methods.lognormal_mcse import MCSE_MODE, check_mcse_proposal, with_lognormal_mcse
from ffa_methods.lognormal_posterior import (
    LOG_SD_COORDINATE,
    MEAN_COORDINATE,
    SOURCE_CLASSIFICATION,
    ClassifiedLognormalPosterior,
    bind_exact_lognormal_csv,
)
from ffa_methods.marked_history import MARKED_ESTIMATOR, MARKED_FORMAT, MarkedSource, parse_marked_source
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode
from ffa_methods.rating_errors import JointRatingScenario
from ffa_methods.rating_posterior import (
    MEASURED_THRESHOLD_FRAME,
    MEASUREMENT_LAW,
    ExposureRatingEpochMembership,
    MeasuredAdditionalExposureSource,
    MeasuredAdditionalSource,
    RatingEpochMembership,
    SharedRatingAdditionalPosterior,
    SharedRatingExposureFamilyPosterior,
    SharedRatingExposureLognormalPosterior,
    SharedRatingFamilyPosterior,
    SharedRatingLognormalPosterior,
    execute_shared_rating_exposure_posterior,
    execute_shared_rating_posterior,
)
from ffa_methods.regional_prior import RegionalPriorEvidence
from ffa_methods.report_schema import (
    ADDITIONAL_EXPOSURE_RATING_SCHEMA,
    ADDITIONAL_EXPOSURE_SCHEMA,
    ADDITIONAL_RATING_SCHEMA,
    ADDITIONAL_SCHEMA,
    ARR_POSITIVE_THRESHOLD_SCHEMA,
    ARR_THRESHOLD_SCHEMA,
    BAYESIAN_SCHEMA,
    EXPOSURE_FAMILY_SCHEMA,
    EXPOSURE_RATING_SCHEMA,
    FAMILY_EXPOSURE_RATING_SCHEMA,
    FAMILY_RATING_SCHEMA,
    FIXED_LOCATION_SHAPE_SCHEMA,
    FIXED_SCALE_SHAPE_SCHEMA,
    FIXED_SHAPE_SCHEMA,
    FLAT_LOGNORMAL_SCHEMA,
    GP_SHAPE_SCHEMA,
    MARKED_HISTORY_SCHEMA,
    REGIONAL_EXPOSURE_SCHEMA,
    REGIONAL_LOGNORMAL_SCHEMA,
    SCALE_ONLY_SCHEMA,
    SHAPE_SCHEMA,
    SHARED_RATING_SCHEMA,
)
from ffa_methods.report_schema import compact_json as _json
from ffa_methods.report_schema import settings_text as _text
from ffa_methods.shape_posterior import (
    BoundedShapePrior,
    ClassifiedFixedLocationGPShapePosterior,
    ClassifiedFixedLocationShapePosterior,
    ClassifiedFixedScaleShapePosterior,
    ClassifiedFreeLocationGPShapePosterior,
    ClassifiedShapePosterior,
    execute_shape_posterior,
)
from ffa_methods.wp06_report_bridge import wp06_output_analysis_result
from ffa_methods.zero_threshold_posterior import (
    LOGIT_COORDINATE,
    POSITIVE_CLASSIFICATION,
    THRESHOLD_CLASSIFICATION,
    ClassifiedZeroThresholdPosterior,
    execute_zero_threshold_posterior,
)

BAYESIAN_SCHEMAS = report_schema.BAYESIAN_SCHEMAS
METHOD_VERSION = "explicit-lognormal-bayesian-cli/1"
EXPOSURE_RATING_ESTIMATOR = "classified_exposure_shared_rating_lognormal_bayesian"
POOLED_RATING_ESTIMATOR = "pooled_group_shared_rating_lognormal_bayesian"
WITHDRAWN_REFERENCE_PRECISION_MODE = "fixed_budget_reference/1"
_FIELDS = frozenset(
    {
        "schema_version",
        "estimator",
        "source_format",
        "source",
        "source_classification",
        "discharge_unit",
        "year_definition",
        "reference_discharge",
        "fixed_log_sd",
        "prior",
        "proposal",
        "sampling",
        "outputs",
        "precision",
    }
)


def _object(value: object, fields: frozenset[str], *, name: str) -> dict[str, object]:
    if not isinstance(value, dict):
        msg = f"{name} must be a JSON object"
        raise TypeError(msg)
    result = cast(dict[str, object], value)
    if frozenset(result) != fields:
        msg = f"{name} keys must match exactly; missing={sorted(fields - set(result))}, unknown={sorted(set(result) - fields)}"
        raise ValueError(msg)
    return result


def _number(value: object, *, name: str) -> float:
    if type(value) not in (int, float):
        msg = f"{name} must be a finite number (not boolean)"
        raise ValueError(msg)
    result = float(cast(int | float, value))
    if not isfinite(result):
        msg = f"{name} must be finite"
        raise ValueError(msg)
    return result


def _integer(value: object, *, name: str) -> int:
    if type(value) is not int:
        msg = f"{name} must be an integer (not boolean)"
        raise ValueError(msg)
    return value


def _items(value: object, *, name: str, maximum: int = 200) -> list[object]:
    if not isinstance(value, list) or len(cast(list[object], value)) > maximum:
        msg = f"{name} must be an array of at most {maximum} entries"
        raise ValueError(msg)
    return cast(list[object], value)


def _vector(value: object, *, name: str, maximum: int = 2) -> tuple[float, ...]:
    return tuple(_number(item, name=name) for item in _items(value, name=name, maximum=maximum))


def _optional_number(value: object, *, name: str) -> float | None:
    return None if value is None else _number(value, name=name)


def _level(value: object, *, name: str) -> float:
    result = _number(value, name=name)
    if not 0 < result < 1:
        msg = f"{name} must be strictly between zero and one"
        raise ValueError(msg)
    return result


def _ordered(value: object, *, name: str, probability: bool, allow_zero: bool = False) -> tuple[float, ...]:
    numbers = _vector(value, name=name, maximum=200)
    if any(n < 0 or (n == 0 and not allow_zero) or (probability and n >= 1) for n in numbers) or any(
        b <= a for a, b in pairwise(numbers)
    ):
        domain = "nonnegative" if allow_zero else "positive"
        msg = f"{name} must be strictly increasing, {domain} and within the requested domain"
        raise ValueError(msg)
    return numbers


@dataclass(frozen=True, slots=True)
class OutputSettings:
    probabilities: tuple[float, ...]
    discharges: tuple[float, ...]
    interval_mass: float


def _outputs(raw: object, *, allow_zero_discharge: bool = False) -> OutputSettings:
    values = _object(raw, frozenset({"non_exceedance_probabilities", "discharges", "interval_mass"}), name="outputs")
    probs = _ordered(values["non_exceedance_probabilities"], name="non_exceedance_probabilities", probability=True)
    flows = _ordered(values["discharges"], name="discharges", probability=False, allow_zero=allow_zero_discharge)
    mass = _level(values["interval_mass"], name="interval_mass")
    if not 0 < len(probs) + len(flows) <= 200 or not 0 < (1 - mass) / 2 < 1 - (1 - mass) / 2 < 1:
        msg = "one to 200 output levels/flows and representable central interval endpoints are required"
        raise ValueError(msg)
    return OutputSettings(probs, flows, mass)


def _normalized_report_outputs(outputs: OutputSettings) -> dict[str, object]:
    return {
        "non_exceedance_probabilities": outputs.probabilities,
        "discharges": outputs.discharges,
        "interval_mass": outputs.interval_mass,
    }


def _prior(raw: object, coordinates: tuple[str, ...], *, family_label: str = "lognormal") -> JointGaussianPrior:
    values = _object(raw, frozenset({"mode", "source", "coordinates", "means", "covariance"}), name="prior")
    named = tuple(
        _text(v, name="prior coordinate") for v in _items(values["coordinates"], name="coordinates", maximum=2)
    )
    if values["mode"] != "supplied" or named != coordinates:
        msg = f"prior must be supplied Gaussian in the exact ordered free {family_label} coordinates"
        raise ValueError(msg)
    covariance = tuple(
        _vector(row, name="prior covariance row")
        for row in _items(values["covariance"], name="prior covariance", maximum=2)
    )
    return JointGaussianPrior(
        coordinates=named,
        means=_vector(values["means"], name="prior means"),
        covariance=covariance,
        source=_text(values["source"], name="prior source"),
        mode=LegacyPriorMode.SUPPLIED,
    )


def _regional_prior(raw: object) -> RegionalPriorEvidence:
    v = _object(
        raw,
        frozenset(
            {
                "mode",
                "source",
                "coordinates",
                "means",
                "covariance",
                "reference_discharge",
                "discharge_unit",
                "analysed_gauge",
                "training_gauges",
                "gauge_id_namespace",
                "training_source",
                "site_in_regional_estimate",
                "overlap_policy",
            }
        ),
        name="regional prior",
    )
    if v["mode"] != "regional" or v["site_in_regional_estimate"] is not False:
        msg = "regional prior requires regional mode and explicit absence of analysed-gauge contribution"
        raise ValueError(msg)
    return RegionalPriorEvidence(
        prior=JointGaussianPrior(
            coordinates=tuple(
                _text(c, name="prior coordinate") for c in _items(v["coordinates"], name="coordinates", maximum=2)
            ),
            means=_vector(v["means"], name="regional prior means"),
            covariance=tuple(
                _vector(row, name="regional covariance row")
                for row in _items(v["covariance"], name="regional covariance", maximum=2)
            ),
            source=_text(v["source"], name="regional prior source"),
            mode=LegacyPriorMode.REGIONAL,
            site_in_regional_estimate=False,
        ),
        reference_discharge=_number(v["reference_discharge"], name="regional reference_discharge"),
        discharge_unit=_text(v["discharge_unit"], name="regional discharge_unit"),
        analysed_gauge=_text(v["analysed_gauge"], name="analysed_gauge"),
        training_gauges=tuple(
            _text(gauge, name="training gauge")
            for gauge in _items(v["training_gauges"], name="training_gauges", maximum=10000)
        ),
        gauge_id_namespace=_text(v["gauge_id_namespace"], name="gauge_id_namespace"),
        training_source=_text(v["training_source"], name="training_source"),
        overlap_policy=_text(v["overlap_policy"], name="overlap_policy"),
    )


@dataclass(frozen=True, slots=True)
class ProposalSettings:
    start: tuple[tuple[str, float], ...]
    controls: CurvatureControls
    gamma: float


def _proposal(raw: object, coordinates: tuple[str, ...]) -> ProposalSettings:
    keys = frozenset(
        {
            "start",
            "gamma",
            "scales",
            "initial_step",
            "max_refinements",
            "max_iterations",
            "gradient_tolerance",
            "mode_tolerance",
            "curvature_tolerance",
            "max_condition",
        }
    )
    v = _object(raw, keys, name="proposal")
    return ProposalSettings(
        tuple(zip(coordinates, _vector(v["start"], name="proposal start"), strict=True)),
        CurvatureControls(
            scales=_vector(v["scales"], name="proposal scales"),
            initial_step=_number(v["initial_step"], name="initial_step"),
            max_refinements=_integer(v["max_refinements"], name="max_refinements"),
            max_iterations=_integer(v["max_iterations"], name="max_iterations"),
            gradient_tolerance=_number(v["gradient_tolerance"], name="gradient_tolerance"),
            mode_tolerance=_number(v["mode_tolerance"], name="mode_tolerance"),
            curvature_tolerance=_number(v["curvature_tolerance"], name="curvature_tolerance"),
            max_condition=_number(v["max_condition"], name="max_condition"),
        ),
        _number(v["gamma"], name="gamma"),
    )


def _sampling(raw: object) -> ExplicitSamplingControls:
    v = _object(
        raw,
        frozenset({"rng", "draw_count", "random_seed", "minimum_effective_size", "maximum_single_weight"}),
        name="sampling",
    )
    if v["rng"] != "python_random_gauss":
        msg = "sampling requires the explicitly supported python_random_gauss stream"
        raise ValueError(msg)
    return ExplicitSamplingControls(
        draw_count=_integer(v["draw_count"], name="draw_count"),
        random_seed=_integer(v["random_seed"], name="random_seed"),
        minimum_effective_size=_number(v["minimum_effective_size"], name="minimum_effective_size"),
        maximum_single_weight=_number(v["maximum_single_weight"], name="maximum_single_weight"),
    )


def _precision_request(raw: object, outputs: OutputSettings, *, allow_location_mean: bool) -> PrecisionRequest:
    v = _object(
        raw,
        frozenset(
            {"meaning", "absolute_tolerance", "non_exceedance", "discharge", "interval_mass", "side", "log_moment"}
        ),
        name="precision request",
    )
    meaning = _text(v["meaning"], name="precision meaning")
    side, moment = v["side"], v["log_moment"]
    if side not in (None, "lower", "upper") or moment not in (None, "mean", "standard_deviation"):
        msg = "unsupported precision side or logarithmic moment"
        raise ValueError(msg)
    request = PrecisionRequest(
        meaning="parameter_mean" if meaning == "parameter_mean" else ResultMeaning(meaning),
        absolute_tolerance=_number(v["absolute_tolerance"], name="absolute_tolerance"),
        non_exceedance=_optional_number(v["non_exceedance"], name="non_exceedance"),
        discharge=_optional_number(v["discharge"], name="discharge"),
        interval_mass=_optional_number(v["interval_mass"], name="interval_mass"),
        side=side,
        log_moment=moment,
    )
    if (
        (request.non_exceedance is not None and request.non_exceedance not in outputs.probabilities)
        or (request.discharge is not None and request.discharge not in outputs.discharges)
        or (request.interval_mass is not None and request.interval_mass != outputs.interval_mass)
        or (request.meaning == "parameter_mean" and not allow_location_mean)
    ):
        msg = "precision request does not identify a configured output or admitted location mean"
        raise ValueError(msg)
    return request


@dataclass(frozen=True, slots=True)
class AuditSettings:
    plan: PrecisionPlan
    requests: tuple[PrecisionRequest, ...]
    report_scalar_reservation: int


def _precision(
    raw: object, sampling: ExplicitSamplingControls, outputs: OutputSettings, *, fixed: bool
) -> AuditSettings | None:
    if raw in ({"mode": "not_assessed"}, {"mode": MCSE_MODE}):
        return None
    if isinstance(raw, dict) and cast(dict[str, object], raw).get("mode") == WITHDRAWN_REFERENCE_PRECISION_MODE:
        msg = "fixed_budget_reference/1 precision mode has been withdrawn; choose an explicit supported precision mode"
        raise ValueError(msg)
    keys = frozenset(
        {
            "mode",
            "audit_seeds",
            "maximum_total_draws",
            "maximum_scalar_evaluations",
            "alpha",
            "minimum_side_count",
            "minimum_side_ess",
            "maximum_log_ratio",
            "criterion_source",
            "requests",
        }
    )
    v = _object(cast(object, raw), keys, name="precision")
    if v["mode"] != "fixed_budget":
        msg = "precision mode must explicitly be not_assessed, approximate_mcse or fixed_budget"
        raise ValueError(msg)
    maximum_log_ratio = _number(v["maximum_log_ratio"], name="maximum_log_ratio")
    requests = tuple(
        _precision_request(item, outputs, allow_location_mean=fixed)
        for item in _items(v["requests"], name="precision requests")
    )
    if len({replace(request, absolute_tolerance=1.0) for request in requests}) != len(requests):
        msg = "precision output identities must be unique, regardless of tolerance"
        raise ValueError(msg)
    # The report sampler runs once; the existing audit replays that primary
    # stream and independently samples its audit streams. Reserve all draws.
    report_reservation = sampling.draw_count * (300 * len(outputs.probabilities) + 20 * len(outputs.discharges) + 10)
    plan = PrecisionPlan(
        primary=sampling,
        audit_seeds=tuple(_integer(seed, name="audit seed") for seed in _items(v["audit_seeds"], name="audit_seeds")),
        maximum_total_draws=_integer(v["maximum_total_draws"], name="maximum_total_draws") - sampling.draw_count,
        maximum_scalar_evaluations=(
            _integer(v["maximum_scalar_evaluations"], name="maximum_scalar_evaluations") - report_reservation
        ),
        alpha=_level(v["alpha"], name="alpha"),
        minimum_side_count=_integer(v["minimum_side_count"], name="minimum_side_count"),
        minimum_side_ess=_number(v["minimum_side_ess"], name="minimum_side_ess"),
        maximum_log_ratio=maximum_log_ratio,
        criterion_source=_text(v["criterion_source"], name="criterion_source"),
    )
    plan.preflight(requests)
    return AuditSettings(plan, requests, report_reservation)


def _csv_flow(token: str, *, retained_excluded: bool = False, allow_zero: bool = False) -> float | None:
    if token == "":
        return None
    if fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", token) is None:
        msg = "classified CSV flow must be a decimal number or an explicitly empty cell"
        raise ValueError(msg)
    value = float(token)
    if (
        (retained_excluded or allow_zero)
        and value == 0
        and any(c in "123456789" for c in token.lower().partition("e")[0])
    ):
        msg = (
            "nonzero retained excluded flow underflows binary64"
            if retained_excluded
            else "threshold flow underflows binary64"
        )
        raise ValueError(msg)
    if not isfinite(value) or (not retained_excluded and (value < 0 or (value == 0 and not allow_zero))):
        msg = "classified CSV nonempty flow and bound cells must be strictly positive finite binary64 values"
        raise ValueError(msg)
    return value


def _classified_rows(
    data: bytes, *, retain_excluded_value: bool = False, allow_threshold_zero: bool = False
) -> tuple[AnnualObservation, ...]:
    """Strict explicit per-year classifications; never interpret native flags."""
    if b"\x00" in data:
        msg = "classified CSV contains NUL bytes"
        raise ValueError(msg)
    reader = csv.reader(StringIO(data.decode("utf-8-sig"), newline=""), strict=True)
    rows: list[AnnualObservation] = []
    try:
        if next(reader, None) != ["Year", "Kind", "Value", "Lower", "Upper"]:
            msg = "expected exact classified CSV header Year,Kind,Value,Lower,Upper"
            raise ValueError(msg)
        for columns in reader:
            if len(columns) != 5 or fullmatch(r"[1-9][0-9]*", columns[0]) is None:
                msg = "classified CSV row needs five columns and a positive integer year"
                raise ValueError(msg)
            year, kind, value, lower, upper = columns
            rows.append(
                AnnualObservation(
                    year=int(year),
                    kind=ObservationKind(kind),
                    exposure=ExposureKind.SYSTEMATIC,
                    value=_csv_flow(
                        value,
                        retained_excluded=retain_excluded_value and kind == ObservationKind.EXCLUDED,
                        allow_zero=allow_threshold_zero and kind == ObservationKind.AT_OR_BELOW_ZERO_THRESHOLD,
                    ),
                    lower_bound=_csv_flow(lower),
                    upper_bound=_csv_flow(upper),
                )
            )
    except csv.Error as exc:
        msg = f"malformed classified CSV: {exc}"
        raise ValueError(msg) from exc
    return tuple(rows)


def _lognormal_prior(
    v: dict[str, object], *, coordinates: tuple[str, ...], reference: float, unit: str
) -> tuple[JointGaussianPrior, RegionalPriorEvidence | None]:
    if v["schema_version"] in (REGIONAL_LOGNORMAL_SCHEMA, REGIONAL_EXPOSURE_SCHEMA):
        regional = _regional_prior(v["prior"])
        effective = regional.lognormal_prior(
            reference_discharge=reference, discharge_unit=unit, coordinates=coordinates
        )
        return effective, regional
    return _prior(v["prior"], coordinates), None


def _model(data: bytes, v: dict[str, object]) -> ClassifiedLognormalPosterior:
    if v["source_classification"] != SOURCE_CLASSIFICATION:
        msg = "source classification must explicitly assert classified systematic annual maxima"
        raise ValueError(msg)
    source = _text(v["source"], name="source")
    unit = _text(v["discharge_unit"], name="discharge_unit")
    year = _text(v["year_definition"], name="year_definition")
    reference = _number(v["reference_discharge"], name="reference_discharge")
    fixed = _optional_number(v["fixed_log_sd"], name="fixed_log_sd")
    coordinates = (MEAN_COORDINATE,) if fixed is not None else (MEAN_COORDINATE, LOG_SD_COORDINATE)
    prior, regional = _lognormal_prior(v, coordinates=coordinates, reference=reference, unit=unit)
    if unit in {"years", "probability"}:
        msg = "discharge_unit must name a physical flow unit"
        raise ValueError(msg)
    if v["source_format"] == "year_ams_csv":
        return bind_exact_lognormal_csv(
            data,
            source=source,
            discharge_unit=unit,
            year_definition=year,
            source_classification=SOURCE_CLASSIFICATION,
            reference_discharge=reference,
            fixed_log_sd=fixed,
            prior=prior,
            regional_evidence=regional,
        )
    if v["source_format"] != "classified_systematic_csv":
        msg = "unsupported Bayesian source format"
        raise ValueError(msg)
    return ClassifiedLognormalPosterior(
        series=ObservationSeries(discharge_unit=unit, annual=_classified_rows(data), year_definition=year),
        source=source,
        source_sha256=sha256(data).hexdigest(),
        source_classification=SOURCE_CLASSIFICATION,
        reference_discharge=reference,
        fixed_log_sd=fixed,
        prior=prior,
        regional_evidence=regional,
    )


def _weight_diagnostics(moments: PosteriorMoments) -> tuple[RunDiagnostic, ...]:
    return (
        RunDiagnostic(name="importance_effective_sample_size", value=moments.effective_sample_size, unit="count"),
        RunDiagnostic(name="importance_largest_weight", value=moments.largest_weight, unit="fraction"),
    )


def _sampling_diagnostics(moments: PosteriorMoments, draw_count: int) -> tuple[RunDiagnostic, ...]:
    return (
        RunDiagnostic(name="importance_draw_count", value=float(draw_count), unit="count"),
        *_weight_diagnostics(moments),
        RunDiagnostic(name="importance_zero_weight_count", value=float(moments.zero_weight_count), unit="count"),
    )


def _covariance_diagnostics(moments: PosteriorMoments, coordinates: tuple[str, ...]) -> tuple[RunDiagnostic, ...]:
    return tuple(
        RunDiagnostic(
            name=f"covariance_{name}_{coordinates[j]}",
            value=moments.covariance[i][j],
            unit="product of named coordinate units",
        )
        for i, name in enumerate(coordinates)
        for j in range(i, len(coordinates))
    )


def _replay_settings(particles: ImportanceParticles, *, source_file: str = "source-ams.csv") -> dict[str, str]:
    return {
        "random_stream": particles.random_stream_description,
        "source_ams_file": source_file,
        "source_settings_file": "source-settings.json",
    }


def calculate_bayesian(
    raw_ams: bytes,
    raw_settings: bytes,
    values: dict[str, object],
    *,
    frequency_report: bool = False,
    warning_threshold: float | None = None,
) -> tuple[AnalysisResult, dict[str, object]]:
    """Compose the admitted target, scaled proposal, actual sampler and typed report."""
    if values.get("schema_version") == FLAT_LOGNORMAL_SCHEMA:
        return _calculate_flat_lognormal(raw_ams, raw_settings, values, warning_threshold=warning_threshold)
    if values.get("schema_version") == EXPOSURE_FAMILY_SCHEMA:
        return _calculate_family_exposure(
            raw_ams, raw_settings, values, frequency_report=frequency_report, warning_threshold=warning_threshold
        )
    if values.get("schema_version") in (ARR_THRESHOLD_SCHEMA, ARR_POSITIVE_THRESHOLD_SCHEMA):
        return _calculate_arr_threshold(raw_ams, raw_settings, values, warning_threshold=warning_threshold)
    if values.get("schema_version") in (EXPOSURE_SETTINGS_SCHEMA, REGIONAL_EXPOSURE_SCHEMA, MARKED_HISTORY_SCHEMA):
        return _calculate_exposure(
            raw_ams, raw_settings, values, frequency_report=frequency_report, warning_threshold=warning_threshold
        )
    if values.get("schema_version") in (SHARED_RATING_SCHEMA, FAMILY_RATING_SCHEMA, ADDITIONAL_RATING_SCHEMA):
        return _calculate_shared_rating(raw_ams, raw_settings, values, warning_threshold=warning_threshold)
    if values.get("schema_version") in (
        EXPOSURE_RATING_SCHEMA,
        FAMILY_EXPOSURE_RATING_SCHEMA,
        ADDITIONAL_EXPOSURE_RATING_SCHEMA,
    ):
        return _calculate_exposure_rating(raw_ams, raw_settings, values, warning_threshold=warning_threshold)
    if values.get("schema_version") in (
        SHAPE_SCHEMA,
        GP_SHAPE_SCHEMA,
        FIXED_LOCATION_SHAPE_SCHEMA,
        FIXED_SCALE_SHAPE_SCHEMA,
    ):
        return _calculate_shape(raw_ams, raw_settings, values, warning_threshold=warning_threshold)
    if values.get("schema_version") in (ADDITIONAL_SCHEMA, ADDITIONAL_EXPOSURE_SCHEMA):
        return _calculate_additional(
            raw_ams, raw_settings, values, frequency_report=frequency_report, warning_threshold=warning_threshold
        )
    if values.get("schema_version") in (FIXED_SHAPE_SCHEMA, SCALE_ONLY_SCHEMA):
        return _calculate_fixed_shape(raw_ams, raw_settings, values, warning_threshold=warning_threshold)
    return _calculate_lognormal(raw_ams, raw_settings, values, warning_threshold=warning_threshold)


def _lognormal_settings(raw_ams: bytes, values: dict[str, object]) -> tuple[dict[str, object], bool]:
    regional = values.get("schema_version") == REGIONAL_LOGNORMAL_SCHEMA
    fields = _FIELDS | {"source_sha256"} if regional else _FIELDS
    v = _object(values, fields, name="Bayesian settings")
    if (
        v["schema_version"] not in (BAYESIAN_SCHEMA, REGIONAL_LOGNORMAL_SCHEMA)
        or v["estimator"] != "lognormal_bayesian"
    ):
        msg = "explicit Bayesian lognormal schema and estimator are required"
        raise ValueError(msg)
    if regional:
        if v["source_sha256"] != sha256(raw_ams).hexdigest():
            msg = "regional settings require the exact annual-source SHA-256"
            raise ValueError(msg)
        if v["precision"] != {"mode": "not_assessed"}:
            msg = "regional prior workflow requires not_assessed precision"
            raise ValueError(msg)
    return v, regional


def _calculate_lognormal(
    raw_ams: bytes,
    raw_settings: bytes,
    values: dict[str, object],
    *,
    warning_threshold: float | None = None,
) -> tuple[AnalysisResult, dict[str, object]]:
    v, regional = _lognormal_settings(raw_ams, values)
    model = _model(raw_ams, v)
    proposal_settings = _proposal(v["proposal"], model.coordinates)
    sampling = _sampling(v["sampling"])
    outputs = _outputs(v["outputs"])
    audit_settings = _precision(
        v["precision"],
        sampling,
        outputs,
        fixed=model.fixed_log_sd is not None,
    )
    provenance = RunProvenance(
        compatibility_profile=LEGACY_FLIKE_PROFILE.identifier,
        method_id="quantile-estimands",
        method_version=METHOD_VERSION,
        package_version=__version__,
        evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
        input_sha256=model.source_sha256,
        settings_sha256=sha256(raw_settings).hexdigest(),
    )
    target = model.target()
    construction = build_curvature_proposal(
        target=target,
        starting_point=proposal_settings.start,
        controls=proposal_settings.controls,
        gamma=proposal_settings.gamma,
    )
    mcse_requested = v["precision"] == {"mode": MCSE_MODE}
    if mcse_requested:
        check_mcse_proposal(model, construction.proposal)
    run = independent_importance_sample(
        proposal=construction.proposal,
        target=target,
        controls=sampling,
        provenance=provenance,
    )
    warnings = [
        "Independent explicitly configured lognormal Bayesian fit; not native Flike-qualified.",
        "Source classification, unit, year definition and prior provenance are caller assertions.",
        "Local curvature and global weight gates do not establish coverage or output-specific numerical precision.",
    ]
    if regional:
        warnings.append(
            "Regional prior training-gauge disjointness and provenance are caller assertions; "
            "overlapping evidence and regional prior estimation are not admitted."
        )
    result = wp06_output_analysis_result(
        provenance=provenance,
        parameters=run.moments.parameters,
        discharge_unit=model.series.discharge_unit,
        quantiles=tuple(
            quantile_outputs(
                run.particles,
                p,
                model.kernel,
                interval_mass=outputs.interval_mass,
                mean_undefined_reason=(
                    "upper design-flood mean diverges for the full Gaussian estimated-log-SD model"
                    if model.fixed_log_sd is None and p > 0.5
                    else None
                ),
            )
            for p in outputs.probabilities
        ),
        probabilities=tuple(
            probability_outputs(run.particles, q, model.kernel, interval_mass=outputs.interval_mass)
            for q in outputs.discharges
        ),
        warnings=warnings,
    )
    audit = None
    if audit_settings is not None:
        audit = audit_lognormal_precision(
            model=model,
            proposal=construction.proposal,
            provenance=provenance,
            plan=audit_settings.plan,
            requests=audit_settings.requests,
        )
    precision_status = "not_assessed" if audit is None else f"selected_audit_estimates_{audit.state.value}"
    precision_note = (
        f"Monte Carlo precision: {precision_status}; unaudited outputs remain unassessed. "
        "Conditional audit acceptance is not posterior uncertainty or native qualification."
    )
    if mcse_requested:
        result = with_lognormal_mcse(result, model, run.particles)
        precision_status = MCSE_MODE
        precision_note = (
            "Approximate Monte Carlo standard errors measure numerical sampling variability for expected AEP "
            "and posterior predictive discharge in each result's units. Other outputs remain unassessed. "
            "These single-run estimates can miss rare contributions. They provide no accuracy guarantee, "
            "hydrological uncertainty interval or native qualification."
        )
    result = replace(
        result,
        diagnostics=(
            *_sampling_diagnostics(run.moments, sampling.draw_count),
            RunDiagnostic(
                name="local_scaled_gradient_norm", value=construction.scaled_gradient_norm, unit="dimensionless"
            ),
            RunDiagnostic(name="local_scaled_condition", value=construction.scaled_condition, unit="dimensionless"),
            *(
                RunDiagnostic(
                    name=f"approximate_parameter_mean_mcse_{coordinate}", value=mcse, unit="source coordinate"
                )
                for coordinate, mcse in zip(model.coordinates, run.approximate_mean_mcse, strict=True)
            ),
        ),
        precision_audit=audit,
        warnings=(*result.warnings, precision_note),
    )
    settings: dict[str, object] = {
        "schema_version": REGIONAL_LOGNORMAL_SCHEMA if regional else BAYESIAN_SCHEMA,
        "estimator": "lognormal_bayesian",
        "source": model.source,
        "source_format": _text(v["source_format"], name="source_format"),
        "source_classification": SOURCE_CLASSIFICATION,
        "year_definition": model.series.year_definition,
        "discharge_unit": model.series.discharge_unit,
        "reference_discharge": model.reference_discharge,
        "fixed_log_sd": model.fixed_log_sd,
        "prior_source": model.prior.source,
        "prior_coordinates": _json(model.coordinates),
        "prior_means": _json(model.prior.means),
        "prior_covariance": _json(model.prior.covariance),
        "proposal_gamma": construction.gamma,
        "proposal_algorithm": construction.algorithm,
        "proposal_scipy_version": construction.scipy_version,
        "proposal_means": _json(construction.proposal.means),
        "proposal_covariance": _json(construction.proposal.covariance),
        "proposal_controls": _json(asdict(proposal_settings.controls)),
        "proposal_start": _json(proposal_settings.start),
        "sampling_draw_count": sampling.draw_count,
        "sampling_seed": sampling.random_seed,
        "minimum_effective_size": sampling.minimum_effective_size,
        "maximum_single_weight": sampling.maximum_single_weight,
        "outputs": _normalized_report_outputs(outputs),
        "precision_status": precision_status,
        "precision_audit_attempted_primary_replay": audit is not None and audit.attempts[0].attempted,
        **_replay_settings(run.particles),
    }
    if regional:
        settings["prior_mode"] = LegacyPriorMode.REGIONAL.value
        settings["regional_prior_source"] = _json(v["prior"])
        settings["source_sha256"] = model.source_sha256
    if audit is not None and audit_settings is not None:
        settings["precision_scheduled_draws_including_report"] = audit.plan.total_draws + sampling.draw_count
        settings["precision_report_scalar_reservation"] = audit_settings.report_scalar_reservation
    return apply_discharge_advisories(
        result,
        settings,
        exact_annual_discharges(model.series.annual),
        threshold=warning_threshold,
    )


def _shape_prior(raw: object) -> BoundedShapePrior:
    v = _object(
        raw, frozenset({"law", "coordinates", "means", "lower_factor", "shape_bounds", "source"}), name="shape prior"
    )
    if v["law"] != "gaussian_scaled_logit":
        msg = "bounded shape requires a supplied gaussian_scaled_logit law"
        raise ValueError(msg)
    bounds = _vector(v["shape_bounds"], name="shape bounds")
    if len(bounds) != 2:
        msg = "two shape bounds are required"
        raise ValueError(msg)
    return BoundedShapePrior(
        coordinates=tuple(
            _text(c, name="prior coordinate") for c in _items(v["coordinates"], name="coordinates", maximum=3)
        ),
        means=_vector(v["means"], name="latent means", maximum=3),
        lower_factor=tuple(
            _vector(row, name="factor row", maximum=3) for row in _items(v["lower_factor"], name="factor", maximum=3)
        ),
        bounds=(bounds[0], bounds[1]),
        source=_text(v["source"], name="prior source"),
    )


def _shape_series(data: bytes, v: dict[str, object]) -> ObservationSeries:
    unit = _text(v["discharge_unit"], name="discharge unit")
    year = _text(v["year_definition"], name="year definition")
    if v["source_format"] == "classified_systematic_csv":
        return ObservationSeries(
            discharge_unit=unit, year_definition=year, annual=_classified_rows(data, retain_excluded_value=True)
        )
    if v["source_format"] == "year_ams_csv":
        return exact_family_series(data, unit, year)
    msg = "unsupported Bayesian source format"
    raise ValueError(msg)


def _gp_shape_model(data: bytes, v: dict[str, object]) -> ClassifiedShapePosterior:
    estimator = _text(v["estimator"], name="estimator")
    location = _optional_number(v["fixed_location"], name="fixed location")
    if v["reference_discharge"] is not None:
        msg = "GP annual maxima require a null log-flow reference"
        raise ValueError(msg)
    series = _shape_series(data, v)
    source = _text(v["source"], name="source")
    classification = _text(v["source_classification"], name="source classification")
    prior = _shape_prior(v["prior"])
    if estimator == "gp_fixed_location_estimated_shape_annual_maxima_bayesian" and location is not None:
        return ClassifiedFixedLocationGPShapePosterior(
            family=PosteriorFamily.GP,
            series=series,
            source=source,
            source_classification=classification,
            source_sha256=sha256(data).hexdigest(),
            reference_discharge=None,
            prior=prior,
            fixed_location=location,
        )
    if estimator == "gp_free_location_estimated_shape_annual_maxima_bayesian" and location is None:
        return ClassifiedFreeLocationGPShapePosterior(
            family=PosteriorFamily.GP,
            series=series,
            source=source,
            source_classification=classification,
            source_sha256=sha256(data).hexdigest(),
            reference_discharge=None,
            prior=prior,
        )
    msg = "GP bounded-shape settings require the matching fixed-location or free-location estimator and location field"
    raise ValueError(msg)


def _shape_model(data: bytes, v: dict[str, object]) -> ClassifiedShapePosterior:
    if v["schema_version"] == GP_SHAPE_SCHEMA:
        return _gp_shape_model(data, v)
    estimator = _text(v["estimator"], name="estimator")
    families = {"gev_bayesian": PosteriorFamily.GEV, "lp3_bayesian": PosteriorFamily.LP3}
    if estimator not in families:
        msg = "expected gev_bayesian or lp3_bayesian for bounded-shape inference"
        raise ValueError(msg)
    if v["schema_version"] == FIXED_SCALE_SHAPE_SCHEMA:
        model = partial(
            ClassifiedFixedScaleShapePosterior,
            fixed_location=_optional_number(v["fixed_location"], name="fixed location or log-flow mean"),
            fixed_log_scale=_number(v["fixed_log_scale"], name="fixed log-scale"),
        )
    elif v["schema_version"] == FIXED_LOCATION_SHAPE_SCHEMA:
        model = partial(
            ClassifiedFixedLocationShapePosterior,
            fixed_location=_number(v["fixed_location"], name="fixed location or log-flow mean"),
        )
    else:
        model = ClassifiedShapePosterior
    return model(
        family=families[estimator],
        series=_shape_series(data, v),
        source=_text(v["source"], name="source"),
        source_classification=_text(v["source_classification"], name="source_classification"),
        source_sha256=sha256(data).hexdigest(),
        reference_discharge=_optional_number(v["reference_discharge"], name="reference discharge"),
        prior=_shape_prior(v["prior"]),
    )


def _shape_warnings(model: ClassifiedShapePosterior) -> list[str]:
    warnings = ["Output-specific integration precision is unassessed. Posterior SDs describe parameter uncertainty."]
    if (
        isinstance(model, ClassifiedFixedLocationShapePosterior | ClassifiedFixedScaleShapePosterior)
        and model.fixed_location is not None
    ):
        name = "GEV location" if model.family == PosteriorFamily.GEV else "LP3 log-flow mean"
        warnings.append(f"{name}={model.fixed_location} is a fixed assumption, not an estimated parameter.")
    if isinstance(model, ClassifiedFixedScaleShapePosterior):
        name = "GEV log-scale" if model.family == PosteriorFamily.GEV else "LP3 log-SD of log flow"
        warnings.append(f"{name}={model.fixed_log_scale} is a fixed assumption. Intervals omit scale uncertainty.")
        warnings.append(
            "Fixed-probability design discharge moments exist. Raw predictive moments depend on shape and "
            "support and are not assessed for this fit."
        )
    elif model.family == PosteriorFamily.LP3:
        warnings.append("All positive raw predictive discharge moments diverge under this unbounded log-scale prior.")
    elif isinstance(model, ClassifiedFixedLocationGPShapePosterior | ClassifiedFreeLocationGPShapePosterior):
        warnings.extend(
            (
                "GP fitted directly to systematic annual maxima; no POT event selection, event rate or annualization.",
                "Physical EVT shape xi = -ARR kappa; shape summaries and plug-in quantiles use posterior mean xi.",
                "Fixed-probability design discharge and log10 design moments exist under the supplied bounded prior.",
                (
                    "Raw predictive moments of order h>0 exist exactly when h times upper EVT shape bound "
                    f"{model.prior.bounds[1]} is at most one."
                ),
            )
        )
        if not model.predictive_moment_exists(1):
            warnings.append("The raw posterior predictive mean and variance diverge; interior quantiles remain finite.")
        elif not model.predictive_moment_exists(2):
            warnings.append("The raw posterior predictive variance diverges; interior quantiles remain finite.")
    else:
        warnings.append(
            f"Predictive absolute moments of order h>0 exist exactly when h times upper EVT shape bound {model.prior.bounds[1]} is at most one."
        )
    return warnings


def _shape_probabilities(
    model: ClassifiedShapePosterior, outputs: OutputSettings, particles: ImportanceParticles
) -> tuple[ProbabilityOutputs, ...]:
    if isinstance(model, ClassifiedFixedLocationGPShapePosterior):
        return _additional_probabilities(model, outputs, particles)
    probabilities = tuple(
        probability_outputs(particles, q, model.kernel, interval_mass=outputs.interval_mass) for q in outputs.discharges
    )
    if any(p.expected_aep == 0.0 or p.expected_non_exceedance == 0.0 for p in probabilities):
        if isinstance(model, ClassifiedFixedScaleShapePosterior):
            msg = "fixed-scale shape inference requires both sampled tails to be positive at requested discharges"
            raise ValueError(msg)
        msg = "sampled mixture cannot resolve a mathematically positive expected tail"
        raise ValueError(msg)
    return probabilities


def _calculate_shape(
    data: bytes,
    raw_settings: bytes,
    values: dict[str, object],
    *,
    warning_threshold: float | None = None,
) -> tuple[AnalysisResult, dict[str, object]]:
    schema = values["schema_version"]
    fields = _FIELDS - {"fixed_log_sd"}
    if schema != SHAPE_SCHEMA:
        fields |= {"fixed_location"}
    if schema == FIXED_SCALE_SHAPE_SCHEMA:
        fields |= {"fixed_log_scale"}
    v = _object(values, fields, name="bounded shape settings")
    model = _shape_model(data, v)
    prop = _object(v["proposal"], frozenset({"law", "gamma"}), name="shape proposal")
    if (
        prop["law"] != "scaled_prior_innovations"
        or _object(v["precision"], frozenset({"mode"}), name="shape precision")["mode"] != "not_assessed"
    ):
        msg = "shape inference requires scaled_prior_innovations and not_assessed output precision"
        raise ValueError(msg)
    gamma = _number(prop["gamma"], name="proposal gamma")
    sampling = _sampling(v["sampling"])
    outputs = _outputs(v["outputs"])
    reasons = tuple(model.raw_mean_undefined_reason(p) for p in outputs.probabilities)
    run = execute_shape_posterior(
        model, gamma=gamma, sampling=sampling, settings_sha256=sha256(raw_settings).hexdigest()
    )
    warnings = _shape_warnings(model)
    probabilities = _shape_probabilities(model, outputs, run.particles)
    log_reason = None
    if model.family == PosteriorFamily.GEV:
        log_reason = (
            "population positivity of GEV design quantiles has not been admitted for log10 moments"
            if isinstance(model, ClassifiedFixedLocationShapePosterior | ClassifiedFixedScaleShapePosterior)
            else "the population assigns positive mass to nonpositive GEV design quantiles"
        )
    result = wp06_output_analysis_result(
        provenance=run.particles.provenance,
        parameters=run.moments.parameters,
        discharge_unit=model.series.discharge_unit,
        quantiles=tuple(
            quantile_outputs(
                run.particles,
                p,
                model.kernel,
                interval_mass=outputs.interval_mass,
                mean_undefined_reason=reason,
                direct_upper_tail=True,
                log_undefined_reason=log_reason,
            )
            for p, reason in zip(outputs.probabilities, reasons, strict=True)
        ),
        probabilities=probabilities,
        warnings=warnings,
    )
    diag = (
        RunDiagnostic(
            name="log_evidence_estimate", value=run.log_evidence, unit="log likelihood in declared flow units"
        ),
        *_weight_diagnostics(run.moments),
        *_covariance_diagnostics(run.moments, model.coordinates),
    )
    settings: dict[str, object] = {
        "schema_version": schema,
        "estimator": _text(v["estimator"], name="estimator"),
        "source": model.source,
        "source_format": _text(v["source_format"], name="source_format"),
        "source_classification": model.source_classification,
        "year_definition": model.series.year_definition,
        "discharge_unit": model.series.discharge_unit,
        "reference_discharge": model.reference_discharge,
        "prior": _json(v["prior"]),
        "proposal": _json(prop),
        "sampling": _json(v["sampling"]),
        "outputs": v["outputs"],
        "precision_status": "not_assessed",
        **_replay_settings(run.particles),
    }
    if isinstance(model, ClassifiedFixedScaleShapePosterior):
        settings["fixed_log_scale"] = model.fixed_log_scale
        settings["fixed_location"] = model.fixed_location
    elif isinstance(model, ClassifiedFixedLocationShapePosterior | ClassifiedFixedLocationGPShapePosterior):
        settings["fixed_location"] = model.fixed_location
    elif schema == GP_SHAPE_SCHEMA:
        settings["fixed_location"] = None
    return apply_discharge_advisories(
        replace(result, diagnostics=diag),
        settings,
        exact_annual_discharges(model.series.annual),
        threshold=warning_threshold,
    )


def _additional_model(data: bytes, v: dict[str, object], *, measured: bool = False) -> ClassifiedAdditionalPosterior:
    estimator = _text(v["estimator"], name="estimator")
    families = {
        "gumbel_bayesian": PosteriorFamily.GUMBEL,
        "gp_annual_maxima_bayesian": PosteriorFamily.GP,
        "gp_free_location_annual_maxima_bayesian": PosteriorFamily.GP,
    }
    if estimator not in families:
        msg = "expected an admitted Gumbel or GP annual-maximum estimator"
        raise ValueError(msg)
    family = families[estimator]
    unit = _text(v["discharge_unit"], name="discharge unit")
    if unit in {"years", "probability"}:
        msg = "discharge_unit must name a physical flow unit"
        raise ValueError(msg)
    year = _text(v["year_definition"], name="year definition")
    if v["source_format"] == "classified_systematic_csv":
        series = ObservationSeries(
            discharge_unit=unit, year_definition=year, annual=_classified_rows(data, retain_excluded_value=True)
        )
    elif v["source_format"] == "year_ams_csv":
        series = exact_family_series(data, unit, year)
    else:
        msg = "unsupported annual-maximum Bayesian source format"
        raise ValueError(msg)
    model_type: type[ClassifiedAdditionalPosterior] = (
        MeasuredAdditionalSource if measured else ClassifiedAdditionalPosterior
    )
    if estimator == "gp_free_location_annual_maxima_bayesian":
        coordinates = GP_FREE_LOCATION_COORDINATES
        model_type = ClassifiedFreeLocationGPPosterior
    else:
        coordinates = GUMBEL_COORDINATES if family == PosteriorFamily.GUMBEL else GP_COORDINATES
    return model_type(
        family=family,
        series=series,
        source=_text(v["source"], name="source"),
        source_classification=_text(v["source_classification"], name="source_classification"),
        source_sha256=sha256(data).hexdigest(),
        reference_discharge=_optional_number(v["reference_discharge"], name="reference discharge"),
        fixed_location=_optional_number(v["fixed_location"], name="fixed location"),
        fixed_shape=_optional_number(v["fixed_shape"], name="fixed EVT shape"),
        prior=_prior(v["prior"], coordinates, family_label=family.value),
    )


def _additional_quantiles(
    model: ClassifiedAdditionalPosterior, outputs: OutputSettings, particles: ImportanceParticles
) -> tuple[QuantileOutputs, ...]:
    gumbel = model.family == PosteriorFamily.GUMBEL
    return tuple(
        quantile_outputs(
            particles,
            p,
            model.kernel,
            interval_mass=outputs.interval_mass,
            direct_upper_tail=True,
            log_undefined_reason="the population assigns positive mass to nonpositive Gumbel design quantiles"
            if gumbel
            else None,
        )
        for p in outputs.probabilities
    )


def _additional_probabilities(
    model: ClassifiedAdditionalPosterior | ClassifiedFixedLocationGPShapePosterior,
    outputs: OutputSettings,
    particles: ImportanceParticles,
) -> tuple[ProbabilityOutputs, ...]:
    result: list[ProbabilityOutputs] = []
    for q in outputs.discharges:
        if model.fixed_location is not None and q <= model.fixed_location:
            # Exact support identity, not a rounded sum of normalized weights.
            result.append(
                ProbabilityOutputs(
                    discharge=q,
                    expected_non_exceedance=0.0,
                    expected_aep=1.0,
                    return_period=1.0,
                    return_period_limits=(1.0, 1.0),
                    interval_mass=outputs.interval_mass,
                    zero_survival_weight=0.0,
                )
            )
            continue
        item = probability_outputs(particles, q, model.kernel, interval_mass=outputs.interval_mass)
        if item.expected_aep == 0.0 or item.expected_non_exceedance == 0.0:
            msg = "sampled mixture cannot resolve a mathematically positive expected tail"
            raise ValueError(msg)
        result.append(item)
    return tuple(result)


def _additional_inputs(
    data: bytes, v: dict[str, object]
) -> tuple[ClassifiedAdditionalPosterior, ExposureSource | None]:
    fields = (_FIELDS - {"fixed_log_sd"}) | {"fixed_location", "fixed_shape"}
    if v["schema_version"] == ADDITIONAL_SCHEMA:
        return _additional_model(data, _object(v, fields, name="Gumbel/GP Bayesian settings")), None

    fields = (fields - {"source", "source_classification", "discharge_unit", "year_definition"}) | {"source_sha256"}
    _object(v, fields, name="classified Gumbel/GP exposure settings")
    families = {
        "classified_exposure_gumbel_bayesian": PosteriorFamily.GUMBEL,
        "classified_exposure_gp_annual_maxima_bayesian": PosteriorFamily.GP,
    }
    estimator = _text(v["estimator"], name="estimator")
    if estimator not in families or v["source_format"] != EXPOSURE_SOURCE_FORMAT:
        msg = "explicit Gumbel or fixed-location GP estimator and classified exposure JSON are required"
        raise ValueError(msg)
    family = families[estimator]
    gumbel = family == PosteriorFamily.GUMBEL
    source = parse_exposure_source(data, _text(v["source_sha256"], name="source_sha256"), unbounded_left=gumbel)
    return _additional_exposure_model(source, v, family, ClassifiedAdditionalExposurePosterior), source


_AdditionalExposure = TypeVar(
    "_AdditionalExposure", ClassifiedAdditionalExposurePosterior, MeasuredAdditionalExposureSource
)


def _additional_exposure_model(
    source: ExposureSource, v: dict[str, object], family: PosteriorFamily, binding: type[_AdditionalExposure]
) -> _AdditionalExposure:
    evidence = source.evidence
    gumbel = family == PosteriorFamily.GUMBEL
    return binding(
        evidence=evidence,
        family=family,
        series=evidence.series,
        source=evidence.source,
        source_sha256=evidence.source_sha256,
        source_classification=evidence.source_classification,
        reference_discharge=_optional_number(v["reference_discharge"], name="reference discharge"),
        fixed_location=_optional_number(v["fixed_location"], name="fixed location"),
        fixed_shape=_optional_number(v["fixed_shape"], name="fixed EVT shape"),
        prior=_prior(v["prior"], GUMBEL_COORDINATES if gumbel else GP_COORDINATES, family_label=family.value),
    )


def _additional_warnings(model: ClassifiedAdditionalPosterior, *, exposure: bool) -> list[str]:
    warnings = [
        "Output-specific integration precision is unassessed. Posterior SDs describe parameter uncertainty.",
        "The supplied Gaussian prior is the proposal (gamma=1); no native optimized proposal is inferred.",
    ]
    if exposure:
        warnings.extend(
            (
                "Explicit classified exposure. Units, year definition and physical classification are caller assertions.",
                "Unmeasured exceedances are counts. Missing and excluded observations supply no likelihood.",
            )
        )
    if model.family == PosteriorFamily.GP:
        warnings.append(
            "GP fitted directly to annual maxima with classified exposure. No POT event selection or annualization."
            if exposure
            else "GP fitted directly to systematic annual maxima; no POT event selection, event rate or annualization."
        )
        if isinstance(model, ClassifiedFreeLocationGPPosterior):
            warnings.append(
                f"GP EVT xi={model.fixed_shape} is fixed; location and scale are estimated in natural-log coordinates."
            )
            warnings.append(
                "Expected-parameter quantiles exponentiate the posterior mean log-location and mean log-scale."
            )
            if not model.predictive_moment_exists(1):
                warnings.append(
                    "The raw posterior predictive mean and variance diverge; interior quantiles remain finite."
                )
            elif not model.predictive_moment_exists(2):
                warnings.append("The raw posterior predictive variance diverges; interior quantiles remain finite.")
        else:
            warnings.append(f"GP location {model.fixed_location} and EVT xi {model.fixed_shape} are fixed assumptions.")

            if exposure and model.fixed_shape is not None:
                if model.fixed_shape >= 1:
                    warnings.append(
                        "The raw posterior predictive mean and variance diverge. Interior quantiles remain finite."
                    )
                elif model.fixed_shape >= 0.5:
                    warnings.append("The raw posterior predictive variance diverges. Interior quantiles remain finite.")
    return warnings


def _calculate_additional(
    data: bytes,
    raw_settings: bytes,
    values: dict[str, object],
    *,
    frequency_report: bool = False,
    warning_threshold: float | None = None,
) -> tuple[AnalysisResult, dict[str, object]]:
    model, exposure = _additional_inputs(data, values)
    prop = _object(values["proposal"], frozenset({"law", "gamma"}), name="additional family proposal")
    if prop["law"] != "supplied_prior" or _number(prop["gamma"], name="proposal gamma") != 1.0:
        msg = "this binding requires the explicitly supplied prior proposal with gamma=1"
        raise ValueError(msg)
    if _object(values["precision"], frozenset({"mode"}), name="precision")["mode"] != "not_assessed":
        msg = "Gumbel/GP output precision must be not_assessed"
        raise ValueError(msg)
    outputs = _outputs(values["outputs"])
    if frequency_report and exposure is not None:
        exposure.for_additional_plot(model.fixed_location)
        if not outputs.probabilities:
            msg = "Gumbel/GP exposure plots require a requested design quantile"
            raise ValueError(msg)
    run = execute_additional_posterior(
        model, sampling=_sampling(values["sampling"]), settings_sha256=sha256(raw_settings).hexdigest()
    )
    result = wp06_output_analysis_result(
        provenance=run.particles.provenance,
        parameters=run.moments.parameters,
        discharge_unit=model.series.discharge_unit,
        quantiles=_additional_quantiles(model, outputs, run.particles),
        probabilities=_additional_probabilities(model, outputs, run.particles),
        warnings=_additional_warnings(model, exposure=exposure is not None),
    )
    diag = (
        *_weight_diagnostics(run.moments),
        *_covariance_diagnostics(run.moments, model.coordinates),
    )
    settings: dict[str, object] = {
        "schema_version": values["schema_version"],
        "estimator": _text(values["estimator"], name="estimator"),
        "source": model.source,
        "source_format": _text(values["source_format"], name="source format"),
        "source_classification": model.source_classification,
        "year_definition": model.series.year_definition,
        "discharge_unit": model.series.discharge_unit,
        "reference_discharge": model.reference_discharge,
        "fixed_location": model.fixed_location,
        "fixed_shape": model.fixed_shape,
        "prior": _json(values["prior"]),
        "proposal": _json(prop),
        "sampling": _json(values["sampling"]),
        "outputs": values["outputs"],
        "precision_status": "not_assessed",
        **_replay_settings(run.particles, source_file="source-exposure.json" if exposure else "source-ams.csv"),
    }
    observations = model.series.annual
    if exposure is not None:
        mean = tuple(parameter.mean for parameter in run.moments.parameters)
        evaluation = exposure.evidence.evaluate(model.kernel(mean))
        settings.update(
            source_sha256=model.source_sha256,
            declared_year_count=exposure.declared_year_count,
            informative_year_count=exposure.informative_year_count,
            likelihood_ledger_coordinate=_json(mean),
            likelihood_ledger_coordinate_names=_json(model.coordinates),
            likelihood_ledger_at_posterior_mean_coordinate=_json(_exposure_ledger(exposure, evaluation)),
            posterior_coordinate_covariance=_json(run.moments.covariance),
        )
        observations = tuple(row.annual() for row in exposure.observations)
    return apply_discharge_advisories(
        replace(result, diagnostics=diag),
        settings,
        exact_annual_discharges(observations),
        threshold=warning_threshold,
    )


def _fixed_shape_model(
    data: bytes, v: dict[str, object]
) -> ClassifiedFixedFamilyPosterior | ClassifiedEstimatedScalePosterior:
    families = {"gev_bayesian": PosteriorFamily.GEV, "lp3_bayesian": PosteriorFamily.LP3}
    estimator = _text(v["estimator"], name="estimator")
    if estimator not in families:
        msg = "expected gev_bayesian or lp3_bayesian for fixed-shape inference"
        raise ValueError(msg)
    family = families[estimator]
    unit = _text(v["discharge_unit"], name="discharge unit")
    if unit in {"years", "probability"}:
        msg = "discharge_unit must name a physical flow unit"
        raise ValueError(msg)
    year = _text(v["year_definition"], name="year definition")
    if v["source_format"] == "classified_systematic_csv":
        series = ObservationSeries(
            discharge_unit=unit, year_definition=year, annual=_classified_rows(data, retain_excluded_value=True)
        )
    elif v["source_format"] == "year_ams_csv":
        series = exact_family_series(data, unit, year)
    else:
        msg = "unsupported fixed-shape Bayesian source format"
        raise ValueError(msg)
    fixed_scale = _optional_number(v["fixed_log_scale"], name="fixed log scale")
    coordinates = (GEV_LOCATION, GEV_LOG_SCALE) if family == PosteriorFamily.GEV else (LP3_MEAN, LP3_LOG_SD)
    fixed_location = (
        _number(v["fixed_location"], name="fixed location") if v["schema_version"] == SCALE_ONLY_SCHEMA else None
    )
    if fixed_location is not None:
        if fixed_scale is not None:
            msg = "scale-only family inference requires estimated log-scale, not fixed log-scale"
            raise ValueError(msg)
        coordinates = coordinates[1:]
    elif fixed_scale is not None:
        coordinates = coordinates[:1]
    source = _text(v["source"], name="source")
    classification = _text(v["source_classification"], name="source classification")
    digest = sha256(data).hexdigest()
    reference = _optional_number(v["reference_discharge"], name="reference discharge")
    shape = _number(v["fixed_shape"], name="fixed shape")
    prior = _prior(v["prior"], coordinates, family_label=family.value)
    if fixed_location is not None:
        return ClassifiedFixedLocationPosterior(
            family=family,
            series=series,
            source=source,
            source_classification=classification,
            source_sha256=digest,
            reference_discharge=reference,
            fixed_shape=shape,
            fixed_location=fixed_location,
            prior=prior,
        )
    if fixed_scale is None:
        return ClassifiedEstimatedScalePosterior(
            family=family,
            series=series,
            source=source,
            source_classification=classification,
            source_sha256=digest,
            reference_discharge=reference,
            fixed_shape=shape,
            prior=prior,
        )
    return ClassifiedFixedFamilyPosterior(
        family=family,
        series=series,
        source=source,
        source_classification=classification,
        source_sha256=digest,
        reference_discharge=reference,
        fixed_shape=shape,
        fixed_log_scale=fixed_scale,
        prior=prior,
    )


def _fixed_location_annotations(
    model: ClassifiedFixedFamilyPosterior | ClassifiedEstimatedScalePosterior,
) -> tuple[tuple[str, ...], dict[str, str | int | float | bool | None]]:
    if not isinstance(model, ClassifiedFixedLocationPosterior):
        return (), {}
    name = "GEV location" if model.family == PosteriorFamily.GEV else "LP3 log-flow mean"
    return (
        (f"{name}={model.fixed_location} is a fixed assumption, not an estimated parameter.",),
        {"fixed_location": model.fixed_location},
    )


def _fixed_shape_outputs(
    model: ClassifiedFixedFamilyPosterior | ClassifiedEstimatedScalePosterior,
    particles: ImportanceParticles,
    outputs: OutputSettings,
    reasons: tuple[str | None, ...],
) -> tuple[tuple[ProbabilityOutputs, ...], tuple[QuantileOutputs, ...]]:
    """Use the same family output and representability rules for both source types."""
    is_gev = model.family == PosteriorFamily.GEV
    probabilities = tuple(
        probability_outputs(particles, q, model.kernel, interval_mass=outputs.interval_mass) for q in outputs.discharges
    )
    if any(p.expected_aep == 0.0 or p.expected_non_exceedance == 0.0 for p in probabilities):
        msg = "sampled mixture cannot resolve a mathematically positive expected tail"
        raise ValueError(msg)
    quantiles = tuple(
        quantile_outputs(
            particles,
            p,
            model.kernel,
            interval_mass=outputs.interval_mass,
            mean_undefined_reason=reason,
            direct_upper_tail=True,
            log_undefined_reason="population positivity of GEV design quantiles has not been admitted for log10 moments"
            if is_gev
            else None,
        )
        for p, reason in zip(outputs.probabilities, reasons, strict=True)
    )
    if not is_gev and any(
        q.nonpositive_quantile_weight > 0
        or min(q.at_expected_parameters, q.predictive_quantile, *q.probability_limits) <= 0
        for q in quantiles
    ):
        msg = "positive LP3 design quantile is not representable in raw discharge"
        raise ValueError(msg)
    return probabilities, quantiles


def _calculate_fixed_shape(
    data: bytes,
    raw_settings: bytes,
    values: dict[str, object],
    *,
    warning_threshold: float | None = None,
) -> tuple[AnalysisResult, dict[str, object]]:
    fields = (_FIELDS - {"fixed_log_sd"}) | {"fixed_log_scale", "fixed_shape"}
    scale_only = values.get("schema_version") == SCALE_ONLY_SCHEMA
    v = _object(values, fields | {"fixed_location"} if scale_only else fields, name="fixed-shape Bayesian settings")
    model = _fixed_shape_model(data, v)
    fixed_location_warnings, fixed_location_settings = _fixed_location_annotations(model)
    if _object(v["precision"], frozenset({"mode"}), name="precision")["mode"] != "not_assessed":
        msg = "fixed-shape family output precision must be not_assessed"
        raise ValueError(msg)
    prop = _proposal(v["proposal"], model.coordinates)
    sampling = _sampling(v["sampling"])
    outputs = _outputs(v["outputs"])
    reasons = tuple(
        model.raw_mean_undefined_reason(p) if isinstance(model, ClassifiedEstimatedScalePosterior) else None
        for p in outputs.probabilities
    )
    if isinstance(model, ClassifiedEstimatedScalePosterior):
        estimated = execute_estimated_scale_posterior(
            model, starting_point=prop.start, curvature=prop.controls, sampling=sampling, gamma=prop.gamma
        )
        run, construction = estimated.sampling, estimated.construction
    else:
        fixed = execute_fixed_family_posterior(
            model, starting_point=prop.start, curvature=prop.controls, sampling=sampling, gamma=prop.gamma
        )
        run, construction = fixed.sampling, fixed.construction
    is_gev = model.family == PosteriorFamily.GEV
    fixed_scale = model.fixed_log_scale if isinstance(model, ClassifiedFixedFamilyPosterior) else None
    shape_name = "EVT xi" if is_gev else "log-flow skew"
    warnings = [
        "Independent explicitly configured fixed-shape Bayesian fit; not native Flike-qualified.",
        "Source classification, unit, year definition and prior provenance are caller assertions.",
        "Output-specific integration precision is unassessed. Posterior SDs describe parameter uncertainty.",
        f"{shape_name}={model.fixed_shape} is a fixed assumption, not an estimated parameter.",
        *fixed_location_warnings,
        "Local curvature and global weight gates do not establish coverage or output-specific precision.",
    ]
    if fixed_scale is not None:
        warnings.append(f"Log-scale={fixed_scale} is a fixed assumption, not an estimated parameter.")
    elif not is_gev:
        warnings.append("All positive raw predictive discharge moments diverge under this unbounded log-scale prior.")
    probabilities, quantiles = _fixed_shape_outputs(model, run.particles, outputs, reasons)
    result = wp06_output_analysis_result(
        provenance=replace(
            run.particles.provenance, method_id="quantile-estimands", settings_sha256=sha256(raw_settings).hexdigest()
        ),
        parameters=run.moments.parameters,
        discharge_unit=model.series.discharge_unit,
        quantiles=quantiles,
        probabilities=probabilities,
        warnings=warnings,
    )
    diagnostics = (
        *_sampling_diagnostics(run.moments, sampling.draw_count),
        RunDiagnostic(name="local_scaled_gradient_norm", value=construction.scaled_gradient_norm, unit="dimensionless"),
        RunDiagnostic(name="local_scaled_condition", value=construction.scaled_condition, unit="dimensionless"),
        *_covariance_diagnostics(run.moments, model.coordinates),
    )
    settings: dict[str, object] = {
        "schema_version": SCALE_ONLY_SCHEMA if scale_only else FIXED_SHAPE_SCHEMA,
        **fixed_location_settings,
        "estimator": _text(v["estimator"], name="estimator"),
        "source": model.source,
        "source_format": _text(v["source_format"], name="source format"),
        "source_classification": model.source_classification,
        "year_definition": model.series.year_definition,
        "discharge_unit": model.series.discharge_unit,
        "reference_discharge": model.reference_discharge,
        "fixed_shape": model.fixed_shape,
        "fixed_log_scale": fixed_scale,
        "prior": _json(v["prior"]),
        "proposal": _json(v["proposal"]),
        "proposal_algorithm": construction.algorithm,
        "proposal_scipy_version": construction.scipy_version,
        "proposal_means": _json(construction.proposal.means),
        "proposal_covariance": _json(construction.proposal.covariance),
        "sampling": _json(v["sampling"]),
        "outputs": v["outputs"],
        "observation_counts": _json(
            {kind.value: sum(row.kind == kind for row in model.series.annual) for kind in ObservationKind}
        ),
        "precision_status": "not_assessed",
        **_replay_settings(run.particles),
    }
    return apply_discharge_advisories(
        replace(result, diagnostics=diagnostics),
        settings,
        exact_annual_discharges(model.series.annual),
        threshold=warning_threshold,
    )


def _exposure_proposal(
    raw: object, coordinates: tuple[str, ...], *, name: str = "exposure proposal", family_label: str = "lognormal"
) -> ExplicitNormalProposal:
    v = _object(raw, frozenset({"source", "coordinates", "means", "covariance"}), name=name)
    names = tuple(_text(item, name="proposal coordinate") for item in _items(v["coordinates"], name="coordinates"))
    if names != coordinates:
        msg = f"{name} must use the exact ordered free {family_label} coordinates"
        raise ValueError(msg)
    return ExplicitNormalProposal(
        coordinates=names,
        means=_vector(v["means"], name="proposal means"),
        covariance=tuple(
            _vector(row, name="proposal covariance row")
            for row in _items(v["covariance"], name="proposal covariance", maximum=2)
        ),
        source=_text(v["source"], name="proposal source"),
    )


def _exposure_ledger(source: ExposureSource, evaluation: LikelihoodResult) -> list[dict[str, object]]:
    return [
        {
            "source_id": identity,
            "term": term.source,
            "included": term.included,
            "log_value": term.log_value if isfinite(term.log_value) else str(term.log_value),
        }
        for identity, term in zip(source.term_identities, evaluation.terms, strict=True)
    ]


def _calculate_exposure(
    raw_source: bytes,
    raw_settings: bytes,
    values: dict[str, object],
    *,
    frequency_report: bool = False,
    warning_threshold: float | None = None,
) -> tuple[AnalysisResult, dict[str, object]]:
    marked = values.get("schema_version") == MARKED_HISTORY_SCHEMA
    v = _object(
        values,
        frozenset(
            {
                "schema_version",
                "estimator",
                "source_format",
                "source_sha256",
                "reference_discharge",
                "fixed_log_sd",
                "prior",
                "proposal",
                "sampling",
                "outputs",
                "precision",
                *({"reporting"} if marked else set()),
            }
        ),
        name="classified exposure settings",
    )
    estimator = MARKED_ESTIMATOR if marked else EXPOSURE_ESTIMATOR
    source_format = MARKED_FORMAT if marked else EXPOSURE_SOURCE_FORMAT
    if v["estimator"] != estimator or v["source_format"] != source_format or v["precision"] is not None:
        msg = "explicit classified exposure settings and null (unassessed) precision are required"
        raise ValueError(msg)
    digest = _text(v["source_sha256"], name="source_sha256")
    source = (
        parse_marked_source(raw_source, digest, v["reporting"]) if marked else parse_exposure_source(raw_source, digest)
    )
    if frequency_report and source.positions is None and not source.censor_rank_bounds:
        msg = (
            "frequency report requires an explicitly admitted threshold exposure declaration or systematic censor ranks"
        )
        raise ValueError(msg)
    fixed = _optional_number(v["fixed_log_sd"], name="fixed_log_sd")
    coordinates = (MEAN_COORDINATE,) if fixed is not None else (MEAN_COORDINATE, LOG_SD_COORDINATE)
    reference = _number(v["reference_discharge"], name="reference_discharge")
    prior, regional = _lognormal_prior(
        v, coordinates=coordinates, reference=reference, unit=source.evidence.series.discharge_unit
    )
    model = ClassifiedExposureLognormalPosterior(
        evidence=source.evidence,
        reference_discharge=reference,
        fixed_log_sd=fixed,
        prior=prior,
        regional_evidence=regional,
    )
    proposal = _exposure_proposal(v["proposal"], model.coordinates)
    sampling = _sampling(v["sampling"])
    outputs = _outputs(v["outputs"])
    run = execute_exposure_lognormal_posterior(
        model, proposal=proposal, sampling=sampling, settings_sha256=sha256(raw_settings).hexdigest()
    )
    scale_label = "fixed-log-SD" if fixed is not None else "estimated-log-SD"
    result = wp06_output_analysis_result(
        provenance=replace(run.particles.provenance, method_id="quantile-estimands"),
        parameters=run.moments.parameters,
        discharge_unit=model.evidence.series.discharge_unit,
        quantiles=tuple(
            quantile_outputs(
                run.particles,
                p,
                model.kernel,
                interval_mass=outputs.interval_mass,
                mean_undefined_reason=(
                    "upper design-flood mean diverges for the full Gaussian estimated-log-SD model"
                    if fixed is None and p > 0.5
                    else None
                ),
            )
            for p in outputs.probabilities
        ),
        probabilities=tuple(
            probability_outputs(run.particles, q, model.kernel, interval_mass=outputs.interval_mass)
            for q in outputs.discharges
        ),
        warnings=(
            f"Independent {scale_label} classified exposure fit; not native Flike-qualified.",
            "Source bytes and declared hash agree; physical classification, units and year definition remain caller assertions.",
            "Missing and excluded observations are retained, not counted as threshold non-events.",
            "Unmeasured exceedances are exchangeable counts, not fabricated yearly peak magnitudes.",
            *(
                ("The caller asserts that no local exposure contributed to the disjoint regional training data.",)
                if regional is not None
                else ()
            ),
            *(
                (
                    "All monitored exceedances are detected. Undated peaks are integrated over eligible years under supplied independent reporting probabilities. No dates were assigned.",
                )
                if marked
                else ()
            ),
            *(
                ("All positive raw predictive discharge moments diverge under the unbounded Gaussian log-SD prior.",)
                if fixed is None
                else ()
            ),
            "Monte Carlo precision: not_assessed; global weight gates are not output-specific precision acceptance.",
        ),
    )
    mean = tuple(parameter.mean for parameter in run.moments.parameters)
    evaluation = model.evaluate(mean)
    ledger = _exposure_ledger(source, evaluation)
    settings: dict[str, object] = {
        "schema_version": v["schema_version"],
        "estimator": estimator,
        "source": model.evidence.source,
        "source_format": source_format,
        "source_classification": model.evidence.source_classification,
        "source_sha256": model.evidence.source_sha256,
        "year_definition": model.evidence.series.year_definition,
        "discharge_unit": model.evidence.series.discharge_unit,
        "reference_discharge": model.reference_discharge,
        "fixed_log_sd": model.fixed_log_sd,
        "prior_source": model.prior.source,
        "prior_coordinates": _json(model.coordinates),
        "prior_means": _json(model.prior.means),
        "prior_covariance": _json(model.prior.covariance),
        "proposal_source": proposal.source,
        "proposal_means": _json(proposal.means),
        "proposal_covariance": _json(proposal.covariance),
        "sampling_draw_count": sampling.draw_count,
        "sampling_seed": sampling.random_seed,
        "minimum_effective_size": sampling.minimum_effective_size,
        "maximum_single_weight": sampling.maximum_single_weight,
        "outputs": _normalized_report_outputs(outputs),
        "declared_year_count": source.declared_year_count,
        "informative_year_count": source.informative_year_count,
        "likelihood_ledger_coordinate": mean[0] if fixed is not None else _json(mean),
        "likelihood_ledger_at_posterior_mean_coordinate": _json(ledger),
        "single_threshold_plot_admitted": regional is None and source.positions is not None and not source.risk_sets,
        **({"multiple_threshold_plot_admitted": True} if regional is None and source.risk_sets else {}),
        **({"systematic_censor_rank_plot_admitted": True} if regional is None and source.censor_rank_bounds else {}),
        **(source.report_fields if isinstance(source, MarkedSource) else {}),
        "precision_status": "not_assessed",
        **_replay_settings(run.particles, source_file="source-exposure.json"),
    }
    if regional is not None:
        settings["prior_mode"] = LegacyPriorMode.REGIONAL.value
        settings["regional_prior_source"] = _json(v["prior"])
    if fixed is None:
        settings["likelihood_ledger_coordinate_names"] = _json(model.coordinates)
        settings["posterior_coordinate_covariance"] = _json(run.moments.covariance)
    return apply_discharge_advisories(
        replace(result, diagnostics=_sampling_diagnostics(run.moments, sampling.draw_count)),
        settings,
        (
            *exact_annual_discharges(row.annual() for row in source.observations),
            *(source.undated if isinstance(source, MarkedSource) else ()),
        ),
        threshold=warning_threshold,
    )


def _family_exposure_model(
    source: ExposureSource, v: dict[str, object], family: PosteriorFamily
) -> ClassifiedExposureFamilyPosterior:
    coordinates = (GEV_LOCATION, GEV_LOG_SCALE) if family == PosteriorFamily.GEV else (LP3_MEAN, LP3_LOG_SD)
    return ClassifiedExposureFamilyPosterior.from_evidence(
        source.evidence,
        family=family,
        fixed_shape=_number(v["fixed_shape"], name="fixed_shape"),
        reference_discharge=_optional_number(v["reference_discharge"], name="reference_discharge"),
        prior=_prior(v["prior"], coordinates, family_label=family.value),
    )


def _calculate_family_exposure(
    raw_source: bytes,
    raw_settings: bytes,
    values: dict[str, object],
    *,
    frequency_report: bool = False,
    warning_threshold: float | None = None,
) -> tuple[AnalysisResult, dict[str, object]]:
    v = _object(
        values,
        frozenset(
            {
                "schema_version",
                "estimator",
                "source_format",
                "source_sha256",
                "reference_discharge",
                "fixed_shape",
                "prior",
                "proposal",
                "sampling",
                "outputs",
                "precision",
            }
        ),
        name="classified family exposure settings",
    )
    families = {
        "classified_exposure_gev_bayesian": PosteriorFamily.GEV,
        "classified_exposure_lp3_bayesian": PosteriorFamily.LP3,
    }
    estimator = _text(v["estimator"], name="estimator")
    if estimator not in families or v["source_format"] != EXPOSURE_SOURCE_FORMAT or v["precision"] is not None:
        msg = "explicit fixed-shape GEV/LP3 classified exposure and null (unassessed) precision are required"
        raise ValueError(msg)
    family = families[estimator]
    is_gev = family == PosteriorFamily.GEV
    source = parse_exposure_source(raw_source, _text(v["source_sha256"], name="source_sha256"), unbounded_left=is_gev)
    if frequency_report:
        source.require_family_plot()
    model = _family_exposure_model(source, v, family)
    proposal = _exposure_proposal(v["proposal"], model.coordinates, family_label=family.value)
    sampling = _sampling(v["sampling"])
    outputs = _outputs(v["outputs"])
    if frequency_report and not outputs.probabilities:
        msg = "GEV/LP3 exposure plots require a requested design quantile"
        raise ValueError(msg)
    reasons = tuple(model.raw_mean_undefined_reason(p) for p in outputs.probabilities)
    run = execute_exposure_family_posterior(
        model, proposal=proposal, sampling=sampling, settings_sha256=sha256(raw_settings).hexdigest()
    )
    probabilities, quantiles = _fixed_shape_outputs(model, run.particles, outputs, reasons)
    shape_name = "EVT xi" if is_gev else "log-flow skew"
    warnings = [
        f"Independent fixed-shape {family.value.upper()} classified exposure fit; not native Flike-qualified.",
        "Source bytes and declared hash agree; physical classification, units and year definition remain caller assertions.",
        f"{shape_name}={model.fixed_shape} is a fixed assumption, not an estimated parameter.",
        "Missing and excluded observations are retained, not counted as threshold non-events.",
        "Unmeasured exceedances are exchangeable counts, not fabricated yearly peak magnitudes.",
        "Monte Carlo precision: not_assessed; global weight gates are not output-specific precision acceptance.",
    ]
    if not is_gev:
        warnings.append("All positive raw predictive discharge moments diverge under this unbounded log-scale prior.")
    elif model.fixed_shape > 0:
        warnings.append("GEV predictive absolute moments of order h diverge when h * fixed EVT xi >= 1.")
    result = wp06_output_analysis_result(
        provenance=replace(run.particles.provenance, method_id="quantile-estimands"),
        parameters=run.moments.parameters,
        discharge_unit=model.series.discharge_unit,
        quantiles=quantiles,
        probabilities=probabilities,
        warnings=warnings,
    )
    mean = tuple(parameter.mean for parameter in run.moments.parameters)
    ledger = _exposure_ledger(source, model.evaluate(mean))
    settings: dict[str, object] = {
        "schema_version": EXPOSURE_FAMILY_SCHEMA,
        "estimator": estimator,
        "source": model.source,
        "source_format": EXPOSURE_SOURCE_FORMAT,
        "source_classification": model.source_classification,
        "source_sha256": model.source_sha256,
        "year_definition": model.series.year_definition,
        "discharge_unit": model.series.discharge_unit,
        "reference_discharge": model.reference_discharge,
        "fixed_shape": model.fixed_shape,
        "fixed_log_scale": None,
        "prior_source": model.prior.source,
        "prior_coordinates": _json(model.coordinates),
        "prior_means": _json(model.prior.means),
        "prior_covariance": _json(model.prior.covariance),
        "proposal_source": proposal.source,
        "proposal_means": _json(proposal.means),
        "proposal_covariance": _json(proposal.covariance),
        "sampling_draw_count": sampling.draw_count,
        "sampling_seed": sampling.random_seed,
        "minimum_effective_size": sampling.minimum_effective_size,
        "maximum_single_weight": sampling.maximum_single_weight,
        "outputs": _normalized_report_outputs(outputs),
        "declared_year_count": source.declared_year_count,
        "informative_year_count": source.informative_year_count,
        "likelihood_ledger_coordinate": _json(mean),
        "likelihood_ledger_coordinate_names": _json(model.coordinates),
        "likelihood_ledger_at_posterior_mean_coordinate": _json(ledger),
        "posterior_coordinate_covariance": _json(run.moments.covariance),
        "single_threshold_plot_admitted": source.has_historical_positions and not source.risk_sets,
        **({"multiple_threshold_plot_admitted": True} if source.has_historical_positions and source.risk_sets else {}),
        **({"systematic_censor_rank_plot_admitted": True} if source.censor_rank_bounds else {}),
        "precision_status": "not_assessed",
        **_replay_settings(run.particles, source_file="source-exposure.json"),
    }
    return apply_discharge_advisories(
        replace(result, diagnostics=_sampling_diagnostics(run.moments, sampling.draw_count)),
        settings,
        exact_annual_discharges(row.annual() for row in source.observations),
        threshold=warning_threshold,
    )


def _rating_membership(raw: object) -> RatingEpochMembership:
    v = _object(raw, frozenset({"identifier", "source_record", "years"}), name="rating epoch")
    return RatingEpochMembership(
        identifier=_text(v["identifier"], name="epoch identifier"),
        source_record=_text(v["source_record"], name="epoch source record"),
        years=tuple(_integer(year, name="epoch year") for year in _items(v["years"], name="years", maximum=10000)),
    )


def _rating_offset(raw: object) -> tuple[str, float]:
    v = _object(raw, frozenset({"epoch", "log_error"}), name="rating offset")
    return _text(v["epoch"], name="offset epoch"), _number(v["log_error"], name="natural-log rating error")


def _rating_scenario(raw: object) -> tuple[str, JointRatingScenario]:
    v = _object(raw, frozenset({"identifier", "weight", "offsets"}), name="joint rating scenario")
    return (
        _text(v["identifier"], name="scenario identifier"),
        JointRatingScenario(
            weight=_number(v["weight"], name="scenario weight"),
            log_error_by_epoch=tuple(_rating_offset(item) for item in _items(v["offsets"], name="scenario offsets")),
        ),
    )


class _SystematicRatingSettings(TypedDict):
    measurement_law: str
    membership: tuple[RatingEpochMembership, ...]
    scenario_source: str
    scenario_sha256: str
    scenario_ids: tuple[str, ...]
    scenarios: tuple[JointRatingScenario, ...]


def _rating_model(
    data: bytes, v: dict[str, object]
) -> SharedRatingLognormalPosterior | SharedRatingFamilyPosterior | SharedRatingAdditionalPosterior:
    if v["schema_version"] == SHARED_RATING_SCHEMA and v["estimator"] != "shared_rating_lognormal_bayesian":
        msg = "explicit shared_rating_lognormal_bayesian estimator is required"
        raise ValueError(msg)
    if v["source_sha256"] != sha256(data).hexdigest():
        msg = "shared-rating source SHA-256 does not match the supplied annual record bytes"
        raise ValueError(msg)
    rating = _object(
        v["rating"], frozenset({"measurement_law", "scenario_source", "epochs", "scenarios"}), name="rating settings"
    )
    if rating["measurement_law"] != MEASUREMENT_LAW:
        msg = "unsupported rating measurement law"
        raise ValueError(msg)
    named = tuple(_rating_scenario(item) for item in _items(rating["scenarios"], name="joint scenarios"))
    settings = _SystematicRatingSettings(
        measurement_law=MEASUREMENT_LAW,
        membership=tuple(_rating_membership(item) for item in _items(rating["epochs"], name="rating epochs")),
        scenario_source=_text(rating["scenario_source"], name="scenario source"),
        scenario_sha256=sha256(_json(rating).encode("utf-8")).hexdigest(),
        scenario_ids=tuple(identifier for identifier, _ in named),
        scenarios=tuple(scenario for _, scenario in named),
    )
    if v["schema_version"] == ADDITIONAL_RATING_SCHEMA:
        estimator = _text(v["estimator"], name="estimator")
        if estimator not in ("shared_rating_gumbel_bayesian", "shared_rating_gp_annual_maxima_bayesian"):
            msg = "expected shared_rating_gumbel_bayesian or shared_rating_gp_annual_maxima_bayesian"
            raise ValueError(msg)
        measured = _additional_model(data, {**v, "estimator": estimator.removeprefix("shared_rating_")}, measured=True)
        if not isinstance(measured, MeasuredAdditionalSource):
            msg = "expected a measured systematic Gumbel or fixed-location GP model"
            raise ValueError(msg)
        return SharedRatingAdditionalPosterior(annual_model=measured, **settings)
    if v["schema_version"] == FAMILY_RATING_SCHEMA:
        estimator = _text(v["estimator"], name="estimator")
        if (
            estimator not in ("shared_rating_gev_bayesian", "shared_rating_lp3_bayesian")
            or v["fixed_log_scale"] is not None
        ):
            msg = "family rating requires shared_rating_gev_bayesian or shared_rating_lp3_bayesian and null fixed_log_scale"
            raise ValueError(msg)
        annual = _fixed_shape_model(data, {**v, "estimator": estimator.removeprefix("shared_rating_")})
        if not isinstance(annual, ClassifiedEstimatedScalePosterior):
            msg = "family rating requires estimated scale"
            raise ValueError(msg)
        return SharedRatingFamilyPosterior(annual_model=annual, **settings)
    return SharedRatingLognormalPosterior(annual_model=_model(data, v), **settings)


def _rating_proposal(raw: object, coordinates: tuple[str, ...]) -> ExplicitNormalProposal:
    v = _object(raw, frozenset({"law", "source", "coordinates", "means", "covariance"}), name="shared rating proposal")
    named = tuple(_text(item, name="proposal coordinate") for item in _items(v["coordinates"], name="coordinates"))
    if v["law"] != "normal" or named != coordinates:
        msg = "shared rating proposal requires a Normal law in the exact ordered free coordinates"
        raise ValueError(msg)
    return ExplicitNormalProposal(
        coordinates=named,
        means=_vector(v["means"], name="proposal means"),
        covariance=tuple(
            _vector(item, name="proposal covariance row") for item in _items(v["covariance"], name="covariance")
        ),
        source=_text(v["source"], name="proposal source"),
    )


def _family_rating_warnings(family: ClassifiedEstimatedScalePosterior) -> list[str]:
    warnings: list[str] = []
    if family.family == PosteriorFamily.GEV:
        warnings.append(f"EVT xi={family.fixed_shape} is fixed. GEV discharge can be nonpositive.")
        warnings.append("GEV predictive absolute moments of order h diverge when h * fixed EVT xi >= 1.")
    else:
        warnings.append(f"Log-flow skew={family.fixed_shape} is fixed.")
        warnings.append("All positive raw predictive discharge moments diverge under this unbounded log-scale prior.")
    return warnings


def _additional_rating_warnings(annual: MeasuredAdditionalSource) -> list[str]:
    shape = annual.fixed_shape
    if shape is None:
        return ["Gumbel discharge can be nonpositive. Log-design moments are undefined."]
    warnings = [
        f"Annual-maximum GP with fixed true location {annual.fixed_location} and EVT xi {shape}. No POT conversion."
    ]
    if shape >= 1.0:
        warnings.append("The raw posterior predictive mean and variance diverge. Interior quantiles remain finite.")
    elif shape >= 0.5:
        warnings.append("The raw posterior predictive variance diverges. Interior quantiles remain finite.")
    return warnings


def _calculate_shared_rating(
    data: bytes,
    raw_settings: bytes,
    values: dict[str, object],
    *,
    warning_threshold: float | None = None,
) -> tuple[AnalysisResult, dict[str, object]]:
    fields = _FIELDS | {"source_sha256", "rating"}
    if values.get("schema_version") == FAMILY_RATING_SCHEMA:
        fields = (fields - {"fixed_log_sd"}) | {"fixed_shape", "fixed_log_scale"}
    if values.get("schema_version") == ADDITIONAL_RATING_SCHEMA:
        fields = (fields - {"fixed_log_sd"}) | {"fixed_shape", "fixed_location"}
    v = _object(values, fields, name="shared rating Bayesian settings")
    model = _rating_model(data, v)
    if _object(v["precision"], frozenset({"mode"}), name="precision")["mode"] != "not_assessed":
        msg = "shared rating output precision must be not_assessed"
        raise ValueError(msg)
    outputs = _outputs(v["outputs"])
    proposal = _rating_proposal(v["proposal"], model.coordinates)
    sampling = _sampling(v["sampling"])
    run = execute_shared_rating_posterior(
        model, proposal=proposal, sampling=sampling, settings_sha256=sha256(raw_settings).hexdigest()
    )
    annual = model.annual_model
    assumptions: dict[str, object]
    warnings: list[str] = []
    if isinstance(model, SharedRatingAdditionalPosterior):
        additional = model.annual_model
        quantiles = _additional_quantiles(additional, outputs, run.particles)
        probabilities = _additional_probabilities(additional, outputs, run.particles)
        assumptions = {"fixed_location": additional.fixed_location, "fixed_shape": additional.fixed_shape}
        warnings.extend(_additional_rating_warnings(additional))
    elif isinstance(model, SharedRatingFamilyPosterior):
        family = model.annual_model
        reasons = tuple(family.raw_mean_undefined_reason(p) for p in outputs.probabilities)
        probabilities, quantiles = _fixed_shape_outputs(family, run.particles, outputs, reasons)
        assumptions = {"fixed_shape": family.fixed_shape, "fixed_log_scale": None}
        warnings.extend(_family_rating_warnings(family))
    else:
        assumptions = {"fixed_log_sd": model.annual_model.fixed_log_sd}
        quantiles = tuple(
            quantile_outputs(
                run.particles,
                p,
                model.kernel,
                interval_mass=outputs.interval_mass,
                mean_undefined_reason=(
                    "upper design-flood mean diverges for the full Gaussian estimated-log-SD shared-rating model"
                    if model.annual_model.fixed_log_sd is None and p > 0.5
                    else None
                ),
            )
            for p in outputs.probabilities
        )
        probabilities = tuple(
            probability_outputs(run.particles, q, model.kernel, interval_mass=outputs.interval_mass)
            for q in outputs.discharges
        )
    result = wp06_output_analysis_result(
        provenance=run.particles.provenance,
        parameters=run.moments.parameters,
        discharge_unit=annual.series.discharge_unit,
        quantiles=quantiles,
        probabilities=probabilities,
        warnings=(
            *warnings,
            "Independent explicit shared log-multiplicative epoch measurement model, not native Flike-qualified.",
            "Joint scenario weights are caller declarations, not a calibrated rating-error distribution.",
            "Annual source bytes are hash-verified; source classifications and scenario provenance are caller assertions.",
            "All flood-frequency outputs refer to unshifted true discharge, not measured discharge.",
            "Output-specific numerical precision is not assessed; global weight gates are not precision certificates.",
        ),
    )
    diagnostics = (
        *_sampling_diagnostics(run.moments, sampling.draw_count),
        *(
            RunDiagnostic(name=f"approximate_parameter_mean_mcse_{coordinate}", value=mcse, unit="source coordinate")
            for coordinate, mcse in zip(model.coordinates, run.approximate_mean_mcse, strict=True)
        ),
    )
    settings: dict[str, object] = {
        "schema_version": v["schema_version"],
        "estimator": v["estimator"],
        "source_format": _text(v["source_format"], name="source format"),
        "source": annual.source,
        "source_sha256": annual.source_sha256,
        "source_classification": annual.source_classification,
        "discharge_unit": annual.series.discharge_unit,
        "year_definition": annual.series.year_definition,
        "reference_discharge": annual.reference_discharge,
        **assumptions,
        "measurement_law": model.measurement_law,
        "prediction_quantity": "true_discharge",
        "scenario_source": model.scenario_source,
        "rating_settings_sha256": model.scenario_sha256,
        "rating": _json(v["rating"]),
        "prior": _json(v["prior"]),
        "proposal": _json(v["proposal"]),
        "sampling": _json(v["sampling"]),
        "outputs": v["outputs"],
        "precision_status": "not_assessed",
        **_replay_settings(run.particles),
    }
    return apply_discharge_advisories(
        replace(result, diagnostics=diagnostics),
        settings,
        exact_annual_discharges(annual.series.annual),
        threshold=warning_threshold,
    )


def _exposure_rating_membership(raw: object, *, pooled: bool) -> ExposureRatingEpochMembership:
    fields = {"identifier", "source_record", "annual_years", "period_source_records"}
    if pooled:
        fields.add("pooled_group_years")
    v = _object(raw, frozenset(fields), name="exposure rating epoch")
    return ExposureRatingEpochMembership(
        identifier=_text(v["identifier"], name="epoch identifier"),
        source_record=_text(v["source_record"], name="epoch source record"),
        annual_years=tuple(
            _integer(year, name="epoch annual year")
            for year in _items(v["annual_years"], name="annual years", maximum=10000)
        ),
        pooled_group_years=tuple(
            _integer(year, name="pooled group year")
            for year in _items(v["pooled_group_years"], name="pooled group years", maximum=10000)
        )
        if pooled
        else (),
        period_source_records=tuple(
            _text(label, name="epoch period source record")
            for label in _items(v["period_source_records"], name="period source records", maximum=10000)
        ),
    )


class _ExposureRatingSettings(TypedDict):
    measurement_law: str
    threshold_frame: str
    membership: tuple[ExposureRatingEpochMembership, ...]
    scenario_source: str
    scenario_sha256: str
    scenario_ids: tuple[str, ...]
    scenarios: tuple[JointRatingScenario, ...]


def _exposure_rating_model(
    source: ExposureSource, v: dict[str, object]
) -> SharedRatingExposureLognormalPosterior | SharedRatingExposureFamilyPosterior:
    rating = _object(
        v["rating"],
        frozenset({"measurement_law", "threshold_frame", "scenario_source", "epochs", "scenarios"}),
        name="combined rating settings",
    )
    if rating["measurement_law"] != MEASUREMENT_LAW or rating["threshold_frame"] != MEASURED_THRESHOLD_FRAME:
        msg = "combined exposure requires the explicit epoch law and measured-discharge threshold frame"
        raise ValueError(msg)
    named = tuple(_rating_scenario(item) for item in _items(rating["scenarios"], name="joint scenarios"))
    pooled = v["estimator"] == POOLED_RATING_ESTIMATOR
    settings = _ExposureRatingSettings(
        measurement_law=MEASUREMENT_LAW,
        threshold_frame=MEASURED_THRESHOLD_FRAME,
        membership=tuple(
            _exposure_rating_membership(item, pooled=pooled) for item in _items(rating["epochs"], name="rating epochs")
        ),
        scenario_source=_text(rating["scenario_source"], name="scenario source"),
        scenario_sha256=sha256(_json(rating).encode("utf-8")).hexdigest(),
        scenario_ids=tuple(identifier for identifier, _ in named),
        scenarios=tuple(scenario for _, scenario in named),
    )
    if v["schema_version"] == ADDITIONAL_EXPOSURE_RATING_SCHEMA:
        families = {
            "classified_exposure_shared_rating_gumbel_bayesian": PosteriorFamily.GUMBEL,
            "classified_exposure_shared_rating_gp_annual_maxima_bayesian": PosteriorFamily.GP,
        }
        estimator = _text(v["estimator"], name="estimator")
        if estimator not in families:
            msg = (
                "combined rating requires an explicit Gumbel or fixed-location, fixed-shape annual-maximum GP estimator"
            )
            raise ValueError(msg)
        return SharedRatingExposureFamilyPosterior(
            exposure_model=_additional_exposure_model(source, v, families[estimator], MeasuredAdditionalExposureSource),
            **settings,
        )
    if v["schema_version"] == FAMILY_EXPOSURE_RATING_SCHEMA:
        families = {
            "classified_exposure_shared_rating_gev_bayesian": PosteriorFamily.GEV,
            "classified_exposure_shared_rating_lp3_bayesian": PosteriorFamily.LP3,
        }
        estimator = _text(v["estimator"], name="estimator")
        if estimator not in families:
            msg = "combined family rating requires an explicit fixed-shape GEV or LP3 estimator"
            raise ValueError(msg)
        return SharedRatingExposureFamilyPosterior(
            exposure_model=_family_exposure_model(source, v, families[estimator]),
            **settings,
        )
    fixed = _optional_number(v["fixed_log_sd"], name="fixed_log_sd")
    if pooled and not any(epoch.pooled_group_years for epoch in settings["membership"]):
        msg = "pooled rating requires explicit pooled group years"
        raise ValueError(msg)
    coordinates = (MEAN_COORDINATE,) if fixed is not None else (MEAN_COORDINATE, LOG_SD_COORDINATE)
    return SharedRatingExposureLognormalPosterior(
        exposure_model=ClassifiedExposureLognormalPosterior(
            evidence=source.evidence,
            reference_discharge=_number(v["reference_discharge"], name="reference_discharge"),
            fixed_log_sd=fixed,
            prior=_prior(v["prior"], coordinates),
        ),
        **settings,
    )


def _calculate_exposure_rating(
    raw_source: bytes,
    raw_settings: bytes,
    values: dict[str, object],
    *,
    warning_threshold: float | None = None,
) -> tuple[AnalysisResult, dict[str, object]]:
    additional = values.get("schema_version") == ADDITIONAL_EXPOSURE_RATING_SCHEMA
    rated_family = additional or values.get("schema_version") == FAMILY_EXPOSURE_RATING_SCHEMA
    v = _object(
        values,
        frozenset(
            {
                "schema_version",
                "estimator",
                "source_format",
                "source_sha256",
                "reference_discharge",
                "fixed_shape" if rated_family else "fixed_log_sd",
                *({"fixed_location"} if additional else set()),
                "prior",
                "proposal",
                "sampling",
                "outputs",
                "precision",
                "rating",
            }
        ),
        name="combined exposure rating settings",
    )
    pooled = v["estimator"] == POOLED_RATING_ESTIMATOR
    valid_estimator = rated_family or pooled or v["estimator"] == EXPOSURE_RATING_ESTIMATOR
    if not valid_estimator or v["source_format"] != EXPOSURE_SOURCE_FORMAT:
        msg = "explicit combined exposure rating estimator and classified exposure JSON are required"
        raise ValueError(msg)
    if _object(v["precision"], frozenset({"mode"}), name="precision")["mode"] != "not_assessed":
        msg = "combined exposure rating output precision must be not_assessed"
        raise ValueError(msg)
    source = parse_exposure_source(
        raw_source,
        _text(v["source_sha256"], name="source_sha256"),
        unbounded_left=v["estimator"] == "classified_exposure_shared_rating_gumbel_bayesian",
    )
    model = _exposure_rating_model(source, v)
    proposal = _rating_proposal(v["proposal"], model.coordinates)
    sampling = _sampling(v["sampling"])
    outputs = _outputs(v["outputs"])
    run = execute_shared_rating_exposure_posterior(
        model, proposal=proposal, sampling=sampling, settings_sha256=sha256(raw_settings).hexdigest()
    )
    series = source.evidence.series
    assumptions: dict[str, object]
    if isinstance(model, SharedRatingExposureFamilyPosterior):
        family = model.exposure_model
        estimated = True
        if isinstance(family, MeasuredAdditionalExposureSource):
            scale_label = "Gumbel" if family.family == PosteriorFamily.GUMBEL else "fixed-location, fixed-shape GP"
            assumptions = {"fixed_location": family.fixed_location, "fixed_shape": family.fixed_shape}
            shape_warnings = _additional_rating_warnings(family)
            probabilities = _additional_probabilities(family, outputs, run.particles)
            quantiles = _additional_quantiles(family, outputs, run.particles)
        else:
            scale_label = f"fixed-shape {family.family.value.upper()}"
            assumptions = {"fixed_shape": family.fixed_shape, "fixed_log_scale": None}
            shape_warnings = _family_rating_warnings(family)
            reasons = tuple(family.raw_mean_undefined_reason(p) for p in outputs.probabilities)
            probabilities, quantiles = _fixed_shape_outputs(family, run.particles, outputs, reasons)
    else:
        fixed = model.exposure_model.fixed_log_sd
        estimated = fixed is None
        scale_label = "estimated-log-SD" if estimated else "fixed-log-SD"
        assumptions = {"fixed_log_sd": fixed}
        shape_warnings = (
            ["All positive raw predictive discharge moments diverge under the unbounded Gaussian log-SD prior."]
            if estimated
            else []
        )
        quantiles = tuple(
            quantile_outputs(
                run.particles,
                p,
                model.kernel,
                interval_mass=outputs.interval_mass,
                mean_undefined_reason=(
                    "upper design-flood mean diverges for the full Gaussian estimated-log-SD combined rating model"
                    if estimated and p > 0.5
                    else None
                ),
            )
            for p in outputs.probabilities
        )
        probabilities = tuple(
            probability_outputs(run.particles, q, model.kernel, interval_mass=outputs.interval_mass)
            for q in outputs.discharges
        )
    result = wp06_output_analysis_result(
        provenance=run.particles.provenance,
        parameters=run.moments.parameters,
        discharge_unit=series.discharge_unit,
        quantiles=quantiles,
        probabilities=probabilities,
        warnings=(
            f"Independent {scale_label} combined exposure and shared-rating fit; not native Flike-qualified.",
            "Source exact discharges and censor thresholds are in the measured discharge frame.",
            "Source classification, year and period membership and joint scenario provenance remain caller assertions."
            if pooled
            else "Source classification, whole-period epoch membership and joint scenario provenance remain caller assertions.",
            "Missing and excluded observations are retained, not counted as threshold non-events.",
            "Pooled counts sum over all feasible allocations conditional on each joint scenario. No event dates are inferred."
            if pooled
            else "Unmeasured exceedances are exchangeable counts, not fabricated yearly peak magnitudes.",
            "All flood-frequency outputs refer to unshifted true discharge, not measured discharge.",
            *shape_warnings,
            "Output-specific numerical precision is not assessed; global weight gates are not precision certificates.",
        ),
    )
    mean = tuple(parameter.mean for parameter in run.moments.parameters)
    joint_log_likelihood = model.log_likelihood(mean)
    settings: dict[str, object] = {
        "schema_version": v["schema_version"],
        "estimator": v["estimator"],
        "source_format": EXPOSURE_SOURCE_FORMAT,
        "source": source.evidence.source,
        "source_sha256": source.evidence.source_sha256,
        "source_classification": source.evidence.source_classification,
        "discharge_unit": series.discharge_unit,
        "year_definition": series.year_definition,
        "reference_discharge": model.exposure_model.reference_discharge,
        **assumptions,
        "measurement_law": model.measurement_law,
        "observation_frame": "measured_discharge",
        "threshold_frame": model.threshold_frame,
        "prediction_quantity": "true_discharge",
        "scenario_source": model.scenario_source,
        "rating_settings_sha256": model.scenario_sha256,
        "rating": _json(v["rating"]),
        "scenario_count": len(model.scenarios),
        "epoch_count": len(model.membership),
        "prior": _json(v["prior"]),
        "proposal": _json(v["proposal"]),
        "sampling": _json(v["sampling"]),
        "outputs": _normalized_report_outputs(outputs),
        "declared_year_count": source.declared_year_count,
        "informative_year_count": source.informative_year_count,
        "source_observation_counts": _json(
            {kind.value: sum(row.kind == kind for row in source.observations) for kind in ObservationKind}
        ),
        "counted_years_at_or_below": sum(period.below for period in source.memberships),
        "counted_years_above": sum(period.above for period in source.memberships),
        "joint_marginal_likelihood_coordinate": _json(mean) if estimated else mean[0],
        "joint_marginal_log_likelihood_at_posterior_mean": (
            joint_log_likelihood if isfinite(joint_log_likelihood) else str(joint_log_likelihood)
        ),
        "precision_status": "not_assessed",
        "replay_command": "ffa fit --ams source-exposure.json --settings source-settings.json --output replay-report",
        **_replay_settings(run.particles, source_file="source-exposure.json"),
    }
    if pooled:
        settings["pooled_group_year_count"] = sum(len(item.pooled_group_years) for item in model.membership)
        settings["pooled_count_law"] = "two_epoch_conditional_binomial_convolution"
    if estimated:
        settings["joint_marginal_likelihood_coordinate_names"] = _json(model.coordinates)
        settings["posterior_coordinate_covariance"] = _json(run.moments.covariance)
    diagnostics = (
        *_sampling_diagnostics(run.moments, sampling.draw_count),
        *(
            RunDiagnostic(name=f"approximate_parameter_mean_mcse_{coordinate}", value=mcse, unit="source coordinate")
            for coordinate, mcse in zip(model.coordinates, run.approximate_mean_mcse, strict=True)
        ),
    )
    return apply_discharge_advisories(
        replace(result, diagnostics=diagnostics),
        settings,
        exact_annual_discharges(row.annual() for row in source.observations),
        threshold=warning_threshold,
    )


def _arr_threshold_model(raw_ams: bytes, values: dict[str, object]) -> ClassifiedZeroThresholdPosterior:
    positive = values.get("schema_version") == ARR_POSITIVE_THRESHOLD_SCHEMA
    classification = POSITIVE_CLASSIFICATION if positive else THRESHOLD_CLASSIFICATION
    threshold_key = "threshold_discharge" if positive else "zero_threshold"
    estimator = "arr_positive_threshold_bayesian" if positive else "arr_zero_threshold_bayesian"
    v = _object(
        values,
        _FIELDS | {"source_sha256", "family", threshold_key, "fixed_skew", "fixed_probability"},
        name="ARR threshold settings",
    )
    if (
        v["schema_version"] not in (ARR_THRESHOLD_SCHEMA, ARR_POSITIVE_THRESHOLD_SCHEMA)
        or v["estimator"] != estimator
        or v["source_format"] != "classified_systematic_csv"
        or v["source_classification"] != classification
        or v["source_sha256"] != sha256(raw_ams).hexdigest()
        or v["precision"] != {"mode": "not_assessed"}
    ):
        msg = "explicit ARR threshold settings, classification, exact source hash and unassessed precision required"
        raise ValueError(msg)
    family = _text(v["family"], name="family")
    if family not in ("lognormal", "lp3"):
        msg = "ARR threshold family must be lognormal or lp3"
        raise ValueError(msg)
    unit = _text(v["discharge_unit"], name="discharge_unit")
    if unit in {"years", "probability"}:
        msg = "discharge_unit must name a physical flow unit"
        raise ValueError(msg)
    fixed = _optional_number(v["fixed_probability"], name="fixed_probability")
    mean = MEAN_COORDINATE if family == "lognormal" else LP3_MEAN
    coordinates = (mean, LOGIT_COORDINATE) if fixed is None else (mean,)
    return ClassifiedZeroThresholdPosterior(
        family=family,
        series=ObservationSeries(
            discharge_unit=unit,
            annual=_classified_rows(raw_ams, retain_excluded_value=True, allow_threshold_zero=True),
            zero_threshold=_number(v[threshold_key], name=threshold_key),
            year_definition=_text(v["year_definition"], name="year_definition"),
            source_file_version="ffa-classified-threshold-annual/1",
        ),
        source=_text(v["source"], name="source"),
        source_sha256=sha256(raw_ams).hexdigest(),
        source_classification=classification,
        reference_discharge=_number(v["reference_discharge"], name="reference_discharge"),
        fixed_log_sd=_number(v["fixed_log_sd"], name="fixed_log_sd"),
        fixed_skew=_number(v["fixed_skew"], name="fixed_skew"),
        fixed_probability=fixed,
        prior=_prior(v["prior"], coordinates, family_label="threshold-family"),
    )


def _calculate_arr_threshold(
    raw_ams: bytes,
    raw_settings: bytes,
    values: dict[str, object],
    *,
    warning_threshold: float | None = None,
) -> tuple[AnalysisResult, dict[str, object]]:
    model = _arr_threshold_model(raw_ams, values)
    proposal = _exposure_proposal(
        values["proposal"], model.coordinates, name="threshold proposal", family_label="threshold-family"
    )
    sampling = _sampling(values["sampling"])
    outputs = _outputs(values["outputs"], allow_zero_discharge=True)
    executed = execute_zero_threshold_posterior(
        model, proposal=proposal, sampling=sampling, settings_sha256=sha256(raw_settings).hexdigest()
    )
    run = executed.sampling
    result = wp06_output_analysis_result(
        provenance=replace(run.particles.provenance, method_id="quantile-estimands"),
        parameters=run.moments.parameters,
        discharge_unit=model.series.discharge_unit,
        quantiles=tuple(executed.design(p, interval_mass=outputs.interval_mass) for p in outputs.probabilities),
        probabilities=tuple(executed.probability(q, interval_mass=outputs.interval_mass) for q in outputs.discharges),
        warnings=(
            f"Independent ARR q0={model.threshold or 0} threshold-represented annual maxima; not native Flike-qualified.",
            "Declared threshold membership, classification, units and prior provenance are caller assertions.",
            "Threshold years contribute probability mass; missing and excluded years contribute no likelihood.",
            "The adopted threshold represents all category years. Strict AEP at the threshold excludes the atom."
            if model.threshold
            else "Strict AEP at zero is the positive-flow probability; generalized quantiles may equal zero.",
            "Monte Carlo precision: not_assessed; weight health gates do not establish output-specific precision.",
        ),
    )
    mean = tuple(parameter.mean for parameter in run.moments.parameters)
    fitted = model.kernel(mean)
    particles = executed.output_particles
    probabilities = executed.atom_probabilities
    tail = (1 - outputs.interval_mass) / 2
    probability_limits = (
        (model.fixed_probability, model.fixed_probability)
        if model.fixed_probability is not None
        else tuple(weighted_quantile(probabilities, particles.weights, p) for p in (tail, 1 - tail))
    )
    settings: dict[str, object] = {
        "schema_version": values["schema_version"],
        "estimator": values["estimator"],
        "family": model.family,
        "source": model.source,
        "source_format": "classified_systematic_csv",
        "source_classification": model.source_classification,
        "source_sha256": model.source_sha256,
        "year_definition": model.series.year_definition,
        "discharge_unit": model.series.discharge_unit,
        "reference_discharge": model.reference_discharge,
        **(
            {
                "threshold_discharge": model.threshold,
                "coarsening": "Explicit category at or below threshold, exact flows strictly above",
                "prior_condition": "Joint Gaussian restricted to positive base survival at threshold",
                "prior_outside_support_draw_count": len(run.particles.draws) - len(particles.draws),
                "exact_exceedance_count": model.positive_count,
            }
            if model.threshold
            else {"zero_threshold": 0.0, "positive_year_count": model.positive_count}
        ),
        "fixed_log_sd": model.fixed_log_sd,
        "fixed_skew": model.fixed_skew,
        "fixed_probability": model.fixed_probability,
        "threshold_year_count": model.threshold_count,
        "declared_year_count": len(model.series.annual),
        "informative_year_count": model.threshold_count + model.positive_count,
        "missing_year_count": sum(row.kind == ObservationKind.MISSING for row in model.series.annual),
        "excluded_year_count": sum(row.kind == ObservationKind.EXCLUDED for row in model.series.annual),
        "expected_threshold_probability": executed.expected_threshold_probability,
        "threshold_probability_at_expected_parameters": fitted.atom_probability,
        "threshold_probability_interval_mass": outputs.interval_mass,
        "threshold_probability_posterior_limits": _json(probability_limits),
        "threshold_probability_limit_construction": "weighted empirical generalized inverse CDF",
        "prior_source": model.prior.source,
        "prior_coordinates": _json(model.coordinates),
        "prior_means": _json(model.prior.means),
        "prior_covariance": _json(model.prior.covariance),
        "proposal_source": proposal.source,
        "proposal_means": _json(proposal.means),
        "proposal_covariance": _json(proposal.covariance),
        "posterior_coordinate_covariance": _json(run.moments.covariance),
        "sampling_draw_count": sampling.draw_count,
        "sampling_seed": sampling.random_seed,
        "minimum_effective_size": sampling.minimum_effective_size,
        "maximum_single_weight": sampling.maximum_single_weight,
        "outputs": _normalized_report_outputs(outputs),
        "precision_status": "not_assessed",
        "replay_command": "ffa fit --ams source-ams.csv --settings source-settings.json --output replay-report",
        **_replay_settings(run.particles),
    }
    return apply_discharge_advisories(
        replace(result, diagnostics=_sampling_diagnostics(run.moments, sampling.draw_count)),
        settings,
        exact_annual_discharges(model.series.annual),
        threshold=warning_threshold,
    )


def _calculate_flat_lognormal(
    raw_ams: bytes, raw_settings: bytes, values: dict[str, object], *, warning_threshold: float | None
) -> tuple[AnalysisResult, dict[str, object]]:
    fields = (_FIELDS - {"proposal", "sampling"}) | {"source_sha256"}
    v = _object(values, fields, name="explicit flat lognormal settings")
    if (
        v["estimator"] != "analytic_flat_lognormal"
        or v["source_format"] != "year_ams_csv"
        or v["source_classification"] != SOURCE_CLASSIFICATION
        or v["source_sha256"] != sha256(raw_ams).hexdigest()
        or v["precision"] != {"mode": "not_assessed"}
    ):
        msg = "analytic flat lognormal requires exact systematic CSV, matching SHA-256 and unassessed precision"
        raise ValueError(msg)
    fixed = _optional_number(v["fixed_log_sd"], name="fixed_log_sd")
    prior = _object(v["prior"], frozenset({"mode", "coordinates", "source"}), name="explicit flat prior")
    mode = FLAT_LOCATION_LOG_SD if fixed is None else FLAT_LOCATION
    coordinates = [MEAN_COORDINATE, LOG_SD_COORDINATE] if fixed is None else [MEAN_COORDINATE]
    if prior["mode"] != mode or prior["coordinates"] != coordinates:
        msg = f"explicit prior {mode} required in ordered coordinates {coordinates}"
        raise ValueError(msg)
    _text(prior["source"], name="prior source")
    _text(v["source"], name="source")
    unit = _text(v["discharge_unit"], name="discharge unit")
    if unit.strip() in {"probability", "years"}:
        msg = "a physical discharge unit is required"
        raise ValueError(msg)
    series = exact_family_series(raw_ams, unit, _text(v["year_definition"], name="year definition"))
    outputs = _outputs(v["outputs"])
    reference = _number(v["reference_discharge"], name="reference discharge")
    peaks = tuple(exact_annual_discharges(series.annual))
    model = FlatLognormalPosterior.fit(tuple(q for _, q in peaks), reference, fixed)
    points = [point for f in outputs.probabilities for point in model.design_points(f, outputs.interval_mass, unit)]
    for q in outputs.discharges:
        points.extend(model.probability_points(q, outputs.interval_mass, unit))
    warnings = [
        "Explicit improper flat measure with a proper posterior. No marginal evidence or native Flike default is inferred.",
        "Exact systematic classification, reference and prior choice are caller assertions.",
        "Analytic posterior distributions with numerical evaluation. Numerical precision is unassessed.",
    ]
    if model.estimated:
        warnings.append(
            "All positive raw posterior design and predictive moments diverge. Posterior mean discharges are undefined at every level."
        )
    result = AnalysisResult(
        provenance=RunProvenance(
            compatibility_profile=LEGACY_FLIKE_PROFILE.identifier,
            method_id="quantile-estimands",
            method_version=f"analytic-lognormal-{mode}/1",
            package_version=__version__,
            evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
            input_sha256=sha256(raw_ams).hexdigest(),
            settings_sha256=sha256(raw_settings).hexdigest(),
        ),
        parameters=model.parameters(),
        values=tuple(points),
        warnings=tuple(warnings),
        undefined_quantile_means_at=outputs.probabilities if model.estimated else (),
    )
    settings: dict[str, object] = {
        **v,
        "prior": _json(prior),
        "precision": _json(v["precision"]),
        "precision_status": "not_assessed",
        "calculation": "analytic",
        "observation_count": model.n,
        "posterior_coordinate_covariance": _json(
            ((model.location_sd**2, 0.0), (0.0, model.eta_sd**2)) if model.estimated else ((model.location_sd**2,),)
        ),
        "replay_command": "ffa fit --ams source-ams.csv --settings source-settings.json --output replay-report",
    }
    return apply_discharge_advisories(result, settings, peaks, threshold=warning_threshold)
