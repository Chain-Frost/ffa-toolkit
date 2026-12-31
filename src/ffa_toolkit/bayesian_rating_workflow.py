"""Prepare and execute shared-rating Bayesian fits."""

from dataclasses import replace
from hashlib import sha256
from math import isfinite
from typing import TypedDict

from ffa_toolkit.bayesian_exposure_workflow import family_exposure_model
from ffa_toolkit.bayesian_outputs import PosteriorEvaluator
from ffa_toolkit.bayesian_settings import (
    SYSTEMATIC_FIELDS,
    OutputSettings,
    normalized_report_outputs,
    parse_gaussian_prior,
    parse_integer,
    parse_items,
    parse_number,
    parse_object,
    parse_optional_number,
    parse_outputs,
    parse_rating_proposal,
    parse_regional_prior,
    parse_sampling,
)
from ffa_toolkit.bayesian_systematic_workflow import (
    additional_exposure_model,
    additional_model,
    additional_probabilities,
    additional_quantiles,
    fixed_shape_model,
    fixed_shape_outputs,
    lognormal_model,
)
from ffa_toolkit.bayesian_workflow_common import (
    MCSE_NOTE,
    BayesianRequest,
    FitContext,
    FitResult,
    PreparedFit,
    mean_diagnostics,
    prior_metadata,
    record_counts,
    replay_command,
    replay_settings,
    sampling_diagnostics,
)
from ffa_toolkit.contracts import ObservationKind
from ffa_toolkit.depth_input import InputConversion
from ffa_toolkit.discharge_advisory import apply_discharge_advisories, exact_annual_discharges
from ffa_toolkit.exposure_inputs import EXPOSURE_SOURCE_FORMAT, ExposureSource, parse_exposure_source
from ffa_toolkit.exposure_posterior import ClassifiedExposureFamilyPosterior, ClassifiedExposureLognormalPosterior
from ffa_toolkit.family_posterior import ClassifiedEstimatedScalePosterior, PosteriorFamily
from ffa_toolkit.importance_sampling import ExplicitNormalProposal, ExplicitSamplingControls
from ffa_toolkit.lognormal_mcse import MCSE_MODE, check_mcse_proposal, with_predictive_mcse
from ffa_toolkit.lognormal_posterior import LOG_SD_COORDINATE, MEAN_COORDINATE
from ffa_toolkit.priors import LegacyPriorMode
from ffa_toolkit.rating_errors import JointRatingScenario
from ffa_toolkit.rating_posterior import (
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
from ffa_toolkit.report_schema import (
    ADDITIONAL_EXPOSURE_RATING_SCHEMA,
    ADDITIONAL_RATING_SCHEMA,
    FAMILY_EXPOSURE_RATING_SCHEMA,
    FAMILY_RATING_SCHEMA,
    SHARED_RATING_SCHEMA,
)
from ffa_toolkit.report_schema import compact_json as _json
from ffa_toolkit.report_schema import settings_text as _text
from ffa_toolkit.wp06_report_bridge import wp06_output_analysis_result

EXPOSURE_RATING_ESTIMATOR = "classified_exposure_shared_rating_lognormal_bayesian"


POOLED_RATING_ESTIMATOR = "pooled_group_shared_rating_lognormal_bayesian"


_POOLED_ADDITIONAL = {
    "pooled_group_shared_rating_gumbel_bayesian": PosteriorFamily.GUMBEL,
    "pooled_group_shared_rating_gp_annual_maxima_bayesian": PosteriorFamily.GP,
}
_POOLED_FAMILIES = {
    "pooled_group_shared_rating_gev_bayesian": PosteriorFamily.GEV,
    "pooled_group_shared_rating_lp3_bayesian": PosteriorFamily.LP3,
}


_AnnualRating = SharedRatingLognormalPosterior | SharedRatingFamilyPosterior | SharedRatingAdditionalPosterior


_ExposureRating = SharedRatingExposureLognormalPosterior | SharedRatingExposureFamilyPosterior


def _rating_metadata(model: _AnnualRating | _ExposureRating, rating: object) -> dict[str, object]:
    return {
        "prediction_quantity": "true_discharge",
        "scenario_source": model.scenario_source,
        "rating_settings_sha256": model.scenario_sha256,
        "rating": _json(rating),
    }


def _rating_membership(raw: object) -> RatingEpochMembership:
    v = parse_object(raw, frozenset({"identifier", "source_record", "years"}), name="rating epoch")
    return RatingEpochMembership(
        identifier=_text(v["identifier"], name="epoch identifier"),
        source_record=_text(v["source_record"], name="epoch source record"),
        years=tuple(
            parse_integer(year, name="epoch year") for year in parse_items(v["years"], name="years", maximum=10000)
        ),
    )


def _rating_offset(raw: object) -> tuple[str, float]:
    v = parse_object(raw, frozenset({"epoch", "log_error"}), name="rating offset")
    return _text(v["epoch"], name="offset epoch"), parse_number(v["log_error"], name="natural-log rating error")


def _rating_scenario(raw: object) -> tuple[str, JointRatingScenario]:
    v = parse_object(raw, frozenset({"identifier", "weight", "offsets"}), name="joint rating scenario")
    return (
        _text(v["identifier"], name="scenario identifier"),
        JointRatingScenario(
            weight=parse_number(v["weight"], name="scenario weight"),
            log_error_by_epoch=tuple(
                _rating_offset(item) for item in parse_items(v["offsets"], name="scenario offsets")
            ),
        ),
    )


class _SystematicRatingSettings(TypedDict):
    measurement_law: str
    membership: tuple[RatingEpochMembership, ...]
    scenario_source: str
    scenario_sha256: str
    scenario_ids: tuple[str, ...]
    scenarios: tuple[JointRatingScenario, ...]


def _rating_model(data: bytes, v: dict[str, object], *, shift: InputConversion = 0) -> _AnnualRating:
    if v["schema_version"] == SHARED_RATING_SCHEMA and v["estimator"] != "shared_rating_lognormal_bayesian":
        msg = "explicit shared_rating_lognormal_bayesian estimator is required"
        raise ValueError(msg)
    if v["source_sha256"] != sha256(data).hexdigest():
        msg = "shared-rating source SHA-256 does not match the supplied annual record bytes"
        raise ValueError(msg)
    rating = parse_object(
        v["rating"], frozenset({"measurement_law", "scenario_source", "epochs", "scenarios"}), name="rating settings"
    )
    if rating["measurement_law"] != MEASUREMENT_LAW:
        msg = "unsupported rating measurement law"
        raise ValueError(msg)
    named = tuple(_rating_scenario(item) for item in parse_items(rating["scenarios"], name="joint scenarios"))
    settings = _SystematicRatingSettings(
        measurement_law=MEASUREMENT_LAW,
        membership=tuple(_rating_membership(item) for item in parse_items(rating["epochs"], name="rating epochs")),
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
        measured = additional_model(
            data, {**v, "estimator": estimator.removeprefix("shared_rating_")}, shift=shift, measured=True
        )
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
        annual = fixed_shape_model(data, {**v, "estimator": estimator.removeprefix("shared_rating_")}, shift=shift)
        if not isinstance(annual, ClassifiedEstimatedScalePosterior):
            msg = "family rating requires estimated scale"
            raise ValueError(msg)
        return SharedRatingFamilyPosterior(annual_model=annual, **settings)
    return SharedRatingLognormalPosterior(annual_model=lognormal_model(data, v, shift=shift), **settings)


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


def prepare_shared_rating(request: BayesianRequest) -> PreparedFit:
    data, values = request.data, request.values
    fields = SYSTEMATIC_FIELDS | {"source_sha256", "rating"}
    if values.get("schema_version") == FAMILY_RATING_SCHEMA:
        fields = (fields - {"fixed_log_sd"}) | {"fixed_shape", "fixed_log_scale"}
    if values.get("schema_version") == ADDITIONAL_RATING_SCHEMA:
        fields = (fields - {"fixed_log_sd"}) | {"fixed_shape", "fixed_location"}
    v = parse_object(values, fields, name="shared rating Bayesian settings")
    model = _rating_model(data, v, shift=request.shift)
    if parse_object(v["precision"], frozenset({"mode"}), name="precision")["mode"] != "not_assessed":
        msg = "shared rating output precision must be not_assessed"
        raise ValueError(msg)
    outputs = parse_outputs(v["outputs"])
    proposal = parse_rating_proposal(v["proposal"], model.coordinates)
    sampling = parse_sampling(v["sampling"])
    return PreparedFit(
        record_counts(model.annual_model.series),
        lambda context: _fit_shared_rating(model, proposal, sampling, outputs, v, context),
    )


def _fit_shared_rating(
    model: _AnnualRating,
    proposal: ExplicitNormalProposal,
    sampling: ExplicitSamplingControls,
    outputs: OutputSettings,
    v: dict[str, object],
    context: FitContext,
) -> FitResult:
    run = execute_shared_rating_posterior(
        model, proposal=proposal, sampling=sampling, settings_sha256=context.settings_sha256
    )
    annual = model.annual_model
    assumptions: dict[str, object]
    warnings: list[str] = []
    if isinstance(model, SharedRatingAdditionalPosterior):
        additional = model.annual_model
        evaluator = PosteriorEvaluator(run.particles, additional.kernel)
        quantiles = additional_quantiles(additional, outputs, evaluator)
        probabilities = additional_probabilities(additional, outputs, evaluator)
        assumptions = {"fixed_location": additional.fixed_location, "fixed_shape": additional.fixed_shape}
        warnings.extend(_additional_rating_warnings(additional))
    elif isinstance(model, SharedRatingFamilyPosterior):
        family = model.annual_model
        reasons = tuple(family.raw_mean_undefined_reason(p) for p in outputs.probabilities)
        probabilities, quantiles = fixed_shape_outputs(family, run.particles, outputs, reasons)
        assumptions = {"fixed_shape": family.fixed_shape, "fixed_log_scale": None}
        warnings.extend(_family_rating_warnings(family))
    else:
        assumptions = {"fixed_log_sd": model.annual_model.fixed_log_sd}
        evaluator = PosteriorEvaluator(run.particles, model.kernel)
        quantiles = evaluator.quantiles(
            outputs.probabilities,
            interval_mass=outputs.interval_mass,
            mean_undefined_reasons=tuple(
                "upper design-flood mean diverges for the full Gaussian estimated-log-SD shared-rating model"
                if model.annual_model.fixed_log_sd is None and p > 0.5
                else None
                for p in outputs.probabilities
            ),
        )
        probabilities = evaluator.probabilities(outputs.discharges, interval_mass=outputs.interval_mass)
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
        *sampling_diagnostics(run.moments, sampling.draw_count),
        *mean_diagnostics(model.coordinates, run.approximate_mean_mcse),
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
        **_rating_metadata(model, v["rating"]),
        "prior": _json(v["prior"]),
        "proposal": _json(v["proposal"]),
        "sampling": _json(v["sampling"]),
        "outputs": v["outputs"],
        "precision_status": "not_assessed",
        **replay_settings(run.particles, v["schema_version"]),
    }
    return apply_discharge_advisories(
        replace(result, diagnostics=diagnostics),
        settings,
        exact_annual_discharges(annual.series.annual),
        threshold=context.warning_threshold,
    )


def _exposure_rating_membership(raw: object, *, pooled: bool) -> ExposureRatingEpochMembership:
    fields = {"identifier", "source_record", "annual_years", "period_source_records"}
    if pooled:
        fields.add("pooled_group_years")
    v = parse_object(raw, frozenset(fields), name="exposure rating epoch")
    return ExposureRatingEpochMembership(
        identifier=_text(v["identifier"], name="epoch identifier"),
        source_record=_text(v["source_record"], name="epoch source record"),
        annual_years=tuple(
            parse_integer(year, name="epoch annual year")
            for year in parse_items(v["annual_years"], name="annual years", maximum=10000)
        ),
        pooled_group_years=tuple(
            parse_integer(year, name="pooled group year")
            for year in parse_items(v["pooled_group_years"], name="pooled group years", maximum=10000)
        )
        if pooled
        else (),
        period_source_records=tuple(
            _text(label, name="epoch period source record")
            for label in parse_items(v["period_source_records"], name="period source records", maximum=10000)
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


def _exposure_rating_model(source: ExposureSource, v: dict[str, object]) -> _ExposureRating:
    rating = parse_object(
        v["rating"],
        frozenset({"measurement_law", "threshold_frame", "scenario_source", "epochs", "scenarios"}),
        name="combined rating settings",
    )
    if rating["measurement_law"] != MEASUREMENT_LAW or rating["threshold_frame"] != MEASURED_THRESHOLD_FRAME:
        msg = "combined exposure requires the explicit epoch law and measured-discharge threshold frame"
        raise ValueError(msg)
    named = tuple(_rating_scenario(item) for item in parse_items(rating["scenarios"], name="joint scenarios"))
    estimator = _text(v["estimator"], name="estimator")
    pooled = estimator == POOLED_RATING_ESTIMATOR or estimator in _POOLED_FAMILIES or estimator in _POOLED_ADDITIONAL
    settings = _ExposureRatingSettings(
        measurement_law=MEASUREMENT_LAW,
        threshold_frame=MEASURED_THRESHOLD_FRAME,
        membership=tuple(
            _exposure_rating_membership(item, pooled=pooled)
            for item in parse_items(rating["epochs"], name="rating epochs")
        ),
        scenario_source=_text(rating["scenario_source"], name="scenario source"),
        scenario_sha256=sha256(_json(rating).encode("utf-8")).hexdigest(),
        scenario_ids=tuple(identifier for identifier, _ in named),
        scenarios=tuple(scenario for _, scenario in named),
    )
    if pooled and not any(epoch.pooled_group_years for epoch in settings["membership"]):
        msg = "pooled rating requires explicit pooled group years"
        raise ValueError(msg)
    if v["schema_version"] == ADDITIONAL_EXPOSURE_RATING_SCHEMA:
        families = {
            "classified_exposure_shared_rating_gumbel_bayesian": PosteriorFamily.GUMBEL,
            "classified_exposure_shared_rating_gp_annual_maxima_bayesian": PosteriorFamily.GP,
            **_POOLED_ADDITIONAL,
        }
        if estimator not in families:
            msg = (
                "combined rating requires an explicit Gumbel or fixed-location, fixed-shape annual-maximum GP estimator"
            )
            raise ValueError(msg)
        return SharedRatingExposureFamilyPosterior(
            exposure_model=additional_exposure_model(source, v, families[estimator], MeasuredAdditionalExposureSource),
            **settings,
        )
    if v["schema_version"] == FAMILY_EXPOSURE_RATING_SCHEMA:
        families = {
            "classified_exposure_shared_rating_gev_bayesian": PosteriorFamily.GEV,
            "classified_exposure_shared_rating_lp3_bayesian": PosteriorFamily.LP3,
            **_POOLED_FAMILIES,
        }
        if estimator not in families:
            msg = "combined family rating requires an explicit fixed-shape GEV or LP3 estimator"
            raise ValueError(msg)
        return SharedRatingExposureFamilyPosterior(
            exposure_model=family_exposure_model(source, v, families[estimator]),
            **settings,
        )
    fixed = parse_optional_number(v["fixed_log_sd"], name="fixed_log_sd")
    coordinates = (MEAN_COORDINATE,) if fixed is not None else (MEAN_COORDINATE, LOG_SD_COORDINATE)
    reference = parse_number(v["reference_discharge"], name="reference_discharge")
    regional = None
    if "independent_regional_training" in v:
        if v["independent_regional_training"] is not True:
            msg = "regional prior requires explicit independent_regional_training=true"
            raise ValueError(msg)
        regional = parse_regional_prior(v["prior"])
        prior = regional.lognormal_prior(
            reference_discharge=reference, discharge_unit=source.evidence.series.discharge_unit, coordinates=coordinates
        )
    else:
        prior = parse_gaussian_prior(v["prior"], coordinates)
    return SharedRatingExposureLognormalPosterior(
        independent_regional_training=regional is not None,
        exposure_model=ClassifiedExposureLognormalPosterior(
            evidence=source.evidence,
            reference_discharge=reference,
            fixed_log_sd=fixed,
            prior=prior,
            regional_evidence=regional,
        ),
        **settings,
    )


def prepare_exposure_rating(request: BayesianRequest) -> PreparedFit:
    raw_source, values = request.data, request.values
    additional = values.get("schema_version") == ADDITIONAL_EXPOSURE_RATING_SCHEMA
    rated_family = additional or values.get("schema_version") == FAMILY_EXPOSURE_RATING_SCHEMA
    v = parse_object(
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
                *(
                    {"independent_regional_training"}
                    if not rated_family and "independent_regional_training" in values
                    else set()
                ),
            }
        ),
        name="combined exposure rating settings",
    )
    valid_estimator = rated_family or v["estimator"] in (POOLED_RATING_ESTIMATOR, EXPOSURE_RATING_ESTIMATOR)
    if not valid_estimator or v["source_format"] != EXPOSURE_SOURCE_FORMAT:
        msg = "explicit combined exposure rating estimator and classified exposure JSON are required"
        raise ValueError(msg)
    precision = parse_object(v["precision"], frozenset({"mode"}), name="precision")["mode"]
    mcse = precision == MCSE_MODE and v["schema_version"] == FAMILY_EXPOSURE_RATING_SCHEMA
    if not mcse and precision != "not_assessed":
        msg = "combined exposure rating output precision must be not_assessed or eligible fixed-shape GEV/LP3 approximate_mcse"
        raise ValueError(msg)
    source = parse_exposure_source(
        raw_source,
        _text(v["source_sha256"], name="source_sha256"),
        allow_depth=False,
        unbounded_left=v["estimator"]
        in ("classified_exposure_shared_rating_gumbel_bayesian", "pooled_group_shared_rating_gumbel_bayesian"),
    )
    model = _exposure_rating_model(source, v)
    pooled = any(epoch.pooled_group_years for epoch in model.membership)
    proposal = parse_rating_proposal(v["proposal"], model.coordinates)
    if mcse and isinstance(model.exposure_model, ClassifiedExposureFamilyPosterior):
        check_mcse_proposal(model.exposure_model, proposal)
    sampling = parse_sampling(v["sampling"])
    outputs = parse_outputs(v["outputs"])
    return PreparedFit(
        record_counts(source.evidence.series, source),
        lambda context: _fit_exposure_rating(model, source, proposal, sampling, outputs, pooled, mcse, v, context),
    )


def _fit_exposure_rating(
    model: _ExposureRating,
    source: ExposureSource,
    proposal: ExplicitNormalProposal,
    sampling: ExplicitSamplingControls,
    outputs: OutputSettings,
    pooled: bool,
    mcse: bool,
    v: dict[str, object],
    context: FitContext,
) -> FitResult:
    run = execute_shared_rating_exposure_posterior(
        model, proposal=proposal, sampling=sampling, settings_sha256=context.settings_sha256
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
            evaluator = PosteriorEvaluator(run.particles, family.kernel)
            probabilities = additional_probabilities(family, outputs, evaluator)
            quantiles = additional_quantiles(family, outputs, evaluator)
        else:
            scale_label = f"fixed-shape {family.family.value.upper()}"
            assumptions = {"fixed_shape": family.fixed_shape, "fixed_log_scale": None}
            shape_warnings = _family_rating_warnings(family)
            reasons = tuple(family.raw_mean_undefined_reason(p) for p in outputs.probabilities)
            probabilities, quantiles = fixed_shape_outputs(family, run.particles, outputs, reasons)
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
        if model.independent_regional_training:
            assumptions.update(prior_metadata(model.exposure_model.prior))
            assumptions.update(
                independent_regional_training=True,
                prior_mode=LegacyPriorMode.REGIONAL.value,
                regional_prior_source=_json(v["prior"]),
            )
            shape_warnings.append(
                "The caller asserts regional training is independent of local exposure and rating calibration."
            )
        evaluator = PosteriorEvaluator(run.particles, model.kernel)
        quantiles = evaluator.quantiles(
            outputs.probabilities,
            interval_mass=outputs.interval_mass,
            mean_undefined_reasons=tuple(
                "upper design-flood mean diverges for the full Gaussian estimated-log-SD combined rating model"
                if estimated and p > 0.5
                else None
                for p in outputs.probabilities
            ),
        )
        probabilities = evaluator.probabilities(outputs.discharges, interval_mass=outputs.interval_mass)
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
            MCSE_NOTE
            if mcse
            else "Output-specific numerical precision is not assessed; global weight gates are not precision certificates.",
        ),
    )
    if mcse and isinstance(model.exposure_model, ClassifiedExposureFamilyPosterior):
        result = with_predictive_mcse(result, model.exposure_model, run.particles)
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
        **_rating_metadata(model, v["rating"]),
        "scenario_count": len(model.scenarios),
        "epoch_count": len(model.membership),
        "prior": _json(v["prior"]),
        "proposal": _json(v["proposal"]),
        "sampling": _json(v["sampling"]),
        "outputs": normalized_report_outputs(outputs),
        **source.unit_metadata,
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
        "precision_status": MCSE_MODE if mcse else "not_assessed",
        "replay_command": replay_command(v["schema_version"]),
        **replay_settings(run.particles, v["schema_version"]),
    }
    if pooled:
        settings["pooled_group_year_count"] = sum(len(item.pooled_group_years) for item in model.membership)
        settings["pooled_count_law"] = (
            "multi_epoch_conditional_binomial_convolution"
            if model.multi_epoch_pool
            else "two_epoch_conditional_binomial_convolution"
        )
    if estimated:
        settings["joint_marginal_likelihood_coordinate_names"] = _json(model.coordinates)
        settings["posterior_coordinate_covariance"] = _json(run.moments.covariance)
    diagnostics = (
        *sampling_diagnostics(run.moments, sampling.draw_count),
        *mean_diagnostics(model.coordinates, run.approximate_mean_mcse),
    )
    return apply_discharge_advisories(
        replace(result, diagnostics=diagnostics),
        settings,
        exact_annual_discharges(row.annual() for row in source.observations),
        threshold=context.warning_threshold,
    )
