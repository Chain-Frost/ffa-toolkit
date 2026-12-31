"""Prepare and execute explicitly configured annual-maximum Bayesian workflows."""

from collections.abc import Callable
from dataclasses import asdict, replace
from functools import partial
from hashlib import sha256
from typing import TypeVar

from ffa_toolkit import __version__
from ffa_toolkit.additional_posterior import (
    GP_COORDINATES,
    GP_FREE_LOCATION_COORDINATES,
    GUMBEL_COORDINATES,
    ClassifiedAdditionalPosterior,
    ClassifiedFreeLocationGPPosterior,
    execute_additional_posterior,
)
from ffa_toolkit.bayesian_outputs import (
    ImportanceParticles,
    PosteriorEvaluator,
    ProbabilityOutputs,
    QuantileOutputs,
)
from ffa_toolkit.bayesian_settings import (
    SYSTEMATIC_FIELDS,
    AuditSettings,
    OutputSettings,
    ProposalSettings,
    normalized_report_outputs,
    parse_gaussian_prior,
    parse_items,
    parse_number,
    parse_object,
    parse_optional_number,
    parse_outputs,
    parse_precision,
    parse_proposal,
    parse_regional_prior,
    parse_sampling,
    parse_vector,
)
from ffa_toolkit.bayesian_workflow_common import (
    MCSE_NOTE,
    BayesianRequest,
    FitContext,
    FitResult,
    PreparedFit,
    covariance_diagnostics,
    curvature_metadata,
    exposure_ledger,
    family_metadata,
    mean_diagnostics,
    prior_metadata,
    record_counts,
    replay_command,
    replay_settings,
    sampling_diagnostics,
    sampling_metadata,
    weight_diagnostics,
)
from ffa_toolkit.compatibility import LEGACY_FLIKE_PROFILE
from ffa_toolkit.contracts import (
    AnalysisResult,
    EvidenceStatus,
    ObservationKind,
    ObservationSeries,
    RunDiagnostic,
    RunProvenance,
)
from ffa_toolkit.depth_input import InputConversion
from ffa_toolkit.discharge_advisory import apply_discharge_advisories, exact_annual_discharges
from ffa_toolkit.exposure_inputs import EXPOSURE_SOURCE_FORMAT, ExposureSource, parse_exposure_source
from ffa_toolkit.exposure_posterior import ClassifiedAdditionalExposurePosterior, ClassifiedMarkedGumbelPosterior
from ffa_toolkit.family_posterior import (
    GEV_LOCATION,
    GEV_LOG_SCALE,
    LP3_LOG_SD,
    LP3_MEAN,
    ClassifiedEstimatedScalePosterior,
    ClassifiedFixedFamilyPosterior,
    ClassifiedFixedLocationPosterior,
    PosteriorFamily,
    execute_estimated_scale_posterior,
    execute_fixed_family_posterior,
)
from ffa_toolkit.flat_lognormal import FLAT_LOCATION, FLAT_LOCATION_LOG_SD, FlatLognormalPosterior, flat_input_logs
from ffa_toolkit.frequency_layout import validate_svg_discharge_unit
from ffa_toolkit.importance_precision import audit_lognormal_precision
from ffa_toolkit.importance_proposal import build_curvature_proposal
from ffa_toolkit.importance_sampling import ExplicitSamplingControls, independent_importance_sample
from ffa_toolkit.lognormal_mcse import MCSE_MODE, check_mcse_proposal, with_predictive_mcse
from ffa_toolkit.lognormal_posterior import (
    LOG_SD_COORDINATE,
    MEAN_COORDINATE,
    SOURCE_CLASSIFICATION,
    ClassifiedLognormalPosterior,
    bind_exact_lognormal_csv,
)
from ffa_toolkit.marked_history import MARKED_FORMAT, MARKED_LAW_WARNING, MarkedSource, parse_marked_source
from ffa_toolkit.priors import JointGaussianPrior, LegacyPriorMode
from ffa_toolkit.rating_posterior import MeasuredAdditionalExposureSource, MeasuredAdditionalSource
from ffa_toolkit.regional_prior import RegionalPriorEvidence
from ffa_toolkit.report_schema import (
    ADDITIONAL_SCHEMA,
    BAYESIAN_SCHEMA,
    FIXED_LOCATION_SHAPE_SCHEMA,
    FIXED_SCALE_SHAPE_SCHEMA,
    GP_SHAPE_SCHEMA,
    MARKED_GUMBEL_SCHEMA,
    REGIONAL_EXPOSURE_SCHEMA,
    REGIONAL_LOGNORMAL_SCHEMA,
    SCALE_ONLY_SCHEMA,
    SHAPE_SCHEMA,
    PlotEligibilityError,
)
from ffa_toolkit.report_schema import compact_json as _json
from ffa_toolkit.report_schema import settings_text as _text
from ffa_toolkit.shape_posterior import (
    BoundedShapePrior,
    ClassifiedFixedLocationGPShapePosterior,
    ClassifiedFixedLocationShapePosterior,
    ClassifiedFixedScaleShapePosterior,
    ClassifiedFreeLocationGPShapePosterior,
    ClassifiedShapePosterior,
    execute_shape_posterior,
    validate_shape_gamma,
)
from ffa_toolkit.systematic_input import (
    exact_annual_series,
    parse_classified_rows,
    require_consecutive_years,
    validate_discharge_unit,
)
from ffa_toolkit.wp06_report_bridge import wp06_output_analysis_result

METHOD_VERSION = "explicit-lognormal-bayesian-cli/1"


def _prepare_systematic_fit(
    request: BayesianRequest,
    series: ObservationSeries,
    outputs: OutputSettings,
    execute: Callable[[FitContext], FitResult],
) -> PreparedFit:
    if request.frequency_report:
        if request.values["source_format"] != "year_ams_csv":
            msg = "Bayesian frequency report requires exact systematic Year,AMS CSV"
            raise PlotEligibilityError(msg)
        if not outputs.probabilities:
            msg = "Bayesian frequency reporting requires requested quantiles; probability-at-flow tables are not curves"
            raise PlotEligibilityError(msg)
        require_consecutive_years([row.year for row in series.annual], for_plot=True)
        validate_svg_discharge_unit(series.discharge_unit)
    return PreparedFit(record_counts(series), execute)


def lognormal_prior(
    v: dict[str, object], *, coordinates: tuple[str, ...], reference: float, unit: str, marked_regional: bool = False
) -> tuple[JointGaussianPrior, RegionalPriorEvidence | None]:
    if marked_regional or v["schema_version"] in (REGIONAL_LOGNORMAL_SCHEMA, REGIONAL_EXPOSURE_SCHEMA):
        regional = parse_regional_prior(v["prior"])
        effective = regional.lognormal_prior(
            reference_discharge=reference, discharge_unit=unit, coordinates=coordinates
        )
        return effective, regional
    return parse_gaussian_prior(v["prior"], coordinates), None


def lognormal_model(data: bytes, v: dict[str, object], *, shift: InputConversion = 0) -> ClassifiedLognormalPosterior:
    if v["source_classification"] != SOURCE_CLASSIFICATION:
        msg = "source classification must explicitly assert classified systematic annual maxima"
        raise ValueError(msg)
    source = _text(v["source"], name="source")
    unit = _text(v["discharge_unit"], name="discharge_unit")
    year = _text(v["year_definition"], name="year_definition")
    reference = parse_number(v["reference_discharge"], name="reference_discharge")
    fixed = parse_optional_number(v["fixed_log_sd"], name="fixed_log_sd")
    coordinates = (MEAN_COORDINATE,) if fixed is not None else (MEAN_COORDINATE, LOG_SD_COORDINATE)
    prior, regional = lognormal_prior(v, coordinates=coordinates, reference=reference, unit=unit)
    validate_discharge_unit(unit)
    if v["source_format"] == "year_ams_csv":
        return bind_exact_lognormal_csv(
            data,
            source=source,
            discharge_unit=unit,
            year_definition=year,
            source_classification=SOURCE_CLASSIFICATION,
            shift=shift,
            reference_discharge=reference,
            fixed_log_sd=fixed,
            prior=prior,
            regional_evidence=regional,
        )
    if v["source_format"] != "classified_systematic_csv":
        msg = "unsupported Bayesian source format"
        raise ValueError(msg)
    return ClassifiedLognormalPosterior(
        series=ObservationSeries(
            discharge_unit=unit, annual=parse_classified_rows(data, shift=shift), year_definition=year
        ),
        source=source,
        source_sha256=sha256(data).hexdigest(),
        source_classification=SOURCE_CLASSIFICATION,
        reference_discharge=reference,
        fixed_log_sd=fixed,
        prior=prior,
        regional_evidence=regional,
    )


def _lognormal_settings(raw_ams: bytes, values: dict[str, object]) -> tuple[dict[str, object], bool]:
    regional = values.get("schema_version") == REGIONAL_LOGNORMAL_SCHEMA
    fields = SYSTEMATIC_FIELDS | {"source_sha256"} if regional else SYSTEMATIC_FIELDS
    v = parse_object(values, fields, name="Bayesian settings")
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


def prepare_lognormal(request: BayesianRequest) -> PreparedFit:
    raw_ams, values = request.data, request.values
    v, regional = _lognormal_settings(raw_ams, values)
    model = lognormal_model(raw_ams, v, shift=request.shift)
    proposal_settings = parse_proposal(v["proposal"], model.coordinates)
    sampling = parse_sampling(v["sampling"])
    outputs = parse_outputs(v["outputs"])
    audit_settings = parse_precision(
        v["precision"],
        sampling,
        outputs,
        fixed=model.fixed_log_sd is not None,
    )
    return _prepare_systematic_fit(
        request,
        model.series,
        outputs,
        lambda context: _fit_lognormal(
            model, proposal_settings, sampling, outputs, audit_settings, regional, v, context
        ),
    )


def _fit_lognormal(
    model: ClassifiedLognormalPosterior,
    proposal_settings: ProposalSettings,
    sampling: ExplicitSamplingControls,
    outputs: OutputSettings,
    audit_settings: AuditSettings | None,
    regional: bool,
    v: dict[str, object],
    context: FitContext,
) -> FitResult:
    provenance = RunProvenance(
        compatibility_profile=LEGACY_FLIKE_PROFILE.identifier,
        method_id="quantile-estimands",
        method_version=METHOD_VERSION,
        package_version=__version__,
        evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
        input_sha256=model.source_sha256,
        settings_sha256=context.settings_sha256,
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
    evaluator = PosteriorEvaluator(run.particles, model.kernel)
    result = wp06_output_analysis_result(
        provenance=provenance,
        parameters=run.moments.parameters,
        discharge_unit=model.series.discharge_unit,
        quantiles=evaluator.quantiles(
            outputs.probabilities,
            interval_mass=outputs.interval_mass,
            mean_undefined_reasons=tuple(
                "upper design-flood mean diverges for the full Gaussian estimated-log-SD model"
                if model.fixed_log_sd is None and p > 0.5
                else None
                for p in outputs.probabilities
            ),
        ),
        probabilities=evaluator.probabilities(outputs.discharges, interval_mass=outputs.interval_mass),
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
        result = with_predictive_mcse(result, model, run.particles)
        precision_status = MCSE_MODE
        precision_note = MCSE_NOTE
    result = replace(
        result,
        diagnostics=(
            *sampling_diagnostics(run.moments, sampling.draw_count),
            RunDiagnostic(
                name="local_scaled_gradient_norm", value=construction.scaled_gradient_norm, unit="dimensionless"
            ),
            RunDiagnostic(name="local_scaled_condition", value=construction.scaled_condition, unit="dimensionless"),
            *mean_diagnostics(model.coordinates, run.approximate_mean_mcse),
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
        **prior_metadata(model.prior),
        "proposal_gamma": construction.gamma,
        **curvature_metadata(construction),
        "proposal_controls": _json(asdict(proposal_settings.controls)),
        "proposal_start": _json(proposal_settings.start),
        **sampling_metadata(sampling),
        "outputs": normalized_report_outputs(outputs),
        "precision_status": precision_status,
        "precision_audit_attempted_primary_replay": audit is not None and audit.attempts[0].attempted,
        **replay_settings(run.particles, v["schema_version"]),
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
        threshold=context.warning_threshold,
        depth=context.depth,
    )


def _shape_prior(raw: object) -> BoundedShapePrior:
    v = parse_object(
        raw, frozenset({"law", "coordinates", "means", "lower_factor", "shape_bounds", "source"}), name="shape prior"
    )
    if v["law"] != "gaussian_scaled_logit":
        msg = "bounded shape requires a supplied gaussian_scaled_logit law"
        raise ValueError(msg)
    bounds = parse_vector(v["shape_bounds"], name="shape bounds")
    if len(bounds) != 2:
        msg = "two shape bounds are required"
        raise ValueError(msg)
    return BoundedShapePrior(
        coordinates=tuple(
            _text(c, name="prior coordinate") for c in parse_items(v["coordinates"], name="coordinates", maximum=3)
        ),
        means=parse_vector(v["means"], name="latent means", maximum=3),
        lower_factor=tuple(
            parse_vector(row, name="factor row", maximum=3)
            for row in parse_items(v["lower_factor"], name="factor", maximum=3)
        ),
        bounds=(bounds[0], bounds[1]),
        source=_text(v["source"], name="prior source"),
    )


def _family_series(data: bytes, v: dict[str, object], *, shift: InputConversion = 0) -> ObservationSeries:
    unit = _text(v["discharge_unit"], name="discharge unit")
    validate_discharge_unit(unit)
    year = _text(v["year_definition"], name="year definition")
    if v["source_format"] == "classified_systematic_csv":
        return ObservationSeries(
            discharge_unit=unit,
            year_definition=year,
            annual=parse_classified_rows(data, shift=shift, retain_excluded_value=True),
        )
    if v["source_format"] == "year_ams_csv":
        return exact_annual_series(data, unit, year, shift=shift)
    msg = "unsupported Bayesian source format"
    raise ValueError(msg)


def _gp_shape_model(data: bytes, v: dict[str, object], *, shift: InputConversion = 0) -> ClassifiedShapePosterior:
    estimator = _text(v["estimator"], name="estimator")
    location = parse_optional_number(v["fixed_location"], name="fixed location")
    if v["reference_discharge"] is not None:
        msg = "GP annual maxima require a null log-flow reference"
        raise ValueError(msg)
    series = _family_series(data, v, shift=shift)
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


def _shape_model(data: bytes, v: dict[str, object], *, shift: InputConversion = 0) -> ClassifiedShapePosterior:
    if v["schema_version"] == GP_SHAPE_SCHEMA:
        return _gp_shape_model(data, v, shift=shift)
    estimator = _text(v["estimator"], name="estimator")
    families = {"gev_bayesian": PosteriorFamily.GEV, "lp3_bayesian": PosteriorFamily.LP3}
    if estimator not in families:
        msg = "expected gev_bayesian or lp3_bayesian for bounded-shape inference"
        raise ValueError(msg)
    if v["schema_version"] == FIXED_SCALE_SHAPE_SCHEMA:
        model = partial(
            ClassifiedFixedScaleShapePosterior,
            fixed_location=parse_optional_number(v["fixed_location"], name="fixed location or log-flow mean"),
            fixed_log_scale=parse_number(v["fixed_log_scale"], name="fixed log-scale"),
        )
    elif v["schema_version"] == FIXED_LOCATION_SHAPE_SCHEMA:
        model = partial(
            ClassifiedFixedLocationShapePosterior,
            fixed_location=parse_number(v["fixed_location"], name="fixed location or log-flow mean"),
        )
    else:
        model = ClassifiedShapePosterior
    return model(
        family=families[estimator],
        series=_family_series(data, v, shift=shift),
        source=_text(v["source"], name="source"),
        source_classification=_text(v["source_classification"], name="source_classification"),
        source_sha256=sha256(data).hexdigest(),
        reference_discharge=parse_optional_number(v["reference_discharge"], name="reference discharge"),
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
    model: ClassifiedShapePosterior, outputs: OutputSettings, evaluator: PosteriorEvaluator
) -> tuple[ProbabilityOutputs, ...]:
    if isinstance(model, ClassifiedFixedLocationGPShapePosterior):
        return additional_probabilities(model, outputs, evaluator)
    probabilities = evaluator.probabilities(outputs.discharges, interval_mass=outputs.interval_mass)
    if any(p.expected_aep == 0.0 or p.expected_non_exceedance == 0.0 for p in probabilities):
        if isinstance(model, ClassifiedFixedScaleShapePosterior):
            msg = "fixed-scale shape inference requires both sampled tails to be positive at requested discharges"
            raise ValueError(msg)
        msg = "sampled mixture cannot resolve a mathematically positive expected tail"
        raise ValueError(msg)
    return probabilities


def prepare_shape(request: BayesianRequest) -> PreparedFit:
    data, values = request.data, request.values
    schema = values["schema_version"]
    fields = SYSTEMATIC_FIELDS - {"fixed_log_sd"}
    if schema != SHAPE_SCHEMA:
        fields |= {"fixed_location"}
    if schema == FIXED_SCALE_SHAPE_SCHEMA:
        fields |= {"fixed_log_scale"}
    v = parse_object(values, fields, name="bounded shape settings")
    model = _shape_model(data, v, shift=request.shift)
    prop = parse_object(v["proposal"], frozenset({"law", "gamma"}), name="shape proposal")
    if (
        prop["law"] != "scaled_prior_innovations"
        or parse_object(v["precision"], frozenset({"mode"}), name="shape precision")["mode"] != "not_assessed"
    ):
        msg = "shape inference requires scaled_prior_innovations and not_assessed output precision"
        raise ValueError(msg)
    gamma = parse_number(prop["gamma"], name="proposal gamma")
    sampling = parse_sampling(v["sampling"])
    outputs = parse_outputs(v["outputs"])
    validate_shape_gamma(gamma)
    return _prepare_systematic_fit(
        request,
        model.series,
        outputs,
        lambda context: _fit_shape(model, gamma, sampling, outputs, prop, v, context),
    )


def _fit_shape(
    model: ClassifiedShapePosterior,
    gamma: float,
    sampling: ExplicitSamplingControls,
    outputs: OutputSettings,
    prop: dict[str, object],
    v: dict[str, object],
    context: FitContext,
) -> FitResult:
    reasons = tuple(model.raw_mean_undefined_reason(p) for p in outputs.probabilities)
    run = execute_shape_posterior(model, gamma=gamma, sampling=sampling, settings_sha256=context.settings_sha256)
    warnings = _shape_warnings(model)
    evaluator = PosteriorEvaluator(run.particles, model.kernel)
    probabilities = _shape_probabilities(model, outputs, evaluator)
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
        quantiles=evaluator.quantiles(
            outputs.probabilities,
            interval_mass=outputs.interval_mass,
            mean_undefined_reasons=reasons,
            direct_upper_tail=True,
            log_undefined_reason=log_reason,
        ),
        probabilities=probabilities,
        warnings=warnings,
    )
    diag = (
        RunDiagnostic(
            name="log_evidence_estimate", value=run.log_evidence, unit="log likelihood in declared flow units"
        ),
        *weight_diagnostics(run.moments),
        *covariance_diagnostics(run.moments, model.coordinates),
    )
    settings: dict[str, object] = {
        "schema_version": v["schema_version"],
        **family_metadata(model, v),
        "prior": _json(v["prior"]),
        "proposal": _json(prop),
        "sampling": _json(v["sampling"]),
        "outputs": v["outputs"],
        "precision_status": "not_assessed",
        **replay_settings(run.particles, v["schema_version"]),
    }
    if isinstance(model, ClassifiedFixedScaleShapePosterior):
        settings["fixed_log_scale"] = model.fixed_log_scale
        settings["fixed_location"] = model.fixed_location
    elif isinstance(model, ClassifiedFixedLocationShapePosterior | ClassifiedFixedLocationGPShapePosterior):
        settings["fixed_location"] = model.fixed_location
    elif v["schema_version"] == GP_SHAPE_SCHEMA:
        settings["fixed_location"] = None
    return apply_discharge_advisories(
        replace(result, diagnostics=diag),
        settings,
        exact_annual_discharges(model.series.annual),
        threshold=context.warning_threshold,
        depth=context.depth,
    )


def additional_model(
    data: bytes, v: dict[str, object], *, shift: InputConversion = 0, measured: bool = False
) -> ClassifiedAdditionalPosterior:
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
    series = _family_series(data, v, shift=shift)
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
        reference_discharge=parse_optional_number(v["reference_discharge"], name="reference discharge"),
        fixed_location=parse_optional_number(v["fixed_location"], name="fixed location"),
        fixed_shape=parse_optional_number(v["fixed_shape"], name="fixed EVT shape"),
        prior=parse_gaussian_prior(v["prior"], coordinates, family_label=family.value),
    )


def additional_quantiles(
    model: ClassifiedAdditionalPosterior, outputs: OutputSettings, evaluator: PosteriorEvaluator
) -> tuple[QuantileOutputs, ...]:
    gumbel = model.family == PosteriorFamily.GUMBEL
    return evaluator.quantiles(
        outputs.probabilities,
        interval_mass=outputs.interval_mass,
        direct_upper_tail=True,
        log_undefined_reason="the population assigns positive mass to nonpositive Gumbel design quantiles"
        if gumbel
        else None,
    )


def additional_probabilities(
    model: ClassifiedAdditionalPosterior | ClassifiedFixedLocationGPShapePosterior,
    outputs: OutputSettings,
    evaluator: PosteriorEvaluator,
) -> tuple[ProbabilityOutputs, ...]:
    result: list[ProbabilityOutputs] = []
    for q in outputs.discharges:
        if model.fixed_location is not None and q <= model.fixed_location:
            result.append(ProbabilityOutputs.certain_exceedance(q, interval_mass=outputs.interval_mass))
            continue
        item = evaluator.probability(q, interval_mass=outputs.interval_mass)
        if item.expected_aep == 0.0 or item.expected_non_exceedance == 0.0:
            msg = "sampled mixture cannot resolve a mathematically positive expected tail"
            raise ValueError(msg)
        result.append(item)
    return tuple(result)


def _additional_inputs(
    data: bytes, v: dict[str, object], *, shift: InputConversion = 0, discharge_advisory: bool = False
) -> tuple[ClassifiedAdditionalPosterior, ExposureSource | None]:
    fields = (SYSTEMATIC_FIELDS - {"fixed_log_sd"}) | {"fixed_location", "fixed_shape"}
    if v["schema_version"] == ADDITIONAL_SCHEMA:
        return additional_model(data, parse_object(v, fields, name="Gumbel/GP Bayesian settings"), shift=shift), None

    fields = (fields - {"source", "source_classification", "discharge_unit", "year_definition"}) | {"source_sha256"}
    if v["schema_version"] == MARKED_GUMBEL_SCHEMA:
        parse_object(v, fields | {"reporting"}, name="marked historical Gumbel settings")
        if v["estimator"] != "marked_history_gumbel_bayesian" or v["source_format"] != MARKED_FORMAT:
            msg = "marked historical Gumbel requires its explicit estimator and marked history JSON"
            raise ValueError(msg)
        marked = parse_marked_source(data, _text(v["source_sha256"], name="source_sha256"), v["reporting"])
        return additional_exposure_model(marked, v, PosteriorFamily.GUMBEL, ClassifiedMarkedGumbelPosterior), marked

    parse_object(v, fields, name="classified Gumbel/GP exposure settings")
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
    source = parse_exposure_source(
        data,
        _text(v["source_sha256"], name="source_sha256"),
        unbounded_left=gumbel,
        discharge_advisory=discharge_advisory,
    )
    return additional_exposure_model(source, v, family, ClassifiedAdditionalExposurePosterior), source


_AdditionalExposure = TypeVar(
    "_AdditionalExposure", ClassifiedAdditionalExposurePosterior, MeasuredAdditionalExposureSource
)


def additional_exposure_model(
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
        reference_discharge=parse_optional_number(v["reference_discharge"], name="reference discharge"),
        fixed_location=parse_optional_number(v["fixed_location"], name="fixed location"),
        fixed_shape=parse_optional_number(v["fixed_shape"], name="fixed EVT shape"),
        prior=parse_gaussian_prior(
            v["prior"], GUMBEL_COORDINATES if gumbel else GP_COORDINATES, family_label=family.value
        ),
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


def prepare_additional(request: BayesianRequest) -> PreparedFit:
    data, values = request.data, request.values
    model, exposure = _additional_inputs(
        data, values, shift=request.shift, discharge_advisory=request.warning_threshold is not None
    )
    prop = parse_object(values["proposal"], frozenset({"law", "gamma"}), name="additional family proposal")
    if prop["law"] != "supplied_prior" or parse_number(prop["gamma"], name="proposal gamma") != 1.0:
        msg = "this binding requires the explicitly supplied prior proposal with gamma=1"
        raise ValueError(msg)
    if parse_object(values["precision"], frozenset({"mode"}), name="precision")["mode"] != "not_assessed":
        msg = "Gumbel/GP output precision must be not_assessed"
        raise ValueError(msg)
    outputs = parse_outputs(values["outputs"])
    sampling = parse_sampling(values["sampling"])

    def execute(context: FitContext) -> FitResult:
        return _fit_additional(model, exposure, sampling, outputs, prop, values, context)

    if exposure is None:
        return _prepare_systematic_fit(request, model.series, outputs, execute)
    if request.frequency_report:
        exposure.for_additional_plot(model.fixed_location)
        if not outputs.probabilities:
            msg = "Gumbel/GP exposure plots require a requested design quantile"
            raise PlotEligibilityError(msg)
        validate_svg_discharge_unit(exposure.evidence.series.discharge_unit)
    return PreparedFit(record_counts(model.series, exposure), execute)


def _fit_additional(
    model: ClassifiedAdditionalPosterior,
    exposure: ExposureSource | None,
    sampling: ExplicitSamplingControls,
    outputs: OutputSettings,
    prop: dict[str, object],
    values: dict[str, object],
    context: FitContext,
) -> FitResult:
    run = execute_additional_posterior(model, sampling=sampling, settings_sha256=context.settings_sha256)
    evaluator = PosteriorEvaluator(run.particles, model.kernel)
    result = wp06_output_analysis_result(
        provenance=run.particles.provenance,
        parameters=run.moments.parameters,
        discharge_unit=model.series.discharge_unit,
        quantiles=additional_quantiles(model, outputs, evaluator),
        probabilities=additional_probabilities(model, outputs, evaluator),
        warnings=(
            *_additional_warnings(model, exposure=exposure is not None),
            *((MARKED_LAW_WARNING,) if isinstance(exposure, MarkedSource) else ()),
        ),
    )
    diag = (
        *weight_diagnostics(run.moments),
        *covariance_diagnostics(run.moments, model.coordinates),
    )
    settings: dict[str, object] = {
        "schema_version": values["schema_version"],
        **family_metadata(model, values),
        "fixed_location": model.fixed_location,
        "fixed_shape": model.fixed_shape,
        "prior": _json(values["prior"]),
        "proposal": _json(prop),
        "sampling": _json(values["sampling"]),
        "outputs": values["outputs"],
        "precision_status": "not_assessed",
        **replay_settings(run.particles, values["schema_version"]),
    }
    observations = model.series.annual
    if exposure is not None:
        mean = tuple(parameter.mean for parameter in run.moments.parameters)
        evaluation = exposure.evidence.evaluate(model.kernel(mean))
        settings.update(
            source_sha256=model.source_sha256,
            **exposure.unit_metadata,
            declared_year_count=exposure.declared_year_count,
            informative_year_count=exposure.informative_year_count,
            likelihood_ledger_coordinate=_json(mean),
            likelihood_ledger_coordinate_names=_json(model.coordinates),
            likelihood_ledger_at_posterior_mean_coordinate=_json(exposure_ledger(exposure, evaluation)),
            posterior_coordinate_covariance=_json(run.moments.covariance),
        )
        if isinstance(exposure, MarkedSource):
            settings.update(exposure.report_fields)
        observations = tuple(row.annual() for row in exposure.observations)
    return apply_discharge_advisories(
        replace(result, diagnostics=diag),
        settings,
        (
            *exact_annual_discharges(observations),
            *(exposure.undated if isinstance(exposure, MarkedSource) else ()),
        ),
        threshold=context.warning_threshold,
        depth=context.depth,
    )


def fixed_shape_model(
    data: bytes, v: dict[str, object], *, shift: InputConversion = 0
) -> ClassifiedFixedFamilyPosterior | ClassifiedEstimatedScalePosterior:
    families = {"gev_bayesian": PosteriorFamily.GEV, "lp3_bayesian": PosteriorFamily.LP3}
    estimator = _text(v["estimator"], name="estimator")
    if estimator not in families:
        msg = "expected gev_bayesian or lp3_bayesian for fixed-shape inference"
        raise ValueError(msg)
    family = families[estimator]
    series = _family_series(data, v, shift=shift)
    fixed_scale = parse_optional_number(v["fixed_log_scale"], name="fixed log scale")
    coordinates = (GEV_LOCATION, GEV_LOG_SCALE) if family == PosteriorFamily.GEV else (LP3_MEAN, LP3_LOG_SD)
    fixed_location = (
        parse_number(v["fixed_location"], name="fixed location") if v["schema_version"] == SCALE_ONLY_SCHEMA else None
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
    reference = parse_optional_number(v["reference_discharge"], name="reference discharge")
    shape = parse_number(v["fixed_shape"], name="fixed shape")
    prior = parse_gaussian_prior(v["prior"], coordinates, family_label=family.value)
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


def fixed_shape_outputs(
    model: ClassifiedFixedFamilyPosterior | ClassifiedEstimatedScalePosterior,
    particles: ImportanceParticles,
    outputs: OutputSettings,
    reasons: tuple[str | None, ...],
) -> tuple[tuple[ProbabilityOutputs, ...], tuple[QuantileOutputs, ...]]:
    """Use the same family output and representability rules for both source types."""
    is_gev = model.family == PosteriorFamily.GEV
    evaluator = PosteriorEvaluator(particles, model.kernel)
    probabilities = evaluator.probabilities(outputs.discharges, interval_mass=outputs.interval_mass)
    if any(p.expected_aep == 0.0 or p.expected_non_exceedance == 0.0 for p in probabilities):
        msg = "sampled mixture cannot resolve a mathematically positive expected tail"
        raise ValueError(msg)
    quantiles = evaluator.quantiles(
        outputs.probabilities,
        interval_mass=outputs.interval_mass,
        mean_undefined_reasons=reasons,
        direct_upper_tail=True,
        log_undefined_reason="population positivity of GEV design quantiles has not been admitted for log10 moments"
        if is_gev
        else None,
    )
    if not is_gev and any(
        q.nonpositive_quantile_weight > 0
        or min(q.at_expected_parameters, q.predictive_quantile, *q.probability_limits) <= 0
        for q in quantiles
    ):
        msg = "positive LP3 design quantile is not representable in raw discharge"
        raise ValueError(msg)
    return probabilities, quantiles


def prepare_fixed_shape(request: BayesianRequest) -> PreparedFit:
    data, values = request.data, request.values
    fields = (SYSTEMATIC_FIELDS - {"fixed_log_sd"}) | {"fixed_log_scale", "fixed_shape"}
    scale_only = values.get("schema_version") == SCALE_ONLY_SCHEMA
    v = parse_object(
        values, fields | {"fixed_location"} if scale_only else fields, name="fixed-shape Bayesian settings"
    )
    model = fixed_shape_model(data, v, shift=request.shift)
    precision = parse_object(v["precision"], frozenset({"mode"}), name="precision")["mode"]
    if precision not in ("not_assessed", MCSE_MODE):
        msg = "fixed-shape family output precision must be not_assessed or approximate_mcse"
        raise ValueError(msg)
    prop = parse_proposal(v["proposal"], model.coordinates)
    sampling = parse_sampling(v["sampling"])
    outputs = parse_outputs(v["outputs"])
    return _prepare_systematic_fit(
        request,
        model.series,
        outputs,
        lambda context: _fit_fixed_shape(model, prop, sampling, outputs, precision == MCSE_MODE, v, context),
    )


def _fit_fixed_shape(
    model: ClassifiedFixedFamilyPosterior | ClassifiedEstimatedScalePosterior,
    prop: ProposalSettings,
    sampling: ExplicitSamplingControls,
    outputs: OutputSettings,
    mcse: bool,
    v: dict[str, object],
    context: FitContext,
) -> FitResult:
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
    if mcse:
        check_mcse_proposal(model, construction.proposal)
    is_gev = model.family == PosteriorFamily.GEV
    fixed_scale = model.fixed_log_scale if isinstance(model, ClassifiedFixedFamilyPosterior) else None
    fixed_location_warnings, fixed_location_settings = _fixed_location_annotations(model)
    shape_name = "EVT xi" if is_gev else "log-flow skew"
    warnings = [
        "Independent explicitly configured fixed-shape Bayesian fit; not native Flike-qualified.",
        "Source classification, unit, year definition and prior provenance are caller assertions.",
        MCSE_NOTE
        if mcse
        else "Output-specific integration precision is unassessed. Posterior SDs describe parameter uncertainty.",
        f"{shape_name}={model.fixed_shape} is a fixed assumption, not an estimated parameter.",
        *fixed_location_warnings,
        "Local curvature and global weight gates do not establish coverage or output-specific precision.",
    ]
    if fixed_scale is not None:
        warnings.append(f"Log-scale={fixed_scale} is a fixed assumption, not an estimated parameter.")
    elif not is_gev:
        warnings.append("All positive raw predictive discharge moments diverge under this unbounded log-scale prior.")
    probabilities, quantiles = fixed_shape_outputs(model, run.particles, outputs, reasons)
    result = wp06_output_analysis_result(
        provenance=replace(
            run.particles.provenance, method_id="quantile-estimands", settings_sha256=context.settings_sha256
        ),
        parameters=run.moments.parameters,
        discharge_unit=model.series.discharge_unit,
        quantiles=quantiles,
        probabilities=probabilities,
        warnings=warnings,
    )
    if mcse:
        result = with_predictive_mcse(result, model, run.particles)
    diagnostics = (
        *sampling_diagnostics(run.moments, sampling.draw_count),
        RunDiagnostic(name="local_scaled_gradient_norm", value=construction.scaled_gradient_norm, unit="dimensionless"),
        RunDiagnostic(name="local_scaled_condition", value=construction.scaled_condition, unit="dimensionless"),
        *covariance_diagnostics(run.moments, model.coordinates),
    )
    settings: dict[str, object] = {
        "schema_version": v["schema_version"],
        **fixed_location_settings,
        **family_metadata(model, v),
        "fixed_shape": model.fixed_shape,
        "fixed_log_scale": fixed_scale,
        "prior": _json(v["prior"]),
        "proposal": _json(v["proposal"]),
        **curvature_metadata(construction),
        "sampling": _json(v["sampling"]),
        "outputs": v["outputs"],
        "observation_counts": _json(
            {kind.value: sum(row.kind == kind for row in model.series.annual) for kind in ObservationKind}
        ),
        "precision_status": MCSE_MODE if mcse else "not_assessed",
        **replay_settings(run.particles, v["schema_version"]),
    }
    return apply_discharge_advisories(
        replace(result, diagnostics=diagnostics),
        settings,
        exact_annual_discharges(model.series.annual),
        threshold=context.warning_threshold,
        depth=context.depth,
    )


def prepare_flat_lognormal(request: BayesianRequest) -> PreparedFit:
    raw_ams, values = request.data, request.values
    fields = (SYSTEMATIC_FIELDS - {"proposal", "sampling"}) | {"source_sha256"}
    source_sha256 = sha256(raw_ams).hexdigest()
    v = parse_object(values, fields, name="explicit flat lognormal settings")
    if (
        v["estimator"] != "analytic_flat_lognormal"
        or v["source_format"] != "year_ams_csv"
        or v["source_classification"] != SOURCE_CLASSIFICATION
        or v["source_sha256"] != source_sha256
        or v["precision"] != {"mode": "not_assessed"}
    ):
        msg = "analytic flat lognormal requires exact systematic CSV, matching SHA-256 and unassessed precision"
        raise ValueError(msg)
    fixed = parse_optional_number(v["fixed_log_sd"], name="fixed_log_sd")
    prior = parse_object(v["prior"], frozenset({"mode", "coordinates", "source"}), name="explicit flat prior")
    mode = FLAT_LOCATION_LOG_SD if fixed is None else FLAT_LOCATION
    coordinates = [MEAN_COORDINATE, LOG_SD_COORDINATE] if fixed is None else [MEAN_COORDINATE]
    if prior["mode"] != mode or prior["coordinates"] != coordinates:
        msg = f"explicit prior {mode} required in ordered coordinates {coordinates}"
        raise ValueError(msg)
    _text(prior["source"], name="prior source")
    _text(v["source"], name="source")
    unit = _text(v["discharge_unit"], name="discharge unit")
    validate_discharge_unit(unit, message="a physical discharge unit is required")
    series = exact_annual_series(
        raw_ams, unit, _text(v["year_definition"], name="year definition"), shift=request.shift
    )
    outputs = parse_outputs(v["outputs"])
    reference = parse_number(v["reference_discharge"], name="reference discharge")
    peaks = tuple(exact_annual_discharges(series.annual))
    flows = tuple(q for _, q in peaks)
    flat_input_logs(flows, reference, fixed)
    return _prepare_systematic_fit(
        request,
        series,
        outputs,
        lambda context: _fit_flat_lognormal(
            flows, reference, fixed, outputs, unit, mode, source_sha256, peaks, prior, v, context
        ),
    )


def _fit_flat_lognormal(
    flows: tuple[float, ...],
    reference: float,
    fixed: float | None,
    outputs: OutputSettings,
    unit: str,
    mode: str,
    source_sha256: str,
    peaks: tuple[tuple[int, float], ...],
    prior: dict[str, object],
    v: dict[str, object],
    context: FitContext,
) -> FitResult:
    model = FlatLognormalPosterior.fit(flows, reference, fixed)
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
            input_sha256=source_sha256,
            settings_sha256=context.settings_sha256,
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
        "replay_command": replay_command(v["schema_version"]),
    }
    return apply_discharge_advisories(result, settings, peaks, threshold=context.warning_threshold, depth=context.depth)
