"""Prepare and execute Bayesian fits on classified annual-maximum exposure."""

from dataclasses import replace

from ffa_toolkit.bayesian_outputs import PosteriorEvaluator
from ffa_toolkit.bayesian_settings import (
    OutputSettings,
    normalized_report_outputs,
    parse_exposure_proposal,
    parse_gaussian_prior,
    parse_number,
    parse_object,
    parse_optional_number,
    parse_outputs,
    parse_sampling,
)
from ffa_toolkit.bayesian_systematic_workflow import fixed_shape_outputs, lognormal_prior
from ffa_toolkit.bayesian_workflow_common import (
    MCSE_NOTE,
    BayesianRequest,
    FitContext,
    FitResult,
    PreparedFit,
    exposure_ledger,
    prior_metadata,
    proposal_metadata,
    record_counts,
    replay_settings,
    sampling_diagnostics,
    sampling_metadata,
)
from ffa_toolkit.discharge_advisory import apply_discharge_advisories, exact_annual_discharges
from ffa_toolkit.exposure_inputs import (
    EXPOSURE_ESTIMATOR,
    EXPOSURE_SOURCE_FORMAT,
    ExposureSource,
    parse_exposure_source,
)
from ffa_toolkit.exposure_posterior import (
    ClassifiedExposureFamilyPosterior,
    ClassifiedExposureLognormalPosterior,
    execute_exposure_family_posterior,
    execute_exposure_lognormal_posterior,
)
from ffa_toolkit.family_posterior import GEV_LOCATION, GEV_LOG_SCALE, LP3_LOG_SD, LP3_MEAN, PosteriorFamily
from ffa_toolkit.frequency_layout import validate_svg_discharge_unit
from ffa_toolkit.importance_sampling import ExplicitNormalProposal, ExplicitSamplingControls
from ffa_toolkit.lognormal_mcse import MCSE_MODE, check_mcse_proposal, with_predictive_mcse
from ffa_toolkit.lognormal_posterior import LOG_SD_COORDINATE, MEAN_COORDINATE
from ffa_toolkit.marked_history import (
    MARKED_ESTIMATOR,
    MARKED_FORMAT,
    MARKED_LAW_WARNING,
    MarkedSource,
    parse_marked_source,
)
from ffa_toolkit.priors import LegacyPriorMode
from ffa_toolkit.report_schema import (
    EXPOSURE_SETTINGS_SCHEMA,
    MARKED_FAMILY_SCHEMA,
    MARKED_HISTORY_SCHEMA,
    REGIONAL_EXPOSURE_SCHEMA,
    PlotEligibilityError,
    workflow_for,
)
from ffa_toolkit.report_schema import compact_json as _json
from ffa_toolkit.report_schema import settings_text as _text
from ffa_toolkit.wp06_report_bridge import wp06_output_analysis_result


def prepare_exposure(request: BayesianRequest) -> PreparedFit:
    raw_source, values = request.data, request.values
    marked = values.get("schema_version") == MARKED_HISTORY_SCHEMA
    marked_regional = marked and "independent_regional_training" in values
    if marked_regional and values["independent_regional_training"] is not True:
        msg = "marked regional prior requires explicit independent_regional_training=true"
        raise ValueError(msg)
    v = parse_object(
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
                *({"independent_regional_training"} if marked_regional else set()),
            }
        ),
        name="classified exposure settings",
    )
    estimator = MARKED_ESTIMATOR if marked else EXPOSURE_ESTIMATOR
    source_format = MARKED_FORMAT if marked else EXPOSURE_SOURCE_FORMAT
    mcse = v["schema_version"] == EXPOSURE_SETTINGS_SCHEMA and v["precision"] == {"mode": MCSE_MODE}
    if v["estimator"] != estimator or v["source_format"] != source_format or (v["precision"] is not None and not mcse):
        msg = "explicit classified exposure settings and null or eligible supplied-prior approximate_mcse precision are required"
        raise ValueError(msg)
    digest = _text(v["source_sha256"], name="source_sha256")
    source = (
        parse_marked_source(raw_source, digest, v["reporting"])
        if marked
        else parse_exposure_source(
            raw_source,
            digest,
            allow_depth=v["schema_version"] != REGIONAL_EXPOSURE_SCHEMA,
            discharge_advisory=request.warning_threshold is not None,
        )
    )
    fixed = parse_optional_number(v["fixed_log_sd"], name="fixed_log_sd")
    coordinates = (MEAN_COORDINATE,) if fixed is not None else (MEAN_COORDINATE, LOG_SD_COORDINATE)
    reference = parse_number(v["reference_discharge"], name="reference_discharge")
    prior, regional = lognormal_prior(
        v,
        coordinates=coordinates,
        reference=reference,
        unit=source.evidence.series.discharge_unit,
        marked_regional=marked_regional,
    )
    model = ClassifiedExposureLognormalPosterior(
        evidence=source.evidence,
        reference_discharge=reference,
        fixed_log_sd=fixed,
        prior=prior,
        regional_evidence=regional,
        independent_marked_training=marked_regional,
    )
    proposal = parse_exposure_proposal(v["proposal"], model.coordinates)
    if mcse:
        check_mcse_proposal(model, proposal)
    sampling = parse_sampling(v["sampling"])
    outputs = parse_outputs(v["outputs"])
    if request.frequency_report:
        if source.positions is None and not source.censor_rank_bounds:
            msg = "frequency report requires an explicitly admitted threshold exposure declaration or systematic censor ranks"
            raise PlotEligibilityError(msg)
        if not outputs.probabilities:
            msg = "Bayesian frequency reporting requires requested quantiles; probability-at-flow tables are not curves"
            raise PlotEligibilityError(msg)
        validate_svg_discharge_unit(source.evidence.series.discharge_unit)
    return PreparedFit(
        record_counts(source.evidence.series, source),
        lambda context: _fit_exposure(model, source, proposal, sampling, outputs, mcse, v, context),
    )


def _fit_exposure(
    model: ClassifiedExposureLognormalPosterior,
    source: ExposureSource,
    proposal: ExplicitNormalProposal,
    sampling: ExplicitSamplingControls,
    outputs: OutputSettings,
    mcse: bool,
    v: dict[str, object],
    context: FitContext,
) -> FitResult:
    run = execute_exposure_lognormal_posterior(
        model, proposal=proposal, sampling=sampling, settings_sha256=context.settings_sha256
    )
    fixed = model.fixed_log_sd
    regional = model.regional_evidence
    scale_label = "fixed-log-SD" if fixed is not None else "estimated-log-SD"
    evaluator = PosteriorEvaluator(run.particles, model.kernel)
    result = wp06_output_analysis_result(
        provenance=replace(run.particles.provenance, method_id="quantile-estimands"),
        parameters=run.moments.parameters,
        discharge_unit=model.evidence.series.discharge_unit,
        quantiles=evaluator.quantiles(
            outputs.probabilities,
            interval_mass=outputs.interval_mass,
            mean_undefined_reasons=tuple(
                "upper design-flood mean diverges for the full Gaussian estimated-log-SD model"
                if fixed is None and p > 0.5
                else None
                for p in outputs.probabilities
            ),
        ),
        probabilities=evaluator.probabilities(outputs.discharges, interval_mass=outputs.interval_mass),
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
                if isinstance(source, MarkedSource)
                else ()
            ),
            *(
                ("All positive raw predictive discharge moments diverge under the unbounded Gaussian log-SD prior.",)
                if fixed is None
                else ()
            ),
            MCSE_NOTE
            if mcse
            else "Monte Carlo precision: not_assessed; global weight gates are not output-specific precision acceptance.",
        ),
    )
    if mcse:
        result = with_predictive_mcse(result, model, run.particles)
    mean = tuple(parameter.mean for parameter in run.moments.parameters)
    evaluation = model.evaluate(mean)
    ledger = exposure_ledger(source, evaluation)
    settings: dict[str, object] = {
        "schema_version": v["schema_version"],
        "estimator": v["estimator"],
        "source": model.evidence.source,
        "source_format": v["source_format"],
        "source_classification": model.evidence.source_classification,
        "source_sha256": model.evidence.source_sha256,
        "year_definition": model.evidence.series.year_definition,
        "discharge_unit": model.evidence.series.discharge_unit,
        "reference_discharge": model.reference_discharge,
        "fixed_log_sd": fixed,
        **prior_metadata(model.prior),
        **proposal_metadata(proposal),
        **sampling_metadata(sampling),
        "outputs": normalized_report_outputs(outputs),
        **source.unit_metadata,
        "declared_year_count": source.declared_year_count,
        "informative_year_count": source.informative_year_count,
        "likelihood_ledger_coordinate": mean[0] if model.fixed_log_sd is not None else _json(mean),
        "likelihood_ledger_at_posterior_mean_coordinate": _json(ledger),
        "single_threshold_plot_admitted": source.positions is not None and not source.risk_sets,
        **({"multiple_threshold_plot_admitted": True} if source.risk_sets else {}),
        **({"systematic_censor_rank_plot_admitted": True} if source.censor_rank_bounds else {}),
        **(source.report_fields if isinstance(source, MarkedSource) else {}),
        "precision_status": MCSE_MODE if mcse else "not_assessed",
        **replay_settings(run.particles, v["schema_version"]),
    }
    if model.independent_marked_training:
        settings["independent_regional_training"] = True
    if regional is not None:
        settings["prior_mode"] = LegacyPriorMode.REGIONAL.value
        settings["regional_prior_source"] = _json(v["prior"])
    if fixed is None:
        settings["likelihood_ledger_coordinate_names"] = _json(model.coordinates)
        settings["posterior_coordinate_covariance"] = _json(run.moments.covariance)
    return apply_discharge_advisories(
        replace(result, diagnostics=sampling_diagnostics(run.moments, sampling.draw_count)),
        settings,
        (
            *exact_annual_discharges(row.annual() for row in source.observations),
            *(source.undated if isinstance(source, MarkedSource) else ()),
        ),
        threshold=context.warning_threshold,
    )


def family_exposure_model(
    source: ExposureSource, v: dict[str, object], family: PosteriorFamily
) -> ClassifiedExposureFamilyPosterior:
    coordinates = (GEV_LOCATION, GEV_LOG_SCALE) if family == PosteriorFamily.GEV else (LP3_MEAN, LP3_LOG_SD)
    return ClassifiedExposureFamilyPosterior.from_evidence(
        source.evidence,
        family=family,
        fixed_shape=parse_number(v["fixed_shape"], name="fixed_shape"),
        reference_discharge=parse_optional_number(v["reference_discharge"], name="reference_discharge"),
        prior=parse_gaussian_prior(v["prior"], coordinates, family_label=family.value),
    )


def prepare_family_exposure(request: BayesianRequest) -> PreparedFit:
    raw_source, values = request.data, request.values
    schema = values["schema_version"]
    marked = schema == MARKED_FAMILY_SCHEMA
    v = parse_object(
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
                *({"reporting"} if marked else set()),
            }
        ),
        name="classified family exposure settings",
    )
    family = PosteriorFamily(workflow_for(schema).fit_family(v))
    mcse = not marked and v["precision"] == {"mode": MCSE_MODE}
    if v["source_format"] != (MARKED_FORMAT if marked else EXPOSURE_SOURCE_FORMAT) or (
        v["precision"] is not None and not mcse
    ):
        msg = "fixed-shape GEV/LP3 exposure requires the matching source format and admitted precision"
        raise ValueError(msg)
    digest = _text(v["source_sha256"], name="source_sha256")
    source = (
        parse_marked_source(raw_source, digest, v["reporting"])
        if marked
        else parse_exposure_source(
            raw_source,
            digest,
            unbounded_left=family == PosteriorFamily.GEV,
            discharge_advisory=request.warning_threshold is not None,
        )
    )
    model = family_exposure_model(source, v, family)
    proposal = parse_exposure_proposal(v["proposal"], model.coordinates, family_label=family.value)
    if mcse:
        check_mcse_proposal(model, proposal)
    sampling = parse_sampling(v["sampling"])
    outputs = parse_outputs(v["outputs"])
    if request.frequency_report:
        source.require_family_plot()
        if not outputs.probabilities:
            msg = "GEV/LP3 exposure plots require a requested design quantile"
            raise PlotEligibilityError(msg)
        validate_svg_discharge_unit(source.evidence.series.discharge_unit)
    return PreparedFit(
        record_counts(source.evidence.series, source),
        lambda context: _fit_family_exposure(model, source, proposal, sampling, outputs, mcse, v, context),
    )


def _fit_family_exposure(
    model: ClassifiedExposureFamilyPosterior,
    source: ExposureSource,
    proposal: ExplicitNormalProposal,
    sampling: ExplicitSamplingControls,
    outputs: OutputSettings,
    mcse: bool,
    values: dict[str, object],
    context: FitContext,
) -> FitResult:
    family = model.family
    is_gev = family == PosteriorFamily.GEV
    reasons = tuple(model.raw_mean_undefined_reason(p) for p in outputs.probabilities)
    run = execute_exposure_family_posterior(
        model, proposal=proposal, sampling=sampling, settings_sha256=context.settings_sha256
    )
    probabilities, quantiles = fixed_shape_outputs(model, run.particles, outputs, reasons)
    shape_name = "EVT xi" if is_gev else "log-flow skew"
    warnings = [
        f"Independent fixed-shape {family.value.upper()} classified exposure fit; not native Flike-qualified.",
        "Source bytes and declared hash agree; physical classification, units and year definition remain caller assertions.",
        f"{shape_name}={model.fixed_shape} is a fixed assumption, not an estimated parameter.",
        "Missing and excluded observations are retained, not counted as threshold non-events.",
        "Unmeasured exceedances are exchangeable counts, not fabricated yearly peak magnitudes.",
        *((MARKED_LAW_WARNING,) if isinstance(source, MarkedSource) else ()),
        MCSE_NOTE
        if mcse
        else "Monte Carlo precision: not_assessed; global weight gates are not output-specific precision acceptance.",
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
    if mcse:
        result = with_predictive_mcse(result, model, run.particles)
    mean = tuple(parameter.mean for parameter in run.moments.parameters)
    ledger = exposure_ledger(source, model.evaluate(mean))
    settings: dict[str, object] = {
        "schema_version": values["schema_version"],
        "estimator": values["estimator"],
        "source": model.source,
        "source_format": values["source_format"],
        "source_classification": model.source_classification,
        "source_sha256": model.source_sha256,
        "year_definition": model.series.year_definition,
        "discharge_unit": model.series.discharge_unit,
        "reference_discharge": model.reference_discharge,
        "fixed_shape": model.fixed_shape,
        "fixed_log_scale": None,
        **prior_metadata(model.prior),
        **proposal_metadata(proposal),
        **sampling_metadata(sampling),
        "outputs": normalized_report_outputs(outputs),
        **source.unit_metadata,
        **(source.report_fields if isinstance(source, MarkedSource) else {}),
        "declared_year_count": source.declared_year_count,
        "informative_year_count": source.informative_year_count,
        "likelihood_ledger_coordinate": _json(mean),
        "likelihood_ledger_coordinate_names": _json(model.coordinates),
        "likelihood_ledger_at_posterior_mean_coordinate": _json(ledger),
        "posterior_coordinate_covariance": _json(run.moments.covariance),
        "single_threshold_plot_admitted": source.has_historical_positions and not source.risk_sets,
        **({"multiple_threshold_plot_admitted": True} if source.has_historical_positions and source.risk_sets else {}),
        **({"systematic_censor_rank_plot_admitted": True} if source.censor_rank_bounds else {}),
        "precision_status": MCSE_MODE if mcse else "not_assessed",
        **replay_settings(run.particles, values["schema_version"]),
    }
    return apply_discharge_advisories(
        replace(result, diagnostics=sampling_diagnostics(run.moments, sampling.draw_count)),
        settings,
        (
            *exact_annual_discharges(row.annual() for row in source.observations),
            *(source.undated if isinstance(source, MarkedSource) else ()),
        ),
        threshold=context.warning_threshold,
    )
