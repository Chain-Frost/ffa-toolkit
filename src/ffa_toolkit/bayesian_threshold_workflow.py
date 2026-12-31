"""Prepare and execute ARR threshold-represented Bayesian fits."""

from dataclasses import replace
from hashlib import sha256

from ffa_toolkit.bayesian_outputs import weighted_quantile
from ffa_toolkit.bayesian_settings import (
    SYSTEMATIC_FIELDS,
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
from ffa_toolkit.bayesian_workflow_common import (
    BayesianRequest,
    FitContext,
    FitResult,
    PreparedFit,
    prior_metadata,
    proposal_metadata,
    record_counts,
    replay_command,
    replay_settings,
    sampling_diagnostics,
    sampling_metadata,
)
from ffa_toolkit.contracts import ObservationKind, ObservationSeries
from ffa_toolkit.depth_input import InputConversion
from ffa_toolkit.discharge_advisory import apply_discharge_advisories, exact_annual_discharges
from ffa_toolkit.family_posterior import LP3_MEAN
from ffa_toolkit.importance_sampling import ExplicitNormalProposal, ExplicitSamplingControls
from ffa_toolkit.lognormal_posterior import MEAN_COORDINATE
from ffa_toolkit.report_schema import ARR_POSITIVE_THRESHOLD_SCHEMA, ARR_THRESHOLD_SCHEMA
from ffa_toolkit.report_schema import compact_json as _json
from ffa_toolkit.report_schema import settings_text as _text
from ffa_toolkit.systematic_input import parse_classified_rows, validate_discharge_unit
from ffa_toolkit.wp06_report_bridge import wp06_output_analysis_result
from ffa_toolkit.zero_threshold_posterior import (
    LOGIT_COORDINATE,
    POSITIVE_CLASSIFICATION,
    THRESHOLD_CLASSIFICATION,
    ClassifiedZeroThresholdPosterior,
    execute_zero_threshold_posterior,
)


def _arr_threshold_model(
    raw_ams: bytes, values: dict[str, object], *, shift: InputConversion
) -> ClassifiedZeroThresholdPosterior:
    positive = values.get("schema_version") == ARR_POSITIVE_THRESHOLD_SCHEMA
    classification = POSITIVE_CLASSIFICATION if positive else THRESHOLD_CLASSIFICATION
    threshold_key = "threshold_discharge" if positive else "zero_threshold"
    estimator = "arr_positive_threshold_bayesian" if positive else "arr_zero_threshold_bayesian"
    v = parse_object(
        values,
        SYSTEMATIC_FIELDS | {"source_sha256", "family", threshold_key, "fixed_skew", "fixed_probability"},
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
    validate_discharge_unit(unit)
    fixed = parse_optional_number(v["fixed_probability"], name="fixed_probability")
    mean = MEAN_COORDINATE if family == "lognormal" else LP3_MEAN
    coordinates = (mean, LOGIT_COORDINATE) if fixed is None else (mean,)
    return ClassifiedZeroThresholdPosterior(
        family=family,
        series=ObservationSeries(
            discharge_unit=unit,
            annual=parse_classified_rows(raw_ams, shift=shift, retain_excluded_value=True, allow_threshold_zero=True),
            zero_threshold=parse_number(v[threshold_key], name=threshold_key),
            year_definition=_text(v["year_definition"], name="year_definition"),
            source_file_version="ffa-classified-threshold-annual/1",
        ),
        source=_text(v["source"], name="source"),
        source_sha256=sha256(raw_ams).hexdigest(),
        source_classification=classification,
        reference_discharge=parse_number(v["reference_discharge"], name="reference_discharge"),
        fixed_log_sd=parse_number(v["fixed_log_sd"], name="fixed_log_sd"),
        fixed_skew=parse_number(v["fixed_skew"], name="fixed_skew"),
        fixed_probability=fixed,
        prior=parse_gaussian_prior(v["prior"], coordinates, family_label="threshold-family"),
    )


def prepare_arr_threshold(request: BayesianRequest) -> PreparedFit:
    raw_ams, values = request.data, request.values
    model = _arr_threshold_model(raw_ams, values, shift=request.shift)
    proposal = parse_exposure_proposal(
        values["proposal"], model.coordinates, name="threshold proposal", family_label="threshold-family"
    )
    sampling = parse_sampling(values["sampling"])
    outputs = parse_outputs(values["outputs"], allow_zero_discharge=True)
    return PreparedFit(
        record_counts(model.series),
        lambda context: _fit_arr_threshold(model, proposal, sampling, outputs, values, context),
    )


def _fit_arr_threshold(
    model: ClassifiedZeroThresholdPosterior,
    proposal: ExplicitNormalProposal,
    sampling: ExplicitSamplingControls,
    outputs: OutputSettings,
    values: dict[str, object],
    context: FitContext,
) -> FitResult:
    executed = execute_zero_threshold_posterior(
        model, proposal=proposal, sampling=sampling, settings_sha256=context.settings_sha256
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
        **prior_metadata(model.prior),
        **proposal_metadata(proposal),
        "posterior_coordinate_covariance": _json(run.moments.covariance),
        **sampling_metadata(sampling),
        "outputs": normalized_report_outputs(outputs),
        "precision_status": "not_assessed",
        "replay_command": replay_command(values["schema_version"]),
        **replay_settings(run.particles, values["schema_version"]),
    }
    return apply_discharge_advisories(
        replace(result, diagnostics=sampling_diagnostics(run.moments, sampling.draw_count)),
        settings,
        exact_annual_discharges(model.series.annual),
        threshold=context.warning_threshold,
    )
