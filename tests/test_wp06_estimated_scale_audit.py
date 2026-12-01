"""Explicit estimated-scale admission, whole reference containment, and refusal tests."""

from dataclasses import replace
from decimal import Decimal
from hashlib import sha256
from math import isclose
from statistics import NormalDist
from unittest.mock import patch

import pytest

from ffa_methods import importance_precision
from ffa_methods.bayesian_outputs import ImportanceParticles
from ffa_methods.censored_reference import CensoredReferenceError, ReferenceBounds
from ffa_methods.contracts import (
    AnnualObservation,
    EvidenceStatus,
    ExposureKind,
    ObservationKind,
    ObservationSeries,
    ResultMeaning,
    RunProvenance,
)
from ffa_methods.estimated_inverse_reference import EstimatedScaleDesignReference, EstimatedScalePredictiveReference
from ffa_methods.estimated_scale_reference import EstimatedScaleControls, EstimatedScaleKind, EstimatedScaleRequest
from ffa_methods.importance_estimated_reference import bound_estimated_scale_reference
from ffa_methods.importance_precision import PrecisionPlan, PrecisionRequest, PrecisionState, audit_lognormal_precision
from ffa_methods.importance_sampling import ExplicitNormalProposal, ExplicitSamplingControls
from ffa_methods.lognormal_posterior import (
    LOG_SD_COORDINATE,
    MEAN_COORDINATE,
    SOURCE_CLASSIFICATION,
    ClassifiedLognormalPosterior,
)
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode
from ffa_methods.return_period_reference import ReturnPeriodInverseReference


def _inputs() -> tuple[ClassifiedLognormalPosterior, ExplicitNormalProposal, RunProvenance, PrecisionPlan]:
    # Single left-censored record and small, explicit correlated-free scale
    # variance. The upper bound equals the reference discharge. Symmetry is
    # deliberately broken by the single censor direction.
    model = ClassifiedLognormalPosterior(
        series=ObservationSeries(
            discharge_unit="m3/s",
            year_definition="calendar year",
            annual=(
                AnnualObservation(
                    year=2000, kind=ObservationKind.LEFT_CENSORED, exposure=ExposureKind.SYSTEMATIC, upper_bound=2.0
                ),
                AnnualObservation(year=2001, kind=ObservationKind.MISSING, exposure=ExposureKind.SYSTEMATIC),
                AnnualObservation(
                    year=2002, kind=ObservationKind.EXCLUDED, exposure=ExposureKind.SYSTEMATIC, value=0.0
                ),
            ),
        ),
        source="original synthetic classified annual maxima",
        source_sha256=sha256(b"single left-censor estimated-scale synthetic identity").hexdigest(),
        source_classification=SOURCE_CLASSIFICATION,
        reference_discharge=2.0,
        fixed_log_sd=None,
        prior=JointGaussianPrior(
            coordinates=(MEAN_COORDINATE, LOG_SD_COORDINATE),
            means=(0.0, 0.0),
            covariance=((0.0009765625, 0.0), (0.0, 0.00390625)),
            source="explicit independent Gaussian prior",
            mode=LegacyPriorMode.SUPPLIED,
        ),
    )
    proposal = ExplicitNormalProposal(
        coordinates=model.coordinates,
        means=model.prior.means,
        covariance=model.prior.covariance,
        source="prior proposal",
    )
    provenance = RunProvenance(
        compatibility_profile="synthetic estimated-scale left censoring",
        method_id="importance-sampling-reference",
        method_version="test",
        package_version="test",
        evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
        input_sha256=model.source_sha256,
    )
    plan = PrecisionPlan(
        primary=ExplicitSamplingControls(
            draw_count=40, random_seed=51, minimum_effective_size=20, maximum_single_weight=0.1
        ),
        audit_seeds=(52, 53),
        maximum_total_draws=120,
        maximum_scalar_evaluations=1_000_000,
        alpha=0.001,
        minimum_side_count=2,
        minimum_side_ess=2.0,
        maximum_log_ratio=2.0,
        criterion_source="small fixed-budget regression of the reference containment and refusal policy",
        estimated_scale_reference_controls=EstimatedScaleControls(
            extent=4, dyadic_level=2, maximum_cells=1024, maximum_cell_terms=10000
        ),
    )
    return model, proposal, provenance, plan


def _requests() -> tuple[PrecisionRequest, ...]:
    return (
        PrecisionRequest(meaning="parameter_mean", absolute_tolerance=0.1),
        PrecisionRequest(
            meaning=ResultMeaning.EXPECTED_NON_EXCEEDANCE_PROBABILITY, discharge=2.0, absolute_tolerance=0.1
        ),
        PrecisionRequest(
            meaning=ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY, discharge=2.0, absolute_tolerance=0.1
        ),
        PrecisionRequest(meaning=ResultMeaning.RETURN_PERIOD_FROM_EXPECTED_AEP, discharge=2.0, absolute_tolerance=0.5),
        PrecisionRequest(meaning=ResultMeaning.POSTERIOR_MEAN_QUANTILE, non_exceedance=0.9, absolute_tolerance=1.0),
        PrecisionRequest(
            meaning=ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE, non_exceedance=0.9, absolute_tolerance=1.0
        ),
    )


def test_estimated_scale_explicit_route_keeps_full_reference_and_schedule() -> None:
    model, proposal, provenance, plan = _inputs()
    requests = _requests()
    audit = audit_lognormal_precision(
        model=model, proposal=proposal, provenance=provenance, plan=plan, requests=requests
    )
    bound = audit.estimated_scale_reference
    assert bound is not None
    assert bound.ratio_eligible
    assert bound.model is model
    assert bound.proposal is proposal
    assert not bound.reference.inputs.exact_flows
    assert len(bound.reference.inputs.censor_events) == 1
    assert bound.reference.normalizer.contains(Decimal("0.5"))
    assert bound.log_ratio_upper is not None
    assert 0.69 < bound.log_ratio_upper < 1.0
    assert audit.completed_count == audit.attempted_count == len(plan.seeds)
    assert tuple(attempt.seed for attempt in audit.attempts) == plan.seeds
    assert audit.states == (PrecisionState.CONDITIONAL_PASS,) * 4 + (
        PrecisionState.UNDEFINED,
        PrecisionState.INDETERMINATE,
    )
    # Conditional Normal integration gives E(mu | left censor) and
    # E(F | left censor) via the bivariate Normal orthant formula.
    # Independent eta quadrature provides these numerical cross-checks.
    expected = (
        Decimal("-0.0007803205570087061"),
        Decimal("0.5003129746914993"),
        Decimal("0.49968702530850073"),
        Decimal("2.001252682882074"),
    )
    for attempt in audit.attempts:
        for index in range(4):
            output = attempt.outputs[index]
            reference = output.reference_interval
            assert reference is not None
            assert output.reference is None
            assert reference.contains(expected[index])
            assert output.estimate is not None
            assert output.window is not None
            if attempt.seed != plan.primary.random_seed:
                (check,) = output.scalar_checks
                assert check.reference is not None
                assert check.interval is not None
                assert output.integration_interval is not None
                assert output.window.contains(output.integration_interval.lower)
                assert output.window.contains(output.integration_interval.upper)
    # Tight window must not be accepted merely because a reference midpoint
    # appears close. No new output may claim a divergent finite mean.
    narrow = replace(requests[2], absolute_tolerance=1e-12)
    rejected = audit_lognormal_precision(
        model=model, proposal=proposal, provenance=provenance, plan=plan, requests=(narrow, requests[-2])
    )
    assert rejected.states[0] != PrecisionState.CONDITIONAL_PASS
    assert rejected.states[1] == PrecisionState.UNDEFINED


def test_estimated_scale_route_is_explicit_and_budgeted() -> None:
    model, proposal, provenance, plan = _inputs()
    controls = plan.estimated_scale_reference_controls
    assert controls is not None
    request = _requests()[2]
    for variant, reason in (
        (replace(plan, estimated_scale_reference_controls=None), "independent production reference"),
        (replace(plan, maximum_log_ratio=0.1), "normalized ratio ceiling exceeded"),
        (replace(plan, estimated_scale_reference_controls=replace(controls, maximum_cell_terms=1)), "cell-term budget"),
    ):
        result = audit_lognormal_precision(
            model=model, proposal=proposal, provenance=provenance, plan=variant, requests=(request,)
        )
        assert result.attempted_count == 0
        assert result.states == (PrecisionState.INDETERMINATE,)
        assert tuple(attempt.seed for attempt in result.attempts) == plan.seeds
        assert all(attempt.reason is not None and reason in attempt.reason for attempt in result.attempts)


def test_estimated_reference_preserves_identity_and_refuses_narrow_proposal() -> None:
    model, proposal, _, plan = _inputs()
    controls = plan.estimated_scale_reference_controls
    assert controls is not None
    controls = replace(controls, dyadic_level=0)
    request = EstimatedScaleRequest(kind=EstimatedScaleKind.EXPECTED_AEP, argument=2.0)
    narrow = replace(proposal, covariance=((0.00048828125, 0.0), (0.0, 0.001953125)))
    reference = bound_estimated_scale_reference(
        model=model, proposal=narrow, controls=controls, requests=(request,), maximum_log_ratio=10.0
    )
    assert not reference.ratio_eligible
    assert reference.log_ratio_upper is None
    assert reference.model is model
    assert reference.proposal is narrow
    assert reference.reference.normalizer.contains(Decimal("0.5"))
    wrong = replace(proposal, coordinates=("wrong.mu", "wrong.eta"))
    with pytest.raises(CensoredReferenceError, match="coordinates"):
        bound_estimated_scale_reference(
            model=model, proposal=wrong, controls=controls, requests=(request,), maximum_log_ratio=10.0
        )


def test_estimated_scale_transforms_use_joint_mean_and_log_moment_references() -> None:
    model, proposal, provenance, plan = _inputs()
    controls = plan.estimated_scale_reference_controls
    assert controls is not None
    # Larger fixed reference extent resolves omitted exponential-moment
    # tails; retain the 40 draws and the existing three scheduled seeds.
    plan = replace(
        plan,
        estimated_scale_reference_controls=replace(controls, extent=6, maximum_cells=2304, maximum_cell_terms=15000),
    )
    requests = (
        PrecisionRequest(
            meaning=ResultMeaning.QUANTILE_AT_EXPECTED_PARAMETERS, non_exceedance=0.2, absolute_tolerance=0.12
        ),
        PrecisionRequest(
            meaning=ResultMeaning.QUANTILE_AT_EXPECTED_PARAMETERS, non_exceedance=0.9, absolute_tolerance=1.2
        ),
        PrecisionRequest(
            meaning=ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT,
            non_exceedance=0.2,
            log_moment="mean",
            absolute_tolerance=0.1,
        ),
        PrecisionRequest(
            meaning=ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT,
            non_exceedance=0.9,
            log_moment="mean",
            absolute_tolerance=0.1,
        ),
    )
    evaluations, critical = plan.preflight(requests)
    assert evaluations == 5220
    assert critical == -NormalDist().inv_cdf(plan.alpha / 24)
    with pytest.raises(ValueError, match="precision output evaluations exceed the declared budget"):
        replace(plan, maximum_scalar_evaluations=evaluations - 1).preflight(requests)
    audit = audit_lognormal_precision(
        model=model, proposal=proposal, provenance=provenance, plan=plan, requests=requests
    )
    assert audit.completed_count == audit.attempted_count == len(plan.seeds)
    assert audit.states == (PrecisionState.CONDITIONAL_PASS,) * 4
    bound = audit.estimated_scale_reference
    assert bound is not None
    assert bound.ratio_eligible
    assert all(isinstance(item.request, EstimatedScaleRequest) for item in bound.reference.values)
    kinds = {item.request.kind for item in bound.reference.values if isinstance(item.request, EstimatedScaleRequest)}
    assert kinds == {
        EstimatedScaleKind.MEAN_MU,
        EstimatedScaleKind.MEAN_ETA,
        EstimatedScaleKind.EXP_ETA,
    }
    # Exact conditional symmetry gives E[eta]=0 and
    # E[exp(eta)]=exp(Var(eta)/2); independent eta quadrature gives E[mu].
    # These values distinguish the two different design estimands.
    expected = (
        Decimal("0.8613499823593638"),
        Decimal("7.198829371758733"),
        Decimal("-0.06553493801885917"),
        Decimal("0.858349994499808"),
    )
    for attempt in audit.attempts:
        for index, output in enumerate(attempt.outputs):
            reference = output.reference_interval
            assert reference is not None
            assert reference.contains(expected[index])
            assert output.window is not None
            assert output.estimate is not None
            if attempt.seed != plan.primary.random_seed:
                assert len(output.scalar_checks) == (2 if index < 2 else 1)
                assert output.integration_interval is not None
                assert output.window.contains(output.integration_interval.lower)
                assert output.window.contains(output.integration_interval.upper)
                for check in output.scalar_checks:
                    assert check.interval is not None
                    assert isinstance(check.reference, ReferenceBounds)
                    assert Decimal(check.interval.lower) <= check.reference.lower
                    assert check.reference.upper <= Decimal(check.interval.upper)


def test_estimated_scale_centered_sd_requires_complete_two_moment_intervals() -> None:
    model, proposal, provenance, plan = _inputs()
    controls = plan.estimated_scale_reference_controls
    assert controls is not None
    plan = replace(
        plan,
        estimated_scale_reference_controls=replace(controls, extent=6, maximum_cells=2304, maximum_cell_terms=19413),
    )
    probabilities = (0.2, 0.5, 0.9)
    requests = tuple(
        PrecisionRequest(
            meaning=ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT,
            non_exceedance=p,
            log_moment="standard_deviation",
            absolute_tolerance=0.08,
        )
        for p in probabilities
    )
    reserved, critical = plan.preflight(requests)
    assert reserved == 4392
    assert critical == -NormalDist().inv_cdf(plan.alpha / 24)
    with pytest.raises(ValueError, match="precision output evaluations exceed the declared budget"):
        replace(plan, maximum_scalar_evaluations=reserved - 1).preflight(requests)
    audit = audit_lognormal_precision(
        model=model, proposal=proposal, provenance=provenance, plan=plan, requests=requests
    )
    assert audit.completed_count == audit.attempted_count == len(plan.seeds)
    assert tuple(attempt.seed for attempt in audit.attempts) == plan.seeds
    # Independent conditional Gaussian quadrature and separately computed
    # cell ranges predict two unresolved second-moment enclosures on seed
    # 53 and a complete conditional pass for the upper-design log SD.
    assert audit.states == (
        PrecisionState.INDETERMINATE,
        PrecisionState.INDETERMINATE,
        PrecisionState.CONDITIONAL_PASS,
    )
    bound = audit.estimated_scale_reference
    assert bound is not None
    assert bound.ratio_eligible
    assert bound.reference.reserved_cell_terms == 19413
    expected = (
        ("-0.0024257183395449645", "0.0037598732977766106", "0.026609138869401954"),
        ("-0.000780320557008706", "0.0009765625", "0.013567470827984521"),
        ("0.0017251558022332114", "0.007439965209341962", "0.037452678472623686"),
    )
    for index, probability in enumerate(probabilities):
        first, second = bound.reference.values[2 * index : 2 * index + 2]
        assert isinstance(first.request, EstimatedScaleRequest)
        assert isinstance(second.request, EstimatedScaleRequest)
        assert first.request.kind == EstimatedScaleKind.CENTERED_LOG_MEAN
        assert second.request.kind == EstimatedScaleKind.CENTERED_LOG_SECOND
        assert first.request.non_exceedance == second.request.non_exceedance == probability
        assert first.request.argument == second.request.argument == NormalDist().inv_cdf(probability)
        assert first.bounds is not None
        assert second.bounds is not None
        assert first.bounds.contains(Decimal(expected[index][0]))
        assert second.bounds.contains(Decimal(expected[index][1]))
        for attempt in audit.attempts:
            output = attempt.outputs[index]
            assert output.reference_interval is not None
            assert output.reference_interval.contains(Decimal(expected[index][2]))
            assert output.estimate is not None
            assert output.window is not None
            if attempt.seed == plan.primary.random_seed:
                assert output.state == PrecisionState.CONDITIONAL_PASS
                continue
            assert len(output.scalar_checks) == 2
            assert output.scalar_checks[0].reference == first.bounds
            assert output.scalar_checks[1].reference == second.bounds
            assert output.integration_interval is not None
            assert output.window.contains(output.integration_interval.lower)
            assert output.window.contains(output.integration_interval.upper)
            if output.state == PrecisionState.CONDITIONAL_PASS:
                for check in output.scalar_checks:
                    assert check.interval is not None
                    assert isinstance(check.reference, ReferenceBounds)
                    assert Decimal(check.interval.lower) <= check.reference.lower
                    assert check.reference.upper <= Decimal(check.interval.upper)
    for output in audit.attempts[-1].outputs[:2]:
        assert output.state == PrecisionState.INDETERMINATE
        assert output.reason == "centered moment reference enclosure is not fully contained"


def test_estimated_scale_centered_sd_budget_refuses_before_draws() -> None:
    model, proposal, provenance, plan = _inputs()
    controls = plan.estimated_scale_reference_controls
    assert controls is not None
    plan = replace(plan, estimated_scale_reference_controls=replace(controls, maximum_cell_terms=1))
    request = PrecisionRequest(
        meaning=ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT,
        non_exceedance=0.9,
        log_moment="standard_deviation",
        absolute_tolerance=0.08,
    )
    result = audit_lognormal_precision(
        model=model, proposal=proposal, provenance=provenance, plan=plan, requests=(request,)
    )
    assert result.attempted_count == 0
    assert result.states == (PrecisionState.INDETERMINATE,)
    assert tuple(attempt.seed for attempt in result.attempts) == plan.seeds
    assert all(attempt.reason is not None and "cell-term budget" in attempt.reason for attempt in result.attempts)


def test_estimated_scale_finite_lower_design_mean_fixed_budget() -> None:
    model, proposal, provenance, plan = _inputs()
    controls = plan.estimated_scale_reference_controls
    assert controls is not None
    plan = replace(
        plan,
        estimated_scale_reference_controls=replace(
            controls, extent=6, dyadic_level=3, maximum_cells=9216, maximum_cell_terms=46941
        ),
    )
    cases = ((0.001, 0.1), (0.2, 0.25), (0.5, 0.5), (0.9, 1.0))
    requests = tuple(
        PrecisionRequest(meaning=ResultMeaning.POSTERIOR_MEAN_QUANTILE, non_exceedance=p, absolute_tolerance=d)
        for p, d in cases
    )
    audit = audit_lognormal_precision(
        model=model, proposal=proposal, provenance=provenance, plan=plan, requests=requests
    )
    assert audit.completed_count == 3
    assert audit.states == (PrecisionState.CONDITIONAL_PASS,) * 3 + (PrecisionState.UNDEFINED,)
    bound = audit.estimated_scale_reference
    assert bound is not None
    assert bound.ratio_eligible
    assert bound.reference.reserved_cell_terms == 46941
    expected = (Decimal("0.0920989886649177"), Decimal("0.8615455485281986"), Decimal("1.999415397877335"))
    for index, oracle in enumerate(expected):
        for attempt in audit.attempts:
            output = attempt.outputs[index]
            reference = output.reference_interval
            assert reference is not None
            assert reference.contains(oracle)
            if attempt.seed != plan.primary.random_seed:
                (check,) = output.scalar_checks
                assert check.reference == reference
                assert check.interval is not None
                assert Decimal(check.interval.lower) <= reference.lower
                assert reference.upper <= Decimal(check.interval.upper)
        assert audit.attempts[0].outputs[index].estimate is not None
    assert all(attempt.outputs[-1].estimate is None for attempt in audit.attempts)
    controls = plan.estimated_scale_reference_controls
    assert controls is not None
    refused = audit_lognormal_precision(
        model=model,
        proposal=proposal,
        provenance=provenance,
        plan=replace(plan, estimated_scale_reference_controls=replace(controls, maximum_cell_terms=46940)),
        requests=requests,
    )
    assert refused.attempted_count == 0
    assert refused.states == (PrecisionState.INDETERMINATE,) * 3 + (PrecisionState.UNDEFINED,)


def test_finite_lower_mean_refuses_lost_positive_sample_contributions() -> None:
    model, _, provenance, _ = _inputs()
    request = PrecisionRequest(
        meaning=ResultMeaning.POSTERIOR_MEAN_QUANTILE, non_exceedance=0.5, absolute_tolerance=0.5
    )
    # Deliberately constructed numerical edge fixtures, not an inference run.
    particles = ImportanceParticles(
        coordinates=model.coordinates,
        draws=((-800.0, 0.0), (0.0, 0.0)),
        log_likelihood=(0.0, 0.0),
        log_prior=(0.0, 0.0),
        log_proposal=(0.0, 0.0),
        provenance=provenance,
        proposal_description="synthetic underflow fixture",
        random_stream_description="deterministic test",
    )
    sample = importance_precision._sample_output  # noqa: SLF001  # pyright: ignore[reportPrivateUsage]
    with pytest.raises(importance_precision.PrecisionUnavailableError, match="positive finite quantity"):
        sample(model, particles, request)
    lost = replace(particles, draws=((0.0, 0.0), (1.0, 0.0)), log_likelihood=(-1000.0, 0.0))
    with pytest.raises(importance_precision.PrecisionUnavailableError, match="positive target weight lost"):
        sample(model, lost, request)


def _predictive_requests() -> tuple[PrecisionRequest, ...]:
    return (
        PrecisionRequest(
            meaning=ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE, non_exceedance=0.1, absolute_tolerance=0.15
        ),
        PrecisionRequest(
            meaning=ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE, non_exceedance=0.999, absolute_tolerance=12.0
        ),
        PrecisionRequest(meaning=ResultMeaning.POSTERIOR_MEDIAN_QUANTILE, non_exceedance=0.9, absolute_tolerance=1.0),
        PrecisionRequest(meaning=ResultMeaning.POSTERIOR_MEAN_QUANTILE, non_exceedance=0.9, absolute_tolerance=1.0),
    )


def _predictive_plan(plan: PrecisionPlan) -> PrecisionPlan:
    return replace(
        plan,
        estimated_scale_predictive_inverse=True,
        estimated_scale_reference_controls=EstimatedScaleControls(
            extent=6, dyadic_level=2, maximum_cells=6912, maximum_cell_terms=32774
        ),
    )


def test_estimated_predictive_inverse_strict_reference_and_replicate_brackets() -> None:
    model, proposal, provenance, plan = _inputs()
    plan = _predictive_plan(plan)
    requests = _predictive_requests()
    audit = audit_lognormal_precision(
        model=model, proposal=proposal, provenance=provenance, plan=plan, requests=requests
    )
    assert audit.completed_count == 3
    assert audit.states == (
        PrecisionState.CONDITIONAL_PASS,
        PrecisionState.CONDITIONAL_PASS,
        PrecisionState.INDETERMINATE,
        PrecisionState.UNDEFINED,
    )
    assert isclose(audit.critical_value, -NormalDist().inv_cdf(plan.alpha / 24), rel_tol=1e-14, abs_tol=0.0)
    reservation = audit.inverse_reference_reservation
    assert reservation is not None
    assert reservation.cells == 6912
    assert reservation.cell_terms == 32774
    bound = audit.estimated_scale_reference
    assert bound is not None
    assert bound.ratio_eligible
    assert bound.reference.reserved_cell_terms == 4770
    cases = (
        (0.5535351784990095, 0.5619874508380731, "0.05776533047122537", "0.15117228474532232"),
        (46.310957013289396, 46.41005196960327, "0.0024997087345137465", "0.0004670448409345976"),
    )
    for index, (population, primary_estimate, low, high) in enumerate(cases):
        first = audit.attempts[0].outputs[index]
        assert first.estimate is not None
        assert isclose(first.estimate, primary_estimate, rel_tol=1e-12, abs_tol=0.0)
        assert first.window is not None
        assert first.window.contains(population)
        reference = first.inverse_reference
        assert isinstance(reference, EstimatedScalePredictiveReference)
        assert reference.survival == (index == 1)
        assert reference.evidence.reserved_cell_terms == 14002
        assert reference.evidence.normalizer == bound.reference.normalizer
        target = Decimal(1 - requests[index].inverse_level if reference.survival else requests[index].inverse_level)
        for side, (endpoint, oracle) in enumerate(zip(reference.endpoints, (low, high), strict=True)):
            probability = endpoint.probability
            assert probability is not None
            assert probability.contains(Decimal(oracle))
            below = (side == 0) != reference.survival
            assert probability.upper < target if below else probability.lower > target
            for attempt in audit.attempts[1:]:
                output = attempt.outputs[index]
                assert output.inverse_reference == reference
                checked = output.inverse_endpoint_checks[side]
                assert checked.discharge == endpoint.discharge
                assert checked.state == PrecisionState.CONDITIONAL_PASS
                check = checked.scalar_check
                assert check is not None
                assert check.reference == probability
                assert check.interval is not None
                assert Decimal(check.interval.lower) <= probability.lower
                assert probability.upper <= Decimal(check.interval.upper)
                assert Decimal(check.interval.upper) < target if below else Decimal(check.interval.lower) > target
    assert all(attempt.outputs[-1].estimate is None for attempt in audit.attempts)
    incomplete = replace(audit, attempts=audit.attempts[:-1])
    assert incomplete.states == (PrecisionState.INDETERMINATE,) * len(requests)


def test_estimated_predictive_aggregate_budget_refuses_before_draws() -> None:
    model, proposal, provenance, plan = _inputs()
    plan = _predictive_plan(plan)
    controls = plan.estimated_scale_reference_controls
    assert controls is not None
    requests = _predictive_requests()
    for smaller in (replace(controls, maximum_cells=6911), replace(controls, maximum_cell_terms=32773)):
        with patch.object(importance_precision, "independent_importance_sample") as sampler:
            audit = audit_lognormal_precision(
                model=model,
                proposal=proposal,
                provenance=provenance,
                plan=replace(plan, estimated_scale_reference_controls=smaller),
                requests=requests,
            )
        sampler.assert_not_called()
        assert audit.attempted_count == 0
        assert tuple(attempt.seed for attempt in audit.attempts) == plan.seeds
        assert audit.states == (PrecisionState.INDETERMINATE,) * 3 + (PrecisionState.UNDEFINED,)
        assert all("aggregate estimated-scale inverse" in str(attempt.reason) for attempt in audit.attempts)


def test_estimated_predictive_ratio_and_failed_stream_refusal() -> None:
    model, proposal, provenance, plan = _inputs()
    plan = _predictive_plan(plan)
    requests = _predictive_requests()
    with pytest.raises(ValueError, match="requires explicit estimated-scale"):
        replace(plan, estimated_scale_reference_controls=None)
    # A valid but deliberately narrow proposal cannot establish ratio admission.
    narrow = replace(proposal, covariance=((0.0005, 0.0), (0.0, 0.002)))
    audit = audit_lognormal_precision(model=model, proposal=narrow, provenance=provenance, plan=plan, requests=requests)
    assert audit.attempted_count == 0
    assert audit.states == (PrecisionState.INDETERMINATE,) * 3 + (PrecisionState.UNDEFINED,)
    assert audit.estimated_scale_reference is not None
    assert not audit.estimated_scale_reference.ratio_eligible
    with patch.object(importance_precision, "independent_importance_sample", side_effect=ValueError("failed stream")):
        failed = audit_lognormal_precision(
            model=model, proposal=proposal, provenance=provenance, plan=plan, requests=requests
        )
    assert failed.attempted_count == 3
    assert failed.completed_count == 0
    assert failed.states == (
        PrecisionState.EXECUTION_FAILED,
        PrecisionState.EXECUTION_FAILED,
        PrecisionState.INDETERMINATE,
        PrecisionState.UNDEFINED,
    )


def test_estimated_predictive_unresolved_probability_refusal() -> None:
    model, _, provenance, _ = _inputs()
    particles = ImportanceParticles(
        coordinates=model.coordinates,
        draws=((-800.0, 0.0), (0.0, 0.0)),
        log_likelihood=(0.0, 0.0),
        log_prior=(0.0, 0.0),
        log_proposal=(0.0, 0.0),
        provenance=provenance,
        proposal_description="synthetic extreme probability fixture",
        random_stream_description="deterministic test",
    )
    values = importance_precision._probability_values  # noqa: SLF001  # pyright: ignore[reportPrivateUsage]
    with pytest.raises(importance_precision.PrecisionUnavailableError, match="saturated or underflowed"):
        values(model, particles, 2.0, survival=True)


def _design_inverse_plan(plan: PrecisionPlan) -> PrecisionPlan:
    return replace(
        plan,
        primary=replace(plan.primary, draw_count=400, minimum_effective_size=200, maximum_single_weight=0.01),
        maximum_total_draws=1200,
        alpha=0.05,
        minimum_side_count=8,
        minimum_side_ess=8.0,
        estimated_scale_inverse=True,
        estimated_scale_reference_controls=EstimatedScaleControls(
            extent=6, dyadic_level=3, maximum_cells=36864, maximum_cell_terms=186651
        ),
    )


def _design_inverse_requests() -> tuple[PrecisionRequest, ...]:
    return (
        PrecisionRequest(meaning=ResultMeaning.POSTERIOR_MEDIAN_QUANTILE, non_exceedance=0.9, absolute_tolerance=0.6),
        PrecisionRequest(
            meaning=ResultMeaning.QUANTILE_MONTE_CARLO_PROBABILITY_LIMIT,
            non_exceedance=0.9,
            interval_mass=0.8,
            side="lower",
            absolute_tolerance=0.35,
        ),
        PrecisionRequest(
            meaning=ResultMeaning.QUANTILE_MONTE_CARLO_PROBABILITY_LIMIT,
            non_exceedance=0.9,
            interval_mass=0.8,
            side="upper",
            absolute_tolerance=0.5,
        ),
    )


def test_estimated_design_inverse_strict_reference_and_replicate_brackets() -> None:
    model, proposal, provenance, plan = _inputs()
    plan = _design_inverse_plan(plan)
    requests = _design_inverse_requests()
    audit = audit_lognormal_precision(
        model=model, proposal=proposal, provenance=provenance, plan=plan, requests=requests
    )
    assert audit.completed_count == 3
    assert audit.states == (PrecisionState.CONDITIONAL_PASS,) * 3
    assert isclose(audit.critical_value, -NormalDist().inv_cdf(plan.alpha / 24), rel_tol=1e-14, abs_tol=0.0)
    reservation = audit.inverse_reference_reservation
    assert reservation is not None
    assert reservation.cells == 36864
    assert reservation.cell_terms == 186651
    bound = audit.estimated_scale_reference
    assert bound is not None
    assert bound.reference.reserved_cell_terms == 18690
    cases = (
        (7.201213417029973, 7.233579277080046, "0.16399533811789382", "0.8302148511599021"),
        (6.471923388822171, 6.501496717936133, "0.02741023370371056", "0.2784682154281224"),
        (8.070085425680325, 7.9771455242005365, "0.3327187142753883", "0.03516461576331893"),
    )
    for index, (population, primary_estimate, low, high) in enumerate(cases):
        first = audit.attempts[0].outputs[index]
        assert first.estimate is not None
        assert isclose(first.estimate, primary_estimate, rel_tol=1e-12, abs_tol=0.0)
        assert first.window is not None
        assert first.window.contains(population)
        reference = first.inverse_reference
        assert isinstance(reference, EstimatedScaleDesignReference)
        assert reference.survival == (index == 2)
        assert reference.design_non_exceedance == 0.9
        assert reference.evidence.reserved_cell_terms == 55827
        assert reference.evidence.normalizer == bound.reference.normalizer
        target = Decimal(1 - requests[index].inverse_level if reference.survival else requests[index].inverse_level)
        for side, (endpoint, oracle) in enumerate(zip(reference.endpoints, (low, high), strict=True)):
            assert endpoint.indicator.survival == reference.survival
            probability = endpoint.probability
            assert probability is not None
            assert probability.contains(Decimal(oracle))
            below = (side == 0) != reference.survival
            assert probability.upper < target if below else probability.lower > target
            for attempt in audit.attempts[1:]:
                output = attempt.outputs[index]
                assert output.inverse_reference == reference
                checked = output.inverse_endpoint_checks[side]
                assert checked.discharge == endpoint.discharge
                assert checked.state == PrecisionState.CONDITIONAL_PASS
                check = checked.scalar_check
                assert check is not None
                assert check.reference == probability
                assert check.interval is not None
                assert Decimal(check.interval.lower) <= probability.lower
                assert probability.upper <= Decimal(check.interval.upper)
                assert Decimal(check.interval.upper) < target if below else Decimal(check.interval.lower) > target
    assert replace(audit, attempts=audit.attempts[:-1]).states == (PrecisionState.INDETERMINATE,) * 3


def test_estimated_design_inverse_aggregate_budget_and_route_refusal() -> None:
    model, proposal, provenance, plan = _inputs()
    plan = _design_inverse_plan(plan)
    requests = _design_inverse_requests()
    controls = plan.estimated_scale_reference_controls
    assert controls is not None
    with pytest.raises(ValueError, match="choose exactly one estimated-scale inverse"):
        replace(plan, estimated_scale_predictive_inverse=True)
    for smaller in (replace(controls, maximum_cells=36863), replace(controls, maximum_cell_terms=186650)):
        with patch.object(importance_precision, "independent_importance_sample") as sampler:
            refused = audit_lognormal_precision(
                model=model,
                proposal=proposal,
                provenance=provenance,
                plan=replace(plan, estimated_scale_reference_controls=smaller),
                requests=requests,
            )
        sampler.assert_not_called()
        assert refused.attempted_count == 0
        assert tuple(attempt.seed for attempt in refused.attempts) == plan.seeds
        assert refused.states == (PrecisionState.INDETERMINATE,) * 3
        assert all("aggregate estimated-scale inverse" in str(attempt.reason) for attempt in refused.attempts)


def test_estimated_return_period_limits_full_endpoint_and_replicate_acceptance() -> None:
    model, proposal, provenance, plan = _inputs()
    plan = replace(
        _design_inverse_plan(plan),
        return_period_inverse=True,
        minimum_side_count=4,
        minimum_side_ess=4.0,
        estimated_scale_reference_controls=EstimatedScaleControls(
            extent=6, dyadic_level=3, maximum_cells=27648, maximum_cell_terms=131374
        ),
    )
    requests = (
        PrecisionRequest(
            meaning=ResultMeaning.RETURN_PERIOD_MONTE_CARLO_PROBABILITY_LIMIT,
            discharge=4.0,
            interval_mass=0.8,
            side="lower",
            absolute_tolerance=0.22,
        ),
        PrecisionRequest(
            meaning=ResultMeaning.RETURN_PERIOD_MONTE_CARLO_PROBABILITY_LIMIT,
            discharge=4.0,
            interval_mass=0.8,
            side="upper",
            absolute_tolerance=0.25,
        ),
    )
    audit = audit_lognormal_precision(
        model=model, proposal=proposal, provenance=provenance, plan=plan, requests=requests
    )
    assert audit.completed_count == 3
    assert audit.states == (PrecisionState.CONDITIONAL_PASS,) * 2
    assert isclose(audit.critical_value, -NormalDist().inv_cdf(plan.alpha / 16), rel_tol=1e-14, abs_tol=0.0)
    reservation = audit.inverse_reference_reservation
    assert reservation is not None
    assert (reservation.cells, reservation.cell_terms) == (27648, 131374)
    assert audit.estimated_scale_reference is not None
    assert audit.estimated_scale_reference.reference.reserved_cell_terms == 18690
    cases = (
        (3.7727926671645857, 3.7991462366388498, "0.014249534912436138", "0.386878924529088"),
        (4.502214840792863, 4.486210380617866, "0.31898652623308954", "0.02814616598897068"),
    )
    for index, (population, primary, low, high) in enumerate(cases):
        first = audit.attempts[0].outputs[index]
        assert first.estimate is not None
        assert isclose(first.estimate, primary, rel_tol=1e-12, abs_tol=0.0)
        assert first.window is not None
        assert first.window.contains(population)
        reference = first.return_period_reference
        assert isinstance(reference, ReturnPeriodInverseReference)
        assert reference.discharge == 4.0
        assert reference.survival == (index == 1)
        assert reference.evidence.reserved_cell_terms == 55956
        assert reference.evidence.normalizer == audit.estimated_scale_reference.reference.normalizer
        target = Decimal(1 - requests[index].inverse_level if reference.survival else requests[index].inverse_level)
        for side, (endpoint, oracle) in enumerate(zip(reference.endpoints, (low, high), strict=True)):
            bounds = endpoint.probability
            assert bounds is not None
            assert bounds.contains(Decimal(oracle))
            below = (side == 0) != reference.survival
            assert bounds.upper < target if below else bounds.lower > target
            for attempt in audit.attempts[1:]:
                output = attempt.outputs[index]
                assert output.return_period_reference == reference
                checked = output.return_period_endpoint_checks[side]
                assert checked.return_period == endpoint.return_period
                assert checked.state == PrecisionState.CONDITIONAL_PASS
                check = checked.scalar_check
                assert check is not None
                assert check.interval is not None
                assert check.reference == bounds
                assert Decimal(check.interval.lower) <= bounds.lower
                assert bounds.upper <= Decimal(check.interval.upper)
                assert Decimal(check.interval.upper) < target if below else Decimal(check.interval.lower) > target
    assert replace(audit, attempts=audit.attempts[:-1]).states == (PrecisionState.INDETERMINATE,) * 2
    controls = plan.estimated_scale_reference_controls
    assert controls is not None
    with pytest.raises(ValueError, match="requires explicit full"):
        replace(plan, estimated_scale_inverse=False)
    for smaller in (replace(controls, maximum_cells=27647), replace(controls, maximum_cell_terms=131373)):
        with patch.object(importance_precision, "independent_importance_sample") as sampler:
            refused = audit_lognormal_precision(
                model=model,
                proposal=proposal,
                provenance=provenance,
                plan=replace(plan, estimated_scale_reference_controls=smaller),
                requests=requests,
            )
        sampler.assert_not_called()
        assert refused.attempted_count == 0
        assert refused.states == (PrecisionState.INDETERMINATE,) * 2
        assert tuple(attempt.seed for attempt in refused.attempts) == plan.seeds


def test_return_period_sample_refuses_saturated_component_probability() -> None:
    model, _, provenance, _ = _inputs()
    request = PrecisionRequest(
        meaning=ResultMeaning.RETURN_PERIOD_MONTE_CARLO_PROBABILITY_LIMIT,
        discharge=2.0,
        interval_mass=0.8,
        side="upper",
        absolute_tolerance=1.0,
    )
    particles = ImportanceParticles(
        coordinates=model.coordinates,
        draws=((-800.0, 0.0), (0.0, 0.0)),
        log_likelihood=(0.0, 0.0),
        log_prior=(0.0, 0.0),
        log_proposal=(0.0, 0.0),
        provenance=provenance,
        proposal_description="synthetic saturated return period",
        random_stream_description="deterministic test",
    )
    sample = importance_precision._inverse_sample  # noqa: SLF001  # pyright: ignore[reportPrivateUsage]
    with pytest.raises(importance_precision.PrecisionUnavailableError, match="saturated or underflowed"):
        sample(model, particles, request)


def test_centered_log_sd_retains_small_scale_contributions_at_a_common_location() -> None:
    model, _, provenance, _ = _inputs()
    particles = ImportanceParticles(
        coordinates=model.coordinates,
        draws=((100.0, -270.0), (100.0, -271.0)),
        log_likelihood=(0.0, 0.0),
        log_prior=(0.0, 0.0),
        log_proposal=(0.0, 0.0),
        provenance=provenance,
        proposal_description="two equal masses",
        random_stream_description="deterministic test",
    )
    request = EstimatedScaleRequest(kind=EstimatedScaleKind.CENTERED_LOG_MEAN, argument=100.0, non_exceedance=0.75)
    sample = importance_precision._centered_sd_sample  # noqa: SLF001  # pyright: ignore[reportPrivateUsage]
    result = sample(particles, request)
    # At mu=center each residual is exp(eta)*sqrt(2)*erfinv(1/2).
    # For two equal masses, log10 SD is their absolute difference divided by 2*ln(10).
    # Reference values evaluated independently at 200 decimal digits.
    assert result.integrands[0] == (float.fromhex("0x1.df1bac3bc3fb9p-391"), float.fromhex("0x1.60820ec496cf0p-392"))
    expected_sd = float.fromhex("0x1.070e42fdda8d6p-393")
    assert isclose(result.estimate, expected_sd, rel_tol=2**-52)
