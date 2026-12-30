"""Independent conjugate reference and fixed-budget precision failure tests."""

from dataclasses import replace
from math import erfc, exp, fsum, isclose, log, nextafter, sqrt
from statistics import NormalDist
from sys import float_info

import pytest

from ffa_methods import importance_precision
from ffa_methods.bayesian_outputs import ImportanceParticles
from ffa_methods.contracts import EvidenceStatus, ResultMeaning, RunProvenance
from ffa_methods.importance_precision import PrecisionPlan, PrecisionRequest, PrecisionState, audit_lognormal_precision
from ffa_methods.importance_sampling import (
    ExplicitNormalProposal,
    ExplicitPosteriorTarget,
    ExplicitSamplingControls,
    IndependentSamplingResult,
    independent_importance_sample,
)
from ffa_methods.lognormal_posterior import (
    LOG_SD_COORDINATE,
    MEAN_COORDINATE,
    SOURCE_CLASSIFICATION,
    ClassifiedLognormalPosterior,
    bind_exact_lognormal_csv,
)
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode
from tests.posterior_inputs import reference_provenance as _provenance


def _model(*, free: bool = False) -> ClassifiedLognormalPosterior:
    data = ("Year,AMS\n" + "".join(f"{2000 + i},{exp(i):.17g}\n" for i in (1, 2, 3))).encode()
    return bind_exact_lognormal_csv(
        data,
        source="synthetic exact lognormal observations",
        discharge_unit="m3/s",
        year_definition="calendar year",
        source_classification=SOURCE_CLASSIFICATION,
        reference_discharge=1.0,
        fixed_log_sd=None if free else 0.0,
        prior=JointGaussianPrior(
            coordinates=(MEAN_COORDINATE, LOG_SD_COORDINATE) if free else (MEAN_COORDINATE,),
            means=(0.0, 0.0) if free else (0.0,),
            covariance=((1.0, 0.0), (0.0, 1.0)) if free else ((1.0,),),
            source="synthetic supplied Gaussian prior",
            mode=LegacyPriorMode.SUPPLIED,
        ),
    )


def _proposal(*, variance: float = 1.0, free: bool = False) -> ExplicitNormalProposal:
    return ExplicitNormalProposal(
        coordinates=(MEAN_COORDINATE, LOG_SD_COORDINATE) if free else (MEAN_COORDINATE,),
        means=(1.5, 0.0) if free else (1.5,),
        covariance=((variance, 0.0), (0.0, 1.0)) if free else ((variance,),),
        source="explicit synthetic broader proposal",
    )


def _plan(*, draws: int = 1800) -> PrecisionPlan:
    return PrecisionPlan(
        primary=ExplicitSamplingControls(
            draw_count=draws, random_seed=51, minimum_effective_size=draws / 3, maximum_single_weight=0.05
        ),
        audit_seeds=(52, 53),
        maximum_total_draws=3 * draws,
        maximum_scalar_evaluations=3 * draws * 400,
        alpha=0.05,
        minimum_side_count=8,
        minimum_side_ess=8.0,
        maximum_log_ratio=1.2,
        criterion_source="predeclared synthetic conjugate test only",
    )


def test_subnormal_one_sided_budget_rounds_down_or_refuses() -> None:
    request = PrecisionRequest(meaning="parameter_mean", absolute_tolerance=1.0)
    unit = nextafter(0.0, 1.0)
    # Two audit streams and two one-sided bounds give four equal slots.
    # Seven units permit one unit per slot; rounding to two spends eight.
    _, critical = replace(_plan(), alpha=7 * unit).preflight((request,))
    assert critical == -NormalDist().inv_cdf(unit)
    # Three units cannot supply any positive binary64 allocation per slot.
    with pytest.raises(ValueError, match="one-sided normal critical value is not representable"):
        replace(_plan(), alpha=3 * unit).preflight((request,))


def _requests() -> tuple[PrecisionRequest, ...]:
    p, x = 0.9, exp(2)
    return (
        PrecisionRequest(meaning="parameter_mean", absolute_tolerance=0.16),
        PrecisionRequest(meaning=ResultMeaning.POSTERIOR_MEAN_QUANTILE, non_exceedance=p, absolute_tolerance=6.0),
        PrecisionRequest(
            meaning=ResultMeaning.EXPECTED_NON_EXCEEDANCE_PROBABILITY, discharge=x, absolute_tolerance=0.09
        ),
        PrecisionRequest(
            meaning=ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY, discharge=x, absolute_tolerance=0.09
        ),
        PrecisionRequest(meaning=ResultMeaning.RETURN_PERIOD_FROM_EXPECTED_AEP, discharge=x, absolute_tolerance=1.0),
        PrecisionRequest(
            meaning=ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT,
            non_exceedance=p,
            log_moment="mean",
            absolute_tolerance=0.09,
        ),
        PrecisionRequest(
            meaning=ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT,
            non_exceedance=p,
            log_moment="standard_deviation",
            absolute_tolerance=0.08,
        ),
        PrecisionRequest(
            meaning=ResultMeaning.QUANTILE_AT_EXPECTED_PARAMETERS, non_exceedance=p, absolute_tolerance=5.0
        ),
        PrecisionRequest(meaning=ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE, non_exceedance=p, absolute_tolerance=9.0),
        PrecisionRequest(meaning=ResultMeaning.POSTERIOR_MEDIAN_QUANTILE, non_exceedance=p, absolute_tolerance=7.0),
        PrecisionRequest(
            meaning=ResultMeaning.QUANTILE_MONTE_CARLO_PROBABILITY_LIMIT,
            non_exceedance=p,
            interval_mass=0.8,
            side="lower",
            absolute_tolerance=2.5,
        ),
        PrecisionRequest(
            meaning=ResultMeaning.QUANTILE_MONTE_CARLO_PROBABILITY_LIMIT,
            non_exceedance=p,
            interval_mass=0.8,
            side="upper",
            absolute_tolerance=8.0,
        ),
        PrecisionRequest(
            meaning=ResultMeaning.RETURN_PERIOD_MONTE_CARLO_PROBABILITY_LIMIT,
            discharge=x,
            interval_mass=0.8,
            side="upper",
            absolute_tolerance=3.0,
        ),
    )


def test_independent_fixed_budget_all_admitted_outputs_against_conjugate_oracle() -> None:
    model, proposal, plan, requests = _model(), _proposal(), _plan(), _requests()
    result = audit_lognormal_precision(
        model=model, proposal=proposal, provenance=_provenance(model), plan=plan, requests=requests
    )
    # Completing the square for log observations 1,2,3, sigma=1 and N(0,1)
    # prior gives posterior N(1.5,1/4) and predictive N(1.5,5/4).
    normal = NormalDist()
    z = normal.inv_cdf(0.9)
    f = normal.cdf(0.5 / sqrt(1.25))
    expected = (
        1.5,
        exp(1.5 + z + 0.125),
        f,
        1 - f,
        1 / (1 - f),
        (1.5 + z) / log(10),
        0.5 / log(10),
        exp(1.5 + z),
        exp(1.5 + sqrt(1.25) * z),
        exp(1.5 + z),
        exp(1.5 + z + 0.5 * normal.inv_cdf(0.1)),
        exp(1.5 + z + 0.5 * z),
        1 / normal.cdf(1.5 - 0.5 * z - 2),
    )
    assert isinstance(result.admission, importance_precision.NormalAdmission)
    assert isclose(result.admission.mean, 1.5, abs_tol=1e-14)
    assert isclose(result.admission.variance, 0.25, abs_tol=1e-14)
    assert isclose(result.admission.log_ratio_bound, log(2), abs_tol=1e-14)
    assert tuple(attempt.seed for attempt in result.attempts) == plan.seeds
    assert all(attempt.attempted and attempt.completed_draws == 1800 for attempt in result.attempts)
    assert result.state == PrecisionState.CONDITIONAL_PASS, result.states
    assert result.attempted_count == result.completed_count == 3
    assert result.failed_count == result.indeterminate_count == result.not_attempted_count == 0
    assert all(spread is not None and spread >= 0 for spread in result.replicate_spreads)
    incomplete = replace(result, attempts=result.attempts[:-1])
    assert incomplete.state == PrecisionState.INDETERMINATE
    assert incomplete.replicate_spreads == (None,) * len(requests)
    # Log SD requires four one-sided bounds, the other outputs two.
    assert result.critical_value == -normal.inv_cdf(plan.alpha / (2 * (2 * len(requests) + 2)))
    for attempt in result.attempts:
        for output, reference in zip(attempt.outputs, expected, strict=True):
            assert output.reference is not None
            assert isclose(output.reference, reference, rel_tol=1e-12)
            assert output.estimate is not None
            assert abs(output.estimate - reference) < output.request.absolute_tolerance
            assert output.window is not None
            assert output.window.contains(reference)
            for check in output.scalar_checks:
                assert check.approximate_mcse is not None
                assert check.approximate_mcse > 0
                assert check.positive.count >= plan.minimum_side_count
                assert check.negative.effective_size >= plan.minimum_side_ess
    # The SD uses the primary log mean for both independently estimated
    # moments; the expected-parameter quantile transforms a mean interval.
    for attempt in result.attempts[1:]:
        sd, at_mean = attempt.outputs[6:8]
        assert len(sd.scalar_checks) == 2
        assert sd.integration_interval is not None
        assert sd.integration_interval.contains(0.5 / log(10))
        assert at_mean.integration_interval is not None
        assert at_mean.integration_interval.contains(exp(1.5 + z))
    assert result.attempts[0].outputs[1].estimate != result.attempts[0].outputs[7].estimate
    # The first audit stream uses the primary window, not its own estimate.
    assert tuple(item.window for item in result.attempts[1].outputs) == tuple(
        item.window for item in result.attempts[0].outputs
    )
    # The empirical variance of the scalar parameter mean should agree with
    # direct weighted arithmetic on replayed original sampler draws.
    replay = independent_importance_sample(
        target=model.target(),
        proposal=proposal,
        controls=replace(plan.primary, random_seed=52),
        provenance=_provenance(model),
    )
    mean = fsum(w * draw[0] for w, draw in zip(replay.particles.weights, replay.particles.draws, strict=True))
    expected_mcse = sqrt(
        fsum(
            (w * (draw[0] - mean)) ** 2
            for w, draw in zip(replay.particles.weights, replay.particles.draws, strict=True)
        )
    )
    diagnostic = result.attempts[1].outputs[0].scalar_checks[0]
    assert diagnostic.approximate_mcse is not None
    assert isclose(diagnostic.approximate_mcse, expected_mcse, rel_tol=1e-12)
    # With proposal variance s²=1 and posterior variance v=1/4,
    # pi²/g is a constant times N(m, u); u=v*s²/(2*s²-v).
    ratio_second = 1 / sqrt(0.25 * 1.75)
    tilted_variance = 0.25 / 1.75
    assert isclose(diagnostic.approximate_mcse, sqrt(ratio_second * tilted_variance / 1800), rel_tol=0.15)


def test_explicit_preflight_seed_and_budget_validation() -> None:
    plan = _plan(draws=300)
    with pytest.raises(ValueError, match="distinct"):
        replace(plan, audit_seeds=(51, 53))
    with pytest.raises(ValueError, match="resource"):
        replace(plan, maximum_total_draws=899)
    with pytest.raises(ValueError, match="evaluations"):
        replace(plan, maximum_scalar_evaluations=1).preflight(_requests())
    with pytest.raises(ValueError, match="strictly between"):
        PrecisionRequest(meaning=ResultMeaning.POSTERIOR_MEAN_QUANTILE, non_exceedance=1.0, absolute_tolerance=1.0)
    with pytest.raises(ValueError, match="side"):
        PrecisionRequest(
            meaning=ResultMeaning.QUANTILE_MONTE_CARLO_PROBABILITY_LIMIT,
            non_exceedance=0.9,
            interval_mass=0.9,
            absolute_tolerance=1.0,
        )
    request = PrecisionRequest(meaning="parameter_mean", absolute_tolerance=0.1)
    for requests in ((), (request, request)):
        with pytest.raises(ValueError, match="nonempty unique precision request set"):
            plan.preflight(requests)


def test_upper_posterior_limit_refuses_rounded_probability_of_one() -> None:
    nearest_interior = nextafter(1.0, 0.0)
    request = PrecisionRequest(
        meaning=ResultMeaning.QUANTILE_MONTE_CARLO_PROBABILITY_LIMIT,
        non_exceedance=0.99,
        interval_mass=nearest_interior,
        side="lower",
        absolute_tolerance=1.0,
    )
    assert request.inverse_level == 2.0**-54
    with pytest.raises(ValueError, match="strictly between zero and one"):
        replace(request, side="upper")
    resolved = replace(request, interval_mass=nextafter(nearest_interior, 0.0), side="upper")
    assert resolved.inverse_level == nearest_interior


def test_unrepresentable_precision_window_retains_estimates() -> None:
    model = _model()
    plan = _plan(draws=100)
    request = PrecisionRequest(meaning="parameter_mean", absolute_tolerance=nextafter(0.0, 1.0))
    result = audit_lognormal_precision(
        model=model, proposal=_proposal(), provenance=_provenance(model), plan=plan, requests=(request,)
    )
    assert result.state == PrecisionState.INDETERMINATE
    assert result.completed_count == len(plan.seeds)
    primary, *audits = (attempt.outputs[0] for attempt in result.attempts)
    assert primary.reason == "requested precision window cannot be represented"
    assert all(output.reason == "primary precision window unavailable" for output in audits)
    for output in (primary, *audits):
        assert output.state == PrecisionState.INDETERMINATE
        assert output.reference is not None
        assert isclose(output.reference, 1.5, rel_tol=1e-14)
        assert output.estimate is not None
        assert output.estimate > 0.0
        assert output.window is None
        assert output.integration_interval is None


def test_precision_audit_refuses_mismatched_source_or_proposal() -> None:
    model = _model()
    proposal = _proposal()
    provenance = _provenance(model)
    for candidate, origin in (
        (proposal, replace(provenance, input_sha256="0" * 64)),
        (proposal, replace(provenance, evidence_status=EvidenceStatus.QUALIFIED_REFERENCE)),
        (_proposal(free=True), provenance),
    ):
        with pytest.raises(ValueError, match="does not identify the bound source model"):
            audit_lognormal_precision(
                model=model,
                proposal=candidate,
                provenance=origin,
                plan=_plan(draws=100),
                requests=(PrecisionRequest(meaning="parameter_mean", absolute_tolerance=0.1),),
            )


def test_unadmitted_proposal_and_divergent_free_scale_mean() -> None:
    requests = (
        PrecisionRequest(meaning=ResultMeaning.POSTERIOR_MEAN_QUANTILE, non_exceedance=0.99, absolute_tolerance=1),
        PrecisionRequest(meaning=ResultMeaning.POSTERIOR_MEDIAN_QUANTILE, non_exceedance=0.99, absolute_tolerance=1),
    )
    fixed = _model()
    for proposal in (_proposal(variance=0.125), replace(_proposal(), means=(8.0,))):
        result = audit_lognormal_precision(
            model=fixed, proposal=proposal, provenance=_provenance(fixed), plan=_plan(draws=100), requests=requests
        )
        assert result.states == (PrecisionState.INDETERMINATE,) * 2
        assert len(result.attempts) == 3
        assert all(not attempt.attempted and attempt.completed_draws is None for attempt in result.attempts)
    free = _model(free=True)
    result = audit_lognormal_precision(
        model=free,
        proposal=_proposal(free=True),
        provenance=_provenance(free),
        plan=_plan(draws=100),
        requests=requests,
    )
    assert result.states == (PrecisionState.UNDEFINED, PrecisionState.INDETERMINATE)
    assert all(not attempt.attempted and attempt.outputs[0].estimate is None for attempt in result.attempts)


def test_failure_retention_and_replay(monkeypatch: pytest.MonkeyPatch) -> None:
    model, proposal, plan = _model(), _proposal(), _plan(draws=300)
    seen: list[int] = []

    def fail_one_stream(
        *,
        proposal: ExplicitNormalProposal,
        target: ExplicitPosteriorTarget,
        controls: ExplicitSamplingControls,
        provenance: RunProvenance,
    ) -> IndependentSamplingResult:
        seen.append(controls.random_seed)
        if controls.random_seed == 52:
            msg = "synthetic density failure"
            raise ValueError(msg)
        return independent_importance_sample(proposal=proposal, target=target, controls=controls, provenance=provenance)

    monkeypatch.setattr(importance_precision, "independent_importance_sample", fail_one_stream)
    requests = (PrecisionRequest(meaning="parameter_mean", absolute_tolerance=0.5),)
    first = audit_lognormal_precision(
        model=model, proposal=proposal, provenance=_provenance(model), plan=plan, requests=requests
    )
    second = audit_lognormal_precision(
        model=model, proposal=proposal, provenance=_provenance(model), plan=plan, requests=requests
    )
    assert first == second
    assert seen == [*plan.seeds, *plan.seeds]
    assert first.state == PrecisionState.EXECUTION_FAILED
    assert first.attempted_count == 3
    assert first.completed_count == 2
    assert first.failed_count == 1
    assert first.not_attempted_count == 0
    assert first.replicate_spreads == (None,)
    assert first.attempts[1].completed_draws is None
    assert first.attempts[1].reason == "synthetic density failure"
    assert first.attempts[2].completed_draws == 300
    assert first.attempts[2].outputs[0].estimate is not None


def test_tight_tolerance_for_scalar_and_transformed_outputs_does_not_pass() -> None:
    model = _model()
    requests = (
        PrecisionRequest(meaning="parameter_mean", absolute_tolerance=1e-7),
        PrecisionRequest(
            meaning=ResultMeaning.QUANTILE_AT_EXPECTED_PARAMETERS, non_exceedance=0.9, absolute_tolerance=1e-7
        ),
        PrecisionRequest(
            meaning=ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT,
            non_exceedance=0.9,
            log_moment="standard_deviation",
            absolute_tolerance=1e-7,
        ),
    )
    result = audit_lognormal_precision(
        model=model, proposal=_proposal(), provenance=_provenance(model), plan=_plan(draws=400), requests=requests
    )
    assert result.states == (PrecisionState.CRITERIA_NOT_MET,) * 3
    assert all(item.estimate is not None for item in result.attempts[0].outputs)


def test_rare_direct_sf_and_unresolved_probability_do_not_silently_pass() -> None:
    model = _model()
    requests = (
        PrecisionRequest(
            meaning=ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY, discharge=exp(12), absolute_tolerance=1e-21
        ),
        PrecisionRequest(
            meaning=ResultMeaning.EXPECTED_NON_EXCEEDANCE_PROBABILITY, discharge=exp(12), absolute_tolerance=0.01
        ),
        PrecisionRequest(
            meaning=ResultMeaning.RETURN_PERIOD_FROM_EXPECTED_AEP, discharge=exp(40), absolute_tolerance=1e100
        ),
        PrecisionRequest(
            meaning=ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY, discharge=exp(50), absolute_tolerance=0.01
        ),
    )
    result = audit_lognormal_precision(
        model=model, proposal=_proposal(), provenance=_provenance(model), plan=_plan(draws=100), requests=requests
    )
    # Conjugate predictive log discharge has mean 1.5 and variance 1.25.
    expected_aep = 0.5 * erfc((12.0 - 1.5) / sqrt(2 * 1.25))
    assert 1.0 - expected_aep == 1.0
    assert result.state == PrecisionState.INDETERMINATE
    assert result.completed_count == 3
    for attempt in result.attempts:
        rare, saturated_cdf, unresolved_period, underflowed_sf = attempt.outputs
        assert rare.estimate is not None
        assert 0 < rare.estimate < 1e-15
        assert rare.reference is not None
        assert isclose(rare.reference, expected_aep, rel_tol=1e-12)
        assert unresolved_period.reference is not None
        assert 1e250 < unresolved_period.reference < 1e270
        assert unresolved_period.reason == "component probability has saturated or underflowed"
        for output in (saturated_cdf, underflowed_sf):
            assert output.reference is None
            assert output.reason == "analytic probability has saturated or underflowed"
        for output in (saturated_cdf, unresolved_period, underflowed_sf):
            assert output.state == PrecisionState.INDETERMINATE
            assert output.estimate is None
            assert output.integration_interval is None


def test_subnormal_weighted_survival_product_refuses_precision() -> None:
    model = _model()
    model = replace(model, prior=replace(model.prior, means=(1.5,), covariance=((1e-8,),)))
    # The nearly equal, strictly positive component SFs are subnormal. With
    # almost uniform weights over 100 draws, individual products round to zero.
    request = PrecisionRequest(
        meaning=ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY,
        discharge=exp(1.5 + 38.42),
        absolute_tolerance=0.01,
    )
    result = audit_lognormal_precision(
        model=model,
        proposal=_proposal(variance=1e-8),
        provenance=_provenance(model),
        plan=_plan(draws=100),
        requests=(request,),
    )
    assert result.state == PrecisionState.INDETERMINATE
    assert result.completed_count == 3
    for attempt in result.attempts:
        (output,) = attempt.outputs
        assert output.reference is not None
        assert 0 < output.reference < float_info.min
        assert output.reason == "weighted integrand underflow"
        assert output.state == PrecisionState.INDETERMINATE
        assert output.estimate is None
        assert output.integration_interval is None


def test_return_period_audit_retains_aep_interval_that_crosses_zero() -> None:
    model = _model()
    # A high critical value widens both audit intervals across zero, where
    # the transformation from expected AEP to return period has a pole.
    plan = replace(_plan(draws=100), alpha=1e-30)
    request = PrecisionRequest(
        meaning=ResultMeaning.RETURN_PERIOD_FROM_EXPECTED_AEP, discharge=exp(4), absolute_tolerance=50.0
    )
    result = audit_lognormal_precision(
        model=model, proposal=_proposal(), provenance=_provenance(model), plan=plan, requests=(request,)
    )
    assert result.state == PrecisionState.INDETERMINATE
    assert result.completed_count == 3
    primary, *audits = (attempt.outputs[0] for attempt in result.attempts)
    assert primary.state == PrecisionState.CONDITIONAL_PASS
    for output in audits:
        assert output.state == PrecisionState.INDETERMINATE
        assert output.reason == "expected-AEP interval is not strictly positive"
        assert output.integration_interval is None
        (check,) = output.scalar_checks
        assert check.interval is not None
        assert check.interval.lower < 0 < check.interval.upper
        assert output.estimate is not None
        assert isclose(output.estimate, 1 / check.estimate, rel_tol=1e-12)


def test_extreme_weight_range_refuses_precision_after_sampling_succeeds() -> None:
    model = _model()
    plan = _plan(draws=40)
    # Deliberately admit globally concentrated weights to exercise the
    # precision guard when positive Normal target weights round to zero.
    plan = replace(
        plan,
        primary=replace(plan.primary, minimum_effective_size=1.0, maximum_single_weight=1.0),
        maximum_log_ratio=10.0,
    )
    request = PrecisionRequest(meaning="parameter_mean", absolute_tolerance=1.0)
    result = audit_lognormal_precision(
        model=model,
        proposal=_proposal(variance=1000.0),
        provenance=_provenance(model),
        plan=plan,
        requests=(request,),
    )
    assert result.state == PrecisionState.INDETERMINATE
    assert result.completed_count == len(plan.seeds)
    for attempt in result.attempts:
        assert attempt.largest_weight is not None
        assert attempt.largest_weight > 0.5
        (output,) = attempt.outputs
        assert output.state == PrecisionState.INDETERMINATE
        assert output.reference is not None
        assert isclose(output.reference, 1.5, abs_tol=1e-14, rel_tol=0)
        assert output.reason == "positive target weight lost numerical resolution"
        assert output.estimate is None
        assert output.integration_interval is None


@pytest.mark.parametrize("probability", [0.01, 0.99])
def test_log_moments_do_not_require_representable_discharge(probability: float) -> None:
    model = replace(_model(), fixed_log_sd=6.0)
    proposal = replace(_proposal(), means=(0.0,))
    requests = tuple(
        PrecisionRequest(
            meaning=ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT,
            non_exceedance=probability,
            log_moment=kind,
            absolute_tolerance=0.09,
        )
        for kind in ("mean", "standard_deviation")
    )
    result = audit_lognormal_precision(
        model=model, proposal=proposal, provenance=_provenance(model), plan=_plan(), requests=requests
    )
    # Independent conjugate completion of the square; the component design
    # flood itself overflows (upper tail) or rounds to zero (lower tail).
    precision = 1 + 3 * exp(-12)
    mean = (6 * exp(-12) / precision + exp(6) * NormalDist().inv_cdf(probability)) / log(10)
    sd = 1 / sqrt(precision) / log(10)
    assert abs(mean) > 400
    assert result.state == PrecisionState.CONDITIONAL_PASS
    for attempt in result.attempts:
        for output, reference in zip(attempt.outputs, (mean, sd), strict=True):
            assert output.reference is not None
            assert isclose(output.reference, reference, rel_tol=1e-12)
            assert output.estimate is not None
            assert abs(output.estimate - reference) < 0.09


def test_second_inverse_bound_failure_retains_first_scalar_diagnostic() -> None:
    model = _model()
    model = replace(model, prior=replace(model.prior, means=(1.5,), covariance=((1e-4,),)))
    request = PrecisionRequest(
        meaning=ResultMeaning.QUANTILE_MONTE_CARLO_PROBABILITY_LIMIT,
        non_exceedance=0.9,
        interval_mass=0.8,
        side="lower",
        absolute_tolerance=1.8,
    )
    result = audit_lognormal_precision(
        model=model,
        proposal=_proposal(variance=1e-4),
        provenance=_provenance(model),
        plan=_plan(draws=300),
        requests=(request,),
    )
    assert result.state == PrecisionState.INDETERMINATE
    for attempt in result.attempts[1:]:
        output = attempt.outputs[0]
        assert output.reason is not None
        assert "saturated" in output.reason
        assert len(output.scalar_checks) == 1
    assert result.attempted_count == result.completed_count == 3


def test_second_log_moment_failure_retains_first_scalar_diagnostic(monkeypatch: pytest.MonkeyPatch) -> None:
    scalar_check = vars(importance_precision)["_scalar_check"]
    calls = 0

    def fail_second_moment(
        particles: ImportanceParticles,
        values: tuple[float, ...],
        reference: float,
        plan: PrecisionPlan,
        critical: float,
    ) -> importance_precision.ScalarCheck:
        nonlocal calls
        calls += 1
        if calls == 2:
            msg = "synthetic unrepresentable second moment"
            raise importance_precision.PrecisionUnavailableError(msg)
        return scalar_check(particles, values, reference, plan, critical)

    monkeypatch.setattr(importance_precision, "_scalar_check", fail_second_moment)
    model = _model()
    request = PrecisionRequest(
        meaning=ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT,
        non_exceedance=0.9,
        log_moment="standard_deviation",
        absolute_tolerance=0.08,
    )
    result = audit_lognormal_precision(
        model=model, proposal=_proposal(), provenance=_provenance(model), plan=_plan(draws=300), requests=(request,)
    )
    assert result.state == PrecisionState.INDETERMINATE
    assert len(result.attempts[1].outputs[0].scalar_checks) == 1
    assert result.attempts[1].outputs[0].reason == "synthetic unrepresentable second moment"
    assert len(result.attempts[2].outputs[0].scalar_checks) == 2


def test_exact_conjugate_reference_at_adjacent_discharge() -> None:
    q = nextafter(100.0, 101.0)
    template = _model()
    model = bind_exact_lognormal_csv(
        f"Year,AMS\n2001,100\n2002,{q}\n".encode(),
        source=template.source,
        discharge_unit="m3/s",
        year_definition="calendar year",
        source_classification=SOURCE_CLASSIFICATION,
        reference_discharge=100.0,
        fixed_log_sd=log(1e-16),
        prior=replace(template.prior, covariance=((1e-32,),)),
    )
    proposal = replace(_proposal(), means=(0.0,), covariance=((1e-32,),))
    request = PrecisionRequest(
        meaning=ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY, discharge=q, absolute_tolerance=0.09
    )
    result = audit_lognormal_precision(
        model=model, proposal=proposal, provenance=_provenance(model), plan=_plan(), requests=(request,)
    )
    assert isinstance(result.admission, importance_precision.NormalAdmission)
    # Complete the square at 120 digits with one log observation zero and the other ln(q/100).
    assert isclose(result.admission.mean, 4.736951571734012e-17, rel_tol=5e-15)
    assert isclose(result.admission.variance, 3.333333333333318e-33, rel_tol=5e-15)
    assert isclose(result.admission.probability(q, survival=True), 0.20597579921906758, rel_tol=5e-15)
    assert tuple(attempt.seed for attempt in result.attempts) == (51, 52, 53)
