"""Source binding and proposal identity for fixed-scale reference evidence."""

from dataclasses import replace
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from math import erfc, exp, fsum, isclose, log, pi, sqrt
from statistics import NormalDist
from unittest.mock import patch

import pytest

from ffa_methods import censored_reference, importance_precision
from ffa_methods.censored_inverse_reference import (
    FixedScaleInverseReference,
    fixed_scale_inverse_reference,
    posterior_design_indicators,
)
from ffa_methods.censored_reference import (
    CensoredReferenceError,
    ReferenceBounds,
    ReferenceControls,
    ReferenceKind,
    ReferenceRequest,
    fixed_scale_reference,
    prepare_fixed_scale_reference,
)
from ffa_methods.contracts import (
    AnnualObservation,
    EvidenceStatus,
    ExposureKind,
    ObservationKind,
    ObservationSeries,
    ResultMeaning,
    RunProvenance,
)
from ffa_methods.importance_censor_reference import bound_fixed_scale_reference
from ffa_methods.importance_precision import Bounds, PrecisionPlan, PrecisionRequest, PrecisionState
from ffa_methods.importance_sampling import (
    ExplicitNormalProposal,
    ExplicitPosteriorTarget,
    ExplicitSamplingControls,
    IndependentSamplingResult,
)
from ffa_methods.lognormal_posterior import (
    LOG_SD_COORDINATE,
    MEAN_COORDINATE,
    SOURCE_CLASSIFICATION,
    ClassifiedLognormalPosterior,
)
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode
from ffa_methods.return_period_reference import ReturnPeriodInverseReference


def _model() -> ClassifiedLognormalPosterior:
    return ClassifiedLognormalPosterior(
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
        source="synthetic explicitly classified annual records",
        source_sha256=sha256(b"synthetic all-censored source identity").hexdigest(),
        source_classification=SOURCE_CLASSIFICATION,
        reference_discharge=2.0,
        fixed_log_sd=0.0,
        prior=JointGaussianPrior(
            coordinates=(MEAN_COORDINATE,),
            means=(0.0,),
            covariance=((1.0,),),
            source="synthetic explicit Gaussian mean prior",
            mode=LegacyPriorMode.SUPPLIED,
        ),
    )


def test_reference_preserves_bound_identity_and_missing_excluded_rows() -> None:
    model = _model()
    proposal = ExplicitNormalProposal(
        coordinates=model.coordinates, means=(0.0,), covariance=((1.0,),), source="synthetic prior proposal"
    )
    controls = ReferenceControls(
        extent=8, dyadic_level=2, maximum_cells=128, maximum_cell_terms=1000, maximum_log_ratio=2.0
    )
    requests = (ReferenceRequest(kind=ReferenceKind.EXPECTED_F, argument=2.0),)
    result = bound_fixed_scale_reference(model=model, proposal=proposal, controls=controls, requests=requests)
    assert result.model is model
    assert result.proposal is proposal
    assert len(result.model.series.annual) == 3
    assert not result.reference.inputs.exact_flows
    assert len(result.reference.inputs.censor_events) == 1
    assert result.reference.inputs.censor_events[0].upper == 2.0
    assert result.reference.normalizer.contains(Decimal("0.5"))
    bounds = result.reference.values[0].bounds
    assert bounds is not None
    assert bounds.contains(Decimal(2) / Decimal(3))
    assert result.reference.ratio_eligible


def test_reference_rejects_free_scale_and_mismatched_proposal() -> None:
    model = _model()
    controls = ReferenceControls(
        extent=4, dyadic_level=1, maximum_cells=32, maximum_cell_terms=1000, maximum_log_ratio=2.0
    )
    proposal = ExplicitNormalProposal(
        coordinates=("wrong",), means=(0.0,), covariance=((1.0,),), source="synthetic wrong coordinate"
    )
    with pytest.raises(CensoredReferenceError, match="coordinates"):
        bound_fixed_scale_reference(model=model, proposal=proposal, controls=controls, requests=())
    free = replace(
        model,
        fixed_log_sd=None,
        prior=JointGaussianPrior(
            coordinates=(MEAN_COORDINATE, LOG_SD_COORDINATE),
            means=(0.0, 0.0),
            covariance=((1.0, 0.0), (0.0, 1.0)),
            source="synthetic explicit joint Gaussian prior",
            mode=LegacyPriorMode.SUPPLIED,
        ),
    )
    with pytest.raises(CensoredReferenceError, match="estimated log-SD"):
        bound_fixed_scale_reference(model=free, proposal=proposal, controls=controls, requests=())


def _audit_inputs() -> tuple[ClassifiedLognormalPosterior, ExplicitNormalProposal, RunProvenance, PrecisionPlan]:
    model = _model()
    proposal = ExplicitNormalProposal(
        coordinates=model.coordinates, means=(0.0,), covariance=((1.0,),), source="synthetic prior proposal"
    )
    provenance = RunProvenance(
        compatibility_profile="synthetic fixed-scale left censoring",
        method_id="importance-sampling-reference",
        method_version="test",
        package_version="test",
        evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
        input_sha256=model.source_sha256,
    )
    plan = PrecisionPlan(
        primary=ExplicitSamplingControls(
            draw_count=1800, random_seed=51, minimum_effective_size=600, maximum_single_weight=0.05
        ),
        audit_seeds=(52, 53),
        maximum_total_draws=5400,
        maximum_scalar_evaluations=1_500_000,
        alpha=0.05,
        minimum_side_count=8,
        minimum_side_ess=8.0,
        maximum_log_ratio=1.2,
        criterion_source="synthetic single-event Beta check",
        censored_reference_controls=ReferenceControls(
            extent=8, dyadic_level=8, maximum_cells=4096, maximum_cell_terms=21_000, maximum_log_ratio=2.0
        ),
    )
    return model, proposal, provenance, plan


def test_fixed_budget_censored_audit_uses_complete_reference_enclosures() -> None:
    model, proposal, provenance, plan = _audit_inputs()
    requests = (
        PrecisionRequest(meaning="parameter_mean", absolute_tolerance=0.16),
        PrecisionRequest(
            meaning=ResultMeaning.EXPECTED_NON_EXCEEDANCE_PROBABILITY, discharge=2.0, absolute_tolerance=0.09
        ),
        PrecisionRequest(
            meaning=ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY, discharge=2.0, absolute_tolerance=0.09
        ),
        PrecisionRequest(
            meaning=ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE, non_exceedance=0.9, absolute_tolerance=1.0
        ),
    )
    result = importance_precision.audit_lognormal_precision(
        model=model, proposal=proposal, provenance=provenance, plan=plan, requests=requests
    )
    assert result.completed_count == 3
    assert result.states == (PrecisionState.CONDITIONAL_PASS,) * 3 + (PrecisionState.INDETERMINATE,)
    assert result.censored_reference is not None
    assert result.censored_reference.reference.reserved_cell_terms == 5 * 4096 + 19
    for index, oracle in enumerate((Decimal("-0.56418958354775628695"), Decimal(2) / 3, Decimal(1) / 3)):
        for attempt in result.attempts:
            output = attempt.outputs[index]
            assert output.reference is None
            reference, window = output.reference_interval, output.window
            assert reference is not None
            assert reference.contains(oracle)
            assert window is not None
            assert window.lower <= float(reference.lower) <= float(reference.upper) <= window.upper
            if attempt.seed != plan.primary.random_seed:
                (check,) = output.scalar_checks
                assert check.reference == reference
                assert check.interval is not None
                assert check.interval.lower <= float(reference.lower)
                assert float(reference.upper) <= check.interval.upper


def test_censored_gate_accounts_for_budget_and_uses_stricter_ratio_ceiling() -> None:
    model, proposal, provenance, plan = _audit_inputs()
    controls = plan.censored_reference_controls
    assert controls is not None
    request = PrecisionRequest(meaning="parameter_mean", absolute_tolerance=0.16)
    for variant, expected in (
        (replace(plan, maximum_log_ratio=0.5), "normalized ratio ceiling exceeded"),
        (replace(plan, censored_reference_controls=replace(controls, maximum_cell_terms=1)), "cell-term budget"),
    ):
        result = importance_precision.audit_lognormal_precision(
            model=model, proposal=proposal, provenance=provenance, plan=variant, requests=(request,)
        )
        assert result.attempted_count == 0
        assert result.states == (PrecisionState.INDETERMINATE,)
        assert tuple(attempt.seed for attempt in result.attempts) == plan.seeds
        assert all(attempt.reason is not None and expected in attempt.reason for attempt in result.attempts)


def test_reference_overlap_cannot_pass_on_midpoint_alone() -> None:
    reference = ReferenceBounds(Decimal("0.2"), Decimal("0.8"))
    assert (
        importance_precision._reference_containment(Bounds(0.3, 0.7), reference)  # noqa: SLF001  # pyright: ignore[reportPrivateUsage]
        == PrecisionState.INDETERMINATE
    )


def test_censored_sampler_failure_preserves_schedule_and_unsupported_state(monkeypatch: pytest.MonkeyPatch) -> None:
    model, proposal, provenance, plan = _audit_inputs()
    controls = plan.censored_reference_controls
    assert controls is not None
    plan = replace(plan, censored_reference_controls=replace(controls, dyadic_level=2))
    run_sampler = importance_precision.independent_importance_sample

    def fail_one_stream(
        *,
        proposal: ExplicitNormalProposal,
        target: ExplicitPosteriorTarget,
        controls: ExplicitSamplingControls,
        provenance: RunProvenance,
    ) -> IndependentSamplingResult:
        if controls.random_seed == 52:
            msg = "synthetic scheduled failure"
            raise ValueError(msg)
        return run_sampler(proposal=proposal, target=target, controls=controls, provenance=provenance)

    monkeypatch.setattr(importance_precision, "independent_importance_sample", fail_one_stream)
    requests = (
        PrecisionRequest(meaning="parameter_mean", absolute_tolerance=0.16),
        PrecisionRequest(meaning=ResultMeaning.POSTERIOR_MEAN_QUANTILE, non_exceedance=0.9, absolute_tolerance=6.0),
    )
    result = importance_precision.audit_lognormal_precision(
        model=model, proposal=proposal, provenance=provenance, plan=plan, requests=requests
    )
    assert tuple(attempt.seed for attempt in result.attempts) == plan.seeds
    assert result.attempted_count == 3
    assert result.completed_count == 2
    assert result.failed_count == 1
    assert result.states == (PrecisionState.EXECUTION_FAILED, PrecisionState.INDETERMINATE)
    assert result.attempts[1].reason == "synthetic scheduled failure"


def _inverse_oracle(discharge: float, request: PrecisionRequest) -> float:
    """Independent beta-law posterior and Simpson mixture integration."""
    threshold = log(discharge / 2)
    survival = request.inverse_level > 0.5
    if request.meaning != ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE:
        assert request.non_exceedance is not None
        threshold -= NormalDist().inv_cdf(request.non_exceedance)
        tail = erfc(threshold / sqrt(2)) / 2
        return tail**2 if survival else 1 - tail**2

    def integrand(location: float) -> float:
        prior = exp(-(location**2) / 2) / sqrt(2 * pi)
        censor = erfc(location / sqrt(2)) / 2
        argument = threshold - location if survival else location - threshold
        return 2 * prior * censor * erfc(argument / sqrt(2)) / 2

    panels = 2048
    step = 24 / panels
    return (
        step
        / 3
        * fsum((1 if i in (0, panels) else 4 if i % 2 else 2) * integrand(-12 + i * step) for i in range(panels + 1))
    )


def _inverse_requests() -> tuple[PrecisionRequest, ...]:
    return (
        PrecisionRequest(
            meaning=ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE, non_exceedance=0.1, absolute_tolerance=0.07
        ),
        PrecisionRequest(
            meaning=ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE, non_exceedance=0.999, absolute_tolerance=12
        ),
        PrecisionRequest(meaning=ResultMeaning.POSTERIOR_MEDIAN_QUANTILE, non_exceedance=0.9, absolute_tolerance=0.8),
        PrecisionRequest(
            meaning=ResultMeaning.QUANTILE_MONTE_CARLO_PROBABILITY_LIMIT,
            non_exceedance=0.9,
            interval_mass=0.8,
            side="lower",
            absolute_tolerance=0.4,
        ),
        PrecisionRequest(
            meaning=ResultMeaning.QUANTILE_MONTE_CARLO_PROBABILITY_LIMIT,
            non_exceedance=0.9,
            interval_mass=0.8,
            side="upper",
            absolute_tolerance=3.0,
        ),
    )


def test_fixed_scale_inverse_independent_endpoint_checks() -> None:
    model, proposal, provenance, plan = _audit_inputs()
    controls = plan.censored_reference_controls
    assert controls is not None
    plan = replace(
        plan,
        fixed_scale_inverse=True,
        maximum_scalar_evaluations=3_000_000,
        censored_reference_controls=replace(controls, dyadic_level=6, maximum_cells=6144, maximum_cell_terms=30_000),
    )
    requests = _inverse_requests()
    original = censored_reference._partition  # noqa: SLF001  # pyright: ignore[reportPrivateUsage]
    with patch.object(censored_reference, "_partition", wraps=original) as partition:
        audit = importance_precision.audit_lognormal_precision(
            model=model, proposal=proposal, provenance=provenance, plan=plan, requests=requests
        )
    assert partition.call_count == 1
    assert audit.censored_reference is not None
    assert audit.censored_reference.partition is None
    assert audit.completed_count == 3
    assert audit.states == (PrecisionState.CONDITIONAL_PASS,) * len(requests)
    assert audit.critical_value == -NormalDist().inv_cdf(plan.alpha / 40)
    reservation = audit.inverse_reference_reservation
    assert reservation is not None
    assert reservation.cells == 6144
    assert reservation.cell_terms <= 30_000
    for index, request in enumerate(requests):
        primary = audit.attempts[0].outputs[index]
        evidence = primary.inverse_reference
        window = primary.window
        assert isinstance(evidence, FixedScaleInverseReference)
        assert window is not None
        assert evidence.survival == (request.inverse_level > 0.5)
        level = 1 - request.inverse_level if evidence.survival else request.inverse_level
        for endpoint_index, endpoint in enumerate(evidence.endpoints):
            bounds = endpoint.probability
            assert bounds is not None
            oracle = _inverse_oracle(endpoint.discharge, request)
            assert bounds.contains(Decimal.from_float(oracle))  # noqa: FURB164
            below = (endpoint_index == 0) != evidence.survival
            assert float(bounds.upper) < level if below else float(bounds.lower) > level
            for attempt in audit.attempts[1:]:
                checked = attempt.outputs[index].inverse_endpoint_checks[endpoint_index]
                assert checked.discharge == endpoint.discharge
                assert checked.state == PrecisionState.CONDITIONAL_PASS
                check = checked.scalar_check
                assert check is not None
                assert check.interval is not None
                assert check.reference == bounds
                assert float(bounds.lower) >= check.interval.lower
                assert float(bounds.upper) <= check.interval.upper
                assert check.interval.upper < level if below else check.interval.lower > level
    incomplete = replace(audit, attempts=audit.attempts[:-1])
    assert incomplete.states == (PrecisionState.INDETERMINATE,) * len(requests)


def test_inverse_aggregate_budget_refusal_and_indicator_resolution() -> None:
    model, proposal, provenance, plan = _audit_inputs()
    controls = plan.censored_reference_controls
    assert controls is not None
    plan = replace(plan, fixed_scale_inverse=True)
    request = _inverse_requests()[1]
    audit = importance_precision.audit_lognormal_precision(
        model=model, proposal=proposal, provenance=provenance, plan=plan, requests=(request,)
    )
    assert audit.attempted_count == 0
    assert audit.states == (PrecisionState.INDETERMINATE,)
    assert tuple(attempt.seed for attempt in audit.attempts) == plan.seeds
    assert all("aggregate inverse reference" in str(attempt.reason) for attempt in audit.attempts)
    threshold = ReferenceBounds(Decimal(0), Decimal(1))
    assert posterior_design_indicators((-1, 2), threshold, survival=True) == (0, 1)
    assert posterior_design_indicators((-1, 2), threshold, survival=False) == (1, 0)
    with pytest.raises(CensoredReferenceError, match="unresolved"):
        posterior_design_indicators((0.5,), threshold, survival=False)


def test_inverse_reference_strict_orientation() -> None:
    check = importance_precision._strict_endpoint_state  # noqa: SLF001  # pyright: ignore[reportPrivateUsage]
    assert check(ReferenceBounds(Decimal("0.1"), Decimal("0.4")), 0.5, below=True) == PrecisionState.CONDITIONAL_PASS
    assert check(ReferenceBounds(Decimal("0.4"), Decimal("0.6")), 0.5, below=True) == PrecisionState.INDETERMINATE
    assert check(ReferenceBounds(Decimal("0.5"), Decimal("0.5")), 0.5, below=True) == PrecisionState.CRITERIA_NOT_MET
    assert check(ReferenceBounds(Decimal("0.6"), Decimal("0.7")), 0.5, below=False) == PrecisionState.CONDITIONAL_PASS


def test_prepared_partition_exact_replay_and_identity() -> None:
    model, proposal, _, plan = _audit_inputs()
    controls = plan.censored_reference_controls
    assert controls is not None
    controls = replace(controls, dyadic_level=2)
    bound = bound_fixed_scale_reference(model=model, proposal=proposal, controls=controls, requests=())
    inputs = bound.reference.inputs
    requests = (
        ReferenceRequest(kind=ReferenceKind.MEAN_MU),
        ReferenceRequest(kind=ReferenceKind.EXPECTED_AEP, argument=2.0),
    )
    prepared = prepare_fixed_scale_reference(inputs, controls, requests)
    assert prepared.evaluate(requests) == fixed_scale_reference(inputs, controls, requests)
    for p, survival in ((None, False), (None, True), (0.9, False), (0.9, True)):
        expected = fixed_scale_inverse_reference(
            inputs, controls, lower=2.0, upper=5.0, survival=survival, design_non_exceedance=p
        )
        actual = fixed_scale_inverse_reference(
            inputs, controls, lower=2.0, upper=5.0, survival=survival, design_non_exceedance=p, partition=prepared
        )
        assert actual == expected
    with pytest.raises(CensoredReferenceError, match="same inputs and controls"):
        fixed_scale_inverse_reference(
            replace(inputs, reference_discharge=3.0),
            controls,
            lower=2.0,
            upper=5.0,
            survival=True,
            design_non_exceedance=None,
            partition=prepared,
        )
    with pytest.raises(CensoredReferenceError, match="duplicate reference requests"):
        prepared.evaluate((requests[0], requests[0]))


def test_fixed_censored_return_period_limits_use_direct_beta_reference() -> None:
    model, proposal, provenance, plan = _audit_inputs()
    controls = plan.censored_reference_controls
    assert controls is not None
    plan = replace(
        plan,
        fixed_scale_inverse=True,
        return_period_inverse=True,
        censored_reference_controls=replace(controls, dyadic_level=6, maximum_cells=3072, maximum_cell_terms=15162),
    )
    requests = (
        PrecisionRequest(
            meaning=ResultMeaning.RETURN_PERIOD_MONTE_CARLO_PROBABILITY_LIMIT,
            discharge=2.0,
            interval_mass=0.8,
            side="lower",
            absolute_tolerance=0.15,
        ),
        PrecisionRequest(
            meaning=ResultMeaning.RETURN_PERIOD_MONTE_CARLO_PROBABILITY_LIMIT,
            discharge=2.0,
            interval_mass=0.8,
            side="upper",
            absolute_tolerance=10.0,
        ),
    )
    audit = importance_precision.audit_lognormal_precision(
        model=model, proposal=proposal, provenance=provenance, plan=plan, requests=requests
    )
    assert audit.completed_count == 3
    assert audit.states == (PrecisionState.CONDITIONAL_PASS,) * 2
    assert isclose(audit.critical_value, -NormalDist().inv_cdf(plan.alpha / 16), rel_tol=1e-14, abs_tol=0.0)
    reservation = audit.inverse_reference_reservation
    assert reservation is not None
    assert (reservation.cells, reservation.cell_terms) == (3072, 15162)
    for index, (population, primary) in enumerate(
        ((1.4624752955742646, 1.461173230784279), (19.486832980505127, 19.99903316677823))
    ):
        first = audit.attempts[0].outputs[index]
        assert first.estimate is not None
        assert isclose(first.estimate, primary, rel_tol=1e-12, abs_tol=0.0)
        assert first.window is not None
        assert first.window.contains(population)
        reference = first.return_period_reference
        assert isinstance(reference, ReturnPeriodInverseReference)
        assert reference.discharge == 2.0
        assert reference.survival == (index == 1)
        assert first.inverse_reference is None
        assert audit.censored_reference is not None
        assert reference.evidence.normalizer == audit.censored_reference.reference.normalizer
        target = Decimal(1 - requests[index].inverse_level if reference.survival else requests[index].inverse_level)
        for side, endpoint in enumerate(reference.endpoints):
            p = 1 / Fraction(endpoint.return_period)
            oracle = 2 * p - p**2 if reference.survival else (1 - p) ** 2
            assert endpoint.probability is not None
            bounds = endpoint.probability
            assert Fraction(bounds.lower) <= oracle <= Fraction(bounds.upper)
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
    controls = plan.censored_reference_controls
    assert controls is not None
    for smaller in (replace(controls, maximum_cells=3071), replace(controls, maximum_cell_terms=15161)):
        with patch.object(importance_precision, "independent_importance_sample") as sampler:
            refused = importance_precision.audit_lognormal_precision(
                model=model,
                proposal=proposal,
                provenance=provenance,
                plan=replace(plan, censored_reference_controls=smaller),
                requests=requests,
            )
        sampler.assert_not_called()
        assert refused.attempted_count == 0
        assert refused.states == (PrecisionState.INDETERMINATE,) * 2
        assert tuple(attempt.seed for attempt in refused.attempts) == plan.seeds
    old_route = importance_precision.audit_lognormal_precision(
        model=model,
        proposal=proposal,
        provenance=provenance,
        plan=replace(plan, return_period_inverse=False),
        requests=requests,
    )
    assert old_route.attempted_count == 0
    assert old_route.states == (PrecisionState.INDETERMINATE,) * 2


def test_fixed_scale_full_route_scalar_moments_against_analytic_reference() -> None:
    model, proposal, provenance, plan = _audit_inputs()
    controls = plan.censored_reference_controls
    assert controls is not None
    plan = replace(
        plan,
        fixed_scale_inverse=True,
        return_period_inverse=True,
        fixed_scale_moments=True,
        censored_reference_controls=replace(controls, dyadic_level=8, maximum_cells=4096, maximum_cell_terms=24598),
    )
    requests = (
        PrecisionRequest(meaning=ResultMeaning.POSTERIOR_MEAN_QUANTILE, non_exceedance=0.9, absolute_tolerance=0.6),
        PrecisionRequest(
            meaning=ResultMeaning.QUANTILE_AT_EXPECTED_PARAMETERS, non_exceedance=0.9, absolute_tolerance=0.45
        ),
        PrecisionRequest(
            meaning=ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT,
            non_exceedance=0.9,
            log_moment="mean",
            absolute_tolerance=0.08,
        ),
        PrecisionRequest(
            meaning=ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT,
            non_exceedance=0.9,
            log_moment="standard_deviation",
            absolute_tolerance=0.10,
        ),
        PrecisionRequest(meaning=ResultMeaning.RETURN_PERIOD_FROM_EXPECTED_AEP, discharge=2.0, absolute_tolerance=0.4),
    )
    audit = importance_precision.audit_lognormal_precision(
        model=model, proposal=proposal, provenance=provenance, plan=plan, requests=requests
    )
    assert audit.completed_count == 3
    assert audit.states == (PrecisionState.CONDITIONAL_PASS,) * 5
    assert isclose(audit.critical_value, -NormalDist().inv_cdf(plan.alpha / 24), rel_tol=1e-14, abs_tol=0.0)
    reservation = audit.inverse_reference_reservation
    assert reservation is not None
    assert (reservation.cells, reservation.cell_terms) == (4096, 24598)
    bound = audit.censored_reference
    assert bound is not None
    assert bound.reference.reserved_cell_terms == 24598
    assert len(bound.reference.values) == 4
    expected = (
        "5.69556394322275",
        "4.0980414422184",
        "0.6125763459723905",
        "0.3585731852814924",
        "3",
    )
    primary = (5.751079171711848, 4.12565229256654, 0.6154926231080742, 0.36391091001358616, 2.963806540227538)
    for index, (oracle, replay) in enumerate(zip(expected, primary, strict=True)):
        first = audit.attempts[0].outputs[index]
        reference = first.reference_interval
        assert reference is not None
        assert reference.contains(Decimal(oracle))
        assert first.estimate is not None
        assert isclose(first.estimate, replay, rel_tol=1e-12, abs_tol=0.0)
        window = first.window
        assert window is not None
        assert Decimal(window.lower) <= reference.lower <= reference.upper <= Decimal(window.upper)
        for attempt in audit.attempts[1:]:
            output = attempt.outputs[index]
            assert output.reference_interval == reference
            assert output.integration_interval is not None
            assert window.contains(output.integration_interval.lower)
            assert window.contains(output.integration_interval.upper)
            assert len(output.scalar_checks) == (2 if index == 3 else 1)
            for check in output.scalar_checks:
                assert isinstance(check.reference, ReferenceBounds)
                assert check.interval is not None
                assert Decimal(check.interval.lower) <= check.reference.lower
                assert check.reference.upper <= Decimal(check.interval.upper)
    controls = plan.censored_reference_controls
    assert controls is not None
    with patch.object(importance_precision, "independent_importance_sample") as sampler:
        refused = importance_precision.audit_lognormal_precision(
            model=model,
            proposal=proposal,
            provenance=provenance,
            plan=replace(plan, censored_reference_controls=replace(controls, maximum_cell_terms=24597)),
            requests=requests,
        )
    sampler.assert_not_called()
    assert refused.states == (PrecisionState.INDETERMINATE,) * 5
    assert refused.attempted_count == 0
    old_route = importance_precision.audit_lognormal_precision(
        model=model,
        proposal=proposal,
        provenance=provenance,
        plan=replace(plan, fixed_scale_moments=False),
        requests=requests,
    )
    assert old_route.states == (PrecisionState.INDETERMINATE,) * 5
    assert old_route.attempted_count == 0
