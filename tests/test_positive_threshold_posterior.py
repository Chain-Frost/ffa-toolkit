"""ARR positive-threshold conditionals and independent posterior references for #63."""

import json
from dataclasses import replace
from hashlib import sha256
from math import e, exp, inf, isclose, log, nextafter
from pathlib import Path
from statistics import NormalDist

import pytest

from ffa_methods.cli import main
from ffa_methods.contracts import ObservationKind
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.distributions import LogCoordinates, Lognormal, LogPearsonIII
from ffa_methods.importance_sampling import ExplicitNormalProposal, ExplicitSamplingControls
from ffa_methods.lognormal_posterior import PosteriorBindingError
from ffa_methods.zero_threshold_posterior import (
    POSITIVE_CLASSIFICATION,
    ClassifiedZeroThresholdPosterior,
    ZeroThresholdKernel,
    execute_zero_threshold_posterior,
)
from tests.test_zero_threshold_posterior import _model, _row  # pyright: ignore[reportPrivateUsage]

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"


def _positive(skew: float) -> ClassifiedZeroThresholdPosterior:
    model = _model("lp3" if skew else "lognormal", skew)
    rows = (
        _row(2000, ObservationKind.AT_OR_BELOW_ZERO_THRESHOLD, 0.5),
        _row(2001, ObservationKind.AT_OR_BELOW_ZERO_THRESHOLD, 1.0),
        *(_row(2002 + i, ObservationKind.EXACT, exp(y)) for i, y in enumerate((0.25, 0.75, 1.25))),
        _row(2005, ObservationKind.MISSING),
        _row(2006, ObservationKind.EXCLUDED, 0.0),
    )
    return replace(
        model,
        series=replace(model.series, annual=rows, zero_threshold=1.0),
        source_classification=POSITIVE_CLASSIFICATION,
        prior=replace(model.prior, covariance=((1.0, 0.6), (0.6, 1.0))),
    )


def test_truncated_lognormal_density_atom_and_exact_likelihood() -> None:
    model = _positive(0.0)
    parameters = (0.0, log(1 / 3))
    kernel = ZeroThresholdKernel(base=Lognormal(LogCoordinates(0, 0)), threshold=1.0, fixed_probability=0.25)
    fitted = model.kernel(parameters)
    assert fitted.ppf(fitted.atom_probability) == 1.0
    assert isclose(fitted.cdf(1.0), 0.25, rel_tol=0, abs_tol=1e-15)
    assert kernel.sf(nextafter(1.0, 0.0)) == 1
    assert kernel.cdf(1.0) == 0.25
    assert kernel.sf(1.0) == 0.75
    assert kernel.logpdf(1.0) == -inf
    assert kernel.isf(0.75) == kernel.ppf(0.25) == 1
    assert isclose(exp(kernel.logpdf(e)), 1.5 * NormalDist().pdf(1) / e)
    assert isclose(kernel.sf(e), 1.5 * NormalDist().cdf(-1))
    expected = 2 * log(0.25) + sum(log(1.5 * NormalDist().pdf(y)) - y for y in (0.25, 0.75, 1.25))
    assert isclose(model.log_likelihood(parameters), expected, rel_tol=0, abs_tol=1e-12)
    # An explicitly adopted category can lack the original magnitude.
    first, *others = model.series.annual
    blank = replace(model, series=replace(model.series, annual=(replace(first, value=None), *others)))
    assert blank.log_likelihood(parameters) == model.log_likelihood(parameters)


def test_negative_skew_prior_is_jointly_normalized_and_has_strict_support() -> None:
    model = _positive(-1.0)
    for mu in (-3.0, -2.0):
        assert model.target().log_prior((mu, 0.3)) == -inf
        assert model.log_likelihood((mu, 0.3)) == -inf
    assert model.log_likelihood((-1.0, 0.3)) == -inf  # valid prior, impossible maximum
    vector = (0.1, 0.3)
    assert isclose(model.target().log_prior(vector), model.prior.logpdf(vector) - log(NormalDist().cdf(2)))
    with pytest.raises(PosteriorBindingError, match="survival"):
        model.kernel((-2.0, 0.3))


@pytest.mark.parametrize("skew", [0.0, -1.0, 1.0])
def test_threshold_inverses_and_unit_reference_changes(skew: float) -> None:
    model = _positive(skew)
    vector = (0.1, -0.3)
    k = model.kernel(vector)
    for level in (0.01, 0.4, 0.5, 0.55, 0.9, 0.999999):
        q = k.ppf(level)
        assert isclose(q, k.isf(1 - level), rel_tol=1e-11)
        assert isclose(k.cdf(q), max(level, k.atom_probability), rel_tol=0, abs_tol=1e-12)
        assert isclose(k.sf(q), 1 - k.cdf(q), rel_tol=0, abs_tol=1e-12)
    factor = 1000.0
    rows = tuple(replace(row, value=None if row.value is None else factor * row.value) for row in model.series.annual)
    scaled = replace(
        model,
        reference_discharge=factor,
        series=replace(model.series, annual=rows, zero_threshold=factor, discharge_unit="L/s"),
    )
    assert isclose(
        scaled.log_likelihood(vector), model.log_likelihood(vector) - 3 * log(factor), rel_tol=0, abs_tol=1e-11
    )
    assert isclose(scaled.kernel(vector).isf(0.1), k.isf(0.1) * factor)
    changed = replace(model, reference_discharge=e, prior=replace(model.prior, means=(-1.0, 0.0)))
    translated = (vector[0] - 1, vector[1])
    assert isclose(changed.log_likelihood(translated), model.log_likelihood(vector))
    assert isclose(changed.log_prior(translated), model.log_prior(vector))


@pytest.mark.parametrize("skew", [0.0, 1.0])
def test_inverse_with_underflowing_unconditional_survival(skew: float) -> None:
    base = Lognormal(LogCoordinates(-40, 0)) if not skew else LogPearsonIII(LogCoordinates(-400, 0), skew)
    kernel = ZeroThresholdKernel(base=base, threshold=1.0, fixed_probability=0.25)
    assert base.sf(1.0) == 0
    assert kernel.log_normalizer < -745
    for aep in (0.74, 0.1, 1e-12):
        assert isclose(kernel.logsf(kernel.isf(aep)), log(aep), rel_tol=0, abs_tol=2e-10)


@pytest.mark.parametrize(
    ("skew", "mean", "atom", "expected_aep", "predictive", "at_expected"),
    [
        (0.0, -0.197371509, 0.442466504, 0.158885871, 3.636482384, 3.465957046),
        (1.0, -0.258589306, 0.437894403, 0.190811712, 4.593872953, 4.412800195),
        (-1.0, 0.128310312, 0.467880714, 0.160327001, 3.384343761, 3.350544021),
    ],
)
def test_correlated_threshold_fit_against_quadrature(
    skew: float, mean: float, atom: float, expected_aep: float, predictive: float, at_expected: float
) -> None:
    # Independent Gauss-Legendre x Gauss-Hermite reference from #167.
    model = _positive(skew)
    proposal = ExplicitNormalProposal(
        coordinates=model.coordinates,
        means=(0.0, -0.25),
        covariance=((0.8, 0.2), (0.2, 0.8)),
        source="synthetic correlated Gaussian",
    )
    sampling = ExplicitSamplingControls(
        draw_count=1600, random_seed=87, minimum_effective_size=500, maximum_single_weight=0.01
    )
    run = execute_zero_threshold_posterior(model, proposal=proposal, sampling=sampling)
    assert isclose(run.sampling.moments.parameters[0].mean, mean, rel_tol=0, abs_tol=0.08)
    assert isclose(run.expected_threshold_probability, atom, rel_tol=0, abs_tol=0.03)
    assert isclose(run.probability(e, interval_mass=0.9).expected_aep, expected_aep, rel_tol=0, abs_tol=0.03)
    for discharge in (0.0, 0.5, nextafter(1.0, 0.0)):
        certain = run.probability(discharge, interval_mass=0.9)
        assert certain.discharge == discharge
        assert certain.expected_non_exceedance == certain.zero_survival_weight == 0
        assert certain.expected_aep == certain.return_period == 1
        assert certain.return_period_limits == (1.0, 1.0)
        assert certain.interval_mass == 0.9
    with pytest.raises(ValueError, match="finite"):
        run.probability(-inf, interval_mass=0.9)
    with pytest.raises(ValueError, match="strictly"):
        run.probability(0.5, interval_mass=1.0)
    assert isclose(run.probability(1, interval_mass=0.9).expected_aep, 1 - run.expected_threshold_probability)
    design = run.design(0.9, interval_mass=0.9)
    assert isclose(design.predictive_quantile, predictive, rel_tol=0, abs_tol=0.3)
    assert isclose(design.at_expected_parameters, at_expected, rel_tol=0, abs_tol=0.3)
    assert design.mean_log10_quantile is not None
    assert design.standard_deviation_log10_quantile is not None
    assert run.design(run.expected_threshold_probability, interval_mass=0.9).predictive_quantile == 1.0
    if skew < 0:
        assert len(run.output_particles.draws) < len(run.sampling.particles.draws)
        assert all(
            w == 0
            for w, p in zip(run.sampling.particles.weights, run.sampling.particles.log_prior, strict=True)
            if p == -inf
        )


@pytest.mark.parametrize(
    ("old", "new"),
    [
        (b"at_or_below_zero_threshold,0.5", b"at_or_below_zero_threshold,1.1"),
        (b"at_or_below_zero_threshold,0.5", b"at_or_below_zero_threshold,-1"),
        (b"at_or_below_zero_threshold,1", b"exact,1"),
        (b"at_or_below_zero_threshold,0.5", b"exact,0.5"),
        (b"missing,,,", b"left_censored,,,1"),
    ],
)
def test_contradictory_rows_refused(old: bytes, new: bytes) -> None:
    raw = (EXAMPLES / "bayesian-positive-threshold-ams.csv").read_bytes()
    changed = raw.replace(old, new)
    assert raw != changed
    settings = json.loads((EXAMPLES / "bayesian-positive-threshold-ln-settings.json").read_bytes())
    settings["source_sha256"] = sha256(changed).hexdigest()
    with pytest.raises(ValueError, match=r"threshold-category|strictly positive|censor bounds"):
        calculate_from_bytes(changed, json.dumps(settings).encode())


def test_explicit_schema_threshold_and_plot_refusals(tmp_path: Path) -> None:
    source = EXAMPLES / "bayesian-positive-threshold-ams.csv"
    config = EXAMPLES / "bayesian-positive-threshold-ln-settings.json"
    target = tmp_path / "out"
    args = ["fit", "--ams", str(source), "--settings", str(config), "--output", str(target), "--frequency-report"]
    with pytest.raises(SystemExit) as error:
        main(args)
    assert error.value.code == 2
    assert not target.exists()
    for overrides in (
        {"threshold_discharge": 0},
        {"threshold_discharge": -1},
        {"fixed_log_sd": None},
        {"source_classification": "caller_asserted_zero_threshold_systematic_annual_maxima"},
        {"schema_version": "ffa-arr-zero-threshold-bayesian/1"},
        {"estimator": "arr_zero_threshold_bayesian"},
        {"source_sha256": "0" * 64},
    ):
        with pytest.raises(ValueError, match=r"q0 > 0|fixed_log_sd|ARR threshold settings"):
            calculate_from_bytes(
                source.read_bytes(), json.dumps({**json.loads(config.read_bytes()), **overrides}).encode()
            )
    with pytest.raises(TypeError, match="prior must be a JSON object"):
        calculate_from_bytes(
            source.read_bytes(), json.dumps({**json.loads(config.read_bytes()), "prior": None}).encode()
        )


def test_tiny_lower_tail_at_lp3_threshold_is_preserved() -> None:
    # Positive skew gives a log support edge at -2. The removed mass
    # remains measurable although its complement rounds to one.
    base = LogPearsonIII(LogCoordinates(0, 0), 1.0)
    q0 = exp(-2 + 1e-5)
    removed = base.cdf(q0)
    assert 0 < removed < 1e-18
    assert base.sf(q0) == 1
    kernel = ZeroThresholdKernel(base=base, threshold=q0, fixed_probability=removed)
    q = kernel.ppf(2 * removed)
    assert q > q0
    assert isclose(kernel.cdf(q), 2 * removed, rel_tol=1e-9)


def test_settings_underflow_cannot_become_a_zero_discharge() -> None:
    source = (EXAMPLES / "bayesian-positive-threshold-ams.csv").read_bytes()
    settings = json.loads((EXAMPLES / "bayesian-positive-threshold-ln-settings.json").read_bytes())
    settings["outputs"]["discharges"] = ["token"]
    template = json.dumps(settings).encode()
    with pytest.raises(ValueError, match="underflows binary64"):
        calculate_from_bytes(source, template.replace(b'"token"', b"1E-500"))
    result, _ = calculate_from_bytes(source, template.replace(b'"token"', b"0.0e-500"))
    assert any(point.input_discharge == 0 for point in result.values)
