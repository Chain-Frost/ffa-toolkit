"""Synthetic, independently calculable WP06 weighted-estimand verification."""

from fractions import Fraction
from math import exp, expm1, fsum, inf, isclose, log, log1p, log10, nextafter, pi, sqrt
from statistics import NormalDist
from unittest.mock import patch

import pytest

from ffa_methods.bayesian_outputs import (
    ImportanceParticles,
    PosteriorEvaluator,
    posterior_moments,
    predictive_quantile,
    probability_outputs,
    quantile_outputs,
    quantile_series,
    require_weight_adequacy,
    tail_effective_sample_size,
    weighted_expectation,
    weighted_probability_mean,
    weighted_quantile,
)
from ffa_methods.contracts import DistributionKernel, EvidenceStatus, ResultMeaning, RunProvenance
from ffa_methods.distributions import GEV, GeneralizedPareto, LogCoordinates, Lognormal, LogPearsonIII
from ffa_methods.estimated_scale_kernel import EstimatedScaleKernel, EstimatedShapeKernel
from ffa_methods.importance_precision import (
    PrecisionRequest,
    PrecisionUnavailableError,
    _sample_output,  # pyright: ignore[reportPrivateUsage]
    _weighted_mean,  # pyright: ignore[reportPrivateUsage]
)
from ffa_methods.likelihood_integration import _as_shared_kernel  # pyright: ignore[reportPrivateUsage]
from ffa_methods.lognormal_posterior import (
    MEAN_COORDINATE,
    SOURCE_CLASSIFICATION,
    PosteriorBindingError,
    bind_exact_lognormal_csv,
)
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode


def near(expected: float | tuple[float, ...] | list[float]) -> object:
    """Isolate pytest's incomplete `approx` type stub for strict Pyright."""
    return pytest.approx(expected)  # pyright: ignore[reportUnknownMemberType]


class ExponentialKernel:
    """Independent analytic exponential CDF/PPF with log-scale parameter."""

    def __init__(self, log_scale: float) -> None:
        self.scale = exp(log_scale)

    def cdf(self, discharge: float) -> float:
        return -expm1(-discharge / self.scale) if discharge >= 0 else 0.0

    def sf(self, discharge: float) -> float:
        return exp(-discharge / self.scale) if discharge >= 0 else 1.0

    def logpdf(self, discharge: float) -> float:
        return -log(self.scale) - discharge / self.scale if discharge >= 0 else -inf

    def logcdf(self, discharge: float) -> float:
        cdf = self.cdf(discharge)
        return log(cdf) if cdf > 0 else -inf

    def logsf(self, discharge: float) -> float:
        return -discharge / self.scale if discharge >= 0 else 0.0

    def isf(self, survival_probability: float) -> float:
        return -self.scale * log(survival_probability)

    def ppf(self, non_exceedance_probability: float) -> float:
        return -self.scale * log1p(-non_exceedance_probability)


class AtomKernel:
    """Analytic zero-mass component; never assumed to be FLIKE's actual model."""

    def __init__(self, mass: float) -> None:
        self.mass = mass

    def cdf(self, discharge: float) -> float:
        if discharge < 0:
            return 0.0
        return self.mass + (1.0 - self.mass) * (-expm1(-discharge))

    def sf(self, discharge: float) -> float:
        if discharge < 0:
            return 1.0
        return (1.0 - self.mass) * exp(-discharge)

    def logpdf(self, discharge: float) -> float:
        return log(1.0 - self.mass) - discharge if discharge > 0 else -inf

    def logcdf(self, discharge: float) -> float:
        cdf = self.cdf(discharge)
        return log(cdf) if cdf > 0 else -inf

    def logsf(self, discharge: float) -> float:
        sf = self.sf(discharge)
        return log(sf) if sf > 0 else -inf

    def isf(self, survival_probability: float) -> float:
        return self.ppf(1.0 - survival_probability)

    def ppf(self, non_exceedance_probability: float) -> float:
        if non_exceedance_probability <= self.mass:
            return 0.0
        return -log((1.0 - non_exceedance_probability) / (1.0 - self.mass))


def particles(
    *, coords: tuple[str, ...] = ("log_scale",), draws: tuple[tuple[float, ...], ...], log_weights: tuple[float, ...]
) -> ImportanceParticles:
    """Set prior and proposal densities equal: exp(log_likelihood) gives weights."""
    n = len(draws)
    return ImportanceParticles(
        coordinates=coords,
        draws=draws,
        log_likelihood=log_weights,
        log_prior=(0.0,) * n,
        log_proposal=(0.0,) * n,
        provenance=RunProvenance(
            compatibility_profile="synthetic-analytic",
            method_id="importance-weighting-invariant",
            method_version="test-only",
            package_version="0.0.0.dev0",
            evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
        ),
        proposal_description="synthetic known proposal, not a legacy sampler",
        random_stream_description="no RNG: deterministic weighted test",
    )


def test_normalised_log_weights_extreme_offsets_and_zero_target() -> None:
    p = particles(draws=((1.0,), (2.0,), (3.0,)), log_weights=(-1000.0, -1000.0 - log(2.0), -inf))
    assert p.weights == near((2 / 3, 1 / 3, 0.0))
    m = posterior_moments(p)
    assert m.effective_sample_size == near(1.8)
    assert m.zero_weight_count == 1
    assert m.largest_weight == near(2 / 3)
    assert m.entropy_effective_size == near(exp(-(2 / 3 * log(2 / 3) + 1 / 3 * log(1 / 3))))
    with pytest.raises(ValueError, match="fails"):
        require_weight_adequacy(p, minimum_effective_size=2.0, maximum_single_weight=0.9)
    assert require_weight_adequacy(p, minimum_effective_size=1.7, maximum_single_weight=0.7) == m


def test_parameter_moments_covariance_and_log_coordinate_are_preserved() -> None:
    p = particles(
        coords=("lp3.mean_loge_flow", "lp3.loge_sd_loge_flow"),
        draws=((1.0, 0.0), (3.0, 1.0)),
        log_weights=(log(3.0), log(1.0)),
    )
    m = posterior_moments(p)
    assert [v.mean for v in m.parameters] == near([1.5, 0.25])
    assert m.covariance[0] == near((0.75, 0.375))
    assert m.covariance[1] == near((0.375, 0.1875))
    assert m.correlation[0][1] == near(1.0)
    assert m.parameters[1].mean == 0.25  # NOT log(mean SD) or mean raw SD
    assert m.parameters[1].standard_deviation == near(sqrt(0.1875))


def test_weighted_empirical_inverse_including_endpoint_and_infinite_period() -> None:
    v, w = (10.0, 1.0, inf), (0.3, 0.6, 0.1)
    assert weighted_quantile(v, w, 0.0) == 1.0
    assert weighted_quantile(v, w, 0.5) == 1.0
    assert weighted_quantile(v, w, 0.95) == inf
    assert weighted_quantile(v, w, 1.0) == inf


def test_tail_resolution_avoids_subnormal_weight_squaring_and_endpoint_loss() -> None:
    assert weighted_quantile((1.0, 2.0), (1.0, 1e-300), 1.0) == 2.0
    assert tail_effective_sample_size((1e-300, 2e-300), (1.0, 2.0), 1.0, upper=True) == near(1.8)
    assert tail_effective_sample_size((0.1, 0.9), (1.0, 2.0), 3.0, upper=True) == 0.0


def test_empirical_inverse_resolves_mass_below_one_ulp_at_a_jump() -> None:
    # Half the total is exactly 1 + 2**-55, strictly above the first point mass.
    assert weighted_quantile((1.0, 2.0, 3.0), (1.0, 1.0, 2**-54), 0.5) == 2.0
    # The endpoints depend only on positivity even across the full binary64 exponent range.
    tiny = nextafter(0.0, 1.0)
    assert weighted_quantile((0.0, 1.0, 2.0), (0.0, tiny, 1e308), 0.0) == 1.0
    assert weighted_quantile((1.0, inf), (1e308, tiny), 1.0) == inf


def test_nonlinearity_distinguishes_expected_parameters_quantile_average_median_and_predictive() -> None:
    p = particles(draws=((0.0,), (log(4.0),)), log_weights=(log(3.0), 0.0))
    out = quantile_outputs(p, 0.8, lambda x: ExponentialKernel(x[0]), interval_mass=0.9)
    c = -log1p(-0.8)
    assert out.at_expected_parameters == near(sqrt(2) * c)
    assert out.mean_of_quantiles == near(1.75 * c)
    assert out.median_of_quantiles == near(c)
    assert out.probability_limits == near((c, 4 * c))
    assert out.lower_limit_effective_size == near(1.0)
    assert out.upper_limit_effective_size == near(1.0)
    assert out.mean_of_quantiles is not None
    assert out.at_expected_parameters < out.predictive_quantile < out.mean_of_quantiles
    assert out.mean_log10_quantile == near(log10(c * (4**0.25)))
    assert out.standard_deviation_log10_quantile == near(sqrt(0.75 * 0.25) * log10(4))


def test_probability_at_flow_preserves_f_vs_aep_and_noncommutation() -> None:
    p = particles(draws=((0.0,), (log(4.0),)), log_weights=(log(3.0), 0.0))
    result = probability_outputs(p, 2.0, lambda x: ExponentialKernel(x[0]), interval_mass=0.9)
    s = 0.75 * exp(-2.0) + 0.25 * exp(-0.5)
    assert result.expected_non_exceedance == near(1.0 - s)
    assert result.expected_aep == near(s)
    assert result.return_period == near(1.0 / s)
    assert result.return_period_limits == near((exp(0.5), exp(2.0)))
    assert result.return_period != near(0.75 * exp(2.0) + 0.25 * exp(0.5))


def test_generalised_inverse_returns_zero_at_unattainable_probability_jump() -> None:
    p = particles(draws=((0.8,), (0.4,)), log_weights=(0.0, 0.0))
    assert predictive_quantile(p, 0.5, lambda x: AtomKernel(x[0])) == 0.0
    result = quantile_outputs(p, 0.5, lambda x: AtomKernel(x[0]), interval_mass=0.9)
    assert result.at_expected_parameters == 0.0
    assert result.predictive_quantile == 0.0
    assert result.nonpositive_quantile_weight == 0.5
    assert result.mean_log10_quantile is None
    assert result.standard_deviation_log10_quantile is None
    assert result.probability_limits[0] == 0.0


def test_infinite_component_return_period_is_explicit_not_legacy_sentinel() -> None:
    p = particles(draws=((0.0,), (log(4.0),)), log_weights=(0.0, 0.0))
    result = probability_outputs(p, 1e4, lambda x: ExponentialKernel(x[0]), interval_mass=0.9)
    assert result.return_period == inf
    assert result.return_period_limits == (inf, inf)
    assert result.zero_survival_weight == near(1.0)


@pytest.mark.parametrize(
    ("coordinates", "draws", "ll", "lp", "lg", "reason"),
    [
        (("x", "x"), ((1.0, 2.0),), (0.0,), (0.0,), (0.0,), "unique"),
        (("x",), (), (), (), (), "nonempty"),
        (("x",), ((1.0, 2.0),), (0.0,), (0.0,), (0.0,), "finite coordinates"),
        (("x",), ((1.0,),), (0.0, 0.0), (0.0,), (0.0,), "one entry"),
        (("x",), ((1.0,),), (float("nan"),), (0.0,), (0.0,), "target log"),
        (("x",), ((1.0,),), (-inf,), (0.0,), (0.0,), "all importance"),
        (("x",), ((1.0,),), (0.0,), (0.0,), (-inf,), "proposal log"),
    ],
)
def test_invalid_particle_inputs_fail_instead_of_reweighting(
    coordinates: tuple[str, ...],
    draws: tuple[tuple[float, ...], ...],
    ll: tuple[float, ...],
    lp: tuple[float, ...],
    lg: tuple[float, ...],
    reason: str,
) -> None:
    with pytest.raises(ValueError, match=reason):
        ImportanceParticles(
            coordinates=coordinates,
            draws=draws,
            log_likelihood=ll,
            log_prior=lp,
            log_proposal=lg,
            provenance=RunProvenance(
                compatibility_profile="test",
                method_id="test",
                method_version="1",
                package_version="1",
                evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
            ),
            proposal_description="test",
            random_stream_description="test",
        )


def test_invalid_levels_and_finite_quantile_fail_explicitly() -> None:
    p = particles(draws=((0.0,),), log_weights=(0.0,))
    for value in (float("nan"), -0.01, 0.0, 1.0, 1.01):
        with pytest.raises(ValueError, match="between zero and one"):
            quantile_outputs(p, value, lambda x: ExponentialKernel(x[0]), interval_mass=0.9)
    with pytest.raises(ValueError, match="between zero and one"):
        probability_outputs(p, 1.0, lambda x: ExponentialKernel(x[0]), interval_mass=1.0)
    with pytest.raises(ValueError, match="quantile probability"):
        weighted_quantile((1.0,), (1.0,), 1.1)


def test_legacy_report_f_return_period_identity_is_an_observation_not_oracle() -> None:
    # Reported Case A and later Case B values: printed precision, NOT paired native reruns.
    assert isclose(1.0 / (1.0 - 0.01599), 1.02, abs_tol=0.005)
    assert isclose(1.0 / (1.0 - 0.12580), 1.14, abs_tol=0.005)
    assert isclose(1.0 / (1.0 - 0.9761832), 41.98716, abs_tol=0.0002)
    assert 41.98716 != 50.0  # at EP q_50, expected probability T need not be 50


class PointMassKernel:
    """Synthetic atom; confirms mathematical generalized inverse, not Flike."""

    def __init__(self, location: float) -> None:
        self.location = location

    def cdf(self, discharge: float) -> float:
        return float(discharge >= self.location)

    def sf(self, discharge: float) -> float:
        return float(discharge < self.location)

    def logpdf(self, discharge: float) -> float:  # noqa: ARG002 - kernel protocol
        return -inf

    def logcdf(self, discharge: float) -> float:
        return 0.0 if discharge >= self.location else -inf

    def logsf(self, discharge: float) -> float:
        return 0.0 if discharge < self.location else -inf

    def ppf(self, non_exceedance_probability: float) -> float:  # noqa: ARG002 - kernel protocol
        return self.location

    def isf(self, survival_probability: float) -> float:  # noqa: ARG002 - kernel protocol
        return self.location


@pytest.mark.parametrize(
    ("multiples", "log_weights", "expected_multiple"),
    [
        ((1, 1), (0.0, 0.0), 1),
        ((3, 3), (0.0, 0.0), 3),
        ((1, 0), (0.0, 0.0), 0),
        ((1, 2), (0.0, 0.0), 2),
        ((1, 1, 9), (0.0, 0.0, -inf), 1),
        ((-1, 3), (0.0, 0.0), 1),
        ((-3, 1), (0.0, 0.0), -1),
        ((-3, 3), (0.0, 0.0), 0),
    ],
)
def test_raw_quantile_mean_recovers_tiny_products(
    multiples: tuple[int, ...], log_weights: tuple[float, ...], expected_multiple: int
) -> None:
    unit = nextafter(0.0, 1.0)
    draws = tuple((multiple * unit,) for multiple in multiples)
    p = particles(draws=draws, log_weights=log_weights)
    # Every positive weight is exactly one half. The exact answer is half
    # the signed sum of the included integer multiples, rounded to even.
    assert tuple(w for w in p.weights if w > 0) == (0.5, 0.5)
    result = quantile_outputs(p, 0.5, lambda draw: PointMassKernel(draw[0]), interval_mass=0.8)
    assert result.mean_of_quantiles == expected_multiple * unit
    # A finite empirical mean does not override a population-moment refusal.
    undefined = quantile_outputs(
        p, 0.5, lambda draw: PointMassKernel(draw[0]), interval_mass=0.8, mean_undefined_reason="synthetic refusal"
    )
    assert undefined.mean_of_quantiles is None
    assert undefined.mean_undefined_reason == "synthetic refusal"


def test_raw_quantile_mean_preserves_ordinary_rounded_product_path() -> None:
    p = particles(draws=((1.3,), (2.7,), (5.1,)), log_weights=(log(3.0), log(2.0), 0.0))
    expected = fsum(w * draw[0] for w, draw in zip(p.weights, p.draws, strict=True))
    out = quantile_outputs(p, 0.5, lambda draw: PointMassKernel(draw[0]), interval_mass=0.8)
    assert out.mean_of_quantiles is not None
    assert isclose(out.mean_of_quantiles, expected, rel_tol=2e-15)


def test_raw_quantile_mean_preserves_smallest_normal_boundary() -> None:
    # Both half-products round into the subnormal range. The exact sum
    # is the predecessor of the smallest normal, not the smallest normal.
    unit = nextafter(0.0, 1.0)
    value = nextafter(float.fromhex("0x1p-1022"), 0.0)
    p = particles(draws=((value,), (value,)), log_weights=(0.0, 0.0))
    assert fsum(w * value for w in p.weights) == value + unit
    out = quantile_outputs(p, 0.5, lambda draw: PointMassKernel(draw[0]), interval_mass=0.8)
    assert out.mean_of_quantiles == value


def test_expected_probability_recovers_subnormal_products_in_both_tails() -> None:
    unit = nextafter(0.0, 1.0)
    p = particles(draws=((0.0,), (0.0,)), log_weights=(0.0, 0.0))
    small_f = probability_outputs(p, unit, lambda x: ExponentialKernel(x[0]), interval_mass=0.8)
    small_s = probability_outputs(p, -log(unit), lambda x: ExponentialKernel(x[0]), interval_mass=0.8)
    assert ExponentialKernel(0.0).sf(-log(unit)) == unit
    assert small_f.expected_non_exceedance == unit
    assert small_s.expected_aep == unit
    assert small_s.zero_survival_weight == 0.0
    # The reciprocal is genuinely outside binary64, not a zero component survival.
    assert small_s.return_period == inf


def test_direct_probability_allows_true_final_underflow_and_support_zero() -> None:
    unit = nextafter(0.0, 1.0)
    p = particles(draws=((0.0,), (log(2.0),)), log_weights=(0.0, 0.0))
    # The stored component CDFs are one and zero minimum units. Their
    # exact half-unit weighted mean rounds to zero, unlike the two-unit case.
    assert ExponentialKernel(0.0).cdf(unit) == unit
    assert ExponentialKernel(log(2.0)).cdf(unit) == 0.0
    out = probability_outputs(p, unit, lambda x: ExponentialKernel(x[0]), interval_mass=0.8)
    assert out.expected_non_exceedance == 0.0
    support = probability_outputs(p, 1.0, lambda x: PointMassKernel(x[0]), interval_mass=0.8)
    assert support.expected_aep == 0.0
    assert support.zero_survival_weight == 1.0
    assert support.return_period_limits == (inf, inf)


def test_precision_retains_existing_lost_positive_product_refusal() -> None:
    unit = nextafter(0.0, 1.0)
    p = particles(draws=((0.0,), (0.0,)), log_weights=(0.0, 0.0))
    with pytest.raises(PrecisionUnavailableError, match="weighted integrand underflow"):
        _weighted_mean(p, (unit, unit))
    # The retired exact-product guard is not an ordinary audit requirement.
    values = (1e-160, 3e-160)
    assert isclose(_weighted_mean(p, values), 2e-160, rel_tol=2e-15)


def test_weighted_source_mean_recovers_signed_tiny_products() -> None:
    unit = nextafter(0.0, 1.0)
    p = particles(draws=((-unit,), (3 * unit,), (1.0,)), log_weights=(0.0, 0.0, -inf))
    assert posterior_moments(p).parameters[0].mean == unit


def test_covariance_recovers_an_intermediate_product_rounded_to_zero() -> None:
    # A least-subnormal weight times 0.5 is a halfway tie to zero. The
    # additional factor 2**500 makes the covariance representable.
    unit = nextafter(0.0, 1.0)
    p = particles(
        coords=("small", "large"),
        draws=((0.0, 0.0), (0.5, 2.0**500)),
        log_weights=(0.0, log(unit)),
    )
    assert p.weights == (1.0, unit)
    result = posterior_moments(p)
    means = tuple(Fraction(x.mean) for x in result.parameters)
    reference = sum(
        (
            Fraction(w) * (Fraction(draw[0]) - means[0]) * (Fraction(draw[1]) - means[1])
            for w, draw in zip(p.weights, p.draws, strict=True)
        ),
        Fraction(0),
    )
    assert float(reference) == 2.0**-575
    assert result.covariance[0][1] == result.covariance[1][0] == float(reference)
    assert result.covariance[0][0] == 0.0  # final variance truly rounds to zero
    assert result.parameters[0].standard_deviation == 2.0**-538
    assert result.correlation[0][1] is not None
    assert isclose(result.correlation[0][1], 1.0, rel_tol=2e-15)


def test_centered_sd_and_correlation_survive_final_variance_underflow() -> None:
    a = 2.0**-600
    p = particles(coords=("a", "b"), draws=((-a, 2 * a), (a, -2 * a)), log_weights=(0.0, 0.0))
    result = posterior_moments(p)
    assert result.covariance == ((0.0, 0.0), (0.0, 0.0))
    for item, expected in zip(result.parameters, (a, 2 * a), strict=True):
        assert item.standard_deviation is not None
        assert isclose(item.standard_deviation, expected, rel_tol=2e-15)
    for i, row in enumerate(result.correlation):
        for j, value in enumerate(row):
            assert value is not None
            assert isclose(value, 1.0 if i == j else -1.0, rel_tol=2e-15)


def test_log_sd_survives_true_variance_underflow() -> None:
    unit = nextafter(0.0, 1.0)
    p = particles(draws=((1.0,), (1.1,)), log_weights=(0.0, log(unit)))
    out = quantile_outputs(p, 0.5, lambda draw: PointMassKernel(draw[0]), interval_mass=0.8)
    # The weighted log variance rounds to zero, but its root is representable.
    expected = 2.0**-537 * log10(1.1)
    assert out.standard_deviation_log10_quantile is not None
    assert isclose(out.standard_deviation_log10_quantile, expected, rel_tol=2e-15)


def test_ordinary_covariance_and_log_reductions_match_independent_scalar_reference() -> None:
    p = particles(coords=("a", "b"), draws=((1.3, 0.7), (2.7, 4.1), (5.1, 3.3)), log_weights=(log(3), log(2), 0.0))
    result = posterior_moments(p)
    means = tuple(fsum(w * draw[i] for w, draw in zip(p.weights, p.draws, strict=True)) for i in range(2))
    expected_cov = tuple(
        tuple(
            fsum(w * (draw[i] - means[i]) * (draw[j] - means[j]) for w, draw in zip(p.weights, p.draws, strict=True))
            for j in range(2)
        )
        for i in range(2)
    )
    for item, expected in zip(result.parameters, means, strict=True):
        assert isclose(item.mean, expected, rel_tol=2e-15)
    for row, expected_row in zip(result.covariance, expected_cov, strict=True):
        for value, expected in zip(row, expected_row, strict=True):
            assert isclose(value, expected, rel_tol=2e-14, abs_tol=1e-15)
    out = quantile_outputs(p, 0.5, lambda draw: PointMassKernel(draw[0]), interval_mass=0.8)
    mean_log = fsum(w * log10(draw[0]) for w, draw in zip(p.weights, p.draws, strict=True))
    assert out.mean_log10_quantile is not None
    assert isclose(out.mean_log10_quantile, mean_log, rel_tol=2e-15)
    expected_sd = sqrt(fsum(w * (log10(draw[0]) - mean_log) ** 2 for w, draw in zip(p.weights, p.draws, strict=True)))
    assert out.standard_deviation_log10_quantile is not None
    assert isclose(out.standard_deviation_log10_quantile, expected_sd, rel_tol=2e-15)


class BadCDFKernel(ExponentialKernel):
    def cdf(self, discharge: float) -> float:  # noqa: ARG002 - invalid CDF test double
        return 1.01


class BadSurvivalKernel(ExponentialKernel):
    def sf(self, discharge: float) -> float:  # noqa: ARG002 - invalid SF test double
        return float("nan")


class InfinitePPFKernel(ExponentialKernel):
    def ppf(self, non_exceedance_probability: float) -> float:  # noqa: ARG002 - invalid PPF test double
        return inf


def test_predictive_mixed_scale_inversion_and_quantity_tolerance() -> None:
    # A fixed 180 real-space bisection returned ~4.6e249 instead of 0.7033.
    p = particles(draws=((0.0,), (700.0,)), log_weights=(log(0.99), log(0.01)))
    quantile = predictive_quantile(p, 0.5, lambda x: ExponentialKernel(x[0]))
    expected = log(99.0 / 49.0)
    assert isclose(quantile, expected, rel_tol=2e-11)

    def mixture_cdf(discharge: float) -> float:
        return 0.99 * (-expm1(-discharge)) + 0.01 * (-expm1(-discharge / exp(700.0)))

    assert mixture_cdf(quantile) >= 0.5
    # The engineering inverse no longer claims the first adjacent binary64.
    assert mixture_cdf(quantile * (1 - 2e-11)) < 0.5


@pytest.mark.parametrize(
    ("scales", "level_units", "crossing_units"),
    [((1.0, 1.0), 1, 1), ((1.0, 1.0), 4, 4), ((1.0, 2.0), 2, 2)],
)
def test_predictive_subnormal_crossing_matches_rounded_stored_expectation(
    scales: tuple[float, float], level_units: int, crossing_units: int
) -> None:
    unit = nextafter(0.0, 1.0)
    p = particles(draws=tuple((log(scale),) for scale in scales), log_weights=(0.0, 0.0))
    assert p.weights == (0.5, 0.5)
    target, crossing = level_units * unit, crossing_units * unit
    for discharge in (nextafter(crossing, 0.0), crossing):
        # Here every exponential CDF rounds to the rounded discharge/scale;
        # the quadratic remainder is far below half a subnormal unit.
        expected = float(sum((Fraction(discharge / scale) / 2 for scale in scales), Fraction(0)))
        actual = probability_outputs(p, discharge, lambda x: ExponentialKernel(x[0]), interval_mass=0.8)
        assert actual.expected_non_exceedance == expected
        assert (expected >= target) == (discharge == crossing)
    for direct_upper_tail in (False, True):
        result = predictive_quantile(p, target, lambda x: ExponentialKernel(x[0]), direct_upper_tail=direct_upper_tail)
        assert result == crossing
        out = quantile_outputs(
            p, target, lambda x: ExponentialKernel(x[0]), interval_mass=0.8, direct_upper_tail=direct_upper_tail
        )
        assert out.predictive_quantile == crossing


class TwoPointTailKernel(PointMassKernel):
    """Two atoms at 1 and 2; stored direct survival of the first atom is explicit."""

    def __init__(self, survival_at_one: float) -> None:
        super().__init__(1.0)
        self.survival_at_one = survival_at_one

    def sf(self, discharge: float) -> float:
        if discharge < 1.0:
            return 1.0
        return self.survival_at_one if discharge < 2.0 else 0.0

    def cdf(self, discharge: float) -> float:
        return 1.0 - self.sf(discharge)

    def logcdf(self, discharge: float) -> float:
        probability = self.cdf(discharge)
        return log(probability) if probability > 0 else -inf

    def logsf(self, discharge: float) -> float:
        probability = self.sf(discharge)
        return log(probability) if probability > 0 else -inf

    def ppf(self, non_exceedance_probability: float) -> float:
        return 1.0 if non_exceedance_probability <= self.cdf(1.0) else 2.0

    def isf(self, survival_probability: float) -> float:
        return 1.0 if survival_probability >= self.survival_at_one else 2.0


def test_predictive_direct_upper_tail_retains_rounded_comparison_not_exact_inequality() -> None:
    unit = nextafter(0.0, 1.0)
    target = nextafter(1.0, 0.0)
    p = particles(draws=((2.0**-52,), (unit,)), log_weights=(0.0, 0.0))
    # The exact survival at q=1 is strictly above 1-F. Its nearest
    # binary64 value equals 1-F; the existing evaluated-tail rule reaches
    # the target. An exact-rational inequality would instead select q=2.
    assert Fraction(2.0**-52) / 2 + Fraction(unit) / 2 > Fraction(1 - target)
    out = probability_outputs(p, 1.0, lambda x: TwoPointTailKernel(x[0]), interval_mass=0.8)
    assert out.expected_aep == 1.0 - target
    assert predictive_quantile(p, target, lambda x: TwoPointTailKernel(x[0]), direct_upper_tail=True) == 1.0


class TwoPointCDFKernel(TwoPointTailKernel):
    """Two atoms at a supplied lower location and 3, with a direct lower-tail mass."""

    def __init__(self, mass: float, first: float) -> None:
        super().__init__(1.0 - mass)
        self.mass = mass
        self.first = first

    def cdf(self, discharge: float) -> float:
        if discharge < self.first:
            return 0.0
        return self.mass if discharge < 3.0 else 1.0

    def sf(self, discharge: float) -> float:
        return 1.0 - self.cdf(discharge)

    def ppf(self, non_exceedance_probability: float) -> float:
        return self.first if non_exceedance_probability <= self.mass else 3.0

    def isf(self, survival_probability: float) -> float:
        return self.first if survival_probability >= 1.0 - self.mass else 3.0


def test_tiny_probability_activation_cannot_reverse_a_normal_cdf_plateau() -> None:
    unit = nextafter(0.0, 1.0)
    second_mass = 0.25 + 5 * 2.0**-54
    p = particles(
        coords=("mass", "first"),
        draws=((0.5, 1.0), (second_mass, 1.0), (unit, 2.0)),
        log_weights=(0.0, 0.0, 0.0),
    )
    assert p.weights == (1.0 / 3.0,) * 3
    target = 0.25 + 2 * 2.0**-54
    normal_products = fsum((p.weights[0] * 0.5, p.weights[1] * second_mass))
    exact_dot = sum(
        (Fraction(w) * Fraction(x) for w, x in zip(p.weights, (0.5, second_mass, unit), strict=True)), Fraction(0)
    )
    assert normal_products == target
    assert float(exact_dot) == 0.25 + 2.0**-54
    # Whole-dot fallback on activation would decrease the CDF by one
    # spacing although the third component has increased. Keep the normal
    # rounded products and recover the exact tiny contribution instead.
    for discharge in (1.0, 2.0):
        out = probability_outputs(p, discharge, lambda x: TwoPointCDFKernel(x[0], x[1]), interval_mass=0.8)
        assert out.expected_non_exceedance == target
    assert predictive_quantile(p, target, lambda x: TwoPointCDFKernel(x[0], x[1])) == 1.0


def test_probability_tiny_product_breaks_normal_sum_midpoint_tie() -> None:
    unit = nextafter(0.0, 1.0)
    weights = (1.0 / 3.0,) * 3
    second_mass = 0.25 + 2 * 2.0**-54
    # The two rounded normal products sum exactly to the midpoint above
    # 0.25. Exact dyadic accumulation moves the final rounding up when
    # a tiny positive product is added; the float64 reduction need only
    # stay monotone and within one spacing of that historical reference.
    midpoint = Fraction(weights[0] * 0.5) + Fraction(weights[1] * second_mass)
    assert midpoint == Fraction(0.25) + Fraction(1, 2**55)
    assert weighted_probability_mean(weights, (0.5, second_mass, 0.0)) == 0.25
    recovered = weighted_probability_mean(weights, (0.5, second_mass, unit))
    assert 0.25 <= recovered <= nextafter(0.25, inf)


def test_predictive_component_ppf_rounds_below_requested_cdf() -> None:
    # The analytic PPF is valid but CDF(PPF(.25)) rounds to 0.24999999999999997.
    root = -log1p(-0.25)
    assert -expm1(-root) < 0.25
    expected = nextafter(root, inf)
    for draws, log_weights in (
        (((0.0,),), (0.0,)),
        (((0.0,), (0.0,)), (0.0, 0.0)),
    ):
        p = particles(draws=draws, log_weights=log_weights)
        result = predictive_quantile(p, 0.25, lambda x: ExponentialKernel(x[0]))
        assert result == expected
        assert -expm1(-result) >= 0.25
        assert -expm1(-nextafter(result, -inf)) < 0.25
        assert (
            quantile_outputs(p, 0.25, lambda x: ExponentialKernel(x[0]), interval_mass=0.9).predictive_quantile
            == expected
        )


def test_generalized_inverse_with_positive_and_negative_discrete_jumps() -> None:
    p = particles(draws=((-10.0,), (3.0,)), log_weights=(0.0, 0.0))
    assert predictive_quantile(p, 0.5, lambda x: PointMassKernel(x[0])) == -10.0
    assert predictive_quantile(p, 0.75, lambda x: PointMassKernel(x[0])) == 3.0


def test_unnormalized_extreme_weights_and_finite_density_ratio() -> None:
    assert weighted_quantile((1.0, 2.0), (1e308, 1e308), 0.5) == 1.0
    assert weighted_quantile((1.0, 2.0), (1e308, 1e308), 0.75) == 2.0
    p = ImportanceParticles(
        coordinates=("mu",),
        draws=((-1.0,), (1.0,)),
        log_likelihood=(-1e308, -1e308),
        log_prior=(-1e308, -1e308),
        log_proposal=(-1e308, -1e308),
        provenance=RunProvenance(
            compatibility_profile="synthetic-analytic",
            method_id="large-finite-log-ratio",
            method_version="test-only",
            package_version="0.0.0.dev0",
            evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
        ),
        proposal_description="fixed synthetic nodes",
        random_stream_description="none; deterministic",
    )
    assert p.weights == (0.5, 0.5)
    moments = posterior_moments(p)
    assert isclose(moments.covariance[0][0], 1.0, rel_tol=2e-15)
    assert moments.correlation[0][0] is not None
    assert isclose(moments.correlation[0][0], 1.0, rel_tol=2e-15)


@pytest.mark.parametrize(
    ("weights", "quantiles", "bound", "reason"),
    [
        ((1.0,), (), 0.0, "equally sized"),
        ((float("nan"),), (1.0,), 0.0, "nonnegative"),
        ((-0.1,), (1.0,), 0.0, "nonnegative"),
        ((1.0,), (1.0,), float("nan"), "negative infinity"),
        ((1.0,), (float("nan"),), 0.0, "negative infinity"),
    ],
)
def test_invalid_tail_resolution_inputs_are_not_silently_ignored(
    weights: tuple[float, ...], quantiles: tuple[float, ...], bound: float, reason: str
) -> None:
    with pytest.raises(ValueError, match=reason):
        tail_effective_sample_size(weights, quantiles, bound, upper=True)


def test_failed_probability_components_are_not_replaced_or_omitted() -> None:
    p = particles(draws=((0.0,),), log_weights=(0.0,))
    with pytest.raises(ValueError, match="invalid non-exceedance"):
        predictive_quantile(p, 0.5, lambda x: BadCDFKernel(x[0]))
    with pytest.raises(ValueError, match="outside"):
        probability_outputs(p, 1.0, lambda x: BadSurvivalKernel(x[0]), interval_mass=0.9)
    with pytest.raises(ValueError, match="non-finite"):
        quantile_outputs(p, 0.5, lambda x: InfinitePPFKernel(x[0]), interval_mass=0.9)


def _normal_conjugate_midpoint_nodes(count: int) -> ImportanceParticles:
    """TEST ONLY: deterministic midpoint quadrature, never iid proposal draws."""
    proposal = NormalDist(mu=0.0, sigma=2.0)
    nodes = tuple(proposal.inv_cdf((i + 0.5) / count) for i in range(count))
    observations = (1.0, 2.0, 3.0)
    log_sqrt_2pi = 0.5 * log(2.0 * pi)
    log_likelihood = tuple(
        -sum(0.5 * ((y - x) / 2.0) ** 2 for y in observations) - len(observations) * (log(2.0) + log_sqrt_2pi)
        for x in nodes
    )
    log_prior = tuple(-0.5 * x * x - log_sqrt_2pi for x in nodes)
    log_proposal = tuple(-0.5 * (x / 2.0) ** 2 - log(2.0) - log_sqrt_2pi for x in nodes)
    return ImportanceParticles(
        coordinates=("mu",),
        draws=tuple((x,) for x in nodes),
        log_likelihood=log_likelihood,
        log_prior=log_prior,
        log_proposal=log_proposal,
        provenance=RunProvenance(
            compatibility_profile="synthetic-analytic",
            method_id="conjugate-normal-midpoint-oracle",
            method_version="test-only",
            package_version="0.0.0.dev0",
            evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
        ),
        proposal_description="deterministic equal-probability midpoint quadrature under Normal(0, 2)",
        random_stream_description="none; equal-probability nodes, explicitly not iid samples",
    )


def test_conjugate_normal_benchmark_converges_by_deterministic_quadrature() -> None:
    # PR #22's likelihood-bayes-vectors.json supplies the independent benchmark.
    # prior N(0,1), y=[1,2,3], observation sigma=2:
    # variance=1/(1+3/4)=4/7, mean=(4/7)*(6/4)=6/7.
    target_mean, target_variance = 6.0 / 7.0, 4.0 / 7.0
    target_limits = (-0.6244506519246364, 2.338736366210351)
    mean_errors: list[float] = []
    variance_errors: list[float] = []
    interval_errors: list[float] = []
    for count in (256, 1024, 4096):
        draws = _normal_conjugate_midpoint_nodes(count)
        assert draws.log_likelihood != draws.log_prior
        assert draws.log_prior != draws.log_proposal
        assert all(weight > 0.0 for weight in draws.weights)
        moments = posterior_moments(draws)
        assert moments.parameters[0].coordinate == "mu"
        if count == 4096:
            assert isclose(moments.parameters[0].standard_deviation or 0.0, sqrt(target_variance), abs_tol=1e-12)
        values = tuple(row[0] for row in draws.draws)
        limits = (
            weighted_quantile(values, draws.weights, 0.025),
            weighted_quantile(values, draws.weights, 0.975),
        )
        mean_errors.append(abs(moments.parameters[0].mean - target_mean))
        variance_errors.append(abs(moments.covariance[0][0] - target_variance))
        interval_errors.append(max(abs(x - y) for x, y in zip(limits, target_limits, strict=True)))
    assert mean_errors[0] < 1e-8
    assert mean_errors[-1] < 1e-12
    assert variance_errors[0] < 1e-8
    assert variance_errors[-1] < 1e-12
    # Step limits resolve more slowly than moments; their error is not
    # required to decrease monotonically with each refinement.
    assert interval_errors[-1] < 0.0011
    assert interval_errors[-1] < interval_errors[0] / 10.0


def test_vectorized_empirical_quantile_preserves_unequal_ties_and_zero_mass() -> None:
    # Independent cumulative masses in sorted value order: 1/8, 5/8, 1.
    values = (3.0, inf, 1.0, 3.0, 10.0)
    weights = (0.25, 0.0, 0.125, 0.25, 0.375)
    assert weighted_quantile(values, weights, 0.0) == 1.0
    assert weighted_quantile(values, weights, 0.125) == 1.0
    assert weighted_quantile(values, weights, nextafter(0.125, inf)) == 3.0
    assert weighted_quantile(values, weights, 0.625) == 3.0
    assert weighted_quantile(values, weights, nextafter(0.625, inf)) == 10.0
    assert weighted_quantile(values, weights, 1.0) == 10.0


def test_predictive_continuous_mixture_direct_tail_matches_independent_equation() -> None:
    p = particles(draws=((log(2.0),), (log(5.0),)), log_weights=(log(0.75), log(0.25)))
    target = 0.999
    q = predictive_quantile(p, target, lambda x: ExponentialKernel(x[0]), direct_upper_tail=True)
    survival = 0.75 * exp(-q / 2) + 0.25 * exp(-q / 5)
    assert isclose(survival, 1 - target, rel_tol=2e-11)
    assert 0.75 * exp(-q * (1 - 2e-11) / 2) + 0.25 * exp(-q * (1 - 2e-11) / 5) > 1 - target


@pytest.mark.parametrize("level", [0.5, 0.75])
@pytest.mark.parametrize("direct_upper_tail", [False, True])
def test_predictive_near_zero_continuous_quantile_brackets_rounding_plateau(
    level: float, direct_upper_tail: bool
) -> None:
    # Shift the unit exponential so its defining-law quantile is zero.
    # The CDF of nearby negative flows can round to the same target.
    p = particles(coords=("location",), draws=((log1p(-level),),), log_weights=(0.0,))

    def factory(draw: tuple[float, ...]) -> DistributionKernel:
        return _as_shared_kernel(GeneralizedPareto(draw[0], 0.0, 0.0))

    result = predictive_quantile(p, level, factory, direct_upper_tail=direct_upper_tail)
    assert isclose(result, 0.0, abs_tol=1e-12)
    assert isclose(factory(p.draws[0]).cdf(result), level, abs_tol=1e-12)


def test_retained_audit_uses_the_ordinary_weighted_reduction() -> None:
    p = particles(draws=((0.1,), (0.2,), (0.3,)), log_weights=(0.0, 0.0, 0.0))
    values = tuple(draw[0] for draw in p.draws)
    expected = weighted_expectation(p.weights, values)
    assert isclose(expected, 0.2, rel_tol=2e-15)
    assert _weighted_mean(p, values) == expected
    assert weighted_probability_mean(p.weights, values) == expected
    assert posterior_moments(p).parameters[0].mean == expected


def test_retained_audit_replays_all_continuous_primary_estimands() -> None:
    model = bind_exact_lognormal_csv(
        b"Year,AMS\n2001,2\n2002,3\n",
        source="synthetic audit replay",
        discharge_unit="m3/s",
        year_definition="calendar year",
        source_classification=SOURCE_CLASSIFICATION,
        reference_discharge=1.0,
        fixed_log_sd=0.0,
        prior=JointGaussianPrior(
            coordinates=(MEAN_COORDINATE,),
            means=(0.0,),
            covariance=((1.0,),),
            source="synthetic Gaussian",
            mode=LegacyPriorMode.SUPPLIED,
        ),
    )
    p = particles(coords=model.coordinates, draws=((-0.2,), (0.4,), (1.7,)), log_weights=(0.0, 0.0, 0.0))
    q = quantile_outputs(p, 0.9, model.kernel, interval_mass=0.8)
    prob = probability_outputs(p, 2.0, model.kernel, interval_mass=0.8)
    requests = (
        (PrecisionRequest(meaning="parameter_mean", absolute_tolerance=1.0), posterior_moments(p).parameters[0].mean),
        (
            PrecisionRequest(meaning=ResultMeaning.POSTERIOR_MEAN_QUANTILE, non_exceedance=0.9, absolute_tolerance=1.0),
            q.mean_of_quantiles,
        ),
        (
            PrecisionRequest(
                meaning=ResultMeaning.QUANTILE_AT_EXPECTED_PARAMETERS, non_exceedance=0.9, absolute_tolerance=1.0
            ),
            q.at_expected_parameters,
        ),
        (
            PrecisionRequest(
                meaning=ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE, non_exceedance=0.9, absolute_tolerance=1.0
            ),
            q.predictive_quantile,
        ),
        (
            PrecisionRequest(
                meaning=ResultMeaning.EXPECTED_NON_EXCEEDANCE_PROBABILITY, discharge=2.0, absolute_tolerance=1.0
            ),
            prob.expected_non_exceedance,
        ),
        (
            PrecisionRequest(
                meaning=ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY, discharge=2.0, absolute_tolerance=1.0
            ),
            prob.expected_aep,
        ),
        (
            PrecisionRequest(
                meaning=ResultMeaning.RETURN_PERIOD_FROM_EXPECTED_AEP, discharge=2.0, absolute_tolerance=1.0
            ),
            prob.return_period,
        ),
        (
            PrecisionRequest(
                meaning=ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT,
                non_exceedance=0.9,
                absolute_tolerance=1.0,
                log_moment="mean",
            ),
            q.mean_log10_quantile,
        ),
        (
            PrecisionRequest(
                meaning=ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT,
                non_exceedance=0.9,
                absolute_tolerance=1.0,
                log_moment="standard_deviation",
            ),
            q.standard_deviation_log10_quantile,
        ),
    )
    for request, expected in requests:
        assert expected is not None
        assert _sample_output(model, p, request).estimate == expected


@pytest.mark.parametrize(
    ("probability", "key"),
    [(0.25, "0x1.249ad2594c37cp+332"), (0.75, "0x1.249ad2594c37fp+332"), (0.9, "0x1.249ad2594d46ap+332")],
)
def test_lognormal_mixed_scales_locate_independent_adjacent_boundary(probability: float, key: str) -> None:
    def kernel(draw: tuple[float, ...]) -> DistributionKernel:
        return _as_shared_kernel(Lognormal(LogCoordinates(0.0, draw[0], reference_discharge=1e100)))

    p = particles(draws=((log(1e-16),), (log(1e-12),)), log_weights=(0.0, 0.0))
    # Traverse successive binary64 flows using two independently evaluated 120-digit erfc tails.
    for survival in (False, True):
        assert predictive_quantile(p, probability, kernel, direct_upper_tail=survival) == float.fromhex(key)
    invalid = particles(draws=((0.0,), (-800.0,)), log_weights=(0.0, -inf))
    with pytest.raises(ValueError, match="scale"):
        predictive_quantile(invalid, probability, kernel)


@pytest.mark.parametrize("xi", [-0.25, 0.0, 0.25])
@pytest.mark.parametrize("survival", [False, True])
def test_fixed_gev_component_order_and_support(xi: float, survival: bool) -> None:
    # At q = +/-4 the first draw is on its finite endpoint for one sign
    # of shape. Other draws can have interior and exterior points at the same q.
    kernels = tuple(EstimatedScaleKernel(GEV(mu, eta, xi)) for mu, eta in ((0.0, 0.0), (1.0, log(2)), (-1.0, 0.0)))
    for q in (-inf, -4.0, -2.0, 0.0, 2.0, 4.0, 6.0, inf):
        actual = EstimatedScaleKernel.batch_probabilities(q, kernels, survival=survival)
        assert actual is not None
        assert actual.tolist() == [k.sf(q) if survival else k.cdf(q) for k in kernels]


@pytest.mark.parametrize("family", ["gev", "lp3"])
@pytest.mark.parametrize("shape", [-0.2, 0.0, 0.2])
def test_fixed_shape_mixture_preserves_both_inverse_tails(family: str, shape: float) -> None:
    p = particles(coords=("mu", "eta"), draws=((3.0, -0.31), (3.1, 0.0), (2.9, 0.18)), log_weights=(-0.5, -1.0, -0.25))

    def kernel(draw: tuple[float, ...]) -> EstimatedScaleKernel:
        if family == "lp3":
            return EstimatedScaleKernel(LogPearsonIII(LogCoordinates(draw[0], draw[1], reference_discharge=2.0), shape))
        return EstimatedScaleKernel(GEV(draw[0], draw[1], shape))

    levels = (0.01, 0.5, 0.99, 0.999)
    with patch.object(EstimatedScaleKernel, "batch_probabilities", return_value=None):
        reference = [predictive_quantile(p, level, kernel, direct_upper_tail=True) for level in levels]
        expected = probability_outputs(p, 6.0, kernel, interval_mass=0.9)
    with (
        patch.object(EstimatedScaleKernel, "cdf", side_effect=AssertionError("unexpected scalar CDF")),
        patch.object(EstimatedScaleKernel, "sf", side_effect=AssertionError("unexpected scalar survival")),
    ):
        assert [predictive_quantile(p, level, kernel, direct_upper_tail=True) for level in levels] == reference
        assert probability_outputs(p, 6.0, kernel, interval_mass=0.9) == expected


def test_batch_excludes_other_laws_mixed_shapes_and_specialised_kernels() -> None:
    class SpecialisedKernel(EstimatedScaleKernel):
        def cdf(self, discharge: float) -> float:
            return super().cdf(discharge)

    first = EstimatedScaleKernel(GEV(0.0, 0.0, 0.2))
    others = (
        EstimatedScaleKernel(GEV(1.0, 0.0, -0.2)),
        SpecialisedKernel(GEV(1.0, 0.0, 0.2)),
        EstimatedScaleKernel(LogPearsonIII(LogCoordinates(0.0, 0.0), 0.2)),
        ExponentialKernel(0.0),
    )
    for other in others:
        assert EstimatedScaleKernel.batch_probabilities(1.0, (first, other), survival=True) is None
    lp3 = LogPearsonIII(LogCoordinates(0.0, 0.0), 0.2)
    for other in (first, SpecialisedKernel(lp3), EstimatedScaleKernel(LogPearsonIII(lp3.log, -0.2))):
        pair = (EstimatedScaleKernel(lp3), other)
        assert EstimatedScaleKernel.batch_probabilities(1.0, pair, survival=True) is None


@pytest.mark.parametrize(("q", "reason"), [(nextafter(-4.0, inf), "moving-endpoint"), (-3.5, "interior family")])
def test_unresolved_fixed_gev_zero_weight_draw_still_fails(q: float, reason: str) -> None:
    p = particles(draws=((-4.0,), (0.0,)), log_weights=(0.0, -inf))
    with pytest.raises(PosteriorBindingError, match=reason):
        probability_outputs(p, q, lambda d: EstimatedScaleKernel(GEV(d[0], 0, 0.25)), interval_mass=0.9)


def test_unresolved_fixed_gev_upper_tail_and_refusal_order() -> None:
    kernel = EstimatedScaleKernel(GEV(0.0, 0.0, 0.0))
    with pytest.raises(PosteriorBindingError, match="interior family probability"):
        EstimatedScaleKernel.batch_probabilities(1000.0, (kernel,), survival=True)
    # The first draw has an underflowed interior CDF. It must fail before
    # the later draw's unresolvable scale, even if standardising in a batch.
    p = particles(draws=((0.0,), (-710.0,)), log_weights=(0.0, 0.0))
    with pytest.raises(PosteriorBindingError, match="interior family probability"):
        probability_outputs(p, -10.0, lambda d: EstimatedScaleKernel(GEV(0.0, d[0], 0.0)), interval_mass=0.9)


@pytest.mark.parametrize("skew", [-1.0, -1.6e-5, -1.599e-5, 0.0, 1.599e-5, 1.6e-5, 1.0])
@pytest.mark.parametrize("survival", [False, True])
def test_fixed_lp3_component_order_and_support(skew: float, survival: bool) -> None:
    # At q = 1 each skew sign of magnitude one has an exact log-flow support endpoint.
    kernels = tuple(
        EstimatedScaleKernel(LogPearsonIII(LogCoordinates(mu, eta, reference_discharge=ref), skew))
        for mu, eta, ref in ((2.0, 0.0, 1.0), (0.3, log(2), 3.0), (-2.0, 0.0, 1.0))
    )
    for q in (-inf, -1.0, 0.0, 0.7, 1.0, 1.5, inf):
        actual = EstimatedScaleKernel.batch_probabilities(q, kernels, survival=survival)
        assert actual is not None
        assert actual.tolist() == [k.sf(q) if survival else k.cdf(q) for k in kernels]


@pytest.mark.parametrize("skew", [-1.0, 1.0])
def test_fixed_lp3_direct_rare_tail_against_erlang(skew: float) -> None:
    # For |skew| = 1 the gamma has integer shape 4. Reflect for negative skew.
    kernel = EstimatedScaleKernel(LogPearsonIII(LogCoordinates(0.0, 0.0), skew))
    z = 25.0
    x = 4.0 + 2.0 * z
    expected = exp(-x) * (1.0 + x + x**2 / 2.0 + x**3 / 6.0)
    assert 1.0 - expected == 1.0
    actual = EstimatedScaleKernel.batch_probabilities(exp(skew * z), (kernel,), survival=skew > 0)
    assert actual is not None
    assert isclose(float(actual[0]), expected, rel_tol=1e-13)


@pytest.mark.parametrize("skew", [-1e-4, 1e-4])
def test_fixed_lp3_exceptional_lower_gamma_tail_keeps_scalar_quadrature(skew: float) -> None:
    # Same independent endpoint integral as test_lp3_scipy_to_log_fallback_transition_matches_quadrature.
    kernel = EstimatedScaleKernel(LogPearsonIII(LogCoordinates(0.0, 0.0), skew))
    q = exp(-37.0 if skew > 0 else 37.0)
    assert EstimatedScaleKernel.batch_probabilities(q, (kernel,), survival=skew < 0) is None
    p = particles(draws=((0.0,),), log_weights=(0.0,))
    out = probability_outputs(p, q, lambda _: kernel, interval_mass=0.9)
    tail = out.expected_non_exceedance if skew > 0 else out.expected_aep
    assert isclose(log(tail), -689.8759739832407111, rel_tol=0.0, abs_tol=2e-9)


def test_fixed_lp3_failure_order_and_zero_weight_endpoint() -> None:
    def kernel(draw: tuple[float, ...]) -> EstimatedScaleKernel:
        return EstimatedScaleKernel(LogPearsonIII(LogCoordinates(draw[0], 0.0), 1.0))

    p = particles(draws=((0.0,), (nextafter(2.0, 0.0),)), log_weights=(0.0, -inf))
    with pytest.raises(PosteriorBindingError, match="moving-endpoint"):
        probability_outputs(p, 1.0, kernel, interval_mass=0.9)
    # The zero-weight interior draw at log flow 40 has an unrepresentable upper tail.
    p = particles(draws=((40.0,), (0.0,)), log_weights=(0.0, -inf))
    with pytest.raises(PosteriorBindingError, match="interior family probability"):
        probability_outputs(
            p,
            exp(40.0),
            lambda d: EstimatedScaleKernel(LogPearsonIII(LogCoordinates(d[0], 0.0), 0.0)),
            interval_mass=0.9,
        )
    # A later unresolved coordinate must not mask the first draw's interior underflow.
    p = particles(draws=((0.0,), (-710.0,)), log_weights=(0.0, 0.0))
    with pytest.raises(PosteriorBindingError, match="interior family probability"):
        probability_outputs(
            p,
            exp(-40.0),
            lambda d: EstimatedScaleKernel(LogPearsonIII(LogCoordinates(0.0, d[0]), 0.0)),
            interval_mass=0.9,
        )


@pytest.mark.parametrize("survival", [False, True])
def test_estimated_gev_pairs_interior_components_with_their_own_shapes(survival: bool) -> None:
    # At q = -4 and +4, respectively, the positive and negative shape draws
    # sit on their endpoints. The zero-shape draw is always interior for finite q.
    kernels = tuple(
        EstimatedShapeKernel(GEV(mu, eta, xi))
        for mu, eta, xi in ((0.0, 0.0, 0.25), (1.0, log(2.0), 0.0), (0.0, 0.0, -0.25), (0.0, 0.0, 0.5))
    )
    for q in (-inf, -4.0, -2.0, 0.0, 4.0, 6.0, inf):
        actual = EstimatedShapeKernel.batch_probabilities(q, kernels, survival=survival)
        assert actual is not None
        assert actual.tolist() == [k.sf(q) if survival else k.cdf(q) for k in kernels]


@pytest.mark.parametrize("sign", [-1.0, 1.0])
@pytest.mark.parametrize("survival", [False, True])
def test_estimated_lp3_reflection_and_moving_support(sign: float, survival: bool) -> None:
    kernels = tuple(
        EstimatedShapeKernel(LogPearsonIII(LogCoordinates(mu, eta, reference_discharge=ref), skew * sign))
        for mu, eta, ref, skew in ((sign * 2.0, 0.0, 1.0, 1.0), (0.3, log(2), 3.0, 0.5), (-1.0, 0.0, 1.0, 0.25))
    )
    for q in (0.0, 0.7, 1.0, 1.5, inf):
        actual = EstimatedShapeKernel.batch_probabilities(q, kernels, survival=survival)
        assert actual is not None
        assert actual.tolist() == [k.sf(q) if survival else k.cdf(q) for k in kernels]


@pytest.mark.parametrize("family", ["gev", "lp3-positive", "lp3-negative", "gumbel"])
def test_estimated_shape_predictive_inverse_and_probabilities_match_scalar(family: str) -> None:
    p = particles(
        coords=("mu", "eta", "shape"),
        draws=((3.0, -0.31, 0.1), (3.1, 0.0, 0.25), (2.9, 0.18, 0.15)),
        log_weights=(-0.5, -1.0, -0.25),
    )

    def kernel(draw: tuple[float, ...]) -> EstimatedShapeKernel:
        mu, eta, shape = draw
        if family.startswith("lp3"):
            skew = shape if family == "lp3-positive" else -shape
            return EstimatedShapeKernel(LogPearsonIII(LogCoordinates(mu, eta), skew))
        return EstimatedShapeKernel(GEV(mu, eta, 0.0 if family == "gumbel" else shape))

    levels = (0.01, 0.5, 0.99, 0.999)
    with patch.object(EstimatedScaleKernel, "batch_probabilities", return_value=None):
        reference = [predictive_quantile(p, level, kernel, direct_upper_tail=True) for level in levels]
        expected = probability_outputs(p, 6.0, kernel, interval_mass=0.9)
    with (
        patch.object(EstimatedShapeKernel, "cdf", side_effect=AssertionError("unexpected scalar CDF")),
        patch.object(EstimatedShapeKernel, "sf", side_effect=AssertionError("unexpected scalar survival")),
    ):
        assert [predictive_quantile(p, level, kernel, direct_upper_tail=True) for level in levels] == reference
        assert probability_outputs(p, 6.0, kernel, interval_mass=0.9) == expected


def test_estimated_shape_restricts_batch_to_admitted_laws() -> None:
    class SpecialisedKernel(EstimatedShapeKernel):
        def cdf(self, discharge: float) -> float:
            return 0.5 if discharge == 1.0 else super().cdf(discharge)

    coordinates = LogCoordinates(0.0, 0.0)
    first = EstimatedShapeKernel(LogPearsonIII(coordinates, 1.0))
    for other in (
        EstimatedShapeKernel(GEV(0.0, 0.0, 0.2)),
        EstimatedScaleKernel(first.raw),
        SpecialisedKernel(first.raw),
        EstimatedShapeKernel(LogPearsonIII(coordinates, -1.0)),
        EstimatedShapeKernel(LogPearsonIII(coordinates, 1e-6)),
    ):
        assert EstimatedShapeKernel.batch_probabilities(1.0, (first, other), survival=False) is None


@pytest.mark.parametrize("sign", [-1.0, 1.0])
def test_estimated_shape_keeps_exceptional_gamma_quadrature(sign: float) -> None:
    kernels = tuple(EstimatedShapeKernel(LogPearsonIII(LogCoordinates(0.0, 0.0), sign * v)) for v in (0.01, 1e-4))
    assert EstimatedShapeKernel.batch_probabilities(exp(-sign * 37), kernels, survival=sign < 0) is None


def test_estimated_shape_zero_weight_and_refusal_order() -> None:
    def kernel(draw: tuple[float, ...]) -> EstimatedShapeKernel:
        return EstimatedShapeKernel(GEV(0.0, draw[0], draw[1]))

    p = particles(coords=("eta", "xi"), draws=((0.0, 0.25), (0.0, 0.0)), log_weights=(0.0, -inf))
    with pytest.raises(PosteriorBindingError, match="interior family probability"):
        probability_outputs(p, 1000.0, kernel, interval_mass=0.9)
    # The earlier interior underflow must take precedence over the subnormal second scale.
    p = particles(coords=("eta", "xi"), draws=((0.0, 0.0), (-710.0, 0.1)), log_weights=(0.0, -inf))
    with pytest.raises(PosteriorBindingError, match="interior family probability"):
        probability_outputs(p, -10.0, kernel, interval_mass=0.9)


def test_quantile_series_reuses_components_across_levels() -> None:
    posterior = particles(draws=((0.0,), (log(4.0),)), log_weights=(log(3.0), 0.0))
    calls = 0

    def factory(draw: tuple[float, ...]) -> ExponentialKernel:
        nonlocal calls
        calls += 1
        return ExponentialKernel(draw[0])

    levels = (0.5, 0.9, 0.99)
    batch = quantile_series(posterior, levels, factory, interval_mass=0.9)
    assert calls == len(posterior.draws) + 1
    assert batch == tuple(quantile_outputs(posterior, p, factory, interval_mass=0.9) for p in levels)


def test_fit_evaluator_reuses_only_the_requested_components() -> None:
    posterior = particles(draws=((0.0,), (log(4.0),)), log_weights=(log(3.0), 0.0))
    calls: list[tuple[float, ...]] = []

    def kernel(draw: tuple[float, ...]) -> ExponentialKernel:
        return ExponentialKernel(draw[0])

    def factory(draw: tuple[float, ...]) -> ExponentialKernel:
        calls.append(draw)
        return kernel(draw)

    evaluate = PosteriorEvaluator(posterior, factory)
    assert evaluate.quantiles((), interval_mass=0.9) == ()
    with pytest.raises(ValueError, match="finite"):
        evaluate.probability(inf, interval_mass=0.9)
    assert not calls
    discharges = (0.5, 1.0, 20.0)
    assert evaluate.probabilities(discharges, interval_mass=0.9) == tuple(
        probability_outputs(posterior, q, kernel, interval_mass=0.9) for q in discharges
    )
    assert calls == list(posterior.draws)
    for mass in (0.8, 0.9):
        levels = (0.5, 0.9)
        assert evaluate.quantiles(levels, interval_mass=mass) == quantile_series(
            posterior, levels, kernel, interval_mass=mass
        )
    assert len(calls) == len(posterior.draws) + 1
    other = PosteriorEvaluator(posterior, factory)
    other.probability(0.5, interval_mass=0.9)
    assert len(calls) == 2 * len(posterior.draws) + 1
