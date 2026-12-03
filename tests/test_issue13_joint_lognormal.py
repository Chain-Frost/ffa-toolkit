"""Independent joint estimated-scale lognormal comparator; see frozen WP06 note."""

import json
import os
import platform
from dataclasses import asdict, dataclass
from hashlib import sha256
from math import erfc, exp, isfinite, log, pi, sqrt
from pathlib import Path
from statistics import NormalDist
from typing import TypedDict, cast

import numpy as np
import pytest
import scipy
from numpy.polynomial.legendre import leggauss
from numpy.typing import NDArray
from scipy.optimize import brentq
from scipy.special import ndtr

from ffa_methods import __version__
from ffa_methods.bayesian_outputs import QuantileOutputs, probability_outputs, quantile_outputs
from ffa_methods.contracts import (
    AnnualObservation,
    EvidenceStatus,
    ExposureKind,
    ObservationKind,
    ObservationSeries,
    ResultMeaning,
    RunProvenance,
)
from ffa_methods.importance_moment_domain import MomentState, assess_lognormal_moments
from ffa_methods.importance_precision import PrecisionRequest
from ffa_methods.importance_sampling import (
    ExplicitNormalProposal,
    ExplicitSamplingControls,
    IndependentSamplingResult,
    independent_importance_sample,
)
from ffa_methods.lognormal_posterior import (
    LOG_SD_COORDINATE,
    MEAN_COORDINATE,
    SOURCE_CLASSIFICATION,
    ClassifiedLognormalPosterior,
)
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode
from tests.test_issue13_posterior_comparator import DRAWS, MASS, Metric

Array = NDArray[np.float64]
COV = ((0.16, 0.02), (0.02, 0.0144))
PROBABILITIES = (0.2, 0.99)
LEVELS = (0.1, 0.5, 0.9)
NORMAL = NormalDist()
LOG10 = log(10)


def _cdf(x: Array) -> Array:
    return np.asarray(ndtr(x), dtype=np.float64)


def _phi(x: Array) -> Array:
    return np.exp(-0.5 * x**2) / sqrt(2 * pi)


def _likelihood(mu: Array, sigma: Array) -> Array:
    # Raw-flow Jacobians exp(-y) for the two exact log flows. Use stable
    # interval subtraction in whichever Normal tail is smaller.
    first, second = (-0.4 - mu) / sigma, (0.5 - mu) / sigma
    exact = _phi(first) * _phi(second) / (sigma**2 * exp(0.1))
    lo, hi = (-0.5 - mu) / sigma, (0.5 - mu) / sigma
    interval = np.where(lo > 0, _cdf(-lo) - _cdf(-hi), _cdf(hi) - _cdf(lo))
    return exact * _cdf((-0.2 - mu) / sigma) * _cdf((mu - 0.1) / sigma) * interval


@dataclass(frozen=True)
class Grid:
    mu: Array
    eta: Array
    sigma: Array
    mass: Array
    likelihood: Array


class JointReference:
    """Independent tensor quadrature with an exact conditional indicator split."""

    def __init__(self, radius: int, order: int) -> None:
        self.radius = radius
        nodes, weights = leggauss(order)
        self.nodes: Array = np.asarray(nodes, dtype=np.float64)
        self.weights: Array = np.asarray(weights, dtype=np.float64)
        self.v = radius * self.nodes[:, None]
        self.eta = sqrt(COV[1][1]) * self.v
        self.sigma = np.exp(self.eta)
        self.slope = COV[0][1] / sqrt(COV[1][1])
        self.sd = sqrt(COV[0][0] - self.slope**2)
        self.vmass = radius * self.weights[:, None] * _phi(self.v)
        self.grid = self._grid(np.full_like(self.v, radius))
        self.first = self.grid.mass * self.grid.likelihood
        self.second = self.first * self.grid.likelihood
        self.z = float(np.sum(self.first))
        self.z2 = float(np.sum(self.second))
        assert self.z > 0
        self.tail_bound = 8e6 * exp(9) * erfc((radius - 3) / sqrt(2)) / 2 / self.z**2
        assert self.tail_bound < 5e-8

    def _grid(self, upper: Array) -> Grid:
        width = (upper + self.radius) / 2
        u = width * self.nodes[None, :] + upper - width
        mu = self.slope * self.v + self.sd * u
        mass = self.vmass * self.weights[None, :] * width * _phi(u)
        return Grid(mu, self.eta, self.sigma, mass, _likelihood(mu, self.sigma))

    def expectation(self, h: Array) -> float:
        return float(np.sum(self.first * h) / self.z)

    def coefficient(self, h: Array, center: float) -> float:
        return float(np.sum(self.second * (h - center) ** 2) / self.z**2)

    def scalar(self, h: Array) -> Metric:
        center = self.expectation(h)
        assert isfinite(center)
        assert abs(center) < 100
        return Metric(center, self.coefficient(h, center))

    def predictive_probability(self, t: float, p: float) -> Array:
        x = (t - self.grid.mu) / self.grid.sigma
        return _cdf(-x if p > 0.5 else x)

    def predictive(self, p: float) -> Metric:
        target = 1 - p if p > 0.5 else p

        def residual(t: float) -> float:
            return self.expectation(self.predictive_probability(t, p)) - target

        root = float(brentq(residual, -12, 12, xtol=1e-12))
        return Metric(exp(root), self.coefficient(self.predictive_probability(root, p), target), target)

    def design_probability(self, t: float, p: float) -> tuple[float, float]:
        # Integrate the smooth density up to the conditional u threshold.
        # The squared-likelihood integral supplies the indicator influence.
        upper = (t - NORMAL.inv_cdf(p) * self.sigma - self.slope * self.v) / self.sd
        grid = self._grid(np.clip(upper, -self.radius, self.radius))
        mass = grid.mass * grid.likelihood
        return float(np.sum(mass) / self.z), float(np.sum(mass * grid.likelihood))

    def design(self, p: float, level: float) -> Metric:
        root = float(brentq(lambda t: self.design_probability(t, p)[0] - level, -12, 12, xtol=1e-12))
        _, indicator_second = self.design_probability(root, p)
        coeff = ((1 - level) ** 2 * indicator_second + level**2 * (self.z2 - indicator_second)) / self.z**2
        return Metric(exp(root), coeff, level)

    def metrics(self) -> dict[str, Metric]:
        mu, eta, sigma = self.grid.mu, self.grid.eta, self.grid.sigma
        m, e = self.scalar(mu), self.scalar(eta)
        result = {
            "mu": m,
            "eta": e,
            "mu_var": self.scalar((mu - m.reference) ** 2),
            "eta_var": self.scalar((eta - e.reference) ** 2),
            "cov": self.scalar((mu - m.reference) * (eta - e.reference)),
            "expected_f": self.scalar(_cdf((0.35 - mu) / sigma)),
            "expected_aep": self.scalar(_cdf((mu - 0.35) / sigma)),
        }
        for p in PROBABILITIES:
            prefix = f"{p}/"
            score = mu + NORMAL.inv_cdf(p) * sigma
            center = self.scalar(score / LOG10)
            result[prefix + "log_mean"] = center
            result[prefix + "log_var"] = self.scalar((score / LOG10 - center.reference) ** 2)
            if p <= 0.5:
                result[prefix + "mean"] = self.scalar(np.exp(score))
            result[prefix + "expected_parameter"] = Metric(_design(m.reference, e.reference, p), 0.0)
            for level in LEVELS:
                result[prefix + f"design_{level}"] = self.design(p, level)
            result[prefix + "predictive"] = self.predictive(p)
        return result


def _design(mu: float, eta: float, p: float) -> float:
    return exp(mu + NORMAL.inv_cdf(p) * exp(eta))


class FrozenRun(TypedDict):
    normalizer: float
    weight_second: float
    metrics: dict[str, list[float | None]]


class FrozenReference(TypedDict):
    schema: str
    coarse: FrozenRun
    refined: FrozenRun


def _verify_references(
    first: JointReference, second: JointReference, coarse: dict[str, Metric], fine: dict[str, Metric]
) -> None:
    frozen = cast(
        FrozenReference, json.loads(Path(__file__).with_name("issue13_joint_reference_v1.json").read_text("utf-8"))
    )
    assert frozen["schema"] == "issue13-joint-independent-reference/1"
    assert set(coarse) == set(fine) == set(frozen["refined"]["metrics"]) == set(frozen["coarse"]["metrics"])
    for ref in (frozen["coarse"], frozen["refined"]):
        assert abs(first.z - ref["normalizer"]) < 5e-8
        assert abs(second.z - ref["normalizer"]) < 5e-8
        assert abs(second.z2 - ref["weight_second"]) < 5e-8
        for name, metric in fine.items():
            value, coefficient = ref["metrics"][name]
            assert value is not None
            assert abs(metric.reference - value) <= 5e-8 * (1 + abs(value)), name
            assert abs(metric.reference - coarse[name].reference) <= 5e-8 * (1 + abs(value)), name
            if coefficient is not None:
                assert abs(metric.influence - coefficient) <= 1e-6 * (1 + abs(coefficient)), name
                assert abs(metric.influence - coarse[name].influence) <= 1e-6 * (1 + abs(coefficient)), name


def _row(
    year: int,
    kind: ObservationKind,
    *,
    value: float | None = None,
    lower: float | None = None,
    upper: float | None = None,
) -> AnnualObservation:
    return AnnualObservation(
        year=year,
        kind=kind,
        exposure=ExposureKind.SYSTEMATIC,
        value=value,
        lower_bound=lower,
        upper_bound=upper,
    )


def _model() -> ClassifiedLognormalPosterior:
    rows = (
        _row(2000, ObservationKind.EXACT, value=exp(-0.4)),
        _row(2001, ObservationKind.EXACT, value=exp(0.5)),
        _row(2002, ObservationKind.LEFT_CENSORED, upper=exp(-0.2)),
        _row(2003, ObservationKind.RIGHT_CENSORED, lower=exp(0.1)),
        _row(2004, ObservationKind.INTERVAL_CENSORED, lower=exp(-0.5), upper=exp(0.5)),
        _row(2005, ObservationKind.MISSING),
        _row(2006, ObservationKind.EXCLUDED, value=0.0),
    )
    return ClassifiedLognormalPosterior(
        series=ObservationSeries(discharge_unit="m3/s", year_definition="calendar year", annual=rows),
        source="issue #13 synthetic correlated lognormal",
        source_sha256=sha256(repr(rows).encode()).hexdigest(),
        source_classification=SOURCE_CLASSIFICATION,
        reference_discharge=1.0,
        fixed_log_sd=None,
        prior=JointGaussianPrior(
            coordinates=(MEAN_COORDINATE, LOG_SD_COORDINATE),
            means=(0.0, 0.0),
            covariance=COV,
            source="explicit supplied correlated Gaussian prior",
            mode=LegacyPriorMode.SUPPLIED,
        ),
    )


@dataclass(frozen=True)
class Check:
    reference: float
    sample: float
    comparison_target: float
    comparison_value: float
    tolerance: float
    status: str


def _comparison(metric: Metric, sample: float, *, actual: float | None = None) -> Check:
    target = metric.reference if metric.probability is None else metric.probability
    value = sample if actual is None else actual
    tolerance = metric.tolerance
    if metric.probability is not None and tolerance >= min(target, 1 - target):
        status = "indeterminate"
    elif isfinite(sample) and isfinite(value) and abs(value - target) <= tolerance:
        status = "pass"
    else:
        status = "mismatch"
    return Check(metric.reference, sample, target, value, tolerance, status)


def _parameter_checks(run: IndependentSamplingResult, metrics: dict[str, Metric]) -> dict[str, Check]:
    m, e = (v.mean for v in run.moments.parameters)
    cov = run.moments.covariance
    dm, de = m - metrics["mu"].reference, e - metrics["eta"].reference
    return {
        "mu": _comparison(metrics["mu"], m),
        "eta": _comparison(metrics["eta"], e),
        "mu_var": _comparison(metrics["mu_var"], cov[0][0], actual=cov[0][0] + dm**2),
        "eta_var": _comparison(metrics["eta_var"], cov[1][1], actual=cov[1][1] + de**2),
        "cov": _comparison(metrics["cov"], cov[0][1], actual=cov[0][1] + dm * de),
    }


def _plugin_check(
    run: IndependentSamplingResult, output: QuantileOutputs, p: float, metrics: dict[str, Metric]
) -> Check:
    mu, eta = metrics["mu"], metrics["eta"]
    sign = 1 if p > 0.5 else -1
    lo = _design(mu.reference - mu.tolerance, eta.reference - sign * eta.tolerance, p)
    hi = _design(mu.reference + mu.tolerance, eta.reference + sign * eta.tolerance, p)
    m, e = (v.mean for v in run.moments.parameters)
    plug = _design(m, e, p)
    sample = output.at_expected_parameters
    tolerance = 5e-8 * (1 + abs(plug))
    passed = lo <= sample <= hi and abs(sample - plug) <= tolerance
    return Check(
        metrics[f"{p}/expected_parameter"].reference, sample, plug, sample, tolerance, "pass" if passed else "mismatch"
    )


def _quantile_checks(
    model: ClassifiedLognormalPosterior,
    proposal: ExplicitNormalProposal,
    run: IndependentSamplingResult,
    p: float,
    reference: JointReference,
    metrics: dict[str, Metric],
) -> dict[str, Check]:
    request = PrecisionRequest(meaning=ResultMeaning.POSTERIOR_MEAN_QUANTILE, non_exceedance=p, absolute_tolerance=1.0)
    domain = assess_lognormal_moments(model, proposal, request)
    state = MomentState.FINITE if p <= 0.5 else MomentState.DIVERGENT
    assert domain.posterior == domain.scalar_second_moments == state
    output = quantile_outputs(
        run.particles,
        p,
        model.kernel,
        interval_mass=MASS,
        direct_upper_tail=True,
        mean_undefined_reason=domain.reason if p > 0.5 else None,
    )
    prefix = f"{p}/"
    assert output.mean_log10_quantile is not None
    assert output.standard_deviation_log10_quantile is not None
    lm, lv = output.mean_log10_quantile, output.standard_deviation_log10_quantile**2
    d = lm - metrics[prefix + "log_mean"].reference
    result = {
        prefix + "log_mean": _comparison(metrics[prefix + "log_mean"], lm),
        prefix + "log_var": _comparison(metrics[prefix + "log_var"], lv, actual=lv + d**2),
        prefix + "expected_parameter": _plugin_check(run, output, p, metrics),
    }
    if p <= 0.5:
        assert output.mean_of_quantiles is not None
        result[prefix + "mean"] = _comparison(metrics[prefix + "mean"], output.mean_of_quantiles)
    else:
        assert output.mean_of_quantiles is None
        assert output.mean_undefined_reason == domain.reason
    estimates = (output.probability_limits[0], output.median_of_quantiles, output.probability_limits[1])
    for level, estimate in zip(LEVELS, estimates, strict=True):
        name = prefix + f"design_{level}"
        result[name] = _comparison(metrics[name], estimate, actual=reference.design_probability(log(estimate), p)[0])
    q = output.predictive_quantile
    name = prefix + "predictive"
    result[name] = _comparison(
        metrics[name], q, actual=reference.expectation(reference.predictive_probability(log(q), p))
    )
    return result


def _stream(seed: int, reference: JointReference, metrics: dict[str, Metric]) -> dict[str, object]:
    model = _model()
    proposal = ExplicitNormalProposal(
        coordinates=model.coordinates, means=model.prior.means, covariance=COV, source="frozen prior proposal"
    )
    run = independent_importance_sample(
        proposal=proposal,
        target=model.target(),
        controls=ExplicitSamplingControls(
            draw_count=DRAWS, random_seed=seed, minimum_effective_size=300, maximum_single_weight=0.03
        ),
        provenance=RunProvenance(
            compatibility_profile="independent synthetic issue #13",
            method_id="quantile-estimands",
            method_version="joint-matched-comparator/1",
            package_version=__version__,
            evidence_status=EvidenceStatus.OBSERVED_ARTIFACT,
            input_sha256=model.source_sha256,
        ),
    )
    # All finite mu/eta have positive mathematical support for these records.
    zero_weights = sum(w == 0 for w in run.particles.weights)
    support_mismatches = sum(not isfinite(v) for v in run.particles.log_likelihood)
    comparisons = _parameter_checks(run, metrics)
    prob = probability_outputs(run.particles, exp(0.35), model.kernel, interval_mass=MASS)
    comparisons["expected_f"] = _comparison(metrics["expected_f"], prob.expected_non_exceedance)
    comparisons["expected_aep"] = _comparison(metrics["expected_aep"], prob.expected_aep)
    for p in PROBABILITIES:
        comparisons.update(_quantile_checks(model, proposal, run, p, reference, metrics))
    assert set(comparisons) == set(metrics)
    passed = not zero_weights and not support_mismatches and all(c.status == "pass" for c in comparisons.values())
    return {
        "seed": seed,
        "status": "pass" if passed else "nonpass",
        "input_sha256": model.source_sha256,
        "coordinates": model.coordinates,
        "ess": run.moments.effective_sample_size,
        "largest_weight": run.moments.largest_weight,
        "support_rejected": 0,
        "support_mismatches": support_mismatches,
        "numerical_zero_weights_on_support": zero_weights,
        "upper_raw_mean": "divergent; withheld",
        "comparisons": {name: asdict(value) for name, value in comparisons.items()},
    }


def test_issue13_joint_estimated_scale(capsys: pytest.CaptureFixture[str], issue13_seeds: tuple[int, ...]) -> None:
    """Check every selected fixed stream against independently resolved references."""
    receipt: dict[str, object] = {
        "schema": "issue13-joint-comparator/1",
        "case": "correlated-mixed-estimated-lognormal",
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "toolkit": __version__,
        "checkout": os.environ.get("GITHUB_SHA", "local: record git rev-parse HEAD"),
        "prior_mean": (0.0, 0.0),
        "prior_covariance": COV,
        "reference_discharge": 1.0,
        "exact_log_flows": (-0.4, 0.5),
        "censors_log_flows": (-0.2, 0.1, -0.5, 0.5),
        "draw_count": DRAWS,
        "seeds": issue13_seeds,
        "qualification_mode": "routine_regression" if len(issue13_seeds) == 1 else "full_comparator",
        "design_f": PROBABILITIES,
        "credible_mass": MASS,
        "fixed_discharge": exp(0.35),
        "minimum_ess": 300,
        "maximum_single_weight": 0.03,
    }
    try:
        first, second = JointReference(14, 96), JointReference(16, 128)
        coarse, fine = first.metrics(), second.metrics()
        receipt["reference"] = {
            "normalizers": (first.z, second.z),
            "weight_seconds": (first.z2, second.z2),
            "tail_bounds_over_z_squared": (first.tail_bound, second.tail_bound),
            "coarse": {name: asdict(value) for name, value in coarse.items()},
            "refined": {name: asdict(value) for name, value in fine.items()},
        }
        _verify_references(first, second, coarse, fine)
        streams: list[dict[str, object]] = []
        for seed in issue13_seeds:
            stream: dict[str, object]
            try:
                stream = _stream(seed, second, fine)
            except (ArithmeticError, AssertionError, ValueError) as exc:
                stream = {"seed": seed, "status": "execution_error", "reason": repr(exc)}
            streams.append(stream)
        receipt["streams"] = streams
        assert all(stream["status"] == "pass" for stream in streams), streams
    except (ArithmeticError, AssertionError, ValueError) as exc:
        receipt["nonpass"] = repr(exc)
        raise
    finally:
        with capsys.disabled():
            print("ISSUE13_JOINT_RECEIPT " + json.dumps(receipt, allow_nan=False, sort_keys=True))
