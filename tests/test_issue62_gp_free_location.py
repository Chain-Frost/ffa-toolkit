"""Independent moving-location GP posterior, support and inverse references (issue #62)."""

import json
from dataclasses import dataclass, replace
from decimal import Decimal, localcontext
from hashlib import sha256
from itertools import pairwise
from math import exp, expm1, fsum, inf, isclose, log, log1p, nextafter, pi, sqrt, ulp
from pathlib import Path
from typing import cast

import numpy as np
import pytest
from numpy.polynomial.legendre import leggauss
from numpy.typing import NDArray

from ffa_methods.additional_posterior import (
    GP_FREE_LOCATION_COORDINATES,
    ClassifiedFreeLocationGPPosterior,
    execute_additional_posterior,
)
from ffa_methods.bayesian_outputs import probability_outputs, quantile_outputs
from ffa_methods.contracts import AnnualObservation, ExposureKind, ObservationKind
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.family_posterior import PosteriorFamily
from ffa_methods.frequency_reporting import render_frequency_files
from ffa_methods.gp_scale_kernel import FreeLocationGPKernel
from ffa_methods.importance_sampling import ExplicitSamplingControls
from ffa_methods.lognormal_posterior import PosteriorBindingError
from ffa_methods.priors import CoordinateTransform, JointGaussianPrior, LegacyPriorMode
from ffa_methods.reporting import report_document
from tests.test_wp06_additional_posterior import _model  # pyright: ignore[reportPrivateUsage]

Array = NDArray[np.float64]
MEANS = (log(2.8), log(2))
SD = 0.16
DRAWS = 1600
P = 0.9
MASS = 0.9
FLOWS = (2.7, 2.8, 3.2, 3.8, 4.1)
SAMPLING = ExplicitSamplingControls(
    draw_count=DRAWS, random_seed=87, minimum_effective_size=300, maximum_single_weight=0.03
)


def _free_model(shape: float) -> ClassifiedFreeLocationGPPosterior:
    original = _model(PosteriorFamily.GP, shape)
    return ClassifiedFreeLocationGPPosterior(
        family=original.family,
        series=original.series,
        source=original.source,
        source_sha256=original.source_sha256,
        source_classification=original.source_classification,
        reference_discharge=None,
        fixed_location=None,
        fixed_shape=shape,
        prior=JointGaussianPrior(
            coordinates=GP_FREE_LOCATION_COORDINATES,
            means=MEANS,
            covariance=((SD**2, 0.0), (0.0, SD**2)),
            source="independent synthetic Gaussian in log-location/log-scale",
            mode=LegacyPriorMode.SUPPLIED,
        ),
    )


def _law(shape: float, mu: Array | float, eta: Array, q: float) -> tuple[Array, Array, Array]:
    """Independent definition, including moving lower and upper support."""
    t = (q - mu) / np.exp(eta)
    inside = (t >= 0) & (1 + shape * t > 0)
    z = np.where(inside, t, 0.0)
    ls = -np.log1p(shape * z) / shape if shape else -z
    return (
        np.where(inside, -np.expm1(ls), np.where(t < 0, 0.0, 1.0)),
        np.where(inside, np.exp(ls), np.where(t < 0, 1.0, 0.0)),
        np.where(inside, np.exp((1 + shape) * ls - eta), 0.0),
    )


def _score(shape: float) -> float:
    return expm1(-shape * log1p(-P)) / shape if shape else -log1p(-P)


def _panels(radius: int, boundaries: list[float]) -> list[float]:
    return sorted({float(x) for x in range(-radius, radius + 1, 2)} | {x for x in boundaries if -radius < x < radius})


@dataclass(frozen=True)
class Grid:
    mass: Array
    likelihood: Array
    lam: Array
    eta: Array

    @property
    def mu(self) -> Array:
        return np.exp(self.lam)

    @property
    def evidence(self) -> float:
        return float(np.sum(self.mass * self.likelihood))

    def statistic(self, values: Array) -> tuple[float, float]:
        ratio = self.likelihood / self.evidence
        mean = float(np.sum(self.mass * ratio * values))
        influence = float(np.sum(self.mass * ratio**2 * (values - mean) ** 2))
        return mean, influence


def _grid(shape: float, radius: int, order: int, *, query: float = 4.0, design_cut: float | None = None) -> Grid:
    """Gaussian-axis quadrature split at each moving support and design indicator boundary."""
    raw_nodes, raw_weights = leggauss(order)
    nodes: Array = np.asarray(raw_nodes, dtype=np.float64)
    weights: Array = np.asarray(raw_weights, dtype=np.float64)
    queries = (*FLOWS, query) if design_cut is None else (*FLOWS, query, design_cut)
    panels = _panels(radius, [(log(q) - MEANS[0]) / SD for q in queries])
    cells: list[Array] = []
    for a, b in pairwise(panels):
        half = (b - a) / 2
        for raw_u, raw_wu in zip(a + half * (1 + nodes), half * weights, strict=True):
            u, wu = float(raw_u), float(raw_wu)
            lam = MEANS[0] + SD * u
            mu = exp(lam)
            boundaries = [(log(-shape * (q - mu)) - MEANS[1]) / SD for q in queries if shape < 0 and q > mu]
            if design_cut is not None and design_cut > mu:
                boundaries.append((log((design_cut - mu) / _score(shape)) - MEANS[1]) / SD)
            points = np.asarray(_panels(radius, boundaries), dtype=np.float64)
            left = points[:-1, None]
            width = (points[1:, None] - left) / 2
            v = (left + width * (1 + nodes)).ravel()
            wv = (width * weights).ravel()
            eta = MEANS[1] + SD * v
            exact = _law(shape, mu, eta, 3.2)[2]
            low, high = _law(shape, mu, eta, 2.7), _law(shape, mu, eta, 4.1)
            interval = np.where(low[0] + high[0] < 1, high[0] - low[0], low[1] - high[1])
            like = exact**2 * _law(shape, mu, eta, 3.8)[0] * _law(shape, mu, eta, 2.8)[1] * interval
            mass = wu * wv * np.exp(-0.5 * (u * u + v * v)) / (2 * pi)
            cells.append(np.stack((mass, like, np.full_like(v, lam), eta)))
    combined = np.concatenate(cells, axis=1)
    return Grid(combined[0], combined[1], combined[2], combined[3])


def _check(coarse: tuple[float, float], fine: tuple[float, float], actual: float) -> None:
    reference, influence = fine
    assert abs(coarse[0] - reference) < 1e-7 * (1 + abs(reference))
    assert isclose(coarse[1], influence, rel_tol=0.01)
    assert influence > 0
    assert abs(actual - reference) <= 6 * sqrt(influence / DRAWS) + 3e-7 * (1 + abs(reference))


@pytest.mark.parametrize("shape", [-0.2, 0.0, 0.2])
def test_executed_free_location_gp(shape: float, issue13_seeds: tuple[int, ...]) -> None:
    for seed in issue13_seeds:
        _check_executed_free_location_gp(shape, seed)


def _check_executed_free_location_gp(shape: float, seed: int) -> None:
    model = _free_model(shape)
    coarse, fine = _grid(shape, 10, 24), _grid(shape, 12, 32)
    run = execute_additional_posterior(model, sampling=replace(SAMPLING, random_seed=seed))
    particles = run.particles
    assert particles.coordinates == GP_FREE_LOCATION_COORDINATES
    assert particles.provenance.method_version == model.method_version
    assert any(like == -inf for like in particles.log_likelihood)
    assert all(abs(lp - lq) <= 1e-10 for lp, lq in zip(particles.log_prior, particles.log_proposal, strict=True))
    z = (
        fsum(
            exp(ll + lp - lq)
            for ll, lp, lq in zip(particles.log_likelihood, particles.log_prior, particles.log_proposal, strict=True)
        )
        / DRAWS
    )

    def evidence(g: Grid) -> tuple[float, float]:
        return g.evidence, float(np.sum(g.mass * g.likelihood**2)) - g.evidence**2

    _check(evidence(coarse), evidence(fine), z)
    for i, (low, high) in enumerate(((coarse.lam, fine.lam), (coarse.eta, fine.eta))):
        _check(coarse.statistic(low), fine.statistic(high), run.moments.parameters[i].mean)
    probability = probability_outputs(particles, 4.0, model.kernel, interval_mass=MASS)
    _check(
        coarse.statistic(_law(shape, coarse.mu, coarse.eta, 4.0)[1]),
        fine.statistic(_law(shape, fine.mu, fine.eta, 4.0)[1]),
        probability.expected_aep,
    )
    quantile = quantile_outputs(particles, P, model.kernel, interval_mass=MASS, direct_upper_tail=True)
    assert quantile.mean_of_quantiles is not None
    _check(
        coarse.statistic(coarse.mu + np.exp(coarse.eta) * _score(shape)),
        fine.statistic(fine.mu + np.exp(fine.eta) * _score(shape)),
        quantile.mean_of_quantiles,
    )
    expected = tuple(v.mean for v in run.moments.parameters)
    assert isclose(quantile.at_expected_parameters, exp(expected[0]) + exp(expected[1]) * _score(shape), rel_tol=1e-12)
    for q, target in zip(
        (quantile.probability_limits[0], quantile.median_of_quantiles, quantile.probability_limits[1]),
        (0.05, 0.5, 0.95),
        strict=True,
    ):
        a, b = _grid(shape, 10, 24, design_cut=q), _grid(shape, 12, 32, design_cut=q)
        left = np.asarray(a.mu + np.exp(a.eta) * _score(shape) <= q, dtype=np.float64)
        right = np.asarray(b.mu + np.exp(b.eta) * _score(shape) <= q, dtype=np.float64)
        _check(a.statistic(left), b.statistic(right), target)
    q = quantile.predictive_quantile
    a, b = _grid(shape, 10, 24, query=q), _grid(shape, 12, 32, query=q)
    _check(a.statistic(_law(shape, a.mu, a.eta, q)[1]), b.statistic(_law(shape, b.mu, b.eta, q)[1]), 1 - P)


def test_gp_moving_support_units_and_jacobian() -> None:
    model = _free_model(-0.25)
    kernel = model.kernel((0.0, 0.0))
    assert kernel.logpdf(0.9) == -inf
    assert kernel.logpdf(1.0) == 0.0
    assert kernel.logsf(5.0) == -inf
    assert kernel.logpdf(5.0) == -inf
    with pytest.raises(PosteriorBindingError, match="endpoint"):
        kernel.logsf(nextafter(5.0, 1.0))
    assert model.log_likelihood((log(4), log(2))) == -inf
    for shape in (-1e-10, 0.0, 1e-10):
        candidate = replace(model, fixed_shape=shape).kernel(MEANS)
        exponential = replace(model, fixed_shape=0.0).kernel(MEANS)
        assert isclose(candidate.sf(4.0), exponential.sf(4.0), rel_tol=1e-9)
        assert isclose(candidate.sf(candidate.isf(0.01)), 0.01, rel_tol=1e-8)

    theta = (log(2), log(2.1))
    # Full covariance and the two raw-coordinate Jacobians.
    prior = replace(model.prior, covariance=((0.0256, 0.01), (0.01, 0.0256)))
    model = replace(model, prior=prior)
    raw = tuple(exp(x) for x in theta)
    transformed = prior.logpdf_in_evaluator_coordinates(
        raw, transformations=(CoordinateTransform.RAW_POSITIVE_TO_LOG,) * 2
    )
    assert isclose(transformed, prior.logpdf(theta) - sum(theta), abs_tol=1e-12)
    c = 8.0
    shifted = tuple(x + log(c) for x in theta)
    shifted_prior = replace(prior, means=tuple(x + log(c) for x in prior.means))
    scaled_rows = tuple(
        replace(
            row,
            value=None if row.value is None else c * row.value,
            lower_bound=None if row.lower_bound is None else c * row.lower_bound,
            upper_bound=None if row.upper_bound is None else c * row.upper_bound,
        )
        for row in model.series.annual
    )
    scaled = replace(model, prior=shifted_prior, series=replace(model.series, annual=scaled_rows))
    assert isclose(prior.logpdf(theta), shifted_prior.logpdf(shifted), abs_tol=1e-12)
    assert isclose(scaled.log_likelihood(shifted), model.log_likelihood(theta) - 2 * log(c), abs_tol=1e-12)
    assert isclose(scaled.kernel(shifted).ppf(P), c * model.kernel(theta).ppf(P), rel_tol=1e-12)


def test_gp_free_location_refusals_and_moment_domains() -> None:
    model = _free_model(1.0)
    assert model.predictive_moment_exists(0.5)
    assert not model.predictive_moment_exists(1.0)
    assert not replace(model, fixed_shape=0.5).predictive_moment_exists(2.0)
    assert replace(model, fixed_shape=-0.5).predictive_moment_exists(100.0)
    assert model.kernel(MEANS).ppf(P) > 0
    with pytest.raises(PosteriorBindingError, match="positive and finite"):
        model.predictive_moment_exists(0.0)
    for shape in (-1.0, -2.0, nextafter(0.0, 1.0), None):
        with pytest.raises(PosteriorBindingError, match="EVT xi"):
            replace(model, fixed_shape=shape)
    with pytest.raises(PosteriorBindingError, match="no fixed location"):
        replace(model, fixed_location=1.0)
    with pytest.raises(PosteriorBindingError, match="location"):
        model.kernel((-1000.0, 0.0))


def test_free_location_exact_report_and_classified_plot_refusal() -> None:
    root = Path(__file__).resolve().parents[1] / "docs" / "examples"
    settings = json.loads((root / "bayesian-gp-free-location-settings.json").read_text(encoding="utf-8"))
    settings["sampling"].update(draw_count=96, minimum_effective_size=2, maximum_single_weight=0.7)
    settings["low_discharge_warning_threshold"] = 3.3
    exact = (root / "bayesian-fixed-shape-ams.csv").read_bytes()
    classified = (root / "bayesian-additional-ams.csv").read_bytes()
    for data, source_format in ((exact, "year_ams_csv"), (classified, "classified_systematic_csv")):
        settings["source_format"] = source_format
        encoded = json.dumps(settings).encode()
        result, meta = calculate_from_bytes(data, encoded)
        assert result.provenance.input_sha256 == sha256(data).hexdigest()
        assert result.provenance.settings_sha256 == sha256(encoded).hexdigest()
        assert result.provenance.method_version == "gp-positive-free-location-fixed-shape-posterior/1"
        assert meta["low_discharge_warning_threshold"] == 3.3
        assert meta["low_discharge_warning_threshold_source"] == "explicit"
        warnings = [warning for warning in result.warnings if "exact annual observations below" in warning]
        assert len(warnings) == 1
        assert "2 exact annual observations below 3.3" in warnings[0]
        assert "year 2000, year 2001." in warnings[0]
        report = report_document(result, settings=meta)
        rows = cast(list[dict[str, object]], report["results"])
        assert all(row["precision_state"] == "not_assessed" for row in rows)
        if source_format == "year_ams_csv":
            files = render_frequency_files(result, settings=meta, raw_ams=data, report_text="", numerical_rows=rows)
            assert "frequency.svg" in files
            assert "estimated log-location and log-scale" in files["frequency.svg"]
        else:
            with pytest.raises(ValueError, match="exact systematic"):
                render_frequency_files(result, settings=meta, raw_ams=data, report_text="", numerical_rows=rows)


def test_free_location_original_endpoint_coordinates() -> None:
    # Deliberately nonzero log-location and log-scale. The upper-tail residual
    # must be evaluated before rounding either physical coordinate.
    lam = log(1.25)
    eta = float.fromhex("0x1.d5240f0e0e078p-1")
    xi = -0.2
    flow = float.fromhex("0x1.b7fffffffffc0p+3")
    kernel = FreeLocationGPKernel(lam, eta, xi)
    with localcontext() as context:
        context.prec = 180
        z = (Decimal(flow) - Decimal(lam).exp()) / Decimal(eta).exp()
        logsf = -(1 + Decimal(xi) * z).ln() / Decimal(xi)
        logpdf = (1 + Decimal(xi)) * logsf - Decimal(eta)
    assert kernel.logsf(flow) == float(logsf)
    assert kernel.logpdf(flow) == float(logpdf)
    assert isclose(kernel.sf(flow), exp(float(logsf)), rel_tol=2e-13)
    assert kernel.logpdf(14.0) == kernel.logsf(14.0) == -inf

    # exp(log(2)) rounds to 2. The original coordinate lies below 2,
    # so this is an interior point, not exact lower-endpoint equality.
    lam = float.fromhex("0x1.62e42fefa39efp-1")
    lower = FreeLocationGPKernel(lam, 0.0, 0.0)
    with localcontext() as context:
        context.prec = 180
        delta = Decimal(2) - Decimal(lam).exp()
    assert lower.logsf(2.0) == -float(delta)
    assert lower.logpdf(nextafter(2.0, 0.0)) == -inf
    exterior = FreeLocationGPKernel(nextafter(lam, inf), 0.0, 0.0)
    assert exterior.logpdf(2.0) == -inf
    assert exterior.sf(2.0) == 1.0


def test_free_location_overflow_and_subnormal_coordinates() -> None:
    with pytest.raises(PosteriorBindingError, match="standardized"):
        FreeLocationGPKernel(0.0, -700.0, 0.2).logsf(1e308)
    assert FreeLocationGPKernel(0.0, -700.0, -0.2).logsf(1e308) == -inf
    kernel = FreeLocationGPKernel(0.0, 700.0, 0.0)
    flow = nextafter(1.0, inf)
    with localcontext() as context:
        context.prec = 180
        z = (Decimal(flow) - 1) / Decimal(700).exp()
    assert kernel.logsf(flow) == -float(z)
    assert kernel.cdf(flow) == float(z) > 0


def test_free_location_endpoint_prepared_censor_likelihood() -> None:
    lam = log(1.25)
    eta = float.fromhex("0x1.d5240f0e0e078p-1")
    xi = -0.2
    upper = float.fromhex("0x1.b7fffffffffc0p+3")
    lower = upper - 32 * ulp(upper)
    exposure = ExposureKind.SYSTEMATIC
    exact = AnnualObservation(year=2000, kind=ObservationKind.EXACT, exposure=exposure, value=upper)
    annual = (
        exact,
        replace(exact, year=2001),
        AnnualObservation(year=2002, kind=ObservationKind.LEFT_CENSORED, exposure=exposure, upper_bound=upper),
        AnnualObservation(year=2003, kind=ObservationKind.RIGHT_CENSORED, exposure=exposure, lower_bound=lower),
        AnnualObservation(
            year=2004,
            kind=ObservationKind.INTERVAL_CENSORED,
            exposure=exposure,
            lower_bound=lower,
            upper_bound=upper,
        ),
    )
    model = _free_model(xi)
    model = replace(model, series=replace(model.series, annual=annual))
    theta = (lam, eta)
    with localcontext() as context:
        context.prec = 180
        m, scale, shape = Decimal(lam).exp(), Decimal(eta).exp(), Decimal(xi)
        hi = -(1 + shape * (Decimal(upper) - m) / scale).ln() / shape
        lo = -(1 + shape * (Decimal(lower) - m) / scale).ln() / shape
        density = (1 + shape) * hi - Decimal(eta)
        reference = (density, density, (1 - hi.exp()).ln(), lo, (lo.exp() - hi.exp()).ln())
        total = float(sum(reference))
    ledger = model.prepared_likelihood.evaluate(model.kernel(theta))
    for term, expected in zip(ledger.terms, reference, strict=True):
        assert isclose(term.log_value, float(expected), rel_tol=2e-13, abs_tol=0.0)
    assert isclose(ledger.log_value, total, rel_tol=0, abs_tol=4e-13)
    assert isclose(model.log_likelihood(theta), total, rel_tol=0, abs_tol=4e-13)
    outside = replace(model, series=replace(model.series, annual=(replace(exact, value=14.0), *annual[1:])))
    assert outside.log_likelihood(theta) == -inf
