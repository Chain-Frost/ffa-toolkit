"""Independent quadrature and support checks for the two bounded GP shape admissions."""

from dataclasses import replace
from math import exp, isclose, log, nextafter, pi, sqrt

import numpy as np
import pytest
from numpy.polynomial.legendre import leggauss

from ffa_methods.bayesian_outputs import probability_outputs, quantile_outputs
from ffa_methods.family_posterior import PosteriorFamily
from ffa_methods.lognormal_posterior import PosteriorBindingError
from ffa_methods.shape_posterior import (
    GP_FIXED_LOCATION_LATENT,
    GP_FREE_LOCATION_LATENT,
    BoundedShapePrior,
    ClassifiedFixedLocationGPShapePosterior,
    ClassifiedFreeLocationGPShapePosterior,
    execute_shape_posterior,
)
from tests.test_issue62_gp_free_location import (
    DRAWS,
    FLOWS,
    MASS,
    MEANS,
    SAMPLING,
    SD,
    Array,
    P,
    _law,  # pyright: ignore[reportPrivateUsage]
    _panels,  # pyright: ignore[reportPrivateUsage]
    _score,  # pyright: ignore[reportPrivateUsage]
)
from tests.test_wp06_additional_posterior import _model  # pyright: ignore[reportPrivateUsage]

Model = ClassifiedFixedLocationGPShapePosterior | ClassifiedFreeLocationGPShapePosterior


def _shape_model(free: bool) -> Model:
    source = _model(PosteriorFamily.GP, 0.0)
    prior = BoundedShapePrior(
        coordinates=GP_FREE_LOCATION_LATENT if free else GP_FIXED_LOCATION_LATENT,
        means=(*MEANS, 0.0) if free else (MEANS[1], 0.0),
        lower_factor=((SD, 0.0, 0.0), (0.0, SD, 0.0), (0.0, 0.0, 0.8)) if free else ((SD, 0.0), (0.0, 0.8)),
        bounds=(-0.4, 0.4),
        source="independent synthetic logit-Normal shape",
    )
    if free:
        return ClassifiedFreeLocationGPShapePosterior(
            family=source.family,
            series=source.series,
            source=source.source,
            source_sha256=source.source_sha256,
            source_classification=source.source_classification,
            reference_discharge=None,
            prior=prior,
        )
    return ClassifiedFixedLocationGPShapePosterior(
        family=source.family,
        series=source.series,
        source=source.source,
        source_sha256=source.source_sha256,
        source_classification=source.source_classification,
        reference_discharge=None,
        prior=prior,
        fixed_location=2.0,
    )


def _normal_axis(points: Array, order: int) -> tuple[Array, Array]:
    nodes, weights = leggauss(order)
    left = points[:-1, None]
    width = (points[1:, None] - left) / 2
    z: Array = np.asarray((left + width * (1 + nodes)).ravel(), dtype=np.float64)
    mass: Array = np.asarray((width * weights).ravel() * np.exp(-0.5 * z * z) / sqrt(2 * pi), dtype=np.float64)
    return z, mass


def _scale_grid(
    shape: float, mu: Array, radius: int, order: int, queries: tuple[float, ...], cuts: tuple[float, ...]
) -> tuple[Array, Array]:
    base: Array = np.asarray(
        np.broadcast_to(np.arange(-radius, radius + 1, 2, dtype=np.float64), (mu.shape[0], radius + 1)),
        dtype=np.float64,
    )
    floor = exp(MEANS[1] - SD * radius)
    boundaries: list[Array] = []
    if shape < 0:
        for q in queries:
            distance = np.where(q > mu, -shape * (q - mu), floor)
            boundaries.append(np.asarray((np.log(distance) - MEANS[1]) / SD, dtype=np.float64))
    for q in cuts:
        distance = np.where(q > mu, (q - mu) / _score(shape), floor)
        boundaries.append(np.asarray((np.log(distance) - MEANS[1]) / SD, dtype=np.float64))
    if boundaries:
        edges = np.concatenate((base, *(np.clip(x, -radius, radius) for x in boundaries)), axis=1)
        base = np.asarray(np.sort(edges, axis=1), dtype=np.float64)
    nodes, weights = leggauss(order)
    left = base[:, :-1, None]
    width = (base[:, 1:, None] - left) / 2
    z: Array = np.asarray((left + width * (1 + nodes)).reshape(mu.shape[0], -1), dtype=np.float64)
    mass: Array = np.asarray(
        (width * weights).reshape(mu.shape[0], -1) * np.exp(-0.5 * z * z) / sqrt(2 * pi), dtype=np.float64
    )
    return MEANS[1] + SD * z, mass


def _reference(
    free: bool, radius: int, order: int, cuts: tuple[float, ...], query: float
) -> tuple[tuple[float, ...], tuple[float, ...]]:
    """Integrate in independent Normal axes, split at support and design inverse boundaries."""
    queries = (*FLOWS, 4.0, query, *cuts)
    shape_axis, shape_mass = _normal_axis(np.asarray(_panels(radius, []), dtype=np.float64), order)
    if free:
        axis, location_mass = _normal_axis(
            np.asarray(_panels(radius, [(log(q) - MEANS[0]) / SD for q in queries]), dtype=np.float64), order
        )
        lam: Array = (MEANS[0] + SD * axis)[:, None]
        mu: Array = np.exp(lam)
        location_mass = location_mass[:, None]
    else:
        lam = np.asarray([[log(2.0)]], dtype=np.float64)
        mu = np.asarray([[2.0]], dtype=np.float64)
        location_mass = np.ones_like(mu)
    first = np.zeros(11 if free else 10, dtype=np.float64)
    second = np.zeros_like(first)
    second_square = np.zeros_like(first)
    for raw_shape, raw_mass in zip(0.4 * np.tanh(0.4 * shape_axis), shape_mass, strict=True):
        shape, smass = float(raw_shape), float(raw_mass)
        eta, emass = _scale_grid(shape, mu, radius, order, queries, cuts)
        ex = _law(shape, mu, eta, 3.2)[2]
        low, high = _law(shape, mu, eta, 2.7), _law(shape, mu, eta, 4.1)
        interval = np.where(low[0] + high[0] < 1, high[0] - low[0], low[1] - high[1])
        like = ex**2 * _law(shape, mu, eta, 3.8)[0] * _law(shape, mu, eta, 2.8)[1] * interval
        mass = smass * location_mass * emass
        weighted = mass * like
        squared = weighted * like
        design = mu + np.exp(eta) * _score(shape)
        features: tuple[Array, ...] = (
            np.ones_like(eta),
            *((np.asarray(np.broadcast_to(lam, eta.shape), dtype=np.float64),) if free else ()),
            eta,
            np.full_like(eta, shape),
            _law(shape, mu, eta, 4.0)[1],
            design,
            np.log10(design),
            *(np.asarray(design <= q, dtype=np.float64) for q in cuts),
            _law(shape, mu, eta, query)[1],
        )
        for i, value in enumerate(features):
            first[i] += float(np.sum(weighted * value))
            second[i] += float(np.sum(squared * value))
            second_square[i] += float(np.sum(squared * value * value))
    evidence = float(first[0])
    means = first / evidence
    variance = (second_square - 2 * means * second + means**2 * second[0]) / evidence**2
    return (
        (evidence, *(float(x) for x in means[1:])),
        (float(second[0]) - evidence**2, *(float(x) for x in variance[1:])),
    )


@pytest.mark.parametrize("free", [False, True])
def test_executed_bounded_gp_shape(free: bool, issue13_seeds: tuple[int, ...]) -> None:
    for seed in issue13_seeds:
        _check_executed_bounded_gp_shape(free, seed)


def _check_executed_bounded_gp_shape(free: bool, seed: int) -> None:
    model = _shape_model(free)
    run = execute_shape_posterior(model, gamma=1.0, sampling=replace(SAMPLING, random_seed=seed))
    assert run.particles.coordinates == model.coordinates
    assert run.particles.provenance.method_version == model.method_version
    assert all(
        isclose(lp, lq, abs_tol=1e-12)
        for lp, lq in zip(run.particles.log_prior, run.particles.log_proposal, strict=True)
    )
    probability = probability_outputs(run.particles, 4.0, model.kernel, interval_mass=MASS)
    quantile = quantile_outputs(run.particles, P, model.kernel, interval_mass=MASS, direct_upper_tail=True)
    assert quantile.mean_of_quantiles is not None
    assert quantile.mean_log10_quantile is not None
    cuts = (quantile.probability_limits[0], quantile.median_of_quantiles, quantile.probability_limits[1])
    coarse, cvar = _reference(free, 10, 20, cuts, quantile.predictive_quantile)
    refined, rvar = _reference(free, 12, 28, cuts, quantile.predictive_quantile)
    observed = (
        exp(run.log_evidence),
        *(v.mean for v in run.moments.parameters),
        probability.expected_aep,
        quantile.mean_of_quantiles,
        quantile.mean_log10_quantile,
        0.05,
        0.5,
        0.95,
        1 - P,
    )
    for low, high, lv, hv, actual in zip(coarse, refined, cvar, rvar, observed, strict=True):
        assert abs(low - high) < 1e-7 * (1 + abs(high))
        assert isclose(lv, hv, rel_tol=0.01)
        assert hv > 0
        assert abs(actual - high) <= 6 * sqrt(hv / DRAWS) + 3e-7 * (1 + abs(high))


@pytest.mark.parametrize("free", [False, True])
def test_bounded_gp_prior_moments_and_support(free: bool) -> None:
    model = _shape_model(free)
    factor = ((SD, 0.0, 0.0), (0.03, SD, 0.0), (0.1, -0.2, 0.8)) if free else ((SD, 0.0), (0.2, 0.8))
    prior = replace(model.prior, lower_factor=factor)
    innovations = (0.3, -0.2, 0.6) if free else (-0.2, 0.6)
    theta = prior.physical(innovations)
    assert all(
        isclose(x, y, rel_tol=1e-12, abs_tol=1e-12) for x, y in zip(prior.innovations(theta), innovations, strict=True)
    )
    shape = theta[-1]
    log_j = sum(log(row[i]) for i, row in enumerate(factor)) + log((shape + 0.4) * (0.4 - shape) / 0.8)
    density = -len(theta) / 2 * log(2 * pi) - sum(u * u for u in innovations) / 2 - log_j
    assert isclose(prior.logpdf(theta), density, abs_tol=1e-12)
    assert model.predictive_moment_exists(2.0)
    assert replace(model, prior=replace(prior, bounds=(-0.4, 0.5))).predictive_moment_exists(2.0)
    assert not replace(model, prior=replace(prior, bounds=(-0.4, nextafter(0.5, 1.0)))).predictive_moment_exists(2.0)
    assert replace(model, prior=replace(prior, bounds=(-0.4, 1.0))).predictive_moment_exists(1.0)
    assert not replace(model, prior=replace(prior, bounds=(-0.4, 1.2))).predictive_moment_exists(1.0)
    with pytest.raises(PosteriorBindingError, match="above -1"):
        replace(model, prior=replace(prior, bounds=(-1.0, 0.4)))
    with pytest.raises(PosteriorBindingError, match="interior EVT shape"):
        model.kernel((*theta[:-1], 0.4))
    mu = exp(theta[0]) if free else 2.0
    eta = theta[-2]
    for xi in (-0.2, 0.0, 0.2):
        values = (*theta[:-1], xi)
        kernel = model.kernel(values)
        cdf, sf, density_values = _law(xi, mu, np.asarray([eta], dtype=np.float64), 4.0)
        assert isclose(kernel.cdf(4.0), float(cdf[0]), abs_tol=2e-12)
        assert isclose(kernel.sf(4.0), float(sf[0]), abs_tol=2e-12)
        assert isclose(exp(kernel.logpdf(4.0)), float(density_values[0]), rel_tol=1e-12)
        assert isclose(kernel.sf(kernel.isf(0.01)), 0.01, rel_tol=1e-8)
    if isinstance(model, ClassifiedFixedLocationGPShapePosterior):
        with pytest.raises(PosteriorBindingError, match="strictly above"):
            replace(model, fixed_location=3.2)


@pytest.mark.parametrize("free", [False, True])
def test_bounded_gp_unit_transform(free: bool) -> None:
    model = _shape_model(free)
    theta = (*MEANS, -0.2) if free else (MEANS[1], -0.2)
    c = 8.0
    shifted = (*(x + log(c) for x in theta[:-1]), theta[-1])
    prior = replace(model.prior, means=(*(x + log(c) for x in model.prior.means[:-1]), model.prior.means[-1]))
    rows = tuple(
        replace(
            row,
            value=None if row.value is None else c * row.value,
            lower_bound=None if row.lower_bound is None else c * row.lower_bound,
            upper_bound=None if row.upper_bound is None else c * row.upper_bound,
        )
        for row in model.series.annual
    )
    series = replace(model.series, annual=rows)
    if isinstance(model, ClassifiedFixedLocationGPShapePosterior):
        scaled: Model = replace(model, series=series, prior=prior, fixed_location=c * model.fixed_location)
    else:
        scaled = replace(model, series=series, prior=prior)
    assert isclose(model.prior.logpdf(theta), scaled.prior.logpdf(shifted), abs_tol=1e-12)
    assert isclose(scaled.log_likelihood(shifted), model.log_likelihood(theta) - 2 * log(c), abs_tol=1e-12)
    assert isclose(scaled.kernel(shifted).ppf(P), c * model.kernel(theta).ppf(P), rel_tol=1e-12)
    assert isclose(scaled.kernel(shifted).sf(c * 4.0), model.kernel(theta).sf(4.0), rel_tol=1e-12)


@pytest.mark.parametrize("free", [False, True])
def test_bounded_gp_scaled_correlated_proposal(free: bool) -> None:
    model = _shape_model(free)
    factor = ((SD, 0.0, 0.0), (0.03, SD, 0.0), (0.1, -0.2, 0.8)) if free else ((SD, 0.0), (0.2, 0.8))
    model = replace(model, prior=replace(model.prior, lower_factor=factor))
    sampling = replace(SAMPLING, draw_count=96, minimum_effective_size=2, maximum_single_weight=0.7)
    gamma = 1.2
    result = execute_shape_posterior(model, gamma=gamma, sampling=sampling)
    for theta, lp, lq in zip(
        result.particles.draws, result.particles.log_prior, result.particles.log_proposal, strict=True
    ):
        u = model.prior.innovations(theta)
        expected = len(theta) * log(gamma) - 0.5 * sum(v * v for v in u) * (1 - 1 / gamma**2)
        assert isclose(lp - lq, expected, abs_tol=2e-14, rel_tol=0)
    with pytest.raises(PosteriorBindingError, match="second-weight-moment"):
        execute_shape_posterior(model, gamma=0.7, sampling=sampling)
