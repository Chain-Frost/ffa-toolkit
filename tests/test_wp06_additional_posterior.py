"""Direct reference cases for Gumbel and fixed-location, fixed-shape GP posteriors."""

import json
from dataclasses import replace
from functools import cache
from hashlib import sha256
from math import exp, expm1, fsum, inf, isclose, log, log1p, nextafter, pi, sqrt
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.additional_posterior import (
    GP_COORDINATES,
    GUMBEL_COORDINATES,
    ClassifiedAdditionalPosterior,
    execute_additional_posterior,
)
from ffa_methods.bayesian_outputs import probability_outputs
from ffa_methods.contracts import AnnualObservation, ExposureKind, ObservationKind, ObservationSeries, ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.family_posterior import PosteriorFamily
from ffa_methods.importance_sampling import ExplicitSamplingControls, IndependentSamplingResult
from ffa_methods.likelihood import log_likelihood
from ffa_methods.lognormal_posterior import SOURCE_CLASSIFICATION, PosteriorBindingError
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode
from ffa_methods.reporting import report_document

CASES: tuple[tuple[PosteriorFamily, float | None], ...] = (
    (PosteriorFamily.GUMBEL, None),
    (PosteriorFamily.GP, 0.2),
    (PosteriorFamily.GP, 0.0),
    (PosteriorFamily.GP, -0.2),
)
SAMPLING = ExplicitSamplingControls(
    draw_count=1600, random_seed=87, minimum_effective_size=300, maximum_single_weight=0.03
)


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


def _model(family: PosteriorFamily, shape: float | None) -> ClassifiedAdditionalPosterior:
    rows = (
        _row(2000, ObservationKind.EXACT, value=3.2),
        _row(2001, ObservationKind.EXACT, value=3.2),
        _row(2002, ObservationKind.LEFT_CENSORED, upper=3.8),
        _row(2003, ObservationKind.RIGHT_CENSORED, lower=2.8),
        _row(2004, ObservationKind.INTERVAL_CENSORED, lower=2.7, upper=4.1),
        _row(2005, ObservationKind.MISSING),
        _row(2006, ObservationKind.EXCLUDED, value=0.0),
    )
    gumbel = family == PosteriorFamily.GUMBEL
    covariance = ((0.25**2, 0.25 * 0.16 * 0.45), (0.25 * 0.16 * 0.45, 0.16**2))
    return ClassifiedAdditionalPosterior(
        family=family,
        series=ObservationSeries(discharge_unit="m3/s", annual=rows, year_definition="calendar year"),
        source="synthetic classified annual maxima",
        source_sha256=sha256(repr(rows).encode()).hexdigest(),
        source_classification=SOURCE_CLASSIFICATION,
        reference_discharge=None,
        fixed_location=None if gumbel else 1.0,
        fixed_shape=shape,
        prior=JointGaussianPrior(
            coordinates=GUMBEL_COORDINATES if gumbel else GP_COORDINATES,
            means=(3.0, 0.0) if gumbel else (log(2.0),),
            covariance=covariance if gumbel else ((0.16**2,),),
            source="synthetic supplied Gaussian",
            mode=LegacyPriorMode.SUPPLIED,
        ),
    )


def _law(family: PosteriorFamily, shape: float | None, mu: float, eta: float, q: float) -> tuple[float, float, float]:
    """Direct independent CDF, survival and raw density from the defining laws."""
    z = (q - mu) / exp(eta)
    if family == PosteriorFamily.GUMBEL:
        intensity = exp(-z)
        return exp(-intensity), -expm1(-intensity), exp(-intensity - z - eta)
    assert shape is not None
    if z < 0:
        return 0.0, 1.0, 0.0
    if 1 + shape * z <= 0:
        return 1.0, 0.0, 0.0
    ls = -log1p(shape * z) / shape if shape else -z
    return -expm1(ls), exp(ls), exp((1 + shape) * ls - eta)


def _quantities(
    family: PosteriorFamily, shape: float | None, theta: tuple[float, ...]
) -> tuple[float, tuple[float, ...]]:
    mu, eta = (theta[0], theta[1]) if family == PosteriorFamily.GUMBEL else (1.0, theta[0])
    exact, left, right, low, high, threshold = (_law(family, shape, mu, eta, q) for q in (3.2, 3.8, 2.8, 2.7, 4.1, 4.0))
    return exact[2] ** 2 * left[0] * right[1] * (high[0] - low[0]), (*theta, threshold[1])


def _transform(family: PosteriorFamily, u: float, v: float) -> tuple[float, ...]:
    if family == PosteriorFamily.GUMBEL:
        return 3 + 0.25 * u, 0.16 * (0.45 * u + sqrt(1 - 0.45**2) * v)
    return (log(2) + 0.16 * u,)


def _reference(
    family: PosteriorFamily, shape: float | None, radius: int, count: int
) -> tuple[tuple[float, ...], tuple[float, ...]]:
    """Integrate on independent standard Normal prior axes, never production kernels."""
    step = 2 * radius / count
    axis = tuple(-radius + (i + 0.5) * step for i in range(count))
    gumbel = family == PosteriorFamily.GUMBEL
    cells: list[tuple[float, float, tuple[float, ...]]] = []
    for u in axis:
        for v in axis if gumbel else (0.0,):
            like, values = _quantities(family, shape, _transform(family, u, v))
            mass = exp(-0.5 * (u * u + v * v)) * step / sqrt(2 * pi)
            if gumbel:
                mass *= step / sqrt(2 * pi)
            cells.append((mass, like, values))
    evidence = fsum(m * like for m, like, _ in cells)
    means = tuple(fsum(m * like * values[k] for m, like, values in cells) / evidence for k in range(len(cells[0][2])))
    coefficients = tuple(
        fsum(m * (like / evidence) ** 2 * (values[k] - center) ** 2 for m, like, values in cells)
        for k, center in enumerate(means)
    )
    return (evidence, *means), (fsum(m * like**2 for m, like, _ in cells) - evidence**2, *coefficients)


@cache
def sample_additional_case(
    family: PosteriorFamily, shape: float | None, sampling: ExplicitSamplingControls
) -> IndependentSamplingResult:
    """Share the immutable actual posterior between matching independent regressions."""
    return execute_additional_posterior(_model(family, shape), sampling=sampling)


@pytest.mark.parametrize(("family", "shape"), CASES)
def test_executed_additional_posterior(family: PosteriorFamily, shape: float | None) -> None:
    model = _model(family, shape)
    theta = model.prior.means
    like, _ = _quantities(family, shape, theta)
    assert isclose(model.log_likelihood(theta), log(like), rel_tol=0, abs_tol=2e-12)
    coarse, cvar = _reference(family, shape, 10, 101)
    refined, rvar = _reference(family, shape, 12, 161)
    run = sample_additional_case(family, shape, SAMPLING)
    particles = run.particles
    evidence = (
        fsum(
            exp(like + prior - prop)
            for like, prior, prop in zip(
                particles.log_likelihood, particles.log_prior, particles.log_proposal, strict=True
            )
        )
        / SAMPLING.draw_count
    )
    output = probability_outputs(particles, 4.0, model.kernel, interval_mass=0.9)
    observed = (evidence, *(v.mean for v in run.moments.parameters), output.expected_aep)
    for low, high, lv, hv, actual in zip(coarse, refined, cvar, rvar, observed, strict=True):
        assert isclose(low, high, rel_tol=0, abs_tol=2e-8)
        assert isclose(lv, hv, rel_tol=0.01)
        assert hv > 0
        assert abs(actual - high) <= 6 * sqrt(hv / SAMPLING.draw_count)
    assert particles.coordinates == model.coordinates
    assert particles.provenance.input_sha256 == model.source_sha256
    assert isclose(output.expected_non_exceedance + output.expected_aep, 1.0, abs_tol=1e-12)
    if family == PosteriorFamily.GP and shape == 0:
        assert execute_additional_posterior(model, sampling=SAMPLING) == run


@pytest.mark.parametrize("shape", [0.2, 0.0, -0.2])
def test_gp_support_density_and_inverse(shape: float) -> None:
    model = _model(PosteriorFamily.GP, shape)
    eta = log(2.0)
    kernel = model.kernel((eta,))
    for flow in (0.5, 1.0, 2.0, 5.0, 20.0):
        cdf, sf, density = _law(PosteriorFamily.GP, shape, 1.0, eta, flow)
        assert isclose(kernel.cdf(flow), cdf, rel_tol=0, abs_tol=2e-14)
        assert isclose(kernel.sf(flow), sf, rel_tol=0, abs_tol=2e-14)
        assert isclose(exp(kernel.logpdf(flow)), density, rel_tol=1e-12)
    for p in (0.01, 0.5, 0.9, 1e-8):
        assert isclose(kernel.cdf(kernel.ppf(p)), p, rel_tol=1e-8)
        assert isclose(kernel.sf(kernel.isf(p)), p, rel_tol=1e-8)
    if shape < 0:
        # A scale of one and a binary-exact shape give an exact upper endpoint.
        bounded = replace(model, fixed_shape=-0.25).kernel((0.0,))
        assert bounded.logsf(5.0) == -inf
        assert bounded.logpdf(5.0) == -inf
        assert bounded.cdf(5.0) == 1.0
        with pytest.raises(PosteriorBindingError, match="endpoint"):
            bounded.logsf(nextafter(5.0, 1.0))
    if shape == 0:
        # Survival underflows in probability space but log censor mass is finite.
        assert isclose(kernel.logsf(2001.0), -1000.0, rel_tol=1e-6, abs_tol=1e-12)
        assert isclose(kernel.logcdf(101.0), log1p(-exp(-50.0)), rel_tol=1e-12, abs_tol=0.0)
        with pytest.raises(PosteriorBindingError, match="probability"):
            kernel.sf(2001.0)


def test_additional_rejections() -> None:
    gp = _model(PosteriorFamily.GP, 0.2)
    gumbel = _model(PosteriorFamily.GUMBEL, None)
    for shape in (None, -1.0, -2.0, nextafter(0.0, 1.0)):
        with pytest.raises(PosteriorBindingError, match="EVT xi"):
            replace(gp, fixed_shape=shape)
    with pytest.raises(PosteriorBindingError, match="fixed finite nonnegative"):
        replace(gp, fixed_location=None)
    with pytest.raises(PosteriorBindingError, match="strictly above"):
        replace(gp, fixed_location=3.2)
    row = _row(2007, ObservationKind.LEFT_CENSORED, upper=1.0)
    with pytest.raises(PosteriorBindingError, match="positive mass"):
        replace(gp, series=replace(gp.series, annual=(*gp.series.annual, row)))
    with pytest.raises(PosteriorBindingError, match="source"):
        replace(gp, source_classification="peaks_over_threshold")
    with pytest.raises(PosteriorBindingError, match="shape parameter"):
        replace(gumbel, fixed_shape=0.0)
    with pytest.raises(PosteriorBindingError, match="coordinates"):
        replace(gumbel, prior=replace(gumbel.prior, coordinates=("gev.location", "gev.log_scale")))
    with pytest.raises(PosteriorBindingError, match="log-flow reference"):
        replace(gp, reference_discharge=1.0)


@pytest.mark.parametrize("kind", ["gumbel", "gp"])
def test_additional_report_contract(kind: str) -> None:
    root = Path(__file__).resolve().parents[1] / "docs" / "examples"
    raw = (root / "bayesian-additional-ams.csv").read_bytes()
    settings = json.loads((root / f"bayesian-{kind}-settings.json").read_text(encoding="utf-8"))
    settings["sampling"].update(draw_count=72, minimum_effective_size=2, maximum_single_weight=0.7)
    settings["outputs"]["non_exceedance_probabilities"] = [0.9]
    if kind == "gp":
        settings["outputs"]["discharges"] = [0.5, 4.0]
    encoded = json.dumps(settings).encode()
    result, meta = calculate_from_bytes(raw, encoded)
    doc = report_document(result, settings=meta)
    assert result.provenance.settings_sha256 == sha256(encoded).hexdigest()
    assert result.provenance.input_sha256 == sha256(raw).hexdigest()
    rows = cast(list[dict[str, object]], doc["results"])
    assert all(row["precision_state"] == "not_assessed" for row in rows)
    meanings = {row["meaning"] for row in rows}
    assert ResultMeaning.QUANTILE_AT_EXPECTED_PARAMETERS in meanings
    assert ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE in meanings
    assert ResultMeaning.POSTERIOR_MEAN_QUANTILE in meanings
    assert (ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT in meanings) == (kind == "gp")
    if kind == "gp":
        assert any("no POT" in warning for warning in result.warnings)
        assert any(
            point.meaning == ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY
            and point.input_discharge == 0.5
            and point.value == 1.0
            for point in result.values
        )
    settings["precision"] = {"mode": "audit"}
    with pytest.raises(ValueError, match="not_assessed"):
        calculate_from_bytes(raw, json.dumps(settings).encode())
    if kind == "gp":
        # Unreleased certificate routes must fail explicitly, not silently run a different audit.
        for route in (
            "gp_fixed_location_shape_probability",
            "gp_fixed_location_shape_predictive_inverse",
            "gp_fixed_location_shape_posterior_inverse",
        ):
            settings["precision"] = {"mode": "fixed_budget_reference/1", "reference_controls": {"route": route}}
            with pytest.raises(ValueError, match="precision keys"):
                calculate_from_bytes(raw, json.dumps(settings).encode())
    settings["precision"] = {"mode": "not_assessed"}
    settings["proposal"]["gamma"] = 1.5
    with pytest.raises(ValueError, match="gamma=1"):
        calculate_from_bytes(raw, json.dumps(settings).encode())


@pytest.mark.parametrize(("family", "shape"), [(PosteriorFamily.GUMBEL, None), (PosteriorFamily.GP, 0.2)])
def test_additional_target_reuses_prepared_likelihood(
    family: PosteriorFamily, shape: float | None, monkeypatch: pytest.MonkeyPatch
) -> None:
    model = _model(family, shape)
    values = model.prior.means
    expected = log_likelihood(model.kernel(values), model.series).log_value

    def unexpected(*_args: object, **_kwargs: object) -> None:
        pytest.fail("sampled likelihood must not repeat exposure validation or create ledger records")

    monkeypatch.setattr("ffa_methods.likelihood.exposure_intervals", unexpected)
    monkeypatch.setattr("ffa_methods.likelihood.LikelihoodTerm", unexpected)
    target = model.target()
    assert target.log_likelihood(values) == expected
    assert target.log_likelihood(values) == expected
