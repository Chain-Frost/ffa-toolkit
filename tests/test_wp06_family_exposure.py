"""Independent mixed-exposure likelihood and posterior regressions for GEV and LP3."""

import json
from dataclasses import dataclass, replace
from hashlib import sha256
from math import exp, expm1, fsum, inf, isclose, log, pi, prod, sqrt
from pathlib import Path
from random import Random
from typing import cast

import pytest

from ffa_methods.bayesian_outputs import probability_outputs, quantile_outputs
from ffa_methods.cli import main
from ffa_methods.contracts import AnnualObservation, ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.exposure_inputs import parse_exposure_source
from ffa_methods.exposure_posterior import ClassifiedExposureFamilyPosterior, execute_exposure_family_posterior
from ffa_methods.family_posterior import (
    GEV_LOCATION,
    GEV_LOG_SCALE,
    LP3_LOG_SD,
    LP3_MEAN,
    ClassifiedEstimatedScalePosterior,
    PosteriorFamily,
)
from ffa_methods.importance_sampling import (
    ExplicitNormalProposal,
    ExplicitSamplingControls,
    independent_importance_sample,
)
from ffa_methods.lognormal_posterior import SOURCE_CLASSIFICATION
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"
COUNT = 1600


@dataclass(frozen=True)
class Case:
    family: PosteriorFamily
    shape: float
    # Z, E[mu], E[eta], E[mu^2], E[eta^2], E[mu*eta], E[AEP(10)].
    reference: tuple[float, ...]
    # Relative Z variance and six SNIS influence variance coefficients.
    coefficients: tuple[float, ...]
    # F=0.9 design lower/median/upper and predictive quantile.
    quantiles: tuple[float, ...]
    # Quantile standard errors at 3200 draws, rounded upward.
    quantile_se: tuple[float, ...]


CASES = (
    Case(
        PosteriorFamily.GEV,
        -0.2,
        (1.5470234385e-5, 9.3968268210, 1.0724317808, 88.7114199638, 1.1700917538, 10.1036463075, 0.5510901969),
        (0.6531, 0.624386, 0.029186, 211.603, 0.133044, 3.832113, 0.011300),
        (13.0076, 14.6793, 16.7101, 14.8457),
        (0.052, 0.033, 0.040, 0.023),
    ),
    Case(
        PosteriorFamily.GEV,
        0.2,
        (1.2171890434e-5, 9.3183620977, 1.0607380899, 87.2297299927, 1.1467391945, 9.9171166407, 0.5468972453),
        (0.8473, 0.710438, 0.039014, 235.224, 0.167867, 5.189970, 0.011400),
        (15.2184, 17.5189, 20.3452, 17.6933),
        (0.085, 0.050, 0.062, 0.036),
    ),
    Case(
        PosteriorFamily.LP3,
        1.0,
        (3.0665689881e-5, -0.0126313764, -0.9317499338, 0.0066641988, 0.8888983245, 0.0152246866, 0.4218450001),
        (0.0954, 0.005294, 0.021436, 0.00006128, 0.077316, 0.004772, 0.005058),
        (13.7965, 16.7381, 20.9464, 16.9642),
        (0.056, 0.050, 0.095, 0.037),
    ),
    Case(
        PosteriorFamily.LP3,
        -1.0,
        (2.4491140274e-5, -0.0468464442, -0.9397928937, 0.0080926857, 0.9014818223, 0.0456789314, 0.5130955710),
        (0.3404, 0.006179, 0.021019, 0.00014138, 0.075589, 0.005490, 0.007096),
        (12.7023, 14.7624, 17.9386, 15.0524),
        (0.043, 0.042, 0.059, 0.029),
    ),
)


def _model(case: Case) -> ClassifiedExposureFamilyPosterior:
    raw = (EXAMPLES / f"classified-exposure-{case.family.value}.json").read_bytes()
    evidence = parse_exposure_source(raw, sha256(raw).hexdigest()).evidence
    gev = case.family == PosteriorFamily.GEV
    return ClassifiedExposureFamilyPosterior.from_evidence(
        evidence,
        family=case.family,
        fixed_shape=case.shape,
        reference_discharge=None if gev else 10.0,
        prior=JointGaussianPrior(
            coordinates=(GEV_LOCATION, GEV_LOG_SCALE) if gev else (LP3_MEAN, LP3_LOG_SD),
            means=(10.0, log(3.0)) if gev else (0.0, log(0.4)),
            covariance=((0.64, 0.036), (0.036, 0.0225)) if gev else ((0.01, 0.0045), (0.0045, 0.0225)),
            source="synthetic correlated Gaussian",
            mode=LegacyPriorMode.SUPPLIED,
        ),
    )


def _proposal(model: ClassifiedExposureFamilyPosterior) -> ExplicitNormalProposal:
    return ExplicitNormalProposal(
        coordinates=model.coordinates,
        means=model.prior.means,
        covariance=model.prior.covariance,
        source="prior-matched explicit Normal",
    )


def _law(case: Case, mu: float, eta: float, q: float) -> tuple[float, float, float]:
    """Independent scalar CDF, survival and raw density, including exterior support."""
    scale = exp(eta)
    if case.family == PosteriorFamily.GEV:
        t = 1 + case.shape * (q - mu) / scale
        if t <= 0:
            return (0.0, 1.0, 0.0) if case.shape > 0 else (1.0, 0.0, 0.0)
        intensity = t ** (-1 / case.shape)
        cdf = exp(-intensity)
        return cdf, -expm1(-intensity), cdf * intensity / (scale * t)
    # Skew +/-1 is a reflected or ordinary standardized Erlang-4 law.
    x = 4 + 2 * case.shape * (log(q / 10) - mu) / scale
    if x <= 0:
        return (0.0, 1.0, 0.0) if case.shape > 0 else (1.0, 0.0, 0.0)
    survival = exp(-x) * (1 + x + x**2 / 2 + x**3 / 6)
    density = exp(-x) * x**3 / (3 * scale * q)
    cdf = 1 - survival
    return (cdf, survival, density) if case.shape > 0 else (survival, cdf, density)


def _terms(case: Case, mu: float, eta: float) -> tuple[float, ...]:
    low, left, exact, threshold, right, high, known = (_law(case, mu, eta, q) for q in (7, 8, 9, 10, 11, 12, 14))
    return (
        exact[2],
        left[0],
        right[1],
        high[0] - low[0],
        1.0,
        1.0,
        3 * exact[0] ** 2 * exact[1],
        known[2] * 3 * threshold[0] ** 2 * threshold[1],
    )


@pytest.mark.parametrize("case", CASES)
def test_mixed_likelihood_and_support(case: Case) -> None:
    model = _model(case)
    assert model.prepared_likelihood is model.evidence.prepared_likelihood
    mu, eta = model.prior.means
    for coords in ((mu, eta), (mu - 0.03, eta + 0.1), (mu + 0.04, eta - 0.05)):
        result = model.evaluate(coords)
        expected = _terms(case, *coords)
        for term, reference in zip(result.terms, expected, strict=True):
            assert isclose(exp(term.log_value), reference, rel_tol=2e-12, abs_tol=1e-15)
        assert result.log_value == model.log_likelihood(coords)
        assert isclose(result.log_value, fsum(log(v) for v in expected), abs_tol=2e-12, rel_tol=0)
        assert tuple(term.source for term in result.terms[-2:]) == ("group:0", "historical:0")
        assert tuple(term.included for term in result.terms[4:6]) == (False, False)
    offset = 100 if case.family == PosteriorFamily.GEV else 5
    outside = mu + (offset if case.shape > 0 else -offset)
    assert model.log_likelihood((outside, eta)) == -inf
    assert model.source_sha256 in model.target().source


@pytest.mark.parametrize("case", CASES)
def test_systematic_reduction(case: Case) -> None:
    original = _model(case)
    evidence = replace(original.evidence, series=replace(original.series, groups=()), historical_periods=())
    model = ClassifiedExposureFamilyPosterior.from_evidence(
        evidence,
        family=original.family,
        fixed_shape=original.fixed_shape,
        reference_discharge=original.reference_discharge,
        prior=original.prior,
    )
    systematic = ClassifiedEstimatedScalePosterior(
        family=model.family,
        series=model.series,
        source=model.source,
        source_sha256=model.source_sha256,
        source_classification=SOURCE_CLASSIFICATION,
        fixed_shape=model.fixed_shape,
        reference_discharge=model.reference_discharge,
        prior=model.prior,
    )
    controls = ExplicitSamplingControls(
        draw_count=128, random_seed=87, minimum_effective_size=10, maximum_single_weight=0.2
    )
    proposal = _proposal(model)
    run = execute_exposure_family_posterior(model, proposal=proposal, sampling=controls)
    reference = independent_importance_sample(
        proposal=proposal,
        target=systematic.target(),
        controls=controls,
        provenance=replace(run.particles.provenance, method_version=systematic.version),
    )
    assert run.particles.draws == reference.particles.draws
    assert run.particles.log_likelihood == reference.particles.log_likelihood
    assert run.particles.weights == reference.particles.weights
    assert run.moments == reference.moments


@pytest.mark.parametrize("case", CASES)
def test_units_reference_and_joint_prior(case: Case) -> None:
    model = _model(case)
    mu, eta = model.prior.means
    factor = 1000.0

    def scale_row(row: AnnualObservation) -> AnnualObservation:
        return replace(
            row,
            value=None if row.value is None else factor * row.value,
            lower_bound=None if row.lower_bound is None else factor * row.lower_bound,
            upper_bound=None if row.upper_bound is None else factor * row.upper_bound,
        )

    series = replace(
        model.series,
        discharge_unit="L/s",
        annual=tuple(scale_row(row) for row in model.series.annual),
        groups=tuple(replace(group, threshold=factor * group.threshold) for group in model.series.groups),
    )
    periods = tuple(
        replace(
            period,
            threshold=factor * period.threshold,
            known_exceedances=tuple((year, q * factor) for year, q in period.known_exceedances),
        )
        for period in model.evidence.historical_periods
    )
    evidence = replace(
        model.evidence,
        series=series,
        historical_periods=periods,
        source_sha256=sha256(repr((series, periods)).encode("utf-8")).hexdigest(),
    )
    cov = model.prior.covariance
    if case.family == PosteriorFamily.GEV:
        coords = (factor * mu, eta + log(factor))
        prior = replace(
            model.prior,
            means=coords,
            covariance=((factor**2 * cov[0][0], factor * cov[0][1]), (factor * cov[1][0], cov[1][1])),
        )
        reference = None
        log_det = log(factor)
    else:
        coords = (mu - log(2), eta)
        prior = replace(model.prior, means=coords)
        reference = 20 * factor
        log_det = 0.0
    transformed = ClassifiedExposureFamilyPosterior.from_evidence(
        evidence, family=model.family, fixed_shape=model.fixed_shape, reference_discharge=reference, prior=prior
    )
    shifted = (coords[0] + 0.02 * (factor if reference is None else 1), coords[1] + 0.03)
    for theta, other in (((mu, eta), coords), ((mu + 0.02, eta + 0.03), shifted)):
        # Two exact raw densities, including the known-year historical peak.
        assert isclose(
            transformed.log_likelihood(other) + 2 * log(factor),
            model.log_likelihood(theta),
            rel_tol=0,
            abs_tol=2e-12,
        )
        assert isclose(prior.logpdf(other) + log_det, model.prior.logpdf(theta), rel_tol=0, abs_tol=2e-12)
    assert isclose(transformed.kernel(coords).ppf(0.9), factor * model.kernel((mu, eta)).ppf(0.9), rel_tol=2e-12)


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("seed", [51, 87])
def test_actual_mixed_posterior(case: Case, seed: int) -> None:
    model = _model(case)
    controls = ExplicitSamplingControls(
        draw_count=COUNT, random_seed=seed, minimum_effective_size=100, maximum_single_weight=0.01
    )
    result = execute_exposure_family_posterior(
        model, proposal=_proposal(model), sampling=controls, settings_sha256="b" * 64
    )
    particles = result.particles
    z = (
        fsum(
            exp(a + b - c)
            for a, b, c in zip(particles.log_likelihood, particles.log_prior, particles.log_proposal, strict=True)
        )
        / COUNT
    )
    assert isclose(z, case.reference[0], rel_tol=6 * sqrt(case.coefficients[0] / COUNT))
    raw_moments = tuple(
        fsum(w * x[i] * x[j] for w, x in zip(particles.weights, particles.draws, strict=True))
        for i, j in ((0, 0), (1, 1), (0, 1))
    )
    aep = probability_outputs(particles, 10, model.kernel, interval_mass=0.9).expected_aep
    actual = (*(p.mean for p in result.moments.parameters), *raw_moments, aep)
    for observed, expected, coefficient in zip(actual, case.reference[1:], case.coefficients[1:], strict=True):
        assert isclose(observed, expected, rel_tol=0, abs_tol=6 * sqrt(coefficient / COUNT))
    quantiles = quantile_outputs(
        particles,
        0.9,
        model.kernel,
        interval_mass=0.9,
        mean_undefined_reason=model.raw_mean_undefined_reason(0.9),
        direct_upper_tail=True,
        log_undefined_reason="GEV population positivity not admitted" if case.family == PosteriorFamily.GEV else None,
    )
    lower, upper = quantiles.probability_limits
    for observed, expected, se in zip(
        (lower, quantiles.median_of_quantiles, upper, quantiles.predictive_quantile),
        case.quantiles,
        case.quantile_se,
        strict=True,
    ):
        # Six approximate SNIS standard errors and a 0.005 m3/s quadrature-grid allowance.
        assert isclose(observed, expected, rel_tol=0, abs_tol=6 * se * sqrt(3200 / COUNT) + 0.005)
    assert (quantiles.mean_of_quantiles is None) == (case.family == PosteriorFamily.LP3)
    assert model.raw_mean_undefined_reason(0.2) is None
    assert particles.provenance.input_sha256 == model.source_sha256
    assert particles.provenance.settings_sha256 == "b" * 64
    assert particles.provenance.method_version == model.version


@pytest.mark.parametrize("case", CASES)
def test_independent_reference_reconstruction(case: Case) -> None:
    # Direct scalar laws on whitened Normal midpoint grids, independent of
    # the Toolkit kernels and of the frozen SciPy Gauss-Hermite calculation.
    mu0, eta0 = (10.0, log(3)) if case.family == PosteriorFamily.GEV else (0.0, log(0.4))
    sd = 0.8 if case.family == PosteriorFamily.GEV else 0.1
    for count in (101, 201):
        step = 16 / count
        axis = tuple(-8 + (i + 0.5) * step for i in range(count))
        cells: list[tuple[float, float, float, float]] = []
        for u in axis:
            mu = mu0 + sd * u
            for v in axis:
                eta = eta0 + 0.15 * (0.3 * u + sqrt(1 - 0.3**2) * v)
                like = 1.0
                for term in _terms(case, mu, eta):
                    like *= term
                mass = exp(-(u * u + v * v) / 2) * step**2 / (2 * pi) * like
                cells.append((mass, mu, eta, _law(case, mu, eta, 10)[1]))
        z = fsum(row[0] for row in cells)
        expected = (
            z,
            fsum(w * mu for w, mu, _, _ in cells) / z,
            fsum(w * eta for w, _, eta, _ in cells) / z,
            fsum(w * mu**2 for w, mu, _, _ in cells) / z,
            fsum(w * eta**2 for w, _, eta, _ in cells) / z,
            fsum(w * mu * eta for w, mu, eta, _ in cells) / z,
            fsum(w * aep for w, _, _, aep in cells) / z,
        )
        assert isclose(expected[0], case.reference[0], rel_tol=1e-6)
        for value, ref in zip(expected[1:], case.reference[1:], strict=True):
            assert isclose(value, ref, abs_tol=1e-6, rel_tol=0)


@pytest.mark.parametrize("family", ["gev", "lp3"])
@pytest.mark.parametrize("defect", ["overlap", "incomplete", "unknown-year", "shape", "prior", "rating", "precision"])
def test_installed_family_exposure_refusals(tmp_path: Path, family: str, defect: str) -> None:
    document = cast(dict[str, object], json.loads((EXAMPLES / f"classified-exposure-{family}.json").read_bytes()))
    settings = cast(
        dict[str, object], json.loads((EXAMPLES / f"classified-exposure-{family}-settings.json").read_bytes())
    )
    groups = cast(list[dict[str, object]], document["groups"])
    history = cast(list[dict[str, object]], document["historical_periods"])
    if defect == "overlap":
        groups[0].update(start_year=1981, end_year=1983)
    elif defect == "incomplete":
        groups[0]["count_above"] = 0
    elif defect == "unknown-year":
        cast(list[dict[str, object]], history[0]["known_exceedances"])[0]["year"] = None
    elif defect == "shape":
        settings["fixed_shape"] = -1 if family == "gev" else 2
    elif defect == "prior":
        cast(dict[str, object], settings["prior"])["mode"] = "default"
    elif defect == "rating":
        settings["rating"] = {}
    else:
        settings["precision"] = {"mode": "fixed_budget"}
    raw = json.dumps(document).encode("utf-8")
    settings["source_sha256"] = sha256(raw).hexdigest()
    source, configuration = tmp_path / "source.json", tmp_path / "settings.json"
    source.write_bytes(raw)
    configuration.write_text(json.dumps(settings), encoding="utf-8")
    destination = tmp_path / "result"
    with pytest.raises(SystemExit) as exc:
        main(["fit", "--ams", str(source), "--settings", str(configuration), "--output", str(destination)])
    assert exc.value.code == 2
    assert not destination.exists()


@pytest.mark.parametrize("case", CASES)
def test_mixed_tail_mcse_against_independent_laws(case: Case) -> None:
    """Reproduce the iid proposal and two influence functions without using production kernels."""

    stem = f"classified-exposure-{case.family.value}"
    raw = (EXAMPLES / f"{stem}.json").read_bytes()
    config = json.loads((EXAMPLES / f"{stem}-settings.json").read_bytes())
    config["source_sha256"] = sha256(raw).hexdigest()
    config["fixed_shape"] = case.shape
    config["precision"] = {"mode": "approximate_mcse"}
    config["sampling"].update(draw_count=512, minimum_effective_size=40, maximum_single_weight=0.08)
    config["outputs"].update(non_exceedance_probabilities=[0.99], discharges=[18])
    result, settings = calculate_from_bytes(raw, json.dumps(config).encode())
    assert settings["precision_status"] == "approximate_mcse"
    rng = Random(87)  # noqa: S311
    cells: list[tuple[float, float, float]] = []
    for _ in range(512):
        u, v = rng.gauss(0, 1), rng.gauss(0, 1)
        mu, base = (10 + 0.8 * u, 3.0) if case.family == PosteriorFamily.GEV else (0.1 * u, 0.4)
        eta = log(base) + 0.15 * (0.3 * u + sqrt(0.91) * v)
        cells.append((prod(_terms(case, mu, eta)), mu, eta))
    total = fsum(w for w, _, _ in cells)
    checked = 0
    for point in result.values:
        predictive = point.meaning == ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE
        if not predictive and point.meaning != ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY:
            assert point.approximate_mcse is None
            continue
        q = point.value if predictive else 18.0
        terms = [(w / total, *_law(case, mu, eta, q)[1:]) for w, mu, eta in cells]
        mean = fsum(w * s for w, s, _ in terms)
        assert isclose(mean, 0.01 if predictive else point.value, rel_tol=2e-10)
        slope = fsum(w * d for w, _, d in terms) if predictive else 1.0
        error = sqrt(fsum((w * (s - mean)) ** 2 for w, s, _ in terms)) / slope
        assert point.approximate_mcse is not None
        assert isclose(point.approximate_mcse, error, rel_tol=2e-10)
        checked += 1
    assert checked == 2
    config["proposal"]["covariance"] = [[0.001, 0], [0, 0.001]]
    with pytest.raises(ValueError, match="second moment"):
        calculate_from_bytes(raw, json.dumps(config).encode())
