"""Independent exact lognormal posterior checks in the advertised prior measures."""

import json
from collections.abc import Callable
from hashlib import sha256
from math import exp, inf, log, sqrt
from pathlib import Path
from statistics import NormalDist
from typing import cast

import pytest
from scipy.integrate import quad

from ffa_methods.cli import main
from ffa_methods.contracts import ResultMeaning, ResultPoint
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.flat_lognormal import FlatLognormalPosterior
from tests.numeric_assertions import near

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
SOURCE = (EXAMPLES / "bayesian-flat-ams.csv").read_bytes()
NORMAL = NormalDist()


def _settings(case: str) -> bytes:
    return (EXAMPLES / f"bayesian-flat-{case}.json").read_bytes()


def _configured(case: str, source: bytes = SOURCE, /, **changes: object) -> bytes:
    cfg = cast(dict[str, object], json.loads(_settings(case)))
    cfg["source_sha256"] = sha256(source).hexdigest()
    cfg.update(changes)
    return json.dumps(cfg).encode()


def test_known_scale_normal_posterior_against_likelihood_integral() -> None:
    result, settings = calculate_from_bytes(SOURCE, _settings("fixed"))
    assert settings["calculation"] == "analytic"
    assert len(result.parameters) == 1
    assert near(result.parameters[0].mean, 0.25)
    sd = result.parameters[0].standard_deviation
    assert sd is not None
    assert near(sd, 1.2 / sqrt(5))
    values = {p.meaning: p.value for p in result.values if p.input_probability == 0.99}

    def likelihood(mu: float) -> float:
        return exp(-0.5 * sum(((y - mu) / 1.2) ** 2 for y in (-0.75, -0.75, 0.25, 1.25, 1.25)))

    mass = float(quad(likelihood, -inf, inf)[0])
    predictive = values[ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE]
    assert near(predictive, 27.33215088400895, rel_tol=1e-12)
    tail = float(quad(lambda m: likelihood(m) * NORMAL.cdf((m - log(predictive)) / 1.2), -inf, inf)[0])
    assert near(tail / mass, 0.01, rel_tol=1e-10)
    median = exp(0.25 + 1.2 * NORMAL.inv_cdf(0.99))
    assert near(values[ResultMeaning.QUANTILE_AT_EXPECTED_PARAMETERS], median, rel_tol=1e-12)
    assert near(values[ResultMeaning.POSTERIOR_MEDIAN_QUANTILE], median, rel_tol=1e-12)
    assert near(values[ResultMeaning.POSTERIOR_MEAN_QUANTILE], median * exp(0.144), rel_tol=1e-12)
    for point in result.values:
        if point.meaning == ResultMeaning.RETURN_PERIOD_ANALYTIC_PROBABILITY_LIMIT:
            assert point.input_discharge is not None
            target = 0.05 if point.probability_limit_side == "lower" else 0.95
            score = -NORMAL.inv_cdf(1 / point.value)
            mu = log(point.input_discharge) - 1.2 * score
            assert near(NORMAL.cdf((0.25 - mu) / sd), target, rel_tol=1e-10)


def _integrate(fn: Callable[[float], float]) -> float:
    # u=1/s, D=1, nu=4. Normalizing integral of u^3 exp(-2u^2) is 1/8.
    return float(quad(lambda u: 8 * u**3 * exp(-2 * u * u) * fn(u), 0, inf, epsabs=1e-12, epsrel=1e-12)[0])


def test_unknown_scale_student_laws_against_conditional_normal_integrals() -> None:
    result, settings = calculate_from_bytes(SOURCE, _settings("estimated"))
    assert len(result.parameters) == 2
    mu, eta = result.parameters
    assert near(mu.mean, 0.25)
    assert mu.standard_deviation is not None
    assert near(mu.standard_deviation**2, _integrate(lambda u: 1 / (5 * u * u)), rel_tol=1e-10)
    assert near(eta.mean, _integrate(lambda u: -log(u)), rel_tol=1e-10)
    assert eta.standard_deviation is not None
    assert near(eta.standard_deviation**2, _integrate(lambda u: (-log(u) - eta.mean) ** 2), rel_tol=1e-10)
    assert json.loads(str(settings["posterior_coordinate_covariance"]))[0][1] == 0
    assert result.undefined_quantile_means_at == (0.1, 0.5, 0.99)
    assert any("diverge" in w for w in result.warnings)
    for point in result.values:
        _check_unknown_scale_point(point, eta.mean)


def _check_unknown_scale_point(point: ResultPoint, mean_eta: float) -> None:
    assert point.meaning != ResultMeaning.POSTERIOR_MEAN_QUANTILE
    assert "monte_carlo" not in point.meaning
    f, q, value = point.input_probability, point.input_discharge, point.value
    target = 0.05 if point.probability_limit_side == "lower" else 0.95
    if f is not None:
        z = NORMAL.inv_cdf(f)
        if point.meaning == ResultMeaning.QUANTILE_AT_EXPECTED_PARAMETERS:
            assert near(value, exp(0.25 + exp(mean_eta) * z), rel_tol=1e-11)
        elif point.meaning == ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE:
            cdf = _integrate(lambda u: NORMAL.cdf((log(value) - 0.25) * u / sqrt(1.2)))
            assert near(cdf, f, rel_tol=2e-9)
        elif point.meaning == ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT:
            avg = _integrate(lambda u: 0.25 + z / u)
            var = _integrate(lambda u: 1 / (5 * u * u) + (0.25 + z / u - avg) ** 2)
            expected = avg if point.log10_moment_kind == "mean" else sqrt(var)
            assert near(value * log(10), expected, rel_tol=1e-10)
        else:
            cdf = _integrate(lambda u: NORMAL.cdf(sqrt(5) * ((log(value) - 0.25) * u - z)))
            assert near(cdf, 0.5 if point.probability_limit_side is None else target, rel_tol=2e-9)
    else:
        assert q is not None
        gap = log(q) - 0.25
        if point.probability_limit_side:
            score = -NORMAL.inv_cdf(1 / value)
            cdf = _integrate(lambda u: NORMAL.cdf(sqrt(5) * (score - gap * u)))
            assert near(cdf, target, rel_tol=2e-9)
        else:
            aep = _integrate(lambda u: NORMAL.cdf(-gap * u / sqrt(1.2)))
            expected = {
                ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY: aep,
                ResultMeaning.EXPECTED_NON_EXCEEDANCE_PROBABILITY: 1 - aep,
                ResultMeaning.RETURN_PERIOD_FROM_EXPECTED_AEP: 1 / aep,
            }
            assert near(value, expected[point.meaning], rel_tol=1e-10)


@pytest.mark.parametrize("case", ["fixed", "estimated"])
def test_change_of_reference_and_units(case: str) -> None:
    fixed = None if case == "estimated" else log(1.2)
    observations = (1.0, 1.5, 1.5, 2.5)
    base = FlatLognormalPosterior.fit(observations, 1, fixed)
    converted = FlatLognormalPosterior.fit(tuple(q * 1000 for q in observations), 2000, fixed)
    assert near(converted.location, base.location - log(2), rel_tol=1e-11)
    for a, b in zip(base.design_points(0.99, 0.9, "m3/s"), converted.design_points(0.99, 0.9, "L/s"), strict=True):
        expected = a.value * 1000 if not a.log10_moment_kind else a.value + (3 if a.log10_moment_kind == "mean" else 0)
        assert near(b.value, expected, rel_tol=1e-10)
    for a, b in zip(
        base.probability_points(2, 0.9, "m3/s"), converted.probability_points(2000, 0.9, "L/s"), strict=True
    ):
        assert near(a.value, b.value, rel_tol=1e-10)


@pytest.mark.parametrize(
    ("samples", "reason"),
    [
        ((1.0,), "improper"),
        ((1.0, 1.0, 1.0, 1.0), "improper"),
        ((1.0, 2.0), "proper but"),
        ((1.0, 2.0, 2.0), "proper but"),
    ],
)
def test_propriety_and_moment_boundaries(samples: tuple[float, ...], reason: str) -> None:
    with pytest.raises(ValueError, match=reason):
        FlatLognormalPosterior.fit(samples, 1, None)
    assert FlatLognormalPosterior.fit(samples, 1, 0).n == len(samples)


@pytest.mark.parametrize("case", ["fixed", "estimated"])
def test_cli_replay_and_refused_plots(case: str, tmp_path: Path) -> None:
    output = tmp_path / "report"
    replay = tmp_path / "replay"
    args = [
        "fit",
        "--ams",
        str(EXAMPLES / "bayesian-flat-ams.csv"),
        "--settings",
        str(EXAMPLES / f"bayesian-flat-{case}.json"),
    ]
    assert main([*args, "--output", str(output)]) == 0
    source = output / "source-ams.csv"
    config = output / "source-settings.json"
    assert source.read_bytes() == SOURCE
    assert config.read_bytes() == _settings(case)
    assert main(["fit", "--ams", str(source), "--settings", str(config), "--output", str(replay)]) == 0
    assert len(list(output.iterdir())) == 5
    for file in output.iterdir():
        assert (replay / file.name).read_bytes() == file.read_bytes()
    report = (output / "report.txt").read_text(encoding="utf-8")
    assert "analytic_probability_limit" in report
    assert "monte_carlo_probability_limit" not in report
    assert "importance_draw_count" not in report
    assert ("posterior_mean_quantile =" in report) == (case == "fixed")
    with pytest.raises(SystemExit) as exc:
        main([*args, "--output", str(tmp_path / "plot"), "--frequency-report"])
    assert exc.value.code == 2
    assert not (tmp_path / "plot").exists()


@pytest.mark.parametrize(
    "changes",
    [
        {"prior": None},
        {"prior": {"mode": "no_prior"}},
        {"prior": {"mode": "default"}},
        {"proposal": {}},
        {"sampling": {}},
        {"source_format": "classified_systematic_csv"},
        {"source_sha256": "0" * 64},
        {"fixed_log_sd": None},
        {"reference_discharge": 0},
        {"rating": {}},
        {"precision": {"mode": "approximate_mcse"}},
        {"fixed_log_sd": -1000},
    ],
)
def test_unadmitted_settings(changes: dict[str, object]) -> None:
    with pytest.raises((TypeError, ValueError), match=r"prior|keys|exact systematic|reference|known log-flow SD"):
        calculate_from_bytes(SOURCE, _configured("fixed", **changes))


@pytest.mark.parametrize("raw", [b"Year,AMS\n2000,0\n", b"Year,AMS\n2000,\n", b"Year,AMS\n2000,2\n2000,1\n"])
def test_reject_non_exact_source(raw: bytes) -> None:
    with pytest.raises(ValueError, match=r"positive|Duplicate"):
        calculate_from_bytes(raw, _configured("fixed", raw))


def test_no_implicit_measure_and_no_unresolved_tail() -> None:
    cfg = cast(dict[str, object], json.loads(_settings("estimated")))
    del cfg["prior"]
    with pytest.raises(ValueError, match="prior"):
        calculate_from_bytes(SOURCE, json.dumps(cfg).encode())
    model = FlatLognormalPosterior.fit((1.0, 2.0, 4.0, 8.0), 1, 0.0)
    with pytest.raises(ValueError, match="representable"):
        model.probability_points(1e50, 0.9, "m3/s")
