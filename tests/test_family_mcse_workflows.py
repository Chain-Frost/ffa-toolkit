"""Independently replay sampling diagnostics in the new Gaussian workflows."""

import json
from collections.abc import Callable, Iterator
from dataclasses import replace
from math import exp, expm1, fsum, isclose, log, prod, sqrt
from pathlib import Path
from random import Random
from statistics import NormalDist
from typing import cast

import pytest
from scipy.stats import multivariate_normal

from ffa_toolkit.contracts import ResultMeaning, ResultPoint
from ffa_toolkit.deterministic_workflow import calculate_from_bytes
from ffa_toolkit.reporting import report_document

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"
SYSTEMATIC = (EXAMPLES / "bayesian-fixed-shape-ams.csv").read_bytes()
EXPOSURE = (EXAMPLES / "classified-exposure.json").read_bytes()


def _settings(stem: str) -> dict[str, object]:
    return cast(dict[str, object], json.loads((EXAMPLES / f"{stem}.json").read_bytes()))


def _normal_draws(
    rng: Random, means: list[float], covariance: list[list[float]], count: int
) -> Iterator[tuple[float, ...]]:
    """Construct the triangular factor directly for the one- and two-dimensional fixtures."""
    first_sd = sqrt(covariance[0][0])
    if len(means) == 1:
        for _ in range(count):
            yield (means[0] + first_sd * rng.gauss(0, 1),)
    else:
        cross = covariance[1][0] / first_sd
        second_sd = sqrt(covariance[1][1] - cross**2)
        for _ in range(count):
            u, v = rng.gauss(0, 1), rng.gauss(0, 1)
            yield means[0] + first_sd * u, means[1] + cross * u + second_sd * v


def _check_error(
    point: ResultPoint,
    law: Callable[[tuple[float, ...], float], tuple[float, float]],
    cells: list[tuple[float, tuple[float, ...]]],
) -> None:
    predictive = point.meaning == ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE
    if not predictive and point.meaning != ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY:
        assert point.approximate_mcse is None
        return
    q = point.value if predictive else point.input_discharge
    assert q is not None
    total = fsum(w for w, _ in cells)
    terms = [(w / total, *law(draw, q)) for w, draw in cells]
    mean = fsum(w * sf for w, sf, _ in terms)
    if predictive:
        assert point.input_probability is not None
        assert isclose(mean, 1 - point.input_probability, rel_tol=2e-10)
    else:
        assert isclose(mean, point.value, rel_tol=2e-10)
    slope = fsum(w * density for w, _, density in terms) if predictive else 1.0
    expected = sqrt(fsum((w * (sf - mean)) ** 2 for w, sf, _ in terms)) / slope
    assert point.approximate_mcse is not None
    assert isclose(point.approximate_mcse, expected, rel_tol=2e-10)


def _run(raw: bytes, config: dict[str, object]) -> tuple[tuple[ResultPoint, ...], dict[str, object]]:
    ordinary, _ = calculate_from_bytes(raw, json.dumps(config).encode())
    result, settings = calculate_from_bytes(
        raw, json.dumps({**config, "precision": {"mode": "approximate_mcse"}}).encode()
    )
    assert settings["precision_status"] == "approximate_mcse"
    assert result.parameters == ordinary.parameters
    assert result.diagnostics == ordinary.diagnostics
    assert tuple(replace(point, approximate_mcse=None) for point in result.values) == ordinary.values
    rows = cast(list[dict[str, object]], report_document(result, settings=settings)["results"])
    assessed = [row for row in rows if row["precision_state"] == "approximate_mcse"]
    assert assessed
    for row in assessed:
        predictive = row["meaning"] == ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE
        assert row["unit"] == ("m3/s" if predictive else "probability")
    return result.values, settings


@pytest.mark.parametrize("scale", ["fixed", "estimated"])
def test_lognormal_classified_exposure_mcse(scale: str) -> None:
    stem = "classified-exposure-estimated-settings" if scale == "estimated" else "classified-exposure-settings"
    config = _settings(stem)
    sampling = cast(dict[str, int], config["sampling"])
    sampling["draw_count"] = 1024 if scale == "estimated" else 512
    outputs = cast(dict[str, object], config["outputs"])
    outputs.update(non_exceedance_probabilities=[0.2, 0.99], discharges=[3, 22])
    points, _ = _run(EXPOSURE, config)
    proposal = cast(dict[str, list[float] | list[list[float]]], config["proposal"])
    draws = _normal_draws(
        Random(sampling["random_seed"]),  # noqa: S311
        cast(list[float], proposal["means"]),
        cast(list[list[float]], proposal["covariance"]),
        sampling["draw_count"],
    )

    def law(draw: tuple[float, ...], q: float) -> tuple[float, float]:
        normal = NormalDist(draw[0], exp(draw[1]) if scale == "estimated" else 1.0)
        transformed = log(q / 10)
        return NormalDist(-normal.mean, normal.stdev).cdf(-transformed), normal.pdf(transformed) / q

    # Prior and proposal match. Four systematic peaks and one dated historical
    # peak contribute densities. The other five monitored years are below 10.
    cells = [(prod(law(draw, q)[1] for q in (13, 8, 6, 3, 15)) * (1 - law(draw, 10)[0]) ** 5, draw) for draw in draws]
    for point in points:
        _check_error(point, law, cells)


@pytest.mark.parametrize(
    "stem",
    [
        "bayesian-fixed-shape-gev-fixed",
        "bayesian-fixed-shape-gev-estimated",
        "bayesian-fixed-shape-lp3-estimated",
        "bayesian-scale-only-gev",
    ],
)
def test_systematic_fixed_shape_mcse(stem: str) -> None:
    config = _settings(stem)
    points, settings = _run(SYSTEMATIC, config)
    prior = cast(dict[str, object], config["prior"])
    proposal_means = cast(list[float], json.loads(cast(str, settings["proposal_means"])))
    proposal_covariance = cast(list[list[float]], json.loads(cast(str, settings["proposal_covariance"])))
    prior_law = multivariate_normal(
        mean=cast(list[float], prior["means"]), cov=cast(list[list[float]], prior["covariance"])
    )
    proposal_law = multivariate_normal(mean=proposal_means, cov=proposal_covariance)
    fixed_scale = cast(float | None, config["fixed_log_scale"])
    fixed_location = cast(float | None, config.get("fixed_location"))
    shape = cast(float, config["fixed_shape"])

    def law(draw: tuple[float, ...], q: float) -> tuple[float, float]:
        location = draw[0] if fixed_location is None else fixed_location
        scale = exp(draw[-1] if fixed_scale is None else fixed_scale)
        if config["estimator"] == "gev_bayesian":
            t = 1 + shape * (q - location) / scale
            if t <= 0:
                return (0.0, 0.0) if shape < 0 else (1.0, 0.0)
            intensity = t ** (-1 / shape)
            return -expm1(-intensity), exp(-intensity) * intensity / (t * scale)
        # Skew +1 gives a standardized gamma with integer shape 4.
        assert shape == 1
        t = 4 + 2 * (log(q / 2) - location) / scale
        if t <= 0:
            return 1.0, 0.0
        return exp(-t) * (1 + t + t**2 / 2 + t**3 / 6), 2 * exp(-t) * t**3 / (6 * scale * q)

    sampling = cast(dict[str, int], config["sampling"])
    draws = _normal_draws(Random(sampling["random_seed"]), proposal_means, proposal_covariance, sampling["draw_count"])  # noqa: S311
    cells = [
        (
            exp(float(prior_law.logpdf(draw) - proposal_law.logpdf(draw)))
            * prod(law(draw, q)[1] for q in (3.2, 3.2, 3.5)),
            draw,
        )
        for draw in draws
    ]
    for point in points:
        _check_error(point, law, cells)


def test_mcse_rejects_a_narrow_proposal_for_classified_exposure() -> None:
    config = _settings("classified-exposure-settings")
    cast(dict[str, object], config["proposal"])["covariance"] = [[0.5]]
    config["precision"] = {"mode": "approximate_mcse"}
    with pytest.raises(ValueError, match="importance weight second moment"):
        calculate_from_bytes(EXPOSURE, json.dumps(config).encode())
