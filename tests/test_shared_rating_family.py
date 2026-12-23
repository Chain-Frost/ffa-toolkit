"""Fixed-shape systematic rating tests independent of the production likelihood and sampler."""

import json
from dataclasses import replace
from hashlib import sha256
from math import exp, log, prod, sqrt
from pathlib import Path
from typing import cast

import numpy as np
import pytest
from scipy.special import roots_hermitenorm
from scipy.stats import genextreme, pearson3

from ffa_methods.bayesian_rating_workflow import (
    _rating_model,  # pyright: ignore[reportPrivateUsage]  # inspect exact CLI target
)
from ffa_methods.cli import main
from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.rating_errors import JointRatingScenario
from ffa_methods.rating_posterior import SharedRatingFamilyPosterior
from tests.numeric_assertions import near

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
RECORD = (EXAMPLES / "bayesian-shared-rating-ams.csv").read_bytes()
SCENARIOS = ((0.35, -0.35, 0.1), (0.65, 0.45, -0.3))
Y = (exp(0.2), exp(0.8), exp(-0.1))


def _settings(name: str) -> bytes:
    return (EXAMPLES / f"bayesian-shared-rating-{name}.json").read_bytes()


def _model(name: str) -> SharedRatingFamilyPosterior:
    model = _rating_model(RECORD, json.loads(_settings(name)))
    assert isinstance(model, SharedRatingFamilyPosterior)
    return model


def _reference(name: str, order: int) -> tuple[float, ...]:
    """Integrate directly against the correlated prior using a tensor Normal quadrature."""
    nodes, weights = roots_hermitenorm(order)
    x, z = np.meshgrid(nodes, nodes)
    mu = (1.1 if name == "gev" else 0.25) + 0.25 * x
    scale = np.exp(-0.45 + 0.072 * x + sqrt(0.0256 - 0.072**2) * z)
    joint = np.zeros_like(mu)
    for weight, a, b in SCENARIOS:
        scenario = np.ones_like(mu)
        for y, offset in zip(Y, (a, a, b), strict=True):
            if name == "gev":
                scenario *= genextreme.pdf(y * exp(-offset), 0.2, loc=mu, scale=scale) * exp(-offset)
            else:
                scenario *= pearson3.pdf(log(y) - offset, 1.0, loc=mu, scale=scale) / y
        joint += weight * scenario
    sf = (
        genextreme.sf(2.0, 0.2, loc=mu, scale=scale)
        if name == "gev"
        else pearson3.sf(log(2.0), 1.0, loc=mu, scale=scale)
    )
    masses = joint * np.outer(weights, weights)
    masses /= masses.sum()
    return tuple(float((masses * q).sum()) for q in (mu, np.log(scale), sf))


@pytest.mark.parametrize("name", ["gev", "lp3"])
def test_prior_quadrature_against_actual_joint_posterior(name: str) -> None:
    expected = _reference(name, 72)
    assert all(abs(a - b) < 1e-5 for a, b in zip(expected, _reference(name, 48), strict=True))
    raw = _settings(name)
    result, settings = calculate_from_bytes(RECORD, raw)
    points = {point.meaning: point.value for point in result.values}
    actual = (
        result.parameters[0].mean,
        result.parameters[1].mean,
        points[ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY],
    )
    for value, reference, tolerance in zip(actual, expected, (0.02, 0.018, 0.012), strict=True):
        assert abs(value - reference) < tolerance
    assert (ResultMeaning.POSTERIOR_MEAN_QUANTILE in points) == (name == "gev")
    assert result.provenance.method_version == f"explicit-shared-rating-{name}-posterior/1"
    assert result.provenance.settings_sha256 == sha256(raw).hexdigest()
    assert settings["source_sha256"] == sha256(RECORD).hexdigest()
    assert settings["prediction_quantity"] == "true_discharge"
    assert settings["precision_status"] == "not_assessed"


@pytest.mark.parametrize("name", ["gev", "lp3"])
def test_whole_record_jacobian_no_error_and_units(name: str) -> None:
    model = _model(name)
    annual = model.annual_model
    values = annual.prior.means
    mu, eta = values

    def density(y: float, offset: float) -> float:
        if name == "gev":
            return float(genextreme.pdf(y * exp(-offset), 0.2, loc=mu, scale=exp(eta))) * exp(-offset)
        return float(pearson3.pdf(log(y) - offset, 1, loc=mu, scale=exp(eta))) / y

    joint = sum(w * prod(density(y, d) for y, d in zip(Y, (a, a, b), strict=True)) for w, a, b in SCENARIOS)
    independent = prod(sum(w * density(y, a if i < 2 else b) for w, a, b in SCENARIOS) for i, y in enumerate(Y))
    assert near(exp(model.log_likelihood(values)), joint, rel_tol=1e-12)
    assert abs(independent - joint) > 1e-3
    zero = JointRatingScenario(weight=1, log_error_by_epoch=(("A", 0.0), ("B", 0.0)))
    unshifted = replace(model, scenarios=(zero,), scenario_ids=("no shift",))
    assert near(unshifted.log_likelihood(values), annual.log_likelihood(values), rel_tol=1e-12)
    converted = replace(
        annual.series,
        discharge_unit="L/s",
        annual=tuple(replace(row, value=y * 1000) for row, y in zip(annual.series.annual, Y, strict=True)),
    )
    litres = replace(
        model, annual_model=replace(annual, series=converted, reference_discharge=None if name == "gev" else 1000)
    )
    coords = (mu * 1000, eta + log(1000)) if name == "gev" else values
    assert near(litres.log_likelihood(coords), log(joint) - 3 * log(1000), rel_tol=1e-12)
    with pytest.raises(ValueError, match="unresolved"):
        model.log_likelihood((mu, -30.0))


@pytest.mark.parametrize("name", ["gev", "lp3"])
def test_measured_censor_limits_and_moving_support(name: str) -> None:
    raw = (
        b"Year,Kind,Value,Lower,Upper\n2001,left_censored,,,1.4\n2002,interval_censored,,1,2\n2003,right_censored,,1,\n"
    )
    cfg = cast(dict[str, object], json.loads(_settings(name)))
    cfg.update(source_format="classified_systematic_csv", source_sha256=sha256(raw).hexdigest())
    model = _rating_model(raw, cfg)
    assert isinstance(model, SharedRatingFamilyPosterior)
    mu, eta = model.annual_model.prior.means

    def cdf(y: float, offset: float) -> float:
        if name == "gev":
            return float(genextreme.cdf(y * exp(-offset), 0.2, loc=mu, scale=exp(eta)))
        return float(pearson3.cdf(log(y) - offset, 1, loc=mu, scale=exp(eta)))

    joint = sum(w * cdf(1.4, a) * (cdf(2, a) - cdf(1, a)) * (1 - cdf(1, b)) for w, a, b in SCENARIOS)
    assert near(exp(model.log_likelihood((mu, eta))), joint, rel_tol=1e-12)
    assert model.log_likelihood((-10.0 if name == "gev" else 10.0, eta)) == -float("inf")


@pytest.mark.parametrize(
    ("key", "value", "message"),
    [
        ("source_sha256", "0" * 64, "source SHA-256"),
        ("fixed_log_scale", 1, "null fixed_log_scale"),
        ("source_format", "classified_exposure_json", "source format"),
        ("estimator", "gev_bayesian", "shared_rating_gev_bayesian"),
        ("rating", {}, "rating settings"),
        ("fixed_shape", -1.0, "EVT xi"),
    ],
)
def test_refuse_unadmitted_settings(key: str, value: object, message: str) -> None:
    cfg = cast(dict[str, object], json.loads(_settings("gev")))
    cfg[key] = value
    with pytest.raises(ValueError, match=message):
        calculate_from_bytes(RECORD, json.dumps(cfg).encode())


def test_refuse_mixed_frame_plot_without_files(tmp_path: Path) -> None:
    dest = tmp_path / "plot"
    with pytest.raises(SystemExit) as exc:
        main(
            [
                "fit",
                "--ams",
                str(EXAMPLES / "bayesian-shared-rating-ams.csv"),
                "--settings",
                str(EXAMPLES / "bayesian-shared-rating-gev.json"),
                "--output",
                str(dest),
                "--frequency-report",
            ]
        )
    assert exc.value.code == 2
    assert not dest.exists()
