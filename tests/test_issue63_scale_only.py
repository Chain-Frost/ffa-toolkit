"""Fixed-location/fixed-shape posterior regression against independent quadrature."""

import json
from hashlib import sha256
from math import inf, isclose, isfinite, log
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.bayesian_workflow import _fixed_shape_model  # pyright: ignore[reportPrivateUsage]
from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.discharge_advisory import WARNING_PREFIX
from ffa_methods.family_posterior import ClassifiedFixedLocationPosterior
from ffa_methods.lognormal_posterior import PosteriorBindingError

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"
EXACT = (EXAMPLES / "bayesian-fixed-shape-ams.csv").read_bytes()
MIXED = (
    b"Year,Kind,Value,Lower,Upper\n"
    b"2000,exact,3.2,,\n2001,exact,3.2,,\n2002,exact,3.5,,\n"
    b"2003,left_censored,,,3.4\n2004,right_censored,,2.9,\n"
    b"2005,interval_censored,,2.8,3.6\n2006,missing,,,\n2007,excluded,1,,\n"
)


def _config(family: str) -> dict[str, object]:
    return cast(dict[str, object], json.loads((EXAMPLES / f"bayesian-scale-only-{family}.json").read_bytes()))


@pytest.mark.parametrize(
    ("family", "shape", "mixed", "mean_eta", "aep", "predictive"),
    [
        ("gev", -0.2, False, -0.07289117345123168, 0.2564915610616419, 4.706103517538547),
        ("gev", -0.2, True, -0.10594963531867832, 0.24660229739583925, 4.650650042252944),
        ("gev", 0.2, False, -0.06507540127994767, 0.315429189674428, 5.696015774267328),
        ("gev", 0.2, True, -0.09567537963690491, 0.3084778255047, 5.614782931231685),
        ("lp3", 1.0, False, -0.07668118704733129, 0.3556770120802124, 11.500040208924501),
        ("lp3", 1.0, True, -0.10639198762215889, 0.3534819213546448, 11.08741597182266),
        ("lp3", -1.0, False, -0.07666634948140233, 0.4799275375826809, 9.46766538788357),
        ("lp3", -1.0, True, -0.10453123539841673, 0.4773741022242596, 9.19738838146545),
    ],
)
def test_scale_only_posterior(
    family: str, shape: float, mixed: bool, mean_eta: float, aep: float, predictive: float
) -> None:
    config = _config(family)
    config["fixed_shape"] = shape
    if mixed:
        config["source_format"] = "classified_systematic_csv"
        config["low_discharge_warning_threshold"] = 4.0
    data = MIXED if mixed else EXACT
    settings = json.dumps(config).encode()
    result, report = calculate_from_bytes(data, settings)
    assert result.provenance.input_sha256 == sha256(data).hexdigest()
    assert result.provenance.settings_sha256 == sha256(settings).hexdigest()
    assert report["fixed_location"] == config["fixed_location"]
    assert report["fixed_shape"] == shape
    assert report["fixed_log_scale"] is None
    assert len(result.parameters) == 1
    assert result.parameters[0].coordinate == ("gev.log_scale" if family == "gev" else "lp3.loge_sd_loge_flow")
    assert isclose(result.parameters[0].mean, mean_eta, abs_tol=0.025, rel_tol=0)
    survival = next(p for p in result.values if p.meaning == ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY)
    quantile = next(
        p
        for p in result.values
        if p.meaning == ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE and p.input_probability == 0.9
    )
    assert isclose(survival.value, aep, abs_tol=0.012, rel_tol=0)
    assert isclose(quantile.value, predictive, abs_tol=0.25 if family == "gev" else 0.65, rel_tol=0)
    assert result.undefined_quantile_means_at == ((0.9,) if family == "lp3" else ())
    assert result.precision_audit is None
    observed = [w for w in result.warnings if w.startswith(WARNING_PREFIX) and "exact annual observations" in w]
    if mixed:
        assert report["low_discharge_warning_threshold"] == 4.0
        assert report["low_discharge_warning_threshold_source"] == "explicit"
        assert len(observed) == 1
        assert "3 exact annual observations" in observed[0]
        assert "year 2000, year 2001, year 2002." in observed[0]
    else:
        assert report["low_discharge_warning_threshold"] == 0.001
        assert report["low_discharge_warning_threshold_source"] == "default_0.001_m3_s"
        assert not observed


@pytest.mark.parametrize(
    ("family", "shape", "outside", "expected_cdf"),
    [
        ("gev", 0.2, 2.0, 0.0),
        ("gev", -0.2, 4.0, 1.0),
        ("lp3", 1.0, 2.0, 0.0),
        ("lp3", -1.0, 5.0, 1.0),
    ],
)
def test_scale_only_kernel_support_and_named_coordinate(
    family: str, shape: float, outside: float, expected_cdf: float
) -> None:
    config = _config(family)
    config["fixed_shape"] = shape
    model = _fixed_shape_model(EXACT, config)
    assert isinstance(model, ClassifiedFixedLocationPosterior)
    assert len(model.coordinates) == 1
    kernel = model.kernel((log(0.1),))
    assert isfinite(kernel.logpdf(3.2))
    assert kernel.logpdf(outside) == -inf
    assert kernel.cdf(outside) == expected_cdf
    assert kernel.sf(outside) == 1.0 - expected_cdf
    assert model.raw_mean_undefined_reason(0.2) is None
    assert (model.raw_mean_undefined_reason(0.9) is not None) == (family == "lp3")
    with pytest.raises(PosteriorBindingError, match="one finite log-scale"):
        model.kernel((0.0, 0.0))


@pytest.mark.parametrize("family", ["gev", "lp3"])
def test_scale_only_density_reference_and_units(family: str) -> None:
    config = _config(family)
    model = _fixed_shape_model(EXACT, config)
    eta = (0.12,)
    factor = 1000.0
    config["discharge_unit"] = "L/s"
    prior = cast(dict[str, object], config["prior"])
    if family == "gev":
        config["fixed_location"] = 3000.0
        prior["means"] = [log(factor)]
        transformed = (eta[0] + log(factor),)
    else:
        config["reference_discharge"] = 4000.0
        config["fixed_location"] = 0.5 - log(2.0)
        transformed = eta
    updated = _fixed_shape_model(b"Year,AMS\n2000,3200\n2001,3200\n2002,3500\n", config)
    assert isclose(
        updated.log_likelihood(transformed) + 3 * log(factor),
        model.log_likelihood(eta),
        abs_tol=2e-12,
        rel_tol=0,
    )
    assert isclose(updated.prior.logpdf(transformed), model.prior.logpdf(eta), abs_tol=2e-12, rel_tol=0)


@pytest.mark.parametrize(
    ("changes", "match"),
    [
        ({"fixed_location": True}, "finite number"),
        ({"fixed_location": None}, "finite number"),
        ({"fixed_log_scale": 0}, "requires estimated log-scale"),
        ({"reference_discharge": 1}, "no log reference"),
        ({"fixed_shape": -1.0}, "EVT xi > -1"),
        ({"schema_version": "ffa-fixed-shape-bayesian/1"}, "keys must match"),
        ({"precision": {"mode": "audit"}}, "not_assessed"),
    ],
)
def test_scale_only_settings_refuse(changes: dict[str, object], match: str) -> None:
    config = _config("gev")
    config.update(changes)
    with pytest.raises(ValueError, match=match):
        calculate_from_bytes(EXACT, json.dumps(config).encode())


@pytest.mark.parametrize(
    ("prior_changes", "match"),
    [
        ({"coordinates": ["gev.location"]}, "exact ordered free gev coordinates"),
        ({"covariance": [[0.0]]}, "positive definite"),
        ({"covariance": [[-0.1]]}, "positive definite"),
    ],
)
def test_scale_only_prior_refuses_wrong_coordinate_or_covariance(prior_changes: dict[str, object], match: str) -> None:
    config = _config("gev")
    prior = cast(dict[str, object], config["prior"])
    prior.update(prior_changes)
    with pytest.raises(ValueError, match=match):
        calculate_from_bytes(EXACT, json.dumps(config).encode())
