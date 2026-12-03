"""Regional prior source contract, independent density and installed posterior regressions."""

import json
from dataclasses import replace
from hashlib import sha256
from math import exp, isclose, log, log1p, nextafter, pi, sqrt
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.cli import main
from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.discharge_advisory import WARNING_PREFIX
from ffa_methods.lognormal_posterior import (
    LOG_SD_COORDINATE,
    MEAN_COORDINATE,
    SOURCE_CLASSIFICATION,
    ClassifiedLognormalPosterior,
    PosteriorBindingError,
    bind_exact_lognormal_csv,
)
from ffa_methods.priors import CoordinateTransform, JointGaussianPrior, LegacyPriorMode
from ffa_methods.regional_prior import DISJOINT_GAUGES_POLICY, RegionalPriorEvidence
from ffa_methods.report_schema import REGIONAL_LOGNORMAL_SCHEMA
from ffa_methods.reporting import report_document

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
COORDINATES = (MEAN_COORDINATE, LOG_SD_COORDINATE)


def _evidence() -> RegionalPriorEvidence:
    return RegionalPriorEvidence(
        prior=JointGaussianPrior(
            coordinates=COORDINATES,
            means=(-log(2), 0.0),
            covariance=((0.16, 0.024), (0.024, 0.0144)),
            source="synthetic joint density",
            mode=LegacyPriorMode.REGIONAL,
            site_in_regional_estimate=False,
        ),
        reference_discharge=2.0,
        discharge_unit="m3/s",
        analysed_gauge="local-001",
        training_gauges=("training-001", "training-002"),
        gauge_id_namespace="synthetic",
        training_source="synthetic cohort v1",
        overlap_policy=DISJOINT_GAUGES_POLICY,
    )


def _raw() -> tuple[bytes, bytes]:
    return (
        (EXAMPLES / "bayesian-censored-ams.csv").read_bytes(),
        (EXAMPLES / "bayesian-regional-settings.json").read_bytes(),
    )


def _settings(raw: bytes) -> dict[str, object]:
    return cast(dict[str, object], json.loads(raw))


def test_correlated_density_reference_translation_and_raw_sd_jacobian() -> None:
    evidence = _evidence()
    effective = evidence.lognormal_prior(reference_discharge=1.0, discharge_unit="m3/s", coordinates=COORDINATES)
    assert effective.means == (0.0, 0.0)
    assert effective.covariance == evidence.prior.covariance
    mu, eta = 0.2, -0.08
    x, y, rho = mu / 0.4, eta / 0.12, 0.5
    reference = -log(2 * pi * 0.4 * 0.12 * sqrt(1 - rho**2)) - (x * x - 2 * rho * x * y + y * y) / (2 * (1 - rho**2))
    assert isclose(effective.logpdf((mu, eta)), reference, abs_tol=2e-14, rel_tol=0.0)
    assert isclose(evidence.prior.logpdf((mu - log(2), eta)), reference, abs_tol=2e-14, rel_tol=0.0)
    transformed = effective.logpdf_in_evaluator_coordinates(
        (mu, exp(eta)),
        transformations=(CoordinateTransform.IDENTITY, CoordinateTransform.RAW_POSITIVE_TO_LOG),
    )
    assert isclose(transformed, reference - eta, abs_tol=2e-14, rel_tol=0.0)
    independent = replace(effective, covariance=((0.16, 0.0), (0.0, 0.0144)))
    assert abs(independent.logpdf((mu, eta)) - reference) > 0.1

    # Nearby large references have a small nonzero translation; do not subtract rounded logs.
    target = 1e200
    source = nextafter(target, float("inf"))
    nearby = replace(evidence, reference_discharge=source, prior=replace(evidence.prior, means=(0.0, 0.0)))
    translated = nearby.lognormal_prior(reference_discharge=target, discharge_unit="m3/s", coordinates=COORDINATES)
    assert translated.means == (log1p((source - target) / target), 0.0)
    assert translated.covariance == nearby.prior.covariance


def test_unit_and_reference_invariance_of_bound_joint_model() -> None:
    evidence = _evidence()

    def bind(data: bytes, regional: RegionalPriorEvidence, reference: float, unit: str) -> ClassifiedLognormalPosterior:
        return bind_exact_lognormal_csv(
            data,
            source="synthetic exact records",
            discharge_unit=unit,
            year_definition="calendar",
            source_classification=SOURCE_CLASSIFICATION,
            reference_discharge=reference,
            fixed_log_sd=None,
            prior=regional.lognormal_prior(reference_discharge=reference, discharge_unit=unit, coordinates=COORDINATES),
            regional_evidence=regional,
        )

    first = bind(b"Year,AMS\n2000,1\n2001,2\n", evidence, 1.0, "m3/s")
    # Coherent unit rescaling and a different reference; no implicit unit conversion.
    scaled_evidence = replace(evidence, reference_discharge=2000.0, discharge_unit="L/s")
    second = bind(b"Year,AMS\n2000,1000\n2001,2000\n", scaled_evidence, 4000.0, "L/s")
    with pytest.raises(PosteriorBindingError, match="effective joint prior must match"):
        replace(first, prior=replace(first.prior, means=(0.1, 0.0)))
    values = (0.2, -0.08)
    translated = (values[0] - log(4), values[1])
    assert isclose(second.prior.logpdf(translated), first.prior.logpdf(values), abs_tol=2e-13, rel_tol=0.0)
    assert isclose(
        second.log_likelihood(translated), first.log_likelihood(values) - 2 * log(1000), abs_tol=2e-12, rel_tol=0.0
    )
    assert isclose(second.kernel(translated).cdf(1500), first.kernel(values).cdf(1.5), abs_tol=2e-14, rel_tol=0.0)
    assert isclose(second.kernel(translated).ppf(0.9), 1000 * first.kernel(values).ppf(0.9), rel_tol=2e-14, abs_tol=0.0)


def test_regional_cli_actual_posterior_and_source_custody(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    raw, settings = _raw()
    result, report = calculate_from_bytes(raw, settings)
    assert result.provenance.input_sha256 == sha256(raw).hexdigest()
    assert result.provenance.settings_sha256 == sha256(settings).hexdigest()
    assert report["schema_version"] == REGIONAL_LOGNORMAL_SCHEMA
    assert report["prior_mode"] == "regional"
    means = cast(str, report["prior_means"])
    parsed_means = cast(list[float], json.loads(means))
    assert len(parsed_means) == 2
    assert all(isclose(mean, 0.0, abs_tol=2e-16, rel_tol=0.0) for mean in parsed_means)
    assert report["prior_covariance"] == "[[0.16,0.024],[0.024,0.0144]]"
    original = cast(str, report["regional_prior_source"])
    assert json.loads(original) == _settings(settings)["prior"]
    assert isclose(result.parameters[0].mean, -0.0002880384933485, abs_tol=0.04, rel_tol=0.0)
    assert isclose(result.parameters[1].mean, -0.010156406669205, abs_tol=0.02, rel_tol=0.0)
    rows = {p.meaning: p.value for p in result.values}
    assert isclose(
        rows[ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY], 0.363161965604434, abs_tol=0.02, rel_tol=0.0
    )
    assert isclose(rows[ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE], 3.84626757278005, abs_tol=0.25, rel_tol=0.0)
    assert ResultMeaning.POSTERIOR_MEAN_QUANTILE not in rows
    assert result.precision_audit is None
    assert report["precision_status"] == "not_assessed"
    ams, config, output = tmp_path / "ams.csv", tmp_path / "settings.json", tmp_path / "report"
    ams.write_bytes(raw)
    # Reuse the existing second execution to prove the advisory does not alter the fit.
    overridden = json.dumps({**_settings(settings), "low_discharge_warning_threshold": 2.0}).encode()
    config.write_bytes(overridden)
    assert main(["fit", "--ams", str(ams), "--settings", str(config), "--output", str(output)]) == 0
    assert (output / "source-ams.csv").read_bytes() == raw
    assert (output / "source-settings.json").read_bytes() == overridden
    published = cast(dict[str, object], json.loads((output / "results.json").read_bytes()))
    baseline = report_document(result, settings=report)
    for key in ("parameters", "results", "diagnostics"):
        assert published[key] == baseline[key]
    provenance = cast(dict[str, object], published["provenance"])
    assert provenance["settings_sha256"] == sha256(overridden).hexdigest()
    published_settings = cast(dict[str, object], published["settings"])
    assert published_settings["regional_prior_source"] == report["regional_prior_source"]
    assert published_settings["prior_covariance"] == report["prior_covariance"]
    assert published_settings["prior_means"] == report["prior_means"]
    assert published_settings["low_discharge_warning_threshold"] == 2.0
    assert published_settings["low_discharge_warning_threshold_source"] == "explicit"
    warnings = [w for w in cast(list[str], published["warnings"]) if w.startswith(WARNING_PREFIX)]
    observed = [w for w in warnings if "exact annual observations" in w]
    assert len(observed) == 1
    assert "2 exact annual observations" in observed[0]
    assert "year 2000, year 2001." in observed[0]
    assert "year 2002" not in observed[0]
    assert "year 2003" not in observed[0]
    stderr = capsys.readouterr().err
    assert all(w in stderr for w in warnings)
    assert (output / "results.csv").is_file()
    assert (output / "report.txt").is_file()


@pytest.mark.parametrize(
    ("override", "message"),
    [
        ({"mode": "default"}, "regional mode"),
        ({"site_in_regional_estimate": None}, "analysed-gauge contribution"),
        ({"site_in_regional_estimate": True}, "analysed-gauge contribution"),
        ({"site_in_regional_estimate": 0}, "analysed-gauge contribution"),
        ({"training_gauges": ["local-001"]}, "overlapping evidence"),
        ({"training_gauges": ["a", "a"]}, "unique"),
        ({"training_gauges": []}, "nonempty"),
        ({"training_source": ""}, "nonempty"),
        ({"overlap_policy": "assume_independent"}, "disjoint training gauges"),
        ({"coordinates": [LOG_SD_COORDINATE, MEAN_COORDINATE]}, "ordered"),
        ({"covariance": [[0.16, 0.05], [0.05, 0.0144]]}, "positive definite"),
        ({"covariance": [[1.0, 1.0], [1.0, 1.0]]}, "positive definite"),
        ({"covariance": [[0.16, 0.024], [0.024000000000001, 0.0144]]}, "exactly symmetric"),
        ({"discharge_unit": "L/s"}, "identical discharge units"),
        ({"reference_discharge": 0}, "regional reference discharge"),
    ],
)
def test_regional_prior_refuses_incompatible_laws(override: dict[str, object], message: str) -> None:
    raw, settings = _raw()
    config = _settings(settings)
    prior = cast(dict[str, object], config["prior"])
    prior.update(override)
    with pytest.raises(ValueError, match=message):
        calculate_from_bytes(raw, json.dumps(config).encode())


def test_regional_schema_does_not_admit_legacy_settings_or_other_modes() -> None:
    raw, settings = _raw()
    with pytest.raises(ValueError, match="exact annual-source SHA-256"):
        calculate_from_bytes(raw + b"\n", settings)
    overrides: tuple[tuple[dict[str, object], str], ...] = (
        ({"fixed_log_sd": 0}, "ordered estimated-scale"),
        ({"precision": {"mode": "fixed_budget"}}, "not_assessed precision"),
        ({"schema_version": "ffa-lognormal-bayesian/1"}, "keys must match"),
    )
    for override, message in overrides:
        with pytest.raises(ValueError, match=message):
            calculate_from_bytes(raw, json.dumps({**_settings(settings), **override}).encode())
