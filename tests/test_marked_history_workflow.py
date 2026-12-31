"""Fixed and estimated-scale LN binding with explicit independent historical reporting marks."""

import json
from hashlib import sha256
from math import exp, fsum, isclose, log, prod, sqrt
from pathlib import Path
from statistics import NormalDist
from typing import cast

import pytest
from scipy.integrate import quad

from ffa_toolkit.cli import main
from ffa_toolkit.exposure_posterior import ClassifiedExposureLognormalPosterior
from ffa_toolkit.inspection import inspect_source
from ffa_toolkit.lognormal_posterior import LOG_SD_COORDINATE, MEAN_COORDINATE
from ffa_toolkit.marked_history import parse_marked_source
from ffa_toolkit.priors import JointGaussianPrior, LegacyPriorMode

_EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"
_SOURCE = _EXAMPLES / "marked-history.json"
_SETTINGS = _EXAMPLES / "marked-history-settings.json"
_ESTIMATED = _EXAMPLES / "marked-history-estimated-settings.json"
_NORMAL = NormalDist()


def _fit(source: Path, settings: Path, output: Path, *extra: str) -> int:
    return main(["fit", "--ams", str(source), "--settings", str(settings), "--output", str(output), *extra])


def _observed(q: float, mu: float) -> float:
    return _NORMAL.pdf(log(q / 10) - mu) / q


def _period(mu: float) -> float:
    # Four unassigned years allow 24 distinct assignments. The reporting
    # probability of any one is .25 for the dated, .5 twice, then .25.
    return (24 / 64) * prod(_observed(q, mu) for q in (15, 20, 30)) * _NORMAL.cdf(mu) * _NORMAL.cdf(-mu)


def _density(mu: float) -> float:
    return _NORMAL.pdf(mu) * _period(mu) * _observed(8, mu) * _observed(12, mu)


def test_installed_path_ledger_and_independent_quadrature(tmp_path: Path) -> None:
    output = tmp_path / "fit"
    assert _fit(_SOURCE, _SETTINGS, output) == 0
    result = json.loads((output / "results.json").read_bytes())
    settings = result["settings"]
    assert result["provenance"]["method_version"] == "explicit-marked-history-lognormal-posterior/1"
    assert result["provenance"]["input_sha256"] == sha256(_SOURCE.read_bytes()).hexdigest()
    assert result["provenance"]["settings_sha256"] == sha256(_SETTINGS.read_bytes()).hexdigest()
    assert settings["declared_year_count"] == settings["informative_year_count"] == 7
    assert settings["precision_status"] == "not_assessed"
    assert json.loads(settings["reporting"]) == json.loads(_SETTINGS.read_bytes())["reporting"]
    assert json.loads(settings["marked_periods"]) == json.loads(_SOURCE.read_bytes())["periods"]
    ledger = json.loads(settings["likelihood_ledger_at_posterior_mean_coordinate"])
    assert [row["source_id"] for row in ledger] == ["gage-A", "gage-B", "ledger-1"]
    mean = result["parameters"][0]["mean"]
    assert mean == settings["likelihood_ledger_coordinate"]
    assert isclose(ledger[-1]["log_value"], log(_period(mean)), rel_tol=0, abs_tol=1e-12)
    # Integrate over the one unknown coordinate independently of the sampler.
    mass = quad(_density, -10, 10, epsabs=1e-22)[0]
    expected_mu = quad(lambda mu: mu * _density(mu), -10, 10, epsabs=1e-22)[0] / mass
    expected_aep = quad(lambda mu: _NORMAL.cdf(mu) * _density(mu), -10, 10, epsabs=1e-22)[0] / mass
    expected_q = quad(lambda mu: 10 * exp(mu + _NORMAL.inv_cdf(0.99)) * _density(mu), -10, 10, epsabs=1e-22)[0] / mass
    (aep,) = (r for r in result["results"] if r["meaning"] == "expected_annual_exceedance_probability")
    (quantile,) = (
        r for r in result["results"] if r["meaning"] == "posterior_mean_quantile" and r["input_probability"] == 0.99
    )
    assert isclose(mean, expected_mu, abs_tol=0.02)
    assert isclose(aep["value"], expected_aep, abs_tol=0.01)
    assert isclose(quantile["value"], expected_q, rel_tol=0.025)

    snapshot = output / "source-exposure.json"
    config = output / "source-settings.json"
    assert snapshot.read_bytes() == _SOURCE.read_bytes()
    assert config.read_bytes() == _SETTINGS.read_bytes()
    replay = tmp_path / "replay"
    assert _fit(snapshot, config, replay) == 0
    assert {p.name: p.read_bytes() for p in output.iterdir()} == {p.name: p.read_bytes() for p in replay.iterdir()}


def test_disjoint_periods_and_skipped_annual_years() -> None:
    data = json.loads(_SOURCE.read_bytes())
    other = dict(
        data["periods"][0],
        id="ledger-2",
        start_year=1980,
        end_year=1981,
        eligible_years=[1980, 1981],
        dated=[],
        undated=[{"id": "old", "value": "27.5"}],
        count_only=0,
    )
    data["periods"].append(other)
    data["annual"].append(dict(data["annual"][0], id="missing", year=2002, kind="missing", value=None))
    raw = json.dumps(data).encode()
    source = parse_marked_source(raw, sha256(raw).hexdigest(), json.loads(_SETTINGS.read_bytes())["reporting"])
    assert (source.declared_year_count, source.informative_year_count) == (10, 9)
    assert source.term_identities == ("gage-A", "gage-B", "missing", "ledger-1", "ledger-2")
    assert source.undated == (("peak-B", 15), ("peak-C", 30), ("old", 27.5))


@pytest.mark.parametrize(
    ("old", "new"),
    [
        ('"year": 2000', '"year": 1994'),
        ('"year": 1991', '"year": null'),
        ('"peak-C"', '"dated-A"'),
        ('"peak-C"', '"gage-A"'),
        ('"30.00"', '"15.00"'),
        ('"30.00"', '"14"'),
        ('"15.00"', '"10"'),
        ('"peak-C"', '"peak-C", "year": 1993'),
        ('"count_only": 1', '"count_only": false'),
        ('"count_at_or_below": 1', '"count_at_or_below": 0'),
        ("[1990, 1992, 1993, 1994]", "[1990, 1991, 1993, 1994]"),
        ('"plotting": null', '"plotting": {}'),
        ('"threshold": "10.00"', '"threshold": "10.00", "threshold": "12"'),
        ("complete_above_constant_measured_threshold", "partial_detection"),
    ],
)
def test_source_boundary(old: str, new: str) -> None:
    original = _SOURCE.read_bytes()
    raw = original.replace(old.encode(), new.encode())
    assert raw != original
    with pytest.raises((ValueError, TypeError)):
        parse_marked_source(raw, sha256(raw).hexdigest(), json.loads(_SETTINGS.read_bytes())["reporting"])


@pytest.mark.parametrize(
    "case",
    ["sha", "law", "units", "timing", "zero", "sum", "missing", "null_with_fixed_prior", "rating", "plot", "legacy"],
)
def test_cli_refuses_unadmitted_settings(case: str, tmp_path: Path) -> None:
    settings = json.loads(_SETTINGS.read_bytes())
    law = settings["reporting"]
    overrides = {
        "law": {"law": "largest_only"},
        "units": {"discharge_unit": "ft3/s"},
        "timing": {"year_definition": "water year"},
        "zero": {"undated": "0", "count_only": "0.75"},
        "sum": {"dated": "0.4"},
    }
    if case in overrides:
        law.update(overrides[case])
    elif case == "missing":
        del settings["reporting"]
    elif case == "null_with_fixed_prior":
        settings["fixed_log_sd"] = None
    elif case == "sha":
        settings["source_sha256"] = "a" * 64
    elif case == "rating":
        settings["rating"] = {}
    elif case == "legacy":
        settings = json.loads((_EXAMPLES / "classified-exposure-settings.json").read_bytes())
        settings["source_sha256"] = sha256(_SOURCE.read_bytes()).hexdigest()
    config = tmp_path / "settings.json"
    config.write_text(json.dumps(settings), encoding="utf-8")
    output = tmp_path / "out"
    with pytest.raises(SystemExit) as exc:
        _fit(_SOURCE, config, output, *(["--frequency-report"] if case == "plot" else []))
    assert exc.value.code == 2
    assert not output.exists()


def _marked_reference(predictive: float) -> tuple[float, tuple[float, ...], tuple[float, ...]]:
    """Direct integration over the prior, independent of the sampler and likelihood code."""
    cells = 141
    dx = 18 / cells
    points = tuple(-9 + (i + 0.5) * dx for i in range(cells))
    nodes = tuple((x, dx * _NORMAL.pdf(x)) for x in points)
    rows: list[tuple[float, float, tuple[float, ...]]] = []
    for u, wu in nodes:
        for v, wv in nodes:
            # Whiten the synthetic supplied prior. Its covariance is also the proposal covariance.
            mu = 0.8 * u
            eta = 0.12 * u + sqrt(0.16 - 0.12**2) * v
            sd = exp(eta)
            density = prod(_NORMAL.pdf((log(q / 10) - mu) / sd) / (q * sd) for q in (8, 12, 15, 20, 30))
            aep = _NORMAL.cdf(mu / sd)
            likelihood = (24 / 64) * density * aep * _NORMAL.cdf(-mu / sd)
            cdf = _NORMAL.cdf((log(predictive / 10) - mu) / sd)
            rows.append((wu * wv, likelihood, (mu, eta, mu**2, eta**2, mu * eta, aep, 10 * exp(mu), cdf)))
    z = fsum(w * ll for w, ll, _ in rows)
    means = tuple(fsum(w * ll * values[i] for w, ll, values in rows) / z for i in range(8))
    variances = tuple(
        fsum(w * (ll / z) ** 2 * (values[i] - mean) ** 2 for w, ll, values in rows) for i, mean in enumerate(means)
    )
    return z, means, variances


def test_estimated_scale_reference_ledger_and_replay(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    out = tmp_path / "estimated"
    assert _fit(_SOURCE, _ESTIMATED, out) == 0
    assert "estimated-log-SD" in capsys.readouterr().out
    report = json.loads((out / "results.json").read_bytes())
    config = json.loads(_ESTIMATED.read_bytes())
    provenance = report["provenance"]
    assert provenance["method_version"] == "explicit-marked-history-estimated-scale-lognormal-posterior/1"
    assert provenance["input_sha256"] == sha256(_SOURCE.read_bytes()).hexdigest()
    assert provenance["settings_sha256"] == sha256(_ESTIMATED.read_bytes()).hexdigest()
    settings = report["settings"]
    assert settings["fixed_log_sd"] is None
    assert settings["declared_year_count"] == settings["informative_year_count"] == 7
    assert settings["precision_status"] == "not_assessed"
    assert json.loads(settings["marked_periods"]) == json.loads(_SOURCE.read_bytes())["periods"]
    assert json.loads(settings["reporting"]) == config["reporting"]
    assert json.loads(settings["likelihood_ledger_coordinate_names"]) == config["prior"]["coordinates"]
    mu, eta = (param["mean"] for param in report["parameters"])
    assert json.loads(settings["likelihood_ledger_coordinate"]) == [mu, eta]
    ledger = json.loads(settings["likelihood_ledger_at_posterior_mean_coordinate"])
    assert [r["source_id"] for r in ledger] == ["gage-A", "gage-B", "ledger-1"]
    law = NormalDist(mu, exp(eta))
    period = (24 / 64) * prod(law.pdf(log(q / 10)) / q for q in (15, 20, 30)) * law.cdf(0) * (1 - law.cdf(0))
    assert isclose(ledger[-1]["log_value"], log(period), rel_tol=0, abs_tol=1e-12)
    cov = json.loads(settings["posterior_coordinate_covariance"])
    points = report["results"]
    (aep,) = (r["value"] for r in points if r["meaning"] == "expected_annual_exceedance_probability")
    means = {r["input_probability"]: r["value"] for r in points if r["meaning"] == "posterior_mean_quantile"}
    assert set(means) == {0.2, 0.5}
    assert any("upper design-flood mean diverges" in w for w in report["warnings"])
    assert any("raw predictive discharge moments diverge" in w for w in report["warnings"])
    (q90,) = (
        r["value"] for r in points if r["meaning"] == "posterior_predictive_quantile" and r["input_probability"] == 0.9
    )
    # Check a predictive quantile on the probability scale by integrating its CDF.
    z, expected, coefficients = _marked_reference(q90)
    assert isclose(z, 2.75965851e-10, rel_tol=1e-7)
    actual = (mu, eta, cov[0][0] + mu * mu, cov[1][1] + eta * eta, cov[0][1] + mu * eta, aep, means[0.5], 0.9)
    for value, reference, coefficient in zip(actual, expected, coefficients, strict=True):
        assert isclose(value, reference, rel_tol=0, abs_tol=6 * sqrt(coefficient / settings["sampling_draw_count"]))

    source = out / "source-exposure.json"
    snapshot = out / "source-settings.json"
    assert source.read_bytes() == _SOURCE.read_bytes()
    assert snapshot.read_bytes() == _ESTIMATED.read_bytes()
    replay = tmp_path / "replay"
    assert _fit(source, snapshot, replay) == 0
    assert {f.name: f.read_bytes() for f in out.iterdir()} == {f.name: f.read_bytes() for f in replay.iterdir()}


@pytest.mark.parametrize("case", ["prior", "proposal", "singular", "units", "reporting", "rating", "precision", "plot"])
def test_estimated_scale_rejects_unadmitted_requests(tmp_path: Path, case: str) -> None:
    config = json.loads(_ESTIMATED.read_bytes())
    if case in ("prior", "proposal"):
        config[case]["coordinates"].reverse()
    elif case == "singular":
        config["prior"]["covariance"] = [[1, 1], [1, 1]]
    elif case == "units":
        config["reporting"]["discharge_unit"] = "L/s"
    elif case == "reporting":
        config["reporting"]["undated"] = None
    elif case == "rating":
        config["rating"] = {}
    elif case == "precision":
        config["precision"] = {"mode": "approximate_mcse"}
    path = tmp_path / "settings.json"
    path.write_text(json.dumps(config), encoding="utf-8")
    dest = tmp_path / "out"
    with pytest.raises(SystemExit) as error:
        _fit(_SOURCE, path, dest, *(["--frequency-report"] if case == "plot" else []))
    assert error.value.code == 2
    assert not dest.exists()


def _scaled_model(*, litres: bool, change_reporting: bool) -> ClassifiedExposureLognormalPosterior:
    source = json.loads(_SOURCE.read_bytes())
    reporting = json.loads(_ESTIMATED.read_bytes())["reporting"]
    if change_reporting:
        reporting.update(dated="0.50", undated="0.25")
    if litres:
        source["discharge_unit"] = reporting["discharge_unit"] = "L/s"
        source["threshold"] = "10000"
        period = source["periods"][0]
        for row in (*source["annual"], *period["dated"], *period["undated"]):
            row["value"] = str(float(row["value"]) * 1000)
    raw = json.dumps(source).encode()
    evidence = parse_marked_source(raw, sha256(raw).hexdigest(), reporting).evidence
    return ClassifiedExposureLognormalPosterior(
        evidence=evidence,
        reference_discharge=10000 if litres else 10,
        fixed_log_sd=None,
        prior=JointGaussianPrior(
            coordinates=(MEAN_COORDINATE, LOG_SD_COORDINATE),
            means=(0.0, 0.0),
            covariance=((0.64, 0.096), (0.096, 0.16)),
            source="synthetic correlated supplied prior",
            mode=LegacyPriorMode.SUPPLIED,
        ),
    )


def test_marked_unit_jacobian_and_reporting_constant() -> None:
    model = _scaled_model(litres=False, change_reporting=False)
    metric = _scaled_model(litres=True, change_reporting=False)
    changed = _scaled_model(litres=False, change_reporting=True)
    for values in ((-0.5, -0.3), (0.2, 0.4)):
        base = model.log_likelihood(values)
        # Five measured densities transform. The two threshold counts retain their probabilities.
        assert isclose(metric.log_likelihood(values) - base, -5 * log(1000), abs_tol=1e-12, rel_tol=0)
        # Twice the dated mark probability and half each of two undated probabilities.
        assert isclose(changed.log_likelihood(values) - base, log(0.5), abs_tol=1e-12, rel_tol=0)


def test_marked_source_scale_fit_inspection_and_replay(tmp_path: Path) -> None:
    data = json.loads(_SOURCE.read_bytes())
    data.update(source_discharge_unit="L/s", threshold="10000")
    period = data["periods"][0]
    peaks = (*data["annual"], *period["dated"], *period["undated"])
    for row, value in zip(peaks, ("8000", "12000", "20000", "15000", "30000"), strict=True):
        row["value"] = value
    source = tmp_path / "litres.json"
    source.write_bytes(json.dumps(data).encode())
    digest = sha256(source.read_bytes()).hexdigest()
    inspected = inspect_source(source.read_bytes())
    assert inspected["source_discharge_unit"] == "L/s"
    assert inspected["discharge_unit"] == "m3/s"
    assert cast(list[dict[str, object]], inspected["periods"])[0]["threshold"] == 10
    config = json.loads(_SETTINGS.read_bytes())
    config["source_sha256"] = digest
    options = tmp_path / "settings.json"
    options.write_bytes(json.dumps(config).encode())
    canonical, converted, replay = tmp_path / "canonical", tmp_path / "converted", tmp_path / "replay"
    assert _fit(_SOURCE, _SETTINGS, canonical) == 0
    assert main(["validate", "--ams", str(source), "--settings", str(options)]) == 0
    assert _fit(source, options, converted) == 0
    actual = json.loads((converted / "results.json").read_bytes())
    expected = json.loads((canonical / "results.json").read_bytes())
    for field in ("parameters", "results", "diagnostics"):
        assert actual[field] == expected[field]
    settings = actual["settings"]
    assert settings["source_sha256"] == actual["provenance"]["input_sha256"] == digest
    assert settings["source_discharge_unit"] == "L/s"
    assert settings["discharge_unit"] == "m3/s"
    assert float(settings["historical_threshold"]) == 10
    assert json.loads(settings["reporting"]) == config["reporting"]
    ledger = json.loads(settings["marked_periods"])[0]
    assert [float(row["value"]) for row in ledger["dated"]] == [20]
    assert [float(row["value"]) for row in ledger["undated"]] == [15, 30]
    for key in ("eligible_years", "count_at_or_below", "count_only"):
        assert ledger[key] == period[key]
    snapshot, saved = converted / "source-exposure.json", converted / "source-settings.json"
    assert snapshot.read_bytes() == source.read_bytes()
    assert saved.read_bytes() == options.read_bytes()
    assert _fit(snapshot, saved, replay) == 0
    assert {p.name: p.read_bytes() for p in converted.iterdir()} == {p.name: p.read_bytes() for p in replay.iterdir()}


def test_marked_reverse_scale_and_reporting_law_units() -> None:
    data = json.loads(_SOURCE.read_bytes())
    data.update(source_discharge_unit="m³/s", discharge_unit="L/s")
    data["periods"][0]["undated"][0]["value"] = "15.000000000000000000000000000001"
    raw = json.dumps(data).encode()
    digest = sha256(raw).hexdigest()
    law = json.loads(_SETTINGS.read_bytes())["reporting"]
    with pytest.raises(ValueError, match="matching discharge units"):
        parse_marked_source(raw, digest, law)
    law["discharge_unit"] = "L/s"
    source = parse_marked_source(raw, digest, law)
    assert source.undated == (("peak-B", 15000), ("peak-C", 30000))
    assert source.evidence.marked_periods[0].threshold == 10000
    assert source.evidence.marked_periods[0].dated == ((1991, 20000),)
    assert (
        json.loads(source.report_fields["marked_periods"])[0]["undated"][0]["value"]
        == "15000.000000000000000000000000001"
    )


@pytest.mark.parametrize("unit", [None, "", "m", "mm", "AEP", "ML/s"])
def test_marked_refuses_invalid_source_scale(unit: object) -> None:
    data = json.loads(_SOURCE.read_bytes())
    data["source_discharge_unit"] = unit
    with pytest.raises(ValueError, match=r"source text|Unsupported discharge unit"):
        inspect_source(json.dumps(data).encode())
