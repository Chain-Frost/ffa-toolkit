"""Fixed-scale LN binding with explicit independent historical reporting marks."""

import json
from hashlib import sha256
from math import exp, isclose, log, prod
from pathlib import Path
from statistics import NormalDist

import pytest
from scipy.integrate import quad

from ffa_methods.cli import main
from ffa_methods.marked_history import parse_marked_source

_EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"
_SOURCE = _EXAMPLES / "marked-history.json"
_SETTINGS = _EXAMPLES / "marked-history-settings.json"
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
    "case", ["sha", "law", "units", "timing", "zero", "sum", "missing", "estimated", "rating", "plot", "legacy"]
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
    elif case == "estimated":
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
