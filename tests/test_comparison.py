"""Comparison identity, provenance and refusal checks using actual fit outputs."""

import json
from hashlib import sha256
from pathlib import Path
from typing import cast

import pytest

from ffa_toolkit import deterministic_workflow
from ffa_toolkit.comparison import compare_reports, render_comparison
from ffa_toolkit.estimators.parametric_bootstrap import (
    BootstrapAttempt,
    BootstrapEndpoint,
    BootstrapResult,
    BootstrapSettings,
)
from ffa_toolkit.reporting import report_document, write_report_bundle
from tests.report_fixtures import EXAMPLES, fit_report_example

_Record = dict[str, object]


def _fit(stem: str, source: str = "ordinary") -> _Record:
    result, settings, _ = fit_report_example(f"{source}-ams.csv", f"{stem}.json")
    return report_document(result, settings=settings)


def _write(directory: Path, data: _Record) -> Path:
    directory.mkdir()
    path = directory / "results.json"
    path.write_text(json.dumps(data), encoding="utf-8")
    return path


def _rows(data: _Record, key: str = "results") -> list[_Record]:
    return cast(list[_Record], data[key])


def test_ordinary_distributions_align_by_exact_probability(tmp_path: Path) -> None:
    gumbel = _fit("ordinary-settings")
    ln = _fit("ordinary-ln2-settings")
    lp3 = _fit("ordinary-lp3-settings")
    first, second = _rows(gumbel)
    third, fourth = _rows(ln)
    _rows(ln).reverse()
    _rows(lp3).pop()
    paths = [_write(tmp_path / "gumbel", gumbel), _write(tmp_path / "ln", ln), _write(tmp_path / "lp3", lp3)]
    report = compare_reports([paths[0].parent, *paths[1:]])
    a, b = _rows(report, "rows")
    assert a["match"] == "complete"
    assert b["match"] == "partial"
    assert a["values"] == [first["value"], third["value"], _rows(lp3)[0]["value"]]
    assert b["values"] == [second["value"], fourth["value"], None]
    assert b["differences_from_first"] == [0.0, cast(float, fourth["value"]) - cast(float, second["value"]), None]
    assert report["input_sha256"] == sha256((EXAMPLES / "ordinary-ams.csv").read_bytes()).hexdigest()
    for metadata, path in zip(_rows(report, "reports"), paths, strict=True):
        assert metadata["report_sha256"] == sha256(path.read_bytes()).hexdigest()
    assert _rows(report, "reports")[1]["provenance"] == ln["provenance"]
    assert [fit["family"] for fit in _rows(report, "reports")] == ["gumbel", "ln", "lp3"]
    text = render_comparison(report)
    assert "lognormal_lmoments" in text
    assert "AEP 10%" in text
    assert "partial" in text
    assert json.loads(json.dumps(report, allow_nan=False)) == report


def test_flat_prior_intervals_and_undefined_means(tmp_path: Path) -> None:
    reports = [
        _write(tmp_path / mode, _fit(f"bayesian-flat-{mode}", "bayesian-flat")) for mode in ("fixed", "estimated")
    ]
    rows = _rows(compare_reports(reports), "rows")
    means = [x for x in rows if x["meaning"] == "posterior_mean_quantile"]
    assert len(means) == 3
    assert all(x["match"] == "unmatched" and x["differences_from_first"] == [0, None] for x in means)
    limits = [x for x in rows if x["meaning"] == "quantile_analytic_probability_limit"]
    assert len(limits) == 12
    assert all(x["match"] == "unmatched" for x in limits)
    assert {x["probability_limit_side"] for x in limits} == {"lower", "upper"}
    expected = [x for x in rows if x["meaning"] == "expected_annual_exceedance_probability"]
    assert [x["input_discharge"] for x in expected] == [1, 2]
    assert all(x["precision_states"] == ["not_assessed", "not_assessed"] for x in expected)


@pytest.mark.parametrize(
    ("section", "key", "value"),
    [
        ("settings", "year_definition", "different"),
        ("settings", "discharge_unit", "cfs"),
        ("settings", "schema_version", "unknown"),
        ("settings", "schema_version", "ffa-shared-rating-lognormal-bayesian/1"),
        ("settings", "schema_version", "ffa-gev-fixed-h/1"),
        ("settings", "estimator", "gumbel_unsupported_lmoments"),
        ("settings", "family", "gp"),
        ("provenance", "method_id", "lh-moments-gev"),
        ("provenance", "input_sha256", "a" * 64),
        ("provenance", "settings_sha256", None),
        ("result", "value", True),
        ("result", "value", float("nan")),
        ("result", "input_annual_exceedance_probability", 0.75),
        ("result", "unit", "years"),
        ("result", "meaning", "bogus"),
        ("result", "reported_probability_level", 0.95),
        ("result", "precision_state", "approximate_mcse"),
    ],
)
def test_incompatible_or_invalid_reports_refused(tmp_path: Path, section: str, key: str, value: object) -> None:
    data = _fit("ordinary-settings")
    good = _write(tmp_path / "original", data)
    item = _rows(data)[0] if section == "result" else cast(_Record, data[section])
    item[key] = value
    other = _write(tmp_path / "other", data)
    with pytest.raises((ValueError, TypeError)):
        compare_reports([good, other])


def test_missing_or_ambiguous_results_refused(tmp_path: Path) -> None:
    document = _fit("ordinary-settings")
    good = _write(tmp_path / "original", document)
    with pytest.raises(ValueError, match="at least two"):
        compare_reports([good])
    _rows(document).append(_rows(document)[0])
    with pytest.raises(ValueError, match="duplicate result"):
        compare_reports([good, _write(tmp_path / "duplicated", document)])
    document["results"] = []
    with pytest.raises(ValueError, match="nonempty"):
        compare_reports([good, _write(tmp_path / "empty", document)])
    bad = tmp_path / "malformed.json"
    bad.write_bytes(b'{"results": [], "results": []}')
    with pytest.raises(ValueError, match="duplicate report key"):
        compare_reports([good, bad])


@pytest.mark.parametrize("state", [None, "fully_qualified", "approximate_mcse"])
def test_invalid_precision_rejected(tmp_path: Path, state: str | None) -> None:
    report = _fit("bayesian-flat-fixed", "bayesian-flat")
    good = _write(tmp_path / "original", report)
    quantile = next(row for row in _rows(report) if row["meaning"] == "posterior_median_quantile")
    if state is None:
        del quantile["precision_state"]
    else:
        quantile["precision_state"] = state
        if state == "approximate_mcse":
            quantile["approximate_mcse"] = 1
    with pytest.raises(ValueError, match=r"precision|MCSE"):
        compare_reports([good, _write(tmp_path / "invalid", report)])


def _bundle(directory: Path, stem: str) -> None:
    result, settings, source_inputs = fit_report_example("ordinary-ams.csv", f"{stem}.json")
    write_report_bundle(result, directory, settings=settings, source_inputs=source_inputs)


def test_directory_comparison_checks_distinct_settings_snapshots_and_format(tmp_path: Path) -> None:
    first, second = tmp_path / "gumbel", tmp_path / "lp3"
    _bundle(first, "ordinary-settings")
    _bundle(second, "ordinary-lp3-settings")
    report = compare_reports([first, second, first / "results.json"])
    metadata = _rows(report, "reports")
    assert [row["snapshot_status"] for row in metadata] == ["verified", "verified", "unverified"]
    assert [row["family"] for row in metadata] == ["gumbel", "lp3", "gumbel"]
    assert all(row["match"] == "complete" for row in _rows(report, "rows"))
    text = render_comparison(report)
    assert text.count("snapshots verified") == 2
    assert text.count("snapshots unverified") == 1
    (second / "source-ams.csv").unlink()
    report = compare_reports([first, second])
    assert _rows(report, "reports")[1]["snapshot_status"] == "unverified"


@pytest.mark.parametrize("filename", ["source-ams.csv", "source-settings.json"])
def test_changed_directory_snapshot_is_refused(tmp_path: Path, filename: str) -> None:
    first, second = tmp_path / "gumbel", tmp_path / "lp3"
    _bundle(first, "ordinary-settings")
    _bundle(second, "ordinary-lp3-settings")
    path = second / filename
    path.write_bytes(path.read_bytes() + b" ")
    with pytest.raises(ValueError, match=rf"{filename} does not match the report SHA-256"):
        compare_reports([first, second])


def test_matching_settings_digest_cannot_validate_contradictory_snapshot(tmp_path: Path) -> None:
    first, second = tmp_path / "gumbel", tmp_path / "lp3"
    _bundle(first, "ordinary-settings")
    _bundle(second, "ordinary-lp3-settings")
    raw = (first / "source-settings.json").read_bytes()
    (second / "source-settings.json").write_bytes(raw)
    file = second / "results.json"
    doc = json.loads(file.read_bytes())
    doc["provenance"]["settings_sha256"] = sha256(raw).hexdigest()
    file.write_text(json.dumps(doc), encoding="utf-8")
    with pytest.raises(ValueError, match="settings snapshot workflow, estimator or family conflicts"):
        compare_reports([first, second])


def _comparison_bootstrap(*_args: object, settings: BootstrapSettings, **_kwargs: object) -> BootstrapResult:
    # Comparison tests run the real point fit and report settings assembly. The installed
    # selected-H smoke checks exercise real bootstrap refits, endpoints, and refusal.
    return BootstrapResult(
        endpoints=((BootstrapEndpoint(20.0, 19.0, 21.0), BootstrapEndpoint(25.0, 24.0, 26.0)),),
        failures=(),
        attempts=(BootstrapAttempt(0),) * settings.replications,
    )


@pytest.mark.parametrize(
    ("stem", "changes"),
    [
        ("bayesian-fixed", {"sampling_seed": 999999, "prior_means": "[999]", "proposal_gamma": 9.9}),
        ("selected-h", {"bootstrap_seed": "999999"}),
    ],
)
def test_verified_inputs_do_not_excuse_changed_run_controls(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, stem: str, changes: _Record
) -> None:
    if stem == "selected-h":
        monkeypatch.setattr(deterministic_workflow, "parametric_bootstrap", _comparison_bootstrap)
        raw = (EXAMPLES / "selected-h-ams.csv").read_bytes()
        config = (EXAMPLES / "selected-h-settings.json").read_bytes()
        result, settings = deterministic_workflow.calculate_from_bytes(raw, config)
    else:
        result, settings, (raw, config) = fit_report_example(f"{stem}-ams.csv", f"{stem}-settings.json")
    directory = tmp_path / stem
    write_report_bundle(result, directory, settings=settings, source_inputs=(raw, config))
    file = directory / "results.json"
    report = compare_reports([directory, file])
    assert [row["snapshot_status"] for row in _rows(report, "reports")] == ["verified", "unverified"]
    original = file.read_bytes()
    for field, value in changes.items():
        report = json.loads(original)
        report["settings"][field] = value
        file.write_text(json.dumps(report), encoding="utf-8")
        with pytest.raises(ValueError, match=field):
            compare_reports([directory, file])
    for key in ("bootstrap", "sampling", "prior", "proposal"):
        saved = json.loads(config)
        if key not in saved:
            continue
        del saved[key]
        changed = json.dumps(saved).encode()
        (directory / "source-settings.json").write_bytes(changed)
        report = json.loads(original)
        report["provenance"]["settings_sha256"] = sha256(changed).hexdigest()
        file.write_text(json.dumps(report), encoding="utf-8")
        with pytest.raises(ValueError, match=key):
            compare_reports([directory, file])
