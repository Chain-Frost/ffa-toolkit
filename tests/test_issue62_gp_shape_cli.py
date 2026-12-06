"""Binding and replay regressions for existing GP estimated-shape posteriors.

These tests compare the installed-workflow contract to direct model execution;
the independent mathematical oracle remains in test_issue62_gp_bounded_shape.
"""

import csv
import json
from dataclasses import replace
from hashlib import sha256
from html import escape
from math import ceil, isclose, isfinite, log10
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.bayesian_outputs import ProbabilityOutputs, probability_outputs, quantile_outputs
from ffa_methods.cli import main
from ffa_methods.contracts import AnnualObservation, ExposureKind, ObservationKind, ObservationSeries
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.family_posterior import PosteriorFamily
from ffa_methods.frequency_quantiles import BAYESIAN_SERIES, POSTERIOR_LIMIT, bayesian_quantile_rows
from ffa_methods.importance_sampling import ExplicitSamplingControls
from ffa_methods.lognormal_posterior import SOURCE_CLASSIFICATION
from ffa_methods.reporting import report_document
from ffa_methods.shape_posterior import (
    GP_FIXED_LOCATION_LATENT,
    GP_FREE_LOCATION_LATENT,
    BoundedShapePrior,
    ClassifiedFixedLocationGPShapePosterior,
    ClassifiedFreeLocationGPShapePosterior,
    execute_shape_posterior,
)
from ffa_methods.wp06_report_bridge import wp06_output_analysis_result

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
PRIOR_SOURCE = "original illustrative correlated Gaussian latent prior; not a native default"
SAMPLING = ExplicitSamplingControls(
    draw_count=1600, random_seed=87, minimum_effective_size=200, maximum_single_weight=0.04
)
Model = ClassifiedFixedLocationGPShapePosterior | ClassifiedFreeLocationGPShapePosterior


def _example(free: bool) -> tuple[bytes, bytes]:
    location = "free" if free else "fixed"
    stem = f"bayesian-gp-{location}-location-estimated-shape"
    return (EXAMPLES / f"{stem}-ams.csv").read_bytes(), (EXAMPLES / f"{stem}-settings.json").read_bytes()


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


def _direct_model(free: bool, raw: bytes) -> Model:
    tied = (_row(2000, ObservationKind.EXACT, value=3.2), _row(2001, ObservationKind.EXACT, value=3.2))
    if free:
        rows = (
            *tied,
            _row(2002, ObservationKind.LEFT_CENSORED, upper=3.8),
            _row(2003, ObservationKind.RIGHT_CENSORED, lower=2.8),
            _row(2004, ObservationKind.INTERVAL_CENSORED, lower=2.7, upper=4.1),
            _row(2005, ObservationKind.MISSING),
            _row(2006, ObservationKind.EXCLUDED, value=0.5),
        )
        return ClassifiedFreeLocationGPShapePosterior(
            family=PosteriorFamily.GP,
            series=ObservationSeries(discharge_unit="m3/s", year_definition="synthetic calendar year", annual=rows),
            source="synthetic classified annual maxima for free-location estimated-shape GP",
            source_sha256=sha256(raw).hexdigest(),
            source_classification=SOURCE_CLASSIFICATION,
            reference_discharge=None,
            prior=BoundedShapePrior(
                coordinates=GP_FREE_LOCATION_LATENT,
                means=(1.0296194171811581, 0.6931471805599453, -0.7),
                lower_factor=((0.16, 0.0, 0.0), (0.03, 0.16, 0.0), (0.1, -0.2, 0.8)),
                bounds=(-0.4, 1.2),
                source=PRIOR_SOURCE,
            ),
        )
    rows = (*tied, _row(2002, ObservationKind.EXACT, value=3.8), _row(2003, ObservationKind.EXACT, value=4.1))
    return ClassifiedFixedLocationGPShapePosterior(
        family=PosteriorFamily.GP,
        series=ObservationSeries(discharge_unit="m3/s", year_definition="synthetic calendar year", annual=rows),
        source="synthetic exact annual maxima for fixed-location estimated-shape GP",
        source_sha256=sha256(raw).hexdigest(),
        source_classification=SOURCE_CLASSIFICATION,
        reference_discharge=None,
        fixed_location=2.0,
        prior=BoundedShapePrior(
            coordinates=GP_FIXED_LOCATION_LATENT,
            means=(0.6931471805599453, 0.4),
            lower_factor=((0.16, 0.0), (0.1, 0.8)),
            bounds=(-0.4, 0.6),
            source=PRIOR_SOURCE,
        ),
    )


@pytest.mark.parametrize("free", [False, True])
def test_estimated_shape_gp_binding_and_replay(free: bool, tmp_path: Path) -> None:
    raw, settings = _example(free)
    model = _direct_model(free, raw)
    direct = execute_shape_posterior(model, gamma=1.0, sampling=SAMPLING, settings_sha256=sha256(settings).hexdigest())
    design = quantile_outputs(direct.particles, 0.9, model.kernel, interval_mass=0.9, direct_upper_tail=True)
    interior = probability_outputs(direct.particles, 4.0, model.kernel, interval_mass=0.9)
    probabilities = (
        (interior,)
        if free
        else (
            ProbabilityOutputs(
                discharge=2.0,
                expected_non_exceedance=0.0,
                expected_aep=1.0,
                return_period=1.0,
                return_period_limits=(1.0, 1.0),
                interval_mass=0.9,
                zero_survival_weight=0.0,
            ),
            interior,
        )
    )
    expected = wp06_output_analysis_result(
        provenance=direct.particles.provenance,
        parameters=direct.moments.parameters,
        discharge_unit="m3/s",
        quantiles=(design,),
        probabilities=probabilities,
    )
    result, effective = calculate_from_bytes(raw, settings)
    assert result.provenance == expected.provenance
    assert result.parameters == expected.parameters
    assert result.parameters[-1].coordinate == "gp.shape_xi"
    assert result.values == expected.values
    assert result.undefined_quantile_means_at == ()
    assert model.predictive_moment_exists(1) == (not free)
    assert not model.predictive_moment_exists(2)
    if free:
        assert any("raw posterior predictive mean and variance diverge" in w for w in result.warnings)
    else:
        assert any("raw posterior predictive variance diverges" in w for w in result.warnings)
    assert design.mean_of_quantiles is not None
    assert design.mean_log10_quantile is not None
    assert effective["fixed_location"] == (None if free else 2.0)
    assert effective["precision_status"] == "not_assessed"
    assert effective["low_discharge_warning_threshold_source"] == "explicit"
    advisory = next(w for w in result.warnings if "exact annual observations below" in w)
    assert "2 exact annual observations" in advisory
    assert "year 2000, year 2001" in advisory
    assert "year 2006" not in advisory

    document = report_document(result, settings=effective)
    assert document["method_qualification"] == "not_established_by_formatter"
    assert document["legacy_comparison_status"] == "not_established_by_formatter"
    assert all(row["precision_state"] == "not_assessed" for row in cast(list[dict[str, object]], document["results"]))
    ams, config = tmp_path / "ams.csv", tmp_path / "settings.json"
    ams.write_bytes(raw)
    config.write_bytes(settings)
    args = ["fit", "--ams", str(ams), "--settings", str(config), "--output"]
    first, second = tmp_path / "first", tmp_path / "second"
    assert main([*args, str(first)]) == 0
    assert main([*args, str(second)]) == 0
    assert json.loads((first / "results.json").read_text(encoding="utf-8")) == document
    assert (first / "source-ams.csv").read_bytes() == raw
    assert (first / "source-settings.json").read_bytes() == settings
    assert {p.name for p in first.iterdir()} == {
        "results.json",
        "results.csv",
        "report.txt",
        "source-ams.csv",
        "source-settings.json",
    }
    for path in first.iterdir():
        assert path.read_bytes() == (second / path.name).read_bytes()

    if free:
        refused = tmp_path / "refused"
        with pytest.raises(SystemExit) as exc:
            main([*args, str(refused), "--frequency-report"])
        assert exc.value.code == 2
        assert not refused.exists()


@pytest.mark.parametrize("free", [False, True])
def test_gp_shape_exact_frequency_report(free: bool, tmp_path: Path) -> None:
    raw, settings = _example(False)
    if free:
        _, free_settings = _example(True)
        config = cast(dict[str, object], json.loads(free_settings))
        config.update(
            source_format="year_ams_csv",
            source="synthetic exact annual maxima for free-location estimated-shape GP",
        )
        settings = json.dumps(config).encode()
    source, config_path = tmp_path / "ams.csv", tmp_path / "settings.json"
    source.write_bytes(raw)
    config_path.write_bytes(settings)
    args = ["fit", "--ams", str(source), "--settings", str(config_path), "--output"]
    plain, plotted = tmp_path / "plain", tmp_path / "plotted"
    assert main([*args, str(plain)]) == 0
    assert main([*args, str(plotted), "--frequency-report"]) == 0
    assert {p.name for p in plotted.iterdir()} - {p.name for p in plain.iterdir()} == {
        "frequency.svg",
        "frequency-coordinates.csv",
        "report.html",
    }
    for path in plain.iterdir():
        assert path.read_bytes() == (plotted / path.name).read_bytes()
    assert (plotted / "source-ams.csv").read_bytes() == raw
    assert (plotted / "source-settings.json").read_bytes() == settings

    result, recorded = calculate_from_bytes(raw, settings)
    doc = report_document(result, settings=recorded)
    assert json.loads((plotted / "results.json").read_bytes()) == doc
    canonical = cast(list[dict[str, object]], doc["results"])
    assert result.undefined_quantile_means_at == ()
    assert all(row["precision_state"] == "not_assessed" for row in canonical)
    if not free:
        structural = {row["meaning"]: row["value"] for row in canonical if row["input_discharge"] == 2.0}
        assert structural["expected_non_exceedance_probability"] == 0.0
        assert structural["expected_annual_exceedance_probability"] == 1.0
        assert structural["return_period_from_expected_aep"] == 1.0

    with (plotted / "frequency-coordinates.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    svg = (plotted / "frequency.svg").read_text(encoding="utf-8")
    html = (plotted / "report.html").read_text(encoding="utf-8")
    observed, model = rows[:4], rows[4:]
    assert [int(row["year"]) for row in observed] == [2003, 2002, 2000, 2001]
    assert [int(row["source_index"]) for row in observed] == [4, 3, 1, 2]
    assert [float(row["discharge"]) for row in observed] == [4.1, 3.8, 3.2, 3.2]
    assert [int(row["descending_rank"]) for row in observed] == [1, 2, 3, 4]
    for row, aep in zip(observed, (1 / 7, 8 / 21, 13 / 21, 6 / 7), strict=True):
        assert isclose(float(row["AEP"]), aep, rel_tol=1e-15)
        assert isclose(float(row["F"]), 1 - aep, rel_tol=1e-15)

    meanings = {meaning.value for meaning in (*BAYESIAN_SERIES, POSTERIOR_LIMIT)}
    indices = [i for i, point in enumerate(canonical, start=1) if point["meaning"] in meanings]
    assert len(model) == len(indices) == 6
    assert [int(row["result_row"]) for row in model] == indices
    for row in model:
        point = canonical[int(row["result_row"]) - 1]
        assert row["meaning"] == point["meaning"]
        assert isfinite(float(row["discharge"]))
        assert float(row["discharge"]) == point["value"]
        assert float(row["F"]) == point["input_non_exceedance_probability"] == 0.9
        assert float(row["AEP"]) == point["input_annual_exceedance_probability"]
        assert row["precision_state"] == point["precision_state"] == "not_assessed"
        assert f'data-result-row="{row["result_row"]}"' in svg
        if row["meaning"] == POSTERIOR_LIMIT.value:
            assert float(row["reported_probability_level"]) == point["reported_probability_level"] == 0.9
            assert row["probability_limit_side"] == point["probability_limit_side"]
            assert row["probability_limit_construction"] == point["probability_limit_construction"]

    decades = max(1, ceil(-log10(min(float(row["AEP"]) for row in rows))))
    high = max(float(row["discharge"]) for row in rows)
    for row in rows:
        assert row["unit"] == "m3/s"
        x = 110 + 850 * (-log10(float(row["AEP"])) / decades)
        y = 445 - 390 * float(row["discharge"]) / high
        assert isclose(float(row["svg_x"]), x, rel_tol=0.0, abs_tol=1e-10)
        assert isclose(float(row["svg_y"]), y, rel_tol=0.0, abs_tol=1e-10)
        assert f'cx="{row["svg_x"]}" cy="{row["svg_y"]}"' in svg

    location = "estimated log-location" if free else "fixed location=2.0 m3/s"
    assert f"GP annual maxima (not POT), {location}, estimated log-scale and bounded EVT xi" in svg
    assert svg.count('data-interval="posterior_quantile"') == 1
    assert "Pointwise posterior quantile interval (mass=0.9)" in svg
    assert "Posterior mean quantiles are defined at every requested probability" in svg
    assert "All plotted numerical precision states are unassessed" in svg
    assert svg.strip() in html
    assert escape((plain / "report.txt").read_text(encoding="utf-8")) in html
    assert "not predictive intervals" in html
    for label in (
        "At expected parameters",
        "Mean of posterior quantiles",
        "Median of posterior quantiles",
        "Posterior predictive quantile",
        "Pointwise posterior quantile limit",
    ):
        assert f"<td>{label}</td>" in html
    warning = (
        "raw posterior predictive mean and variance diverge" if free else "raw posterior predictive variance diverges"
    )
    assert warning in html

    wrong = replace(result, provenance=replace(result.provenance, method_version="wrong/1"))
    with pytest.raises(ValueError, match="plot"):
        bayesian_quantile_rows(wrong, settings=recorded, unit="m3/s", numerical_rows=canonical)
    for change in (
        {"fixed_location": 2.0 if free else None},
        {"fixed_location": True},
        {"source_format": "classified_systematic_csv"},
        {"estimator": "gp_free_location_annual_maxima_bayesian"},
    ):
        with pytest.raises(ValueError, match="plot"):
            bayesian_quantile_rows(result, settings={**recorded, **change}, unit="m3/s", numerical_rows=canonical)


@pytest.mark.parametrize("case", ["classified", "incomplete", "missing", "zero", "no-quantiles", "location"])
def test_gp_shape_plot_refuses_before_sampling(
    case: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    raw, settings = _example(case == "classified")
    config = cast(dict[str, object], json.loads(settings))
    if case == "incomplete":
        raw = raw.replace(b"2002,3.8\n", b"")
    elif case == "missing":
        raw = raw.replace(b"2002,3.8", b"2002,")
    elif case == "zero":
        raw = raw.replace(b"2002,3.8", b"2002,0")
    elif case == "no-quantiles":
        cast(dict[str, object], config["outputs"])["non_exceedance_probabilities"] = []
    elif case == "location":
        config["fixed_location"] = None

    def unexpected(*_args: object, **_kwargs: object) -> None:
        pytest.fail("unsupported GP plot reached Bayesian dispatch")

    monkeypatch.setattr("ffa_methods.deterministic_workflow.calculate_bayesian", unexpected)
    source, config_path, target = tmp_path / "ams.csv", tmp_path / "settings.json", tmp_path / "refused"
    source.write_bytes(raw)
    config_path.write_text(json.dumps(config), encoding="utf-8")
    args = ["fit", "--ams", str(source), "--settings", str(config_path), "--output", str(target)]
    with pytest.raises(SystemExit) as exc:
        main([*args, "--frequency-report"])
    assert exc.value.code == 2
    assert not target.exists()
    message = {
        "classified": "requires exact systematic Year,AMS CSV",
        "incomplete": "requires consecutive systematic years",
        "missing": "requires exact positive systematic annual maxima",
        "zero": "requires exact positive systematic annual maxima",
        "no-quantiles": "requires requested quantiles",
        "location": "requires matching estimator",
    }[case]
    assert message in capsys.readouterr().err


@pytest.mark.parametrize("free", [False, True])
@pytest.mark.parametrize(
    "override",
    [
        {"fixed_shape": 0.2},
        {"reference_discharge": 1.0},
        {"precision": {"mode": "fixed_budget"}},
        {"proposal": {"law": "scaled_prior_innovations", "gamma": 0.7}},
        {"source_format": "historical_grouped_csv"},
        {"estimator": "gev_bayesian"},
        {"estimator": "lp3_bayesian"},
        {"estimator": "gp_free_location_annual_maxima_bayesian"},
        {"fixed_log_sd": 0.2},
        {"fixed_location": True},
        {"fixed_location": -1.0},
    ],
)
def test_gp_shape_rejects_unadmitted_fields(free: bool, override: dict[str, object]) -> None:
    raw, settings = _example(free)
    config = cast(dict[str, object], json.loads(settings))
    config.update(override)
    with pytest.raises((ValueError, TypeError)):
        calculate_from_bytes(raw, json.dumps(config).encode())


@pytest.mark.parametrize("free", [False, True])
def test_gp_shape_requires_its_explicit_schema_and_location(free: bool) -> None:
    raw, settings = _example(free)
    config = cast(dict[str, object], json.loads(settings))
    del config["fixed_location"]
    with pytest.raises(ValueError, match=r"missing=.*fixed_location"):
        calculate_from_bytes(raw, json.dumps(config).encode())

    config["schema_version"] = "ffa-bounded-shape-bayesian/1"
    with pytest.raises(ValueError, match="expected gev_bayesian or lp3_bayesian"):
        calculate_from_bytes(raw, json.dumps(config).encode())


@pytest.mark.parametrize("free", [False, True])
def test_gp_shape_rejects_raw_predictive_moment_requests(free: bool) -> None:
    raw, settings = _example(free)
    config = cast(dict[str, object], json.loads(settings))
    outputs = cast(dict[str, object], config["outputs"])
    outputs["predictive_raw_moment_orders"] = [1, 2]
    with pytest.raises(ValueError, match=r"unknown=.*predictive_raw_moment_orders"):
        calculate_from_bytes(raw, json.dumps(config).encode())


@pytest.mark.parametrize("free", [False, True])
def test_gp_shape_rejects_prior_and_location_errors(free: bool) -> None:
    raw, settings = _example(free)
    config = cast(dict[str, object], json.loads(settings))
    prior = cast(dict[str, object], config["prior"])
    for override in (
        {"source": ""},
        {"shape_bounds": [-1, 0.6]},
        {"shape_bounds": [0.6, -0.4]},
        {"coordinates": ["gp.logit_shape_fraction", "gp.log_scale"]},
        {"lower_factor": [[0, 0], [0, 1]]},
    ):
        with pytest.raises((ValueError, TypeError)):
            calculate_from_bytes(raw, json.dumps({**config, "prior": {**prior, **override}}).encode())
    with pytest.raises((ValueError, TypeError)):
        calculate_from_bytes(raw, json.dumps({**config, "fixed_location": 2.0 if free else None}).encode())
    if not free:
        with pytest.raises(ValueError, match="strictly above"):
            calculate_from_bytes(raw, json.dumps({**config, "fixed_location": 3.2}).encode())


@pytest.mark.parametrize("free", [False, True])
def test_gp_shape_also_admits_other_systematic_source_format(free: bool) -> None:
    _, settings = _example(free)
    config = cast(dict[str, object], json.loads(settings))
    raw, _ = _example(not free)
    config["source_format"] = "year_ams_csv" if free else "classified_systematic_csv"
    result, _ = calculate_from_bytes(raw, json.dumps(config).encode())
    assert result.provenance.input_sha256 == sha256(raw).hexdigest()
    assert result.parameters[-1].coordinate == "gp.shape_xi"
    assert result.values


def test_fixed_location_shape_rejects_censor_upper_endpoint() -> None:
    raw, _ = _example(True)
    _, settings = _example(False)
    config = cast(dict[str, object], json.loads(settings))
    config["source_format"] = "classified_systematic_csv"
    bad = raw.replace(b"left_censored,,,3.8", b"left_censored,,,2.0")
    with pytest.raises(ValueError, match="positive mass above"):
        calculate_from_bytes(bad, json.dumps(config).encode())
