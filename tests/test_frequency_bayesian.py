"""Exact-record Bayesian static presentation: no new inference or precision claim."""

import csv
import json
from dataclasses import replace
from math import isclose
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.cli import main
from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.frequency_quantiles import BAYESIAN_SERIES, POSTERIOR_LIMIT, bayesian_quantile_rows
from ffa_methods.reporting import report_document

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"


def _settings() -> bytes:
    return (EXAMPLES / "bayesian-fixed-settings.json").read_bytes()


def _ams() -> bytes:
    return (EXAMPLES / "bayesian-fixed-ams.csv").read_bytes()


def _result_rows(document: dict[str, object]) -> list[dict[str, object]]:
    return cast(list[dict[str, object]], document["results"])


@pytest.mark.parametrize("probabilities", [(0.9,), (0.5, 0.9, 0.99)])
def test_bayesian_quantile_plot_keeps_report_identity(tmp_path: Path, probabilities: tuple[float, ...]) -> None:
    ams = EXAMPLES / "bayesian-fixed-ams.csv"
    settings = tmp_path / "settings.json"
    config = cast(dict[str, object], json.loads(_settings()))
    if probabilities != (0.9,):
        outputs = cast(dict[str, object], config["outputs"])
        outputs["non_exceedance_probabilities"] = list(probabilities)
        config["precision"] = {"mode": "not_assessed"}
        cast(dict[str, object], config["sampling"]).update(
            draw_count=72, minimum_effective_size=2, maximum_single_weight=0.7
        )
    settings.write_text(json.dumps(config), encoding="utf-8")
    plain, plotted = tmp_path / "plain", tmp_path / "plotted"
    args = ["fit", "--ams", str(ams), "--settings", str(settings), "--output"]
    assert main([*args, str(plain)]) == 0
    assert main([*args, str(plotted), "--frequency-report"]) == 0
    for path in plain.iterdir():
        assert path.read_bytes() == (plotted / path.name).read_bytes()
    document = cast(dict[str, object], json.loads((plotted / "results.json").read_text(encoding="utf-8")))
    canonical = _result_rows(document)
    recorded = cast(dict[str, object], document["settings"])
    assert "outputs" not in recorded
    assert recorded["non_exceedance_probabilities"] == json.dumps(probabilities, separators=(",", ":"))
    assert recorded["interval_mass"] == 0.8
    with (plotted / "frequency-coordinates.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 3 + 6 * len(probabilities)
    for row, aep in zip(rows[:3], (3 / 16, 1 / 2, 13 / 16), strict=True):
        assert isclose(float(row["AEP"]), aep, rel_tol=1e-15)
    assert [int(row["year"]) for row in rows[:3]] == [2003, 2002, 2001]
    svg = (plotted / "frequency.svg").read_text(encoding="utf-8")
    html = (plotted / "report.html").read_text(encoding="utf-8")
    model = rows[3:]
    assert {row["meaning"] for row in model} == {meaning.value for meaning in (*BAYESIAN_SERIES, POSTERIOR_LIMIT)}
    for row in model:
        source = canonical[int(row["result_row"]) - 1]
        assert row["meaning"] == source["meaning"]
        assert float(row["discharge"]) == source["value"]
        assert float(row["F"]) == source["input_non_exceedance_probability"]
        assert float(row["AEP"]) == source["input_annual_exceedance_probability"]
        assert row["unit"] == source["unit"]
        assert row["precision_state"] == source["precision_state"] == "not_assessed"
        assert f'data-result-row="{row["result_row"]}"' in svg
        assert f'cx="{row["svg_x"]}" cy="{row["svg_y"]}"' in svg
        if row["meaning"] == POSTERIOR_LIMIT.value:
            assert float(row["reported_probability_level"]) == source["reported_probability_level"] == 0.8
            assert row["probability_limit_side"] == source["probability_limit_side"]
            assert row["probability_limit_construction"] == source["probability_limit_construction"]
    assert svg.strip() in html
    assert svg.count('data-interval="posterior_quantile"') == len(probabilities)
    assert "not predictive intervals" in html


def test_bayesian_series_contract_rejects_bad_rows() -> None:
    config = cast(dict[str, object], json.loads(_settings()))
    config["precision"] = {"mode": "not_assessed"}
    cast(dict[str, object], config["sampling"]).update(
        draw_count=72, minimum_effective_size=2, maximum_single_weight=0.7
    )
    result, settings = calculate_from_bytes(_ams(), json.dumps(config).encode("utf-8"))
    canonical = _result_rows(report_document(result, settings=settings))
    rows = bayesian_quantile_rows(result, settings=settings, unit="m3/s", numerical_rows=canonical)
    assert len(rows) == 6
    altered = [dict(row) for row in canonical]
    altered[rows[0].index - 1]["value"] = -100.0
    with pytest.raises(ValueError, match="canonical numerical report row"):
        bayesian_quantile_rows(result, settings=settings, unit="m3/s", numerical_rows=altered)
    with pytest.raises(ValueError, match="exact systematic"):
        bayesian_quantile_rows(
            result,
            settings={**settings, "source_format": "classified_systematic_csv"},
            unit="m3/s",
            numerical_rows=canonical,
        )
    incomplete = replace(result, values=tuple(p for p in result.values if p.probability_limit_side != "upper"))
    with pytest.raises(ValueError, match="incomplete or duplicate"):
        bayesian_quantile_rows(
            incomplete,
            settings=settings,
            unit="m3/s",
            numerical_rows=_result_rows(report_document(incomplete, settings=settings)),
        )
    without_precision = [dict(row) for row in canonical]
    without_precision[rows[0].index - 1].pop("precision_state")
    with pytest.raises(ValueError, match="canonical per-result numerical precision state"):
        bayesian_quantile_rows(result, settings=settings, unit="m3/s", numerical_rows=without_precision)
    with pytest.raises(ValueError, match="complete canonical rows and matching omitted means"):
        bayesian_quantile_rows(result, settings=settings, unit="m3/s", numerical_rows=canonical[:-1])

    two_lower_limits = replace(
        result,
        values=tuple(
            replace(point, probability_limit_side="lower") if point.probability_limit_side == "upper" else point
            for point in result.values
        ),
    )
    with pytest.raises(ValueError, match="lower/upper posterior quantile interval pair"):
        bayesian_quantile_rows(
            two_lower_limits,
            settings=settings,
            unit="m3/s",
            numerical_rows=_result_rows(report_document(two_lower_limits, settings=settings)),
        )


def test_estimated_scale_retains_only_defined_means(tmp_path: Path) -> None:
    config = cast(dict[str, object], json.loads((EXAMPLES / "bayesian-estimated-settings.json").read_bytes()))
    cast(dict[str, object], config["sampling"]).update(
        draw_count=72, minimum_effective_size=2, maximum_single_weight=0.7
    )
    settings = tmp_path / "estimated.json"
    settings.write_text(json.dumps(config), encoding="utf-8")
    target = tmp_path / "plotted"
    plain = tmp_path / "plain"
    args = ["fit", "--ams", str(EXAMPLES / "bayesian-fixed-ams.csv"), "--settings", str(settings), "--output"]
    assert main([*args, str(target), "--frequency-report"]) == 0
    assert main([*args, str(plain)]) == 0
    for path in plain.iterdir():
        assert path.read_bytes() == (target / path.name).read_bytes()
    with (target / "frequency-coordinates.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    means = [row for row in rows if row["meaning"] == ResultMeaning.POSTERIOR_MEAN_QUANTILE.value]
    assert [float(row["F"]) for row in means] == [0.1, 0.5]
    assert sum(row["meaning"] == POSTERIOR_LIMIT.value for row in rows) == 6
    assert "UNDEFINED posterior mean quantile" in (target / "report.html").read_text(encoding="utf-8")


@pytest.mark.parametrize("family", ["gev", "lp3"])
def test_bounded_shape_frequency_rows(tmp_path: Path, family: str) -> None:
    target = tmp_path / "plot"
    ams = EXAMPLES / "ordinary-ams.csv"
    config = cast(dict[str, object], json.loads((EXAMPLES / f"bayesian-{family}-plot.json").read_bytes()))
    # Presentation checks need real report rows, not a statistical precision campaign.
    cast(dict[str, object], config["sampling"]).update(
        draw_count=72, minimum_effective_size=2, maximum_single_weight=0.7
    )
    if family == "gev":
        # A signed lower-tail estimate must stay visible on the detached SVG.
        ams = tmp_path / "small.csv"
        ams.write_bytes(b"Year,AMS\n2000,0.01\n2001,0.02\n2002,0.03\n")
        cast(dict[str, object], config["prior"])["means"] = [0.1, 0, 0]
    settings = tmp_path / f"{family}.json"
    settings.write_text(json.dumps(config), encoding="utf-8")
    args = ["fit", "--ams", str(ams), "--settings", str(settings), "--output"]
    assert main([*args, str(target), "--frequency-report"]) == 0
    doc = cast(dict[str, object], json.loads((target / "results.json").read_bytes()))
    recorded = cast(dict[str, object], doc["settings"])
    assert recorded["outputs"] == json.dumps(
        config["outputs"], sort_keys=True, ensure_ascii=True, allow_nan=False, separators=(",", ":")
    )
    coordinates = [p["coordinate"] for p in cast(list[dict[str, object]], doc["parameters"])]
    diagnostics = cast(list[dict[str, object]], doc["diagnostics"])
    assert [d["name"] for d in diagnostics] == [
        "log_evidence_estimate",
        "importance_effective_sample_size",
        "importance_largest_weight",
        *(f"covariance_{name}_{other}" for i, name in enumerate(coordinates) for other in coordinates[i:]),
    ]
    with (target / "frequency-coordinates.csv").open(encoding="utf-8", newline="") as stream:
        rows = [row for row in csv.DictReader(stream) if row["series"] != "observed"]
    means = [float(row["F"]) for row in rows if row["meaning"] == ResultMeaning.POSTERIOR_MEAN_QUANTILE.value]
    assert means == ([0.2, 0.9] if family == "gev" else [0.2])
    assert sum(row["meaning"] == POSTERIOR_LIMIT.value for row in rows) == 4
    assert any(float(row["discharge"]) < 0 for row in rows) == (family == "gev")
    assert ("Negative model discharges are nonphysical" in (target / "frequency.svg").read_text(encoding="utf-8")) == (
        family == "gev"
    )
    canonical = _result_rows(doc)
    for row in rows:
        point = canonical[int(row["result_row"]) - 1]
        assert row["meaning"] == point["meaning"]
        assert float(row["discharge"]) == point["value"]
        assert float(row["F"]) == point["input_non_exceedance_probability"]
        assert row["precision_state"] == point["precision_state"] == "not_assessed"


@pytest.mark.parametrize("kind", ["gumbel", "gp"])
def test_additional_family_frequency_rows(tmp_path: Path, kind: str) -> None:
    ams = tmp_path / "ams.csv"
    ams.write_bytes(b"Year,AMS\n2000,3.2\n2001,3.2\n2002,3.5\n")
    config = cast(dict[str, object], json.loads((EXAMPLES / f"bayesian-{kind}-settings.json").read_bytes()))
    config.update(source_format="year_ams_csv", source="synthetic exact annual maxima for presentation only")
    # Same small presentation-only draw controls as the existing additional-family report regression.
    cast(dict[str, object], config["sampling"]).update(
        draw_count=72, minimum_effective_size=2, maximum_single_weight=0.7
    )
    cast(dict[str, object], config["outputs"])["non_exceedance_probabilities"] = [0.2, 0.9]
    settings = tmp_path / "settings.json"
    settings.write_text(json.dumps(config), encoding="utf-8")
    plain, plotted = tmp_path / "plain", tmp_path / "plotted"
    args = ["fit", "--ams", str(ams), "--settings", str(settings), "--output"]
    assert main([*args, str(plain)]) == 0
    assert main([*args, str(plotted), "--frequency-report"]) == 0
    for path in plain.iterdir():
        assert path.read_bytes() == (plotted / path.name).read_bytes()
    canonical = _result_rows(cast(dict[str, object], json.loads((plotted / "results.json").read_bytes())))
    with (plotted / "frequency-coordinates.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 15
    assert [int(row["year"]) for row in rows[:3]] == [2002, 2000, 2001]
    svg = (plotted / "frequency.svg").read_text(encoding="utf-8")
    html = (plotted / "report.html").read_text(encoding="utf-8")
    assert ("Gumbel Bayesian fit" if kind == "gumbel" else "GP Bayesian annual maxima (not POT)") in svg
    assert svg.strip() in html
    assert svg.count('data-interval="posterior_quantile"') == 2
    for row in rows[3:]:
        point = canonical[int(row["result_row"]) - 1]
        assert row["meaning"] == point["meaning"]
        assert float(row["discharge"]) == point["value"]
        assert float(row["F"]) == point["input_non_exceedance_probability"]
        assert float(row["AEP"]) == point["input_annual_exceedance_probability"]
        assert row["unit"] == point["unit"]
        assert row["precision_state"] == point["precision_state"] == "not_assessed"
        assert f'data-result-row="{row["result_row"]}"' in svg
        assert f'cx="{row["svg_x"]}" cy="{row["svg_y"]}"' in svg
        if row["meaning"] == POSTERIOR_LIMIT.value:
            assert float(row["reported_probability_level"]) == point["reported_probability_level"] == 0.9
            assert row["probability_limit_side"] == point["probability_limit_side"]
            assert row["probability_limit_construction"] == point["probability_limit_construction"]


@pytest.mark.parametrize("kind", ["gumbel", "gp"])
def test_additional_family_plot_refuses_classified_records(tmp_path: Path, kind: str) -> None:
    config = cast(dict[str, object], json.loads((EXAMPLES / f"bayesian-{kind}-settings.json").read_bytes()))
    cast(dict[str, object], config["sampling"]).update(
        draw_count=72, minimum_effective_size=2, maximum_single_weight=0.7
    )
    cast(dict[str, object], config["outputs"])["non_exceedance_probabilities"] = [0.9]
    settings = tmp_path / "settings.json"
    settings.write_text(json.dumps(config), encoding="utf-8")
    destination = tmp_path / "refused"
    with pytest.raises(SystemExit) as exc:
        main(
            [
                "fit",
                "--ams",
                str(EXAMPLES / "bayesian-additional-ams.csv"),
                "--settings",
                str(settings),
                "--output",
                str(destination),
                "--frequency-report",
            ]
        )
    assert exc.value.code == 2
    assert not destination.exists()
