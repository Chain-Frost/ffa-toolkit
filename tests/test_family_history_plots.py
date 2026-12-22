"""Synthetic threshold examples with estimated-scale GEV, LP3, GP and Gumbel posterior reports."""

import csv
import json
from fractions import Fraction
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.bayesian_workflow import calculate_bayesian
from ffa_methods.cli import main
from ffa_methods.reporting import write_report_bundle

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"
SOURCES = {"single": "classified-exposure.json", "multiple": "classified-multiple-thresholds.json"}
# Within-band ranks with the independently audited 1/5 single threshold and
# 3/10 then 13/20 cumulative threshold probabilities in the ten-year examples.
EXPECTED = {
    "single": [(1991, "3/55"), (2000, "8/55"), (2001, "7/20"), (2002, "3/5"), (2003, "17/20")],
    "multiple": [
        (1991, "9/160"),
        (1994, "3/20"),
        (2000, "39/160"),
        (1995, "87/220"),
        (2001, "61/110"),
        (2002, "33/40"),
    ],
}


def _csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def _verify_peaks(folder: Path, kind: str, observed: list[dict[str, str]], svg: str) -> None:
    positions = _csv(folder / "exposure-positions.csv")
    assert len(positions) == len(observed) == svg.count('data-series="observed"')
    for row, position, (year, probability) in zip(observed, positions, EXPECTED[kind], strict=True):
        aep = Fraction(probability)
        assert position["year"] == row["year"] == str(year)
        assert position["source_id"] == ("historical" if year < 2000 else "gauged") + f"-{year}"
        assert position["source_index"] == row["source_index"]
        assert position["stratum_rank"] == row["stratum_rank"]
        assert Fraction(int(position["AEP_numerator"]), int(position["AEP_denominator"])) == aep
        assert float(row["AEP"]) == float(aep)
        assert float(row["F"]) == float(1 - aep)
        assert float(row["discharge"]) == float(position["original_decimal_discharge"])
        assert f'cx="{row["svg_x"]}" cy="{row["svg_y"]}"' in svg


@pytest.mark.parametrize("kind", ["single", "multiple"])
@pytest.mark.parametrize("family", ["gev", "lp3", "gp", "gumbel"])
def test_historical_family_report_preserves_numerical_outputs(tmp_path: Path, family: str, kind: str) -> None:
    source = EXAMPLES / SOURCES[kind]
    config = EXAMPLES / f"classified-history-{family}-{kind}.json"
    if family in ("gp", "gumbel") and kind == "single":
        config = EXAMPLES / f"classified-exposure-{family}-settings.json"
    args = ["fit", "--ams", str(source), "--settings", str(config), "--output"]
    plain, plot = tmp_path / "plain", tmp_path / "plot"
    assert main([*args, str(plain)]) == 0
    assert main([*args, str(plot), "--frequency-report"]) == 0
    for file in plain.iterdir():
        assert file.read_bytes() == (plot / file.name).read_bytes()
    assert (plot / "source-exposure.json").read_bytes() == source.read_bytes()
    assert (plot / "source-settings.json").read_bytes() == config.read_bytes()
    svg = (plot / "frequency.svg").read_text(encoding="utf-8")
    html = (plot / "report.html").read_text(encoding="utf-8")
    labels = {
        "gev": "GEV Bayesian fit, fixed EVT xi=0.12",
        "lp3": "Log-Pearson III Bayesian fit, fixed log-flow skew=0.2",
        "gp": "GP Bayesian annual maxima (not POT), fixed location=1.0, EVT xi=0.2",
        "gumbel": "Gumbel Bayesian fit, estimated location and log-scale",
    }
    assert labels[family] in svg
    assert f"Observed {kind}-threshold positions" in svg
    assert "10 declared years" in html
    assert ("Historical threshold risk sets" in html) == (kind == "multiple")
    coordinates = _csv(plot / "frequency-coordinates.csv")
    _verify_peaks(plot, kind, [row for row in coordinates if row["series"] == "observed"], svg)
    _verify_quantiles(plot, family, kind, [row for row in coordinates if row["series"] != "observed"])


def _verify_quantiles(plot: Path, family: str, kind: str, rows: list[dict[str, str]]) -> None:
    document = cast(dict[str, object], json.loads((plot / "results.json").read_bytes()))
    canonical = cast(list[dict[str, object]], document["results"])
    assert len(rows) == (11 if family == "lp3" else 12)
    for row in rows:
        record = canonical[int(row["result_row"]) - 1]
        assert row["meaning"] == record["meaning"]
        assert float(row["discharge"]) == record["value"]
        assert float(row["AEP"]) == record["input_annual_exceedance_probability"]
        assert row["precision_state"] == record["precision_state"] == "not_assessed"
    means = [float(row["F"]) for row in rows if row["meaning"] == "posterior_mean_quantile"]
    upper = 0.99 if family in ("gumbel", "gp") and kind == "single" else 0.9
    assert means == ([0.5] if family == "lp3" else [0.5, upper])


def test_family_history_refuses_mislabelling_and_stale_plot_declarations(tmp_path: Path) -> None:
    source = (EXAMPLES / SOURCES["single"]).read_bytes()
    raw = (EXAMPLES / "classified-history-gev-single.json").read_bytes()
    result, settings = calculate_bayesian(source, raw, json.loads(raw))
    for i, mismatch in enumerate(
        (
            {"estimator": "classified_exposure_lp3_bayesian"},
            {"fixed_log_scale": 0.0},
            {"multiple_threshold_plot_admitted": True},
            {"systematic_censor_rank_plot_admitted": True},
        )
    ):
        destination = tmp_path / str(i)
        with pytest.raises(ValueError, match="historical"):
            write_report_bundle(
                result,
                destination,
                settings={**settings, **mismatch},
                source_inputs=(source, raw),
                frequency_report=True,
            )
        assert not destination.exists()


def test_family_history_requires_historical_threshold_declaration(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    source = EXAMPLES / "classified-exposure-gev.json"
    settings = EXAMPLES / "classified-exposure-gev-settings.json"
    destination = tmp_path / "refused"
    with pytest.raises(SystemExit) as exc:
        main(
            [
                "fit",
                "--ams",
                str(source),
                "--settings",
                str(settings),
                "--output",
                str(destination),
                "--frequency-report",
            ]
        )
    assert exc.value.code == 2
    assert "matching known-year historical threshold declaration" in capsys.readouterr().err
    assert not destination.exists()
