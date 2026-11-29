"""Installed fixed-shape schema and exact-only numerical/report identity."""

import csv
import json
from hashlib import sha256
from math import isclose, log
from pathlib import Path
from typing import cast

import pytest

from ffa_methods.bayesian_workflow import _fixed_shape_model  # pyright: ignore[reportPrivateUsage]
from ffa_methods.cli import main
from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes

EXAMPLES = Path(__file__).resolve().parents[1] / "docs" / "examples"
AMS = EXAMPLES / "bayesian-fixed-shape-ams.csv"
KINDS = ("gev-fixed", "gev-estimated", "lp3-fixed", "lp3-estimated")


@pytest.mark.parametrize("kind", KINDS)
def test_fixed_shape_frequency_report(tmp_path: Path, kind: str) -> None:
    settings = EXAMPLES / f"bayesian-fixed-shape-{kind}.json"
    plain, plotted = tmp_path / "plain", tmp_path / "plotted"
    args = ["fit", "--ams", str(AMS), "--settings", str(settings), "--output"]
    assert main([*args, str(plain)]) == 0
    assert main([*args, str(plotted), "--frequency-report"]) == 0
    for path in plain.iterdir():
        assert path.read_bytes() == (plotted / path.name).read_bytes()
    doc = cast(dict[str, object], json.loads((plotted / "results.json").read_bytes()))
    provenance = cast(dict[str, object], doc["provenance"])
    assert provenance["input_sha256"] == sha256(AMS.read_bytes()).hexdigest()
    assert provenance["settings_sha256"] == sha256(settings.read_bytes()).hexdigest()
    assert (plotted / "source-ams.csv").read_bytes() == AMS.read_bytes()
    assert (plotted / "source-settings.json").read_bytes() == settings.read_bytes()
    canonical = cast(list[dict[str, object]], doc["results"])
    with (plotted / "frequency-coordinates.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert [int(row["year"]) for row in rows[:3]] == [2002, 2000, 2001]
    means = [float(row["F"]) for row in rows if row["meaning"] == ResultMeaning.POSTERIOR_MEAN_QUANTILE.value]
    assert means == ([0.2] if kind == "lp3-estimated" else [0.2, 0.9])
    svg = (plotted / "frequency.svg").read_text(encoding="utf-8")
    html = (plotted / "report.html").read_text(encoding="utf-8")
    assert svg.strip() in html
    assert svg.count('data-interval="posterior_quantile"') == 2
    assert ("fixed log-scale=" if kind.endswith("fixed") else "estimated log-scale") in svg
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
    assert ("UNDEFINED posterior mean quantile" in html) == (kind == "lp3-estimated")


@pytest.mark.parametrize(
    ("kind", "changes", "match"),
    [
        ("gev-fixed", {"fixed_shape": -1}, "EVT xi"),
        ("lp3-fixed", {"fixed_shape": 1e-6}, "skew"),
        ("lp3-estimated", {"reference_discharge": None}, "reference discharge"),
        ("gev-estimated", {"reference_discharge": 1}, "no log reference"),
        ("gev-fixed", {"precision": {"mode": "audit"}}, "not_assessed"),
        ("lp3-fixed", {"fixed_log_scale": None}, "ordered free"),
        ("gev-fixed", {"source_classification": "native"}, "explicit source"),
    ],
)
def test_fixed_shape_settings_refuse(kind: str, changes: dict[str, object], match: str) -> None:
    config = cast(dict[str, object], json.loads((EXAMPLES / f"bayesian-fixed-shape-{kind}.json").read_bytes()))
    config.update(changes)
    with pytest.raises(ValueError, match=match):
        calculate_from_bytes(AMS.read_bytes(), json.dumps(config).encode())


def test_fixed_shape_classified_plot_refused(tmp_path: Path) -> None:
    config = cast(dict[str, object], json.loads((EXAMPLES / "bayesian-fixed-shape-gev-fixed.json").read_bytes()))
    config["source_format"] = "classified_systematic_csv"
    settings = tmp_path / "settings.json"
    settings.write_text(json.dumps(config), encoding="utf-8")
    output = tmp_path / "refused"
    with pytest.raises(SystemExit) as exc:
        main(
            [
                "fit",
                "--ams",
                str(EXAMPLES / "bayesian-additional-ams.csv"),
                "--settings",
                str(settings),
                "--output",
                str(output),
                "--frequency-report",
            ]
        )
    assert exc.value.code == 2
    assert not output.exists()


@pytest.mark.parametrize("kind", KINDS)
def test_fixed_shape_settings_unit_and_reference_transforms(kind: str) -> None:
    config = cast(dict[str, object], json.loads((EXAMPLES / f"bayesian-fixed-shape-{kind}.json").read_bytes()))
    model = _fixed_shape_model(AMS.read_bytes(), config)
    original = model.prior.means
    factor = 1000.0
    converted = b"Year,AMS\n2000,3200\n2001,3200\n2002,3500\n"
    config["discharge_unit"] = "L/s"
    prior = cast(dict[str, object], config["prior"])
    if kind.startswith("gev"):
        transformed = (original[0] * factor, *(eta + log(factor) for eta in original[1:]))
        scales = (factor,) if len(original) == 1 else (factor, 1.0)
        covariance = model.prior.covariance
        prior["covariance"] = [
            [covariance[i][j] * scales[i] * scales[j] for j in range(len(original))]
            for i in range(len(original))
        ]
        if len(original) == 1:
            config["fixed_log_scale"] = log(factor)
        prior_jacobian = log(factor)
    else:
        config["reference_discharge"] = 4000.0
        transformed = (original[0] - log(2.0), *original[1:])
        prior_jacobian = 0.0
    prior["means"] = list(transformed)
    updated = _fixed_shape_model(converted, config)
    assert isclose(
        updated.log_likelihood(transformed) + 3 * log(factor),
        model.log_likelihood(original),
        rel_tol=0,
        abs_tol=2e-12,
    )
    assert isclose(
        updated.prior.logpdf(transformed) + prior_jacobian, model.prior.logpdf(original), rel_tol=0, abs_tol=2e-12
    )
