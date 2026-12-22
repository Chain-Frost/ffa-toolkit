"""Count-only historical exceedances contribute to both risk and rank denominators."""

import csv
import json
from hashlib import sha256
from math import isclose, log10
from pathlib import Path

import pytest

from ffa_methods.cli import main
from ffa_methods.exposure_inputs import parse_exposure_source

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"


def _source(*, method: bool = True, count: int = 1) -> bytes:
    source = json.loads((EXAMPLES / "classified-exposure.json").read_bytes())
    source["groups"][0].update(count_at_or_below=2 - count, count_above=count)
    if method:
        source["plotting"]["method"] = "historical_count_rank_bounds"
    return json.dumps(source).encode()


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def test_historical_rank_bounds(tmp_path: Path) -> None:
    raw = _source()
    path = tmp_path / "data.json"
    path.write_bytes(raw)
    settings = json.loads((EXAMPLES / "classified-exposure-settings.json").read_bytes())
    settings["source_sha256"] = sha256(raw).hexdigest()
    config = tmp_path / "settings.json"
    config.write_text(json.dumps(settings), encoding="utf-8")
    plain, plot = tmp_path / "plain", tmp_path / "plot"
    for folder in plain, plot:
        args = ["fit", "--ams", str(path), "--settings", str(config), "--output", str(folder)]
        assert main(args + (["--frequency-report"] if folder == plot else [])) == 0
    for file in plain.iterdir():
        assert file.read_bytes() == (plot / file.name).read_bytes()
    ranges = _rows(plot / "historical-rank-bounds.csv")
    # Three exceedances among ten years. Insert the unknown peak before, between or after 15 and 13.
    assert [(r["year"], r["rank_min"], r["rank_max"], r["AEP_min"], r["AEP_max"]) for r in ranges] == [
        ("1991", "1", "2", "9/160", "3/20"),
        ("2000", "2", "3", "3/20", "39/160"),
    ]
    for field, aep in (("svg_x_at_AEP_min", 9 / 160), ("svg_x_at_AEP_max", 3 / 20)):
        assert isclose(float(ranges[0][field]), 110 - 425 * log10(aep), abs_tol=1e-10, rel_tol=0)
    exact = _rows(plot / "exposure-positions.csv")
    assert [(r["year"], r["AEP_numerator"], r["AEP_denominator"]) for r in exact] == [
        ("2001", "69", "160"),
        ("2002", "13", "20"),
        ("2003", "139", "160"),
    ]
    assert [r["year"] for r in _rows(plot / "frequency-coordinates.csv") if r["series"] == "observed"] == [
        "2001",
        "2002",
        "2003",
    ]
    assert (plot / "frequency.svg").read_text(encoding="utf-8").count('data-series="historical-rank-bound"') == 2
    assert "2 measured and 1 count-only" in (plot / "report.html").read_text(encoding="utf-8")


@pytest.mark.parametrize("raw", [_source(method=False), _source(count=0), _source().replace(b'"10.00"', b'"11.00"', 1)])
def test_incomplete_or_undeclared_positions_fail(raw: bytes) -> None:
    with pytest.raises(ValueError, match=r"single-threshold plotting|historical count rank bounds"):
        parse_exposure_source(raw, sha256(raw).hexdigest())
