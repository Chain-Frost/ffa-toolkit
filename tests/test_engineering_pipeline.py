"""End-to-end synthetic water years with an independent Gumbel L-moment reference."""

import csv
import json
from datetime import date, timedelta
from hashlib import sha256
from itertools import combinations
from math import isclose, log
from pathlib import Path
from statistics import fmean

from ffa_methods.cli import main


def test_water_year_to_review_and_engineering_quantiles(tmp_path: Path) -> None:
    # The first 30 positive squares have known, nonconstant annual maxima.
    # December peaks belong to the following June-ending year. Include leap days.
    source = tmp_path / "daily.csv"
    start = date(1989, 7, 1)
    stop = date(2019, 7, 1)
    with source.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Site Ref", "Collected Date", "Discharge (m³/s) MAX", "Quality"])
        for offset in reversed(range((stop - start).days)):
            day = start + timedelta(days=offset)
            flow = (day.year - 1988) ** 2 if (day.month, day.day) == (12, 10) else 0
            writer.writerow(["001", day.isoformat(), flow, "A"])
    extracted = tmp_path / "extracted"
    assert (
        main(
            [
                "convert-dwer",
                "--input",
                str(source),
                "--water-year-start-month",
                "7",
                "--year-label",
                "end",
                "--output",
                str(extracted),
            ]
        )
        == 0
    )
    ams = extracted / "AMS_001.csv"
    peaks = [i**2 for i in range(1, 31)]
    with ams.open(encoding="utf-8", newline="") as handle:
        assert list(csv.DictReader(handle)) == [
            {"Year": str(year), "AMS": str(q)} for year, q in enumerate(peaks, 1990)
        ]
    evidence = extracted / "QA_001.json"
    review = tmp_path / "review"
    assert main(["screen-ams", "--ams", str(ams), "--evidence", str(evidence), "--output", str(review)]) == 0
    register = json.loads((review / "review.json").read_bytes())
    assert register["station_id"] == "001"
    assert register["source_sha256"] == sha256(ams.read_bytes()).hexdigest()
    assert register["evidence_sha256"] == sha256(evidence.read_bytes()).hexdigest()
    assert register["counts"]["exact_positive"] == len(peaks)
    # This fixture is known complete by construction. QA never asserts that a gauge is fit for use.
    probabilities = [0.5, 0.9, 0.99]
    settings = tmp_path / "settings.json"
    settings.write_text(
        json.dumps(
            {
                "schema_version": "ffa-ordinary-lmoments/1",
                "estimator": "gumbel_lmoments",
                "discharge_unit": "m3/s",
                "year_definition": "July-June ending year",
                "source_classification": "caller_asserted_complete_exact_positive_annual_maxima",
                "non_exceedance_probabilities": probabilities,
            }
        ),
        encoding="utf-8",
    )
    # L2 is half the mean absolute difference over distinct pairs.
    scale = fmean(abs(x - y) for x, y in combinations(peaks, 2)) / (2 * log(2))
    location = fmean(peaks) - 0.5772156649015329 * scale
    report = tmp_path / "report"
    assert main(["fit", "--ams", str(ams), "--settings", str(settings), "--output", str(report)]) == 0
    assert (report / "source-ams.csv").read_bytes() == ams.read_bytes()
    with (report / "results.csv").open(encoding="utf-8", newline="") as handle:
        for row, probability in zip(csv.DictReader(handle), probabilities, strict=True):
            assert float(row["input_non_exceedance_probability"]) == probability
            assert row["unit"] == "m3/s"
            expected = location - scale * log(-log(probability))
            assert isclose(float(row["value"]), expected, rel_tol=1e-12)
