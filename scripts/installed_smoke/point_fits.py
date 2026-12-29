"""Installed ordinary L-moments, GEV support and selected-H workflows."""

import json
from hashlib import sha256
from math import exp, expm1, isclose, log, log1p, pi, sqrt
from pathlib import Path
from statistics import NormalDist

from .common import (
    FitCase,
    check_frequency_files,
    invoke,
    require_frequency_files,
    timed,
)


def _ordinary_reference(
    estimator: str, extra: dict[str, object], probabilities: tuple[float, ...]
) -> tuple[dict[str, float], tuple[float, ...]]:
    """Independent identities for the three-point [1, 2, 4] synthetic example."""
    first, second = 7.0 / 3.0, 1.0
    if estimator == "gumbel_lmoments":
        scale = second / log(2.0)
        location = first - 0.5772156649015329 * scale
        return (
            {"gumbel.location": location, "gumbel.scale": scale},
            tuple(location - scale * log(-log(p)) for p in probabilities),
        )
    if estimator == "lognormal_lmoments":
        sd = sqrt(2.0) * NormalDist().inv_cdf((1.0 + second / first) / 2.0)
        mean = log(first / 2.0) - sd**2 / 2.0
        return (
            {"lognormal.mean_loge_flow": mean, "lognormal.loge_sd_loge_flow": log(sd)},
            tuple(2.0 * exp(mean + sd * NormalDist().inv_cdf(p)) for p in probabilities),
        )
    if estimator == "lp3_lmoments":
        sd = sqrt(pi) * 2.0 * log(2.0) / 3.0
        return (
            {"lp3.mean_loge_flow": 0.0, "lp3.loge_sd_loge_flow": log(sd), "lp3.skew_loge_flow": 0.0},
            tuple(2.0 * exp(sd * NormalDist().inv_cdf(p)) for p in probabilities),
        )
    if extra["gp_location_mode"] == "fixed":
        location, scale, kappa = 0.25, 325.0 / 144.0, 1.0 / 12.0
        return (
            {"gp.location": location, "gp.scale": scale, "gp.shape_xi": -kappa},
            tuple(location - scale * expm1(kappa * log1p(-p)) / kappa for p in probabilities),
        )
    location, scale = 1.0 / 3.0, 2.0
    return (
        {"gp.location": location, "gp.scale": scale, "gp.shape_xi": 0.0},
        tuple(location - scale * log1p(-p) for p in probabilities),
    )


def _check_ordinary_result(
    destination: Path,
    settings_bytes: bytes,
    ams_bytes: bytes,
    expected: dict[str, float],
    quantiles: tuple[float, ...],
    probabilities: tuple[float, ...],
) -> None:
    """Check the installed report against independent values and byte custody."""
    doc = json.loads((destination / "results.json").read_text(encoding="utf-8"))
    provenance = doc["provenance"]
    if (
        provenance["method_id"] != "l-moments"
        or provenance["input_sha256"] != sha256(ams_bytes).hexdigest()
        or provenance["settings_sha256"] != sha256(settings_bytes).hexdigest()
        or (destination / "source-ams.csv").read_bytes() != ams_bytes
        or (destination / "source-settings.json").read_bytes() != settings_bytes
    ):
        msg = "ordinary installed example source identity changed"
        raise RuntimeError(msg)
    if doc["method_qualification"] != "not_established_by_formatter":
        msg = "ordinary result incorrectly qualified"
        raise RuntimeError(msg)
    parameters = doc["parameters"]
    if set(expected) != {parameter["coordinate"] for parameter in parameters}:
        msg = "ordinary installed example parameter coordinates differ"
        raise RuntimeError(msg)
    for parameter in parameters:
        if (
            parameter["summary_kind"] != "point_estimate"
            or parameter["mean"] is not None
            or parameter["standard_deviation"] is not None
            or not isclose(parameter["point_estimate"], expected[parameter["coordinate"]], rel_tol=2e-11, abs_tol=2e-12)
        ):
            msg = f"ordinary installed example parameter mismatch: {parameter}"
            raise RuntimeError(msg)
    for point, quantile, probability in zip(doc["results"], quantiles, probabilities, strict=True):
        if (
            point["meaning"] != "deterministic_fitted_quantile"
            or point["unit"] != "m3/s"
            or point["input_non_exceedance_probability"] != probability
            or not isclose(point["input_annual_exceedance_probability"], 1.0 - probability, abs_tol=1e-15)
            or not isclose(point["value"], quantile, rel_tol=2e-11, abs_tol=2e-12)
        ):
            msg = f"ordinary installed example quantile mismatch: {point}"
            raise RuntimeError(msg)


@timed
def check_ordinary_walkthrough(console: Path, output: Path, env: dict[str, str]) -> None:
    """Run the unchanged getting-started pair, with and without a frequency report."""
    ams = output / "ordinary-ams.csv"
    settings = output / "ordinary-settings.json"
    plain, plotted = output / "ordinary-replay", output / "ordinary-result"
    args = [str(console), "fit", "--ams", str(ams), "--settings", str(settings), "--output"]
    invoke([*args, str(plotted), "--frequency-report"], cwd=output, env=env, expected_code=0)
    invoke(
        [
            str(console),
            "fit",
            "--ams",
            str(plotted / "source-ams.csv"),
            "--settings",
            str(plotted / "source-settings.json"),
            "--output",
            str(plain),
        ],
        cwd=output,
        env=env,
        expected_code=0,
    )
    check_frequency_files(plotted, plain, source=ams, settings=settings)
    probabilities = (0.5, 0.9)
    expected, quantiles = _ordinary_reference("gumbel_lmoments", {}, probabilities)
    _check_ordinary_result(plotted, settings.read_bytes(), ams.read_bytes(), expected, quantiles, probabilities)
    svg = (plotted / "frequency.svg").read_text(encoding="utf-8")
    if "Annual exceedance probability (AEP, log scale)" not in svg or "Requested fitted quantile" not in svg:
        msg = "ordinary walkthrough frequency report lacks its AEP/point-fit labels"
        raise RuntimeError(msg)


@timed
def check_dwer_installed(console: Path, interpreter: Path, output: Path, env: dict[str, str]) -> None:
    """Exercise installed XLSX extraction, advisory review, validation and fitting."""
    source = output / "dwer-synthetic.xlsx"
    workbook = """
import sys
from datetime import date, timedelta
from openpyxl import DEFUSEDXML, Workbook

assert DEFUSEDXML
workbook = Workbook(write_only=True)
sheet = workbook.create_sheet("Daily export")
sheet.append(["Site Ref", "Collected Date", "Discharge (m3/s) MAX", "Quality", "Stage (m) MAX", "Quality"])
start, stop = date(1999, 7, 1), date(2002, 7, 1)
for offset in reversed(range((stop - start).days)):
    day = start + timedelta(days=offset)
    peak = (1, 2, 4)[day.year - 1999] if (day.month, day.day) == (12, 10) else 0
    sheet.append(["001", day, str(peak), "A", 100, "B"])
workbook.create_sheet("Derived").append(["Year", "AMS"])
workbook.save(sys.argv[1])
"""
    invoke(
        [str(interpreter), "-I", "-c", workbook, str(source)],
        cwd=output,
        env=env,
        expected_code=0,
        label="create synthetic DWER workbook with installed dependencies",
    )
    source_hash = sha256(source.read_bytes()).hexdigest()
    extraction, review = output / "dwer-extraction", output / "dwer-review"
    invoke(
        [
            str(console),
            "convert-dwer",
            "--input",
            str(source),
            "--water-year-start-month",
            "7",
            "--year-label",
            "end",
            "--output",
            str(extraction),
        ],
        cwd=output,
        env=env,
        expected_code=0,
    )
    ams, evidence = extraction / "AMS_001.csv", extraction / "QA_001.json"
    ams_bytes = ams.read_bytes()
    manifest = json.loads((extraction / "dwer-extraction.json").read_bytes())
    if (
        ams_bytes != b"Year,AMS\n2000,1\n2001,2\n2002,4\n"
        or manifest["source"]["sha256"] != source_hash
        or manifest["source"]["worksheet"] != "Daily export"
        or manifest["summary"]["warning_count"] != 0
    ):
        msg = "installed DWER extraction changed annual peaks, source identity or coverage"
        raise RuntimeError(msg)
    invoke(
        [str(console), "screen-ams", "--ams", str(ams), "--evidence", str(evidence), "--output", str(review)],
        cwd=output,
        env=env,
        expected_code=0,
    )
    register = json.loads((review / "review.json").read_bytes())
    ams_hash = sha256(ams_bytes).hexdigest()
    if (
        register["station_id"] != "001"
        or register["source_sha256"] != ams_hash
        or register["evidence_sha256"] != sha256(evidence.read_bytes()).hexdigest()
        or register["counts"]["exact_positive"] != 3
    ):
        msg = "installed DWER advisory review changed site identity, evidence or positive-year counts"
        raise RuntimeError(msg)
    settings = output / "dwer-settings.json"
    config = json.loads((output / "ordinary-settings.json").read_bytes())
    settings.write_text(json.dumps({**config, "year_definition": "July-June ending year"}), encoding="utf-8")
    validation = invoke(
        [str(console), "validate", "--ams", str(ams), "--settings", str(settings), "--format", "json"],
        cwd=output,
        env=env,
        expected_code=0,
    )
    result = json.loads(validation.stdout)
    if result["informative_year_count"] != 3 or result["input_sha256"] != ams_hash:
        msg = "installed DWER validation changed peak identity or informative-year counts"
        raise RuntimeError(msg)
    destination = output / "dwer-fit"
    FitCase(console, ams, settings, destination).invoke(env)
    probabilities = (0.5, 0.9)
    expected, quantiles = _ordinary_reference("gumbel_lmoments", {}, probabilities)
    _check_ordinary_result(destination, settings.read_bytes(), ams_bytes, expected, quantiles, probabilities)


@timed
def check_ordinary_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Execute every documented configuration through the actual installed console."""
    config = json.loads((output / "ordinary-settings.json").read_text(encoding="utf-8"))
    ams = output / "ordinary-ams.csv"
    ams_bytes = ams.read_bytes()
    probabilities = (0.5, 0.9)
    cases: tuple[tuple[str, str, dict[str, object]], ...] = (
        ("gumbel", "gumbel_lmoments", {}),
        ("ln2", "lognormal_lmoments", {"reference_discharge": 2}),
        ("lp3", "lp3_lmoments", {"reference_discharge": 2}),
        ("gp-fixed", "gp_lmoments", {"gp_location_mode": "fixed", "gp_location": 0.25}),
        ("gp-free", "gp_lmoments", {"gp_location_mode": "free"}),
    )
    for name, estimator, extra in cases:
        if name == "gumbel":
            settings_path = output / "gumbel-advisory-settings.json"
            settings_path.write_bytes(json.dumps({**config, "low_discharge_warning_threshold": 10.0}).encode("utf-8"))
        else:
            settings_path = output / f"ordinary-{name}-settings.json"
        settings_bytes = settings_path.read_bytes()
        plotted = output / f"{name}-frequency-report"
        completed = invoke(
            [
                str(console),
                "fit",
                "--ams",
                str(ams),
                "--settings",
                str(settings_path),
                "--output",
                str(plotted),
                "--frequency-report",
            ],
            cwd=output,
            env=env,
            expected_code=0,
        )
        expected, quantiles = _ordinary_reference(estimator, extra, probabilities)
        _check_ordinary_result(plotted, settings_bytes, ams_bytes, expected, quantiles, probabilities)
        require_frequency_files(plotted)
        if name == "gumbel":
            doc = json.loads((plotted / "results.json").read_text(encoding="utf-8"))
            warnings = [warning for warning in doc["warnings"] if warning.startswith("Low-discharge advisory:")]
            if (
                len(warnings) != 2
                or completed.stderr.count("Low-discharge advisory:") != 2
                or doc["settings"]["low_discharge_warning_threshold"] != 10.0
            ):
                msg = "installed low-discharge advisories missing from console or report"
                raise RuntimeError(msg)


@timed
def check_gev_support_report(console: Path, output: Path, env: dict[str, str]) -> None:
    """Exercise a support-violating fit using the installed entry point."""
    values = (1, 100, 101, 102, 103, 104, 105, 106, 107, 108)
    (output / "support-ams.csv").write_text(
        "Year,AMS\n" + "".join(f"{2000 + i},{q}\n" for i, q in enumerate(values)), encoding="utf-8"
    )
    destination = output / "support-report"
    invoke(
        [
            str(console),
            "fit",
            "--ams",
            "support-ams.csv",
            "--settings",
            "fixed-gev-settings.json",
            "--output",
            str(destination),
        ],
        cwd=output,
        env=env,
        expected_code=0,
    )
    doc = json.loads((destination / "results.json").read_text(encoding="utf-8"))
    support = doc["gev_fitted_support"]
    if (
        support["kind"] != "finite_upper"
        or support["outside"] != [{"year": 2008, "discharge": 107}, {"year": 2009, "discharge": 108}]
        or support["at_endpoint_count"] != 0
        or "gev_fitted_support_json" not in (destination / "results.csv").read_text(encoding="utf-8")
        or "outside: year=2009," not in (destination / "report.txt").read_text(encoding="utf-8")
    ):
        msg = "installed GEV support reporting did not retain the synthetic outside observations"
        raise RuntimeError(msg)


@timed
def check_selected_h_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    ams = output / "selected-h-ams.csv"
    config = output / "selected-h-settings.json"
    settings = json.loads(config.read_bytes())
    target = output / "selected-h-report"
    invoke(
        [
            str(console),
            "fit",
            "--ams",
            str(ams),
            "--settings",
            str(config),
            "--output",
            str(target),
            "--frequency-report",
        ],
        cwd=output,
        env=env,
        expected_code=0,
    )
    report = json.loads((target / "results.json").read_text(encoding="utf-8"))
    attempts = json.loads(report["settings"]["bootstrap_attempts"])
    if (
        report["settings"]["lh_shift"] != 0
        or set(report["candidate_gev_support"]) != set("01234")
        or [point["probability_limit_side"] for point in report["results"]] != [None, "lower", "upper"]
        or len(attempts) != 24
        or not (target / "frequency-coordinates.csv").is_file()
        or 'data-interval="parametric_bootstrap"' not in (target / "frequency.svg").read_text(encoding="utf-8")
    ):
        msg = "installed selected-H CLI did not report five fitted supports, H=0, bootstrap limits and all attempts"
        raise RuntimeError(msg)

    settings["bootstrap"] = {
        "replications": 4,
        "seed": 42,
        "confidence": 0.8,
        "maximum_failure_fraction": 0.0,
        "endpoint_tolerance": 1.0,
    }
    config = output / "selected-h-refusal-settings.json"
    config.write_text(json.dumps(settings), encoding="utf-8")
    target = output / "selected-h-bootstrap-refused"
    invoke(
        [str(console), "fit", "--ams", str(ams), "--settings", str(config), "--output", str(target)],
        cwd=output,
        env=env,
        expected_code=2,
    )
    report = json.loads((target / "results.json").read_text(encoding="utf-8"))
    if (
        report["settings"]["bootstrap_refusal_code"] != "endpoint_count"
        or [point["probability_limit_side"] for point in report["results"]] != [None]
        or [attempt["selected_h"] for attempt in json.loads(report["settings"]["bootstrap_attempts"])] != [0] * 4
    ):
        msg = "installed selected-H CLI failed to retain the point fit and four reselections on interval refusal"
        raise RuntimeError(msg)
