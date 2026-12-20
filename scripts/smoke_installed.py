"""Install and exercise the wheel from a clean venv outside the checkout."""

import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from html import escape
from math import exp, expm1, isclose, isfinite, log, log1p, pi, sqrt
from pathlib import Path
from statistics import NormalDist
from time import perf_counter
from zipfile import ZipFile


def _invoke(
    command: list[str], *, cwd: Path, env: dict[str, str], expected_code: int, label: str | None = None
) -> subprocess.CompletedProcess[str]:
    """Run a fixed argument vector and report its elapsed wall time."""
    started = perf_counter()
    result = subprocess.run(command, check=False, text=True, capture_output=True, cwd=cwd, env=env)
    elapsed = perf_counter() - started
    if label is None:
        label = " ".join([Path(command[0]).name, *(arg.removeprefix(f"{cwd}{os.sep}") for arg in command[1:])])
    print(f"smoke {elapsed:.2f}s (exit {result.returncode}): {label}", flush=True)
    if result.returncode != expected_code:
        msg = (
            f"command failed: {command!r}; status={result.returncode}, "
            f"expected={expected_code}; stdout={result.stdout!r}; stderr={result.stderr!r}"
        )
        raise RuntimeError(msg)
    return result


def _check_installed_method_pages(console: Path, output: Path, env: dict[str, str]) -> None:
    """Require all declared offline method pages in the installed wheel."""
    for method_id in (
        "mgb-low-flow-screen",
        "legacy-zero-threshold",
        "censored-historical-likelihood",
        "correlated-rating-error",
        "quantile-estimands",
        "importance-sampling-reference",
        "lh-moments-gev",
        "l-moments",
        "frequency-plots",
    ):
        page = _invoke(
            [str(console), "explain", method_id, "--format", "markdown"],
            cwd=output,
            env=env,
            expected_code=0,
        )
        # Redirected Windows CPython 3.11 output can use the legacy Western code page.
        # Exercise its encoding even when the current terminal accepts Unicode.
        page.stdout.encode("cp1252")
        if not page.stdout.startswith("# ") or f"Method ID:** `{method_id}`" not in page.stdout:
            msg = f"installed wheel has missing or incorrect offline technical page: {method_id}"
            raise RuntimeError(msg)
    _invoke([str(console), "explain", "--format", "markdown"], cwd=output, env=env, expected_code=2)
    _invoke([str(console), "explain", "lp3", "--format", "markdown"], cwd=output, env=env, expected_code=2)

    manual = _invoke([str(console), "manual"], cwd=output, env=env, expected_code=0)
    if not manual.stdout.startswith("<!doctype html>") or 'id="examples"' not in manual.stdout:
        msg = "installed wheel lacks the offline HTML method manual"
        raise RuntimeError(msg)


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


def _check_ordinary_walkthrough(console: Path, output: Path, env: dict[str, str]) -> None:
    """Run the unchanged getting-started pair, with and without a frequency report."""
    ams = output / "ordinary-ams.csv"
    settings = output / "ordinary-settings.json"
    plain, plotted = output / "ordinary-replay", output / "ordinary-result"
    args = [str(console), "fit", "--ams", str(ams), "--settings", str(settings), "--output"]
    _invoke([*args, str(plotted), "--frequency-report"], cwd=output, env=env, expected_code=0)
    _invoke(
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
    _check_frequency_files(plotted, plain, source=ams, settings=settings)
    probabilities = (0.5, 0.9)
    expected, quantiles = _ordinary_reference("gumbel_lmoments", {}, probabilities)
    _check_ordinary_result(plotted, settings.read_bytes(), ams.read_bytes(), expected, quantiles, probabilities)
    svg = (plotted / "frequency.svg").read_text(encoding="utf-8")
    if "Annual exceedance probability (AEP, log scale)" not in svg or "Requested fitted quantile" not in svg:
        msg = "ordinary walkthrough frequency report lacks its AEP/point-fit labels"
        raise RuntimeError(msg)


def _check_ordinary_installed(console: Path, output: Path, env: dict[str, str]) -> None:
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
        completed = _invoke(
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
        _require_frequency_files(plotted)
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


def _require_frequency_files(plotted: Path) -> None:
    """Check installed numerical, static report and source snapshot files."""
    for name in (
        "results.json",
        "results.csv",
        "report.txt",
        "frequency.svg",
        "frequency-coordinates.csv",
        "report.html",
        "source-ams.csv",
        "source-settings.json",
    ):
        if not (plotted / name).is_file():
            msg = f"installed frequency report missing {name}"
            raise RuntimeError(msg)


def _check_frequency_files(plotted: Path, plain: Path, *, source: Path, settings: Path) -> None:
    """Check numerical report identity and the plotted snapshots against their inputs."""
    _require_frequency_files(plotted)
    for name in ("results.json", "results.csv", "report.txt"):
        if (plotted / name).read_bytes() != (plain / name).read_bytes():
            msg = f"frequency report changed {name}"
            raise RuntimeError(msg)
    for name, original in (("source-ams.csv", source), ("source-settings.json", settings)):
        if (plotted / name).read_bytes() != original.read_bytes():
            msg = f"frequency report changed {name}"
            raise RuntimeError(msg)


def _check_gev_support_report(console: Path, output: Path, env: dict[str, str]) -> None:
    """Exercise a support-violating fit using the installed entry point."""
    values = (1, 100, 101, 102, 103, 104, 105, 106, 107, 108)
    (output / "support-ams.csv").write_text(
        "Year,AMS\n" + "".join(f"{2000 + i},{q}\n" for i, q in enumerate(values)), encoding="utf-8"
    )
    destination = output / "support-report"
    _invoke(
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


def _check_regional_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    ams = output / "bayesian-censored-ams.csv"
    settings = output / "bayesian-regional-settings.json"
    destination = output / "bayesian-regional-report"
    args = [str(console), "fit", "--ams", str(ams), "--settings", str(settings), "--output", str(destination)]
    _invoke(args, cwd=output, env=env, expected_code=0)
    doc = json.loads((destination / "results.json").read_text(encoding="utf-8"))
    rows = {point["meaning"]: point for point in doc["results"]}
    if (
        doc["method_qualification"] != "not_established_by_formatter"
        or doc["provenance"]["input_sha256"] != sha256(ams.read_bytes()).hexdigest()
        or doc["provenance"]["settings_sha256"] != sha256(settings.read_bytes()).hexdigest()
        or doc["settings"]["prior_mode"] != "regional"
        or json.loads(doc["settings"]["prior_means"]) != [0.0, 0.0]
        or json.loads(doc["settings"]["prior_covariance"]) != [[0.16, 0.024], [0.024, 0.0144]]
        or json.loads(doc["settings"]["regional_prior_source"]) != json.loads(settings.read_bytes())["prior"]
        or (destination / "source-ams.csv").read_bytes() != ams.read_bytes()
        or (destination / "source-settings.json").read_bytes() != settings.read_bytes()
        or not isclose(doc["parameters"][0]["mean"], -0.0002880384933485, abs_tol=0.04)
        or not isclose(doc["parameters"][1]["mean"], -0.010156406669205, abs_tol=0.02)
        or not isclose(rows["expected_annual_exceedance_probability"]["value"], 0.363161965604434, abs_tol=0.02)
        or not isclose(rows["posterior_predictive_quantile"]["value"], 3.84626757278005, abs_tol=0.25)
        or any(row["precision_state"] != "not_assessed" for row in doc["results"])
        or "posterior_mean_quantile" in rows
    ):
        msg = "installed regional Bayesian example failed source identity or independent reference"
        raise RuntimeError(msg)


def _check_issue63_plot_content(plotted: Path, *, label: str, divergent: bool) -> None:
    svg = (plotted / "frequency.svg").read_text(encoding="utf-8")
    html = (plotted / "report.html").read_text(encoding="utf-8")
    doc = json.loads((plotted / "results.json").read_bytes())
    if (
        label not in svg
        or svg.strip() not in html
        or "All plotted numerical precision states are unassessed" not in svg
        or svg.count('data-interval="posterior_quantile"') != 2
        or ("Undefined posterior means are omitted" in svg) != divergent
    ):
        msg = "installed Issue 63 plot labels or posterior limits differ"
        raise RuntimeError(msg)
    with (plotted / "frequency-coordinates.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != (14 if divergent else 15):
        msg = "installed Issue 63 plot row count differs"
        raise RuntimeError(msg)
    for row in rows[3:]:
        point = doc["results"][int(row["result_row"]) - 1]
        if (
            row["meaning"] != point["meaning"]
            or float(row["discharge"]) != point["value"]
            or float(row["F"]) != point["input_non_exceedance_probability"]
            or float(row["AEP"]) != point["input_annual_exceedance_probability"]
            or row["precision_state"] != point["precision_state"]
            or f'data-result-row="{row["result_row"]}"' not in svg
        ):
            msg = "installed Issue 63 plotted quantile differs from its numerical row"
            raise RuntimeError(msg)
    print(f"smoke verified {plotted.name}: {len(rows)} coordinates, 2 posterior intervals, {label}", flush=True)


def _check_regional_plot_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Exercise the separate exact regional example, retaining prior and source custody."""
    ams = output / "bayesian-regional-exact-ams.csv"
    settings = output / "bayesian-regional-exact-settings.json"
    plain, plotted = output / "regional-exact", output / "regional-exact-plot"
    args = [str(console), "fit", "--ams", str(ams), "--settings", str(settings), "--output"]
    _invoke([*args, str(plain)], cwd=output, env=env, expected_code=0)
    _invoke([*args, str(plotted), "--frequency-report"], cwd=output, env=env, expected_code=0)
    _check_frequency_files(plotted, plain, source=ams, settings=settings)
    _check_issue63_plot_content(plotted, label="supplied regional prior, estimated log SD", divergent=True)


def _check_bayesian_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Check real console execution from admitted synthetic bytes outside checkout."""
    for kind in ("fixed", "censored", "shape"):
        ams = output / f"bayesian-{kind}-ams.csv"
        settings = output / f"bayesian-{kind}-settings.json"
        destination = output / f"bayesian-{kind}-report"
        args = [str(console), "fit", "--ams", str(ams), "--settings", str(settings), "--output", str(destination)]
        _invoke(args, cwd=output, env=env, expected_code=0)
        doc = json.loads((destination / "results.json").read_text(encoding="utf-8"))
        if (
            doc["method_qualification"] != "not_established_by_formatter"
            or doc["provenance"]["input_sha256"] != sha256(ams.read_bytes()).hexdigest()
            or doc["provenance"]["settings_sha256"] != sha256(settings.read_bytes()).hexdigest()
            or (destination / "source-ams.csv").read_bytes() != ams.read_bytes()
            or (destination / "source-settings.json").read_bytes() != settings.read_bytes()
        ):
            msg = "installed Bayesian workflow lost source custody or qualification status"
            raise RuntimeError(msg)
        rows = {point["meaning"]: point for point in doc["results"]}
        aep = rows["expected_annual_exceedance_probability"]
        if kind == "fixed":
            reference = 1 - NormalDist(1.5, sqrt(1.25)).cdf(2.0)
            z = NormalDist().inv_cdf(0.9)
            if (
                not isclose(doc["parameters"][0]["mean"], 1.5, abs_tol=0.16)
                or not isclose(aep["value"], reference, abs_tol=0.09)
                or not isclose(rows["posterior_predictive_quantile"]["value"], exp(1.5 + sqrt(1.25) * z), abs_tol=9)
                or not isclose(rows["posterior_mean_quantile"]["value"], exp(1.5 + z + 0.125), abs_tol=6)
                or rows["posterior_mean_quantile"]["value"] == rows["quantile_at_expected_parameters"]["value"]
                or aep["precision_state"] != "conditional_pass"
                or doc["precision_audit"]["completed_count"] != 3
            ):
                msg = "installed fixed-scale Bayesian fit failed conjugate reference or selected-output audit"
                raise RuntimeError(msg)
        elif kind == "shape":
            # Six reference SEs from the independent 3D posterior, fixed N=1600.
            if (
                not isclose(aep["value"], 0.16638535628, abs_tol=0.009655002185, rel_tol=0)
                or aep["precision_state"] != "not_assessed"
            ):
                msg = "installed bounded-shape LP3 fit failed the 3D expected-AEP comparison"
                raise RuntimeError(msg)
        elif (
            not isclose(doc["parameters"][0]["mean"], 0.003598304886871672, abs_tol=0.032)
            or not isclose(doc["parameters"][1]["mean"], -0.01338564667751898, abs_tol=0.012)
            or not isclose(aep["value"], 0.3686203803796388, abs_tol=0.012)
            or "posterior_mean_quantile" in rows
            or aep["precision_state"] != "not_assessed"
            or not any("UNDEFINED" in warning and "diverges" in warning for warning in doc["warnings"])
        ):
            msg = "installed estimated-scale censored Bayesian fit failed independent quadrature reference"
            raise RuntimeError(msg)
        if kind == "fixed":
            _check_bayesian_replay(args, destination, output, env)
        _check_classified_plot_request(kind, args, destination, output, env)
    bad_ams = output / "bayesian-invalid-ams.csv"
    bad_ams.write_bytes(b"Year,AMS\n2000,0\n")
    invalid_destination = output / "bayesian-invalid-report"
    _invoke(
        [
            str(console),
            "fit",
            "--ams",
            str(bad_ams),
            "--settings",
            str(output / "bayesian-fixed-settings.json"),
            "--output",
            str(invalid_destination),
        ],
        cwd=output,
        env=env,
        expected_code=2,
    )
    if invalid_destination.exists():
        msg = "invalid installed Bayesian input created an output bundle"
        raise RuntimeError(msg)


def _check_bayesian_replay(args: list[str], destination: Path, output: Path, env: dict[str, str]) -> None:
    """Keep one representative installed seeded replay and output-collision check."""
    replay = output / "bayesian-fixed-replay"
    replay_args = [
        args[0],
        "fit",
        "--ams",
        str(destination / "source-ams.csv"),
        "--settings",
        str(destination / "source-settings.json"),
        "--output",
        str(replay),
    ]
    _invoke(replay_args, cwd=output, env=env, expected_code=0)
    if any(item.read_bytes() != (replay / item.name).read_bytes() for item in destination.iterdir()):
        msg = "installed Bayesian same-environment seeded replay differs"
        raise RuntimeError(msg)
    _invoke(args, cwd=output, env=env, expected_code=2)


def _check_precision_installed(console: Path, output: Path, env: dict[str, str], fixture_dir: Path) -> None:
    """Copy source-controlled refusal inputs, then exercise only the installed CLI."""
    ams = output / "bayesian-precision-ams.csv"
    settings = output / "bayesian-precision-settings.json"
    ams.write_bytes((fixture_dir / ams.name).read_bytes())
    settings.write_bytes((fixture_dir / settings.name).read_bytes())
    destination = output / "bayesian-precision-report"
    result = _invoke(
        [str(console), "fit", "--ams", str(ams), "--settings", str(settings), "--output", str(destination)],
        cwd=output,
        env=env,
        expected_code=2,
    )
    if destination.exists() or "fixed_budget_reference/1 precision mode has been withdrawn" not in result.stderr:
        msg = "withdrawn precision settings must fail explicitly without publishing a report"
        raise RuntimeError(msg)


def _check_classified_plot_request(
    kind: str, args: list[str], destination: Path, output: Path, env: dict[str, str]
) -> None:
    plotted = output / f"bayesian-{kind}-frequency-report"
    _invoke(
        [*args[:-1], str(plotted), "--frequency-report"],
        cwd=output,
        env=env,
        expected_code=0 if kind == "fixed" else 2,
    )
    if kind == "fixed":
        _check_frequency_files(
            plotted,
            destination,
            source=output / "bayesian-fixed-ams.csv",
            settings=output / "bayesian-fixed-settings.json",
        )
        svg = (plotted / "frequency.svg").read_text(encoding="utf-8")
        if any(
            label not in svg
            for label in (
                "Annual exceedance probability (AEP, log scale)",
                "At expected parameters",
                "Mean of posterior quantiles",
                "Median of posterior quantiles",
                "Posterior predictive quantile",
                "Pointwise posterior quantile interval (mass=0.8)",
            )
        ):
            msg = "Bayesian walkthrough frequency report lacks its estimand/interval labels"
            raise RuntimeError(msg)
    elif plotted.exists():
        msg = "censored Bayesian frequency request created an unsupported report bundle"
        raise RuntimeError(msg)


def _check_additional_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Exercise the two new packaged schema examples with original source snapshots."""
    ams = output / "bayesian-additional-ams.csv"
    # Outward-rounded six reference SEs at the fixed 1600 draws.
    for kind, reference, tolerance in (("gumbel", 0.29331642628, 0.012244), ("gp", 0.27525059730, 0.006926)):
        settings = output / f"bayesian-{kind}-settings.json"
        destination = output / f"bayesian-{kind}-report"
        args = [str(console), "fit", "--ams", str(ams), "--settings", str(settings), "--output", str(destination)]
        _invoke(args, cwd=output, env=env, expected_code=0)
        report = json.loads((destination / "results.json").read_text(encoding="utf-8"))
        rows = {row["meaning"]: row for row in report["results"]}
        aep = rows["expected_annual_exceedance_probability"]
        if (
            report["method_qualification"] != "not_established_by_formatter"
            or report["provenance"]["input_sha256"] != sha256(ams.read_bytes()).hexdigest()
            or report["provenance"]["settings_sha256"] != sha256(settings.read_bytes()).hexdigest()
            or not isclose(aep["value"], reference, rel_tol=0, abs_tol=tolerance)
            or aep["precision_state"] != "not_assessed"
            or (destination / "source-ams.csv").read_bytes() != ams.read_bytes()
            or (destination / "source-settings.json").read_bytes() != settings.read_bytes()
        ):
            msg = "installed Gumbel/GP posterior reference, source custody or precision state differs"
            raise RuntimeError(msg)
        exact = output / "additional-exact-ams.csv"
        exact.write_bytes(b"Year,AMS\n2000,3.2\n2001,3.2\n2002,3.5\n")
        config = json.loads(settings.read_bytes())
        config.update(source_format="year_ams_csv", source="synthetic exact annual maxima for presentation only")
        config["sampling"].update(draw_count=72, minimum_effective_size=2, maximum_single_weight=0.7)
        config["outputs"]["non_exceedance_probabilities"] = [0.2, 0.9]
        exact_settings = output / f"bayesian-{kind}-plot-settings.json"
        exact_settings.write_text(json.dumps(config), encoding="utf-8")
        plotted = output / f"bayesian-{kind}-plot"
        plot_args = [str(console), "fit", "--ams", str(exact), "--settings", str(exact_settings), "--output"]
        _invoke([*plot_args, str(plotted), "--frequency-report"], cwd=output, env=env, expected_code=0)
        _require_frequency_files(plotted)
        if (plotted / "source-ams.csv").read_bytes() != exact.read_bytes() or (
            plotted / "source-settings.json"
        ).read_bytes() != exact_settings.read_bytes():
            msg = "additional-family plotting changed source snapshots"
            raise RuntimeError(msg)


def _check_gp_free_location_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Exercise the packaged exact-record example and additive plot contract."""
    ams = output / "bayesian-fixed-shape-ams.csv"
    settings = output / "bayesian-gp-free-location-settings.json"
    plain = output / "bayesian-gp-free-location-report"
    plotted = output / "bayesian-gp-free-location-plot"
    args = [str(console), "fit", "--ams", str(ams), "--settings", str(settings), "--output"]
    _invoke([*args, str(plain)], cwd=output, env=env, expected_code=0)
    report = json.loads((plain / "results.json").read_text(encoding="utf-8"))
    rows = {row["meaning"]: row for row in report["results"]}
    aep = rows["expected_annual_exceedance_probability"]
    # Independent two-dimensional quadrature and outward-rounded six reference SEs.
    if (
        report["provenance"]["method_version"] != "gp-positive-free-location-fixed-shape-posterior/1"
        or report["method_qualification"] != "not_established_by_formatter"
        or not isclose(aep["value"], 0.5600659841214857, rel_tol=0, abs_tol=0.014411)
        or aep["precision_state"] != "not_assessed"
        or report["provenance"]["input_sha256"] != sha256(ams.read_bytes()).hexdigest()
        or report["provenance"]["settings_sha256"] != sha256(settings.read_bytes()).hexdigest()
    ):
        msg = "installed free-location GP posterior reference or provenance differs"
        raise RuntimeError(msg)
    _invoke([*args, str(plotted), "--frequency-report"], cwd=output, env=env, expected_code=0)
    _check_frequency_files(plotted, plain, source=ams, settings=settings)
    for destination in (plain, plotted):
        if (destination / "source-ams.csv").read_bytes() != ams.read_bytes() or (
            destination / "source-settings.json"
        ).read_bytes() != settings.read_bytes():
            msg = "free-location GP source snapshots differ"
            raise RuntimeError(msg)


def _check_gp_shape_plot_content(plotted: Path, *, free: bool) -> None:
    svg = (plotted / "frequency.svg").read_text(encoding="utf-8")
    html = (plotted / "report.html").read_text(encoding="utf-8")
    doc = json.loads((plotted / "results.json").read_bytes())
    location = "estimated log-location" if free else "fixed location=2.0 m3/s"
    warning = (
        "raw posterior predictive mean and variance diverge" if free else "raw posterior predictive variance diverges"
    )
    if (
        f"GP annual maxima (not POT), {location}, estimated log-scale and bounded EVT xi" not in svg
        or svg.strip() not in html
        or escape((plotted / "report.txt").read_text(encoding="utf-8")) not in html
        or "All plotted numerical precision states are unassessed" not in svg
        or "Posterior mean quantiles are defined at every requested probability" not in svg
        or "Pointwise posterior quantile interval (mass=0.9)" not in svg
        or svg.count('data-interval="posterior_quantile"') != 1
        or "not predictive intervals" not in html
        or warning not in html
    ):
        msg = "installed estimated-shape GP plot labels or posterior limits differ"
        raise RuntimeError(msg)
    with (plotted / "frequency-coordinates.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    observed, model = rows[:4], rows[4:]
    if (
        len(rows) != 10
        or [int(row["year"]) for row in observed] != [2003, 2002, 2000, 2001]
        or [int(row["source_index"]) for row in observed] != [4, 3, 1, 2]
        or [int(row["descending_rank"]) for row in observed] != [1, 2, 3, 4]
        or [float(row["discharge"]) for row in observed] != [4.1, 3.8, 3.2, 3.2]
        or any(row["unit"] != "m3/s" for row in rows)
    ):
        msg = "installed estimated-shape GP plot observation identity differs"
        raise RuntimeError(msg)
    for row, aep in zip(observed, (1 / 7, 8 / 21, 13 / 21, 6 / 7), strict=True):
        if not isclose(float(row["AEP"]), aep, rel_tol=1e-15) or not isclose(float(row["F"]), 1 - aep, rel_tol=1e-15):
            msg = "installed estimated-shape GP Cunnane position differs"
            raise RuntimeError(msg)
    meanings = {
        "quantile_at_expected_parameters",
        "posterior_mean_quantile",
        "posterior_median_quantile",
        "posterior_predictive_quantile",
        "quantile_monte_carlo_probability_limit",
    }
    expected = [i for i, point in enumerate(doc["results"], start=1) if point["meaning"] in meanings]
    if [int(row["result_row"]) for row in model] != expected:
        msg = "installed estimated-shape GP plot canonical row membership differs"
        raise RuntimeError(msg)
    for row in model:
        point = doc["results"][int(row["result_row"]) - 1]
        if (
            row["meaning"] != point["meaning"]
            or not isfinite(float(row["discharge"]))
            or float(row["discharge"]) != point["value"]
            or float(row["F"]) != point["input_non_exceedance_probability"]
            or float(row["AEP"]) != point["input_annual_exceedance_probability"]
            or row["unit"] != point["unit"]
            or row["precision_state"] != point["precision_state"]
            or row["precision_state"] != "not_assessed"
            or f'data-result-row="{row["result_row"]}"' not in svg
        ):
            msg = "installed estimated-shape GP plot quantile differs from its numerical row"
            raise RuntimeError(msg)
        if point["meaning"] == "quantile_monte_carlo_probability_limit" and (
            float(row["reported_probability_level"]) != point["reported_probability_level"]
            or float(row["reported_probability_level"]) != 0.9
            or row["probability_limit_side"] != point["probability_limit_side"]
            or row["probability_limit_construction"] != point["probability_limit_construction"]
        ):
            msg = "installed estimated-shape GP plot interval metadata differs"
            raise RuntimeError(msg)
    structural = {row["meaning"]: row["value"] for row in doc["results"] if row["input_discharge"] == 2.0}
    if not free and (
        structural["expected_non_exceedance_probability"] != 0.0
        or structural["expected_annual_exceedance_probability"] != 1.0
        or structural["return_period_from_expected_aep"] != 1.0
    ):
        msg = "installed fixed-location GP structural probability result differs"
        raise RuntimeError(msg)
    print(f"smoke verified {plotted.name}: 10 coordinates, 1 posterior interval, {location}", flush=True)


def _check_gp_shape_installed(console: Path, interpreter: Path, output: Path, env: dict[str, str]) -> None:
    """Compare clean-wheel reports with direct executions of the existing models."""
    direct_probe = """
import csv
import json
import sys
from hashlib import sha256
from pathlib import Path
from ffa_methods.bayesian_outputs import ProbabilityOutputs, probability_outputs, quantile_outputs
from ffa_methods.contracts import AnnualObservation, ExposureKind, ObservationKind, ObservationSeries
from ffa_methods.family_posterior import PosteriorFamily
from ffa_methods.importance_sampling import ExplicitSamplingControls
from ffa_methods.reporting import report_document
from ffa_methods.shape_posterior import (
    BoundedShapePrior, ClassifiedFixedLocationGPShapePosterior,
    ClassifiedFreeLocationGPShapePosterior, execute_shape_posterior,
)
from ffa_methods.wp06_report_bridge import wp06_output_analysis_result

source, settings, destination = map(Path, sys.argv[1:])
raw = source.read_bytes()
config_bytes = settings.read_bytes()
config = json.loads(config_bytes)
doc = json.loads((destination / "results.json").read_text(encoding="utf-8"))
rows = []
def optional_flow(token):
    return float(token) if token else None
with source.open(encoding="utf-8", newline="") as stream:
    for row in csv.DictReader(stream):
        exact = "AMS" in row
        rows.append(AnnualObservation(
            year=int(row["Year"]), exposure=ExposureKind.SYSTEMATIC,
            kind=ObservationKind.EXACT if exact else ObservationKind(row["Kind"]),
            value=float(row["AMS"]) if exact else optional_flow(row["Value"]),
            lower_bound=optional_flow(row.get("Lower")), upper_bound=optional_flow(row.get("Upper")),
        ))
prior = config["prior"]
common = dict(
    family=PosteriorFamily.GP,
    series=ObservationSeries(discharge_unit=config["discharge_unit"], year_definition=config["year_definition"],
                             annual=tuple(rows)),
    source=config["source"], source_sha256=sha256(raw).hexdigest(),
    source_classification=config["source_classification"], reference_discharge=None,
    prior=BoundedShapePrior(coordinates=tuple(prior["coordinates"]), means=tuple(prior["means"]),
                            lower_factor=tuple(tuple(row) for row in prior["lower_factor"]),
                            bounds=tuple(prior["shape_bounds"]), source=prior["source"]),
)
location = config["fixed_location"]
model = (ClassifiedFreeLocationGPShapePosterior(**common) if location is None
         else ClassifiedFixedLocationGPShapePosterior(**common, fixed_location=location))
sampling = ExplicitSamplingControls(**{k: v for k, v in config["sampling"].items() if k != "rng"})
run = execute_shape_posterior(model, gamma=config["proposal"]["gamma"], sampling=sampling,
                              settings_sha256=sha256(config_bytes).hexdigest())
outputs = config["outputs"]
mass = outputs["interval_mass"]
quantiles = tuple(quantile_outputs(run.particles, p, model.kernel, interval_mass=mass,
                                  direct_upper_tail=True) for p in outputs["non_exceedance_probabilities"])
probabilities = tuple(
    ProbabilityOutputs(discharge=q, expected_non_exceedance=0.0, expected_aep=1.0, return_period=1.0,
                       return_period_limits=(1.0, 1.0), interval_mass=mass, zero_survival_weight=0.0)
    if location is not None and q <= location
    else probability_outputs(run.particles, q, model.kernel, interval_mass=mass)
    for q in outputs["discharges"]
)
result = wp06_output_analysis_result(provenance=run.particles.provenance, parameters=run.moments.parameters,
                                    discharge_unit=config["discharge_unit"], quantiles=quantiles,
                                    probabilities=probabilities)
expected = report_document(result, settings=doc["settings"])
for key in ("provenance", "parameters", "results"):
    assert doc[key] == expected[key], key
assert doc["settings"]["schema_version"] == config["schema_version"]
assert doc["settings"]["estimator"] == config["estimator"]
assert doc["settings"]["fixed_location"] == location
assert doc["settings"]["precision_status"] == "not_assessed"
assert doc["parameters"][-1]["coordinate"] == "gp.shape_xi"
assert doc["method_qualification"] == doc["legacy_comparison_status"] == "not_established_by_formatter"
assert all(row["precision_state"] == "not_assessed" for row in doc["results"])
assert (destination / "source-ams.csv").read_bytes() == raw
assert (destination / "source-settings.json").read_bytes() == config_bytes
assert any("Low-discharge advisory:" in warning for warning in doc["warnings"])
assert not model.predictive_moment_exists(2)
if location is None:
    assert not model.predictive_moment_exists(1)
    assert any("raw posterior predictive mean and variance diverge" in warning for warning in doc["warnings"])
else:
    assert model.predictive_moment_exists(1)
    assert any("raw posterior predictive variance diverges" in warning for warning in doc["warnings"])
"""
    for location in ("fixed", "free", "free-exact"):
        stem = f"bayesian-gp-{location}-location-estimated-shape"
        if location == "free-exact":
            source = output / "bayesian-gp-fixed-location-estimated-shape-ams.csv"
            original = output / "bayesian-gp-free-location-estimated-shape-settings.json"
            config = json.loads(original.read_bytes())
            config.update(
                source_format="year_ams_csv",
                source="synthetic exact annual maxima for free-location estimated-shape GP",
            )
            settings = output / f"{stem}-settings.json"
            settings.write_text(json.dumps(config), encoding="utf-8")
        else:
            source = output / f"{stem}-ams.csv"
            settings = output / f"{stem}-settings.json"
        destination = output / f"{stem}-report"
        args = [str(console), "fit", "--ams", str(source), "--settings", str(settings), "--output"]
        _invoke([*args, str(destination)], cwd=output, env=env, expected_code=0)
        _invoke(
            [str(interpreter), "-c", direct_probe, str(source), str(settings), str(destination)],
            cwd=output,
            env=env,
            expected_code=0,
            label=f"direct installed {location}-location estimated-shape GP report comparison",
        )
        replay = output / f"{stem}-replay"
        _invoke([*args, str(replay)], cwd=output, env=env, expected_code=0)
        if any(item.read_bytes() != (replay / item.name).read_bytes() for item in destination.iterdir()):
            msg = "estimated-shape GP installed seeded replay differs"
            raise RuntimeError(msg)
        plotted = output / f"{stem}-plot"
        if location == "free":
            refusal = _invoke([*args, str(plotted), "--frequency-report"], cwd=output, env=env, expected_code=2)
            if plotted.exists() or "requires exact systematic Year,AMS CSV" not in refusal.stderr:
                msg = "classified estimated-shape GP plot request was not explicitly refused"
                raise RuntimeError(msg)
        else:
            _invoke([*args, str(plotted), "--frequency-report"], cwd=output, env=env, expected_code=0)
            _check_frequency_files(plotted, destination, source=source, settings=settings)
            _check_gp_shape_plot_content(plotted, free=location == "free-exact")
            incomplete = output / f"{stem}-incomplete.csv"
            incomplete.write_bytes(source.read_bytes().replace(b"2002,3.8\n", b""))
            refused = output / f"{stem}-incomplete-plot"
            refusal = _invoke(
                [
                    str(console),
                    "fit",
                    "--ams",
                    str(incomplete),
                    "--settings",
                    str(settings),
                    "--output",
                    str(refused),
                    "--frequency-report",
                ],
                cwd=output,
                env=env,
                expected_code=2,
            )
            if refused.exists() or "requires consecutive systematic years" not in refusal.stderr:
                msg = "incomplete estimated-shape GP plot request was not explicitly refused"
                raise RuntimeError(msg)


def _check_fixed_shape_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Run all four packaged fixed-shape settings through the actual installed executable."""
    ams = output / "bayesian-fixed-shape-ams.csv"
    for kind in ("gev-fixed", "gev-estimated", "lp3-fixed", "lp3-estimated"):
        settings = output / f"bayesian-fixed-shape-{kind}.json"
        destination = output / f"fixed-shape-{kind}"
        args = [str(console), "fit", "--ams", str(ams), "--settings", str(settings), "--output", str(destination)]
        _invoke([*args, "--frequency-report"], cwd=output, env=env, expected_code=0)
        doc = json.loads((destination / "results.json").read_bytes())
        if (
            doc["method_qualification"] != "not_established_by_formatter"
            or doc["provenance"]["input_sha256"] != sha256(ams.read_bytes()).hexdigest()
            or doc["provenance"]["settings_sha256"] != sha256(settings.read_bytes()).hexdigest()
            or (destination / "source-ams.csv").read_bytes() != ams.read_bytes()
            or (destination / "source-settings.json").read_bytes() != settings.read_bytes()
            or any(row["precision_state"] != "not_assessed" for row in doc["results"])
        ):
            msg = "installed fixed-shape provenance, source custody or precision state differs"
            raise RuntimeError(msg)
        means = [
            row["input_non_exceedance_probability"]
            for row in doc["results"]
            if row["meaning"] == "posterior_mean_quantile"
        ]
        if means != ([0.2] if kind == "lp3-estimated" else [0.2, 0.9]):
            msg = "installed fixed-shape design mean admission differs"
            raise RuntimeError(msg)
        for name in ("frequency.svg", "frequency-coordinates.csv", "report.html"):
            if not (destination / name).is_file():
                msg = f"installed fixed-shape frequency report missing {name}"
                raise RuntimeError(msg)
        with (destination / "frequency-coordinates.csv").open(encoding="utf-8", newline="") as stream:
            coordinates = list(csv.DictReader(stream))
        for row in coordinates:
            if row["series"] == "observed":
                continue
            canonical = doc["results"][int(row["result_row"]) - 1]
            if (
                row["meaning"] != canonical["meaning"]
                or float(row["discharge"]) != canonical["value"]
                or float(row["F"]) != canonical["input_non_exceedance_probability"]
                or row["precision_state"] != canonical["precision_state"]
            ):
                msg = "installed fixed-shape plot row differs from the numerical report"
                raise RuntimeError(msg)


def _check_scale_only_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Check both installed scale-only examples and paired static reports."""
    ams = output / "bayesian-fixed-shape-ams.csv"
    cases = (
        ("gev", -0.07289117345123168, 0.2564915610616419, 4.706103517538547, 0.25),
        ("lp3", -0.07668118704733129, 0.3556770120802124, 11.500040208924501, 0.65),
    )
    for family, mean_eta, reference, predictive, tolerance in cases:
        settings = output / f"bayesian-scale-only-{family}.json"
        target = output / f"scale-only-{family}"
        args = [str(console), "fit", "--ams", str(ams), "--settings", str(settings), "--output", str(target)]
        _invoke(args, cwd=output, env=env, expected_code=0)
        doc = json.loads((target / "results.json").read_bytes())
        config = json.loads(settings.read_bytes())
        aep = next(p for p in doc["results"] if p["meaning"] == "expected_annual_exceedance_probability")
        quantile = next(
            p
            for p in doc["results"]
            if p["meaning"] == "posterior_predictive_quantile" and p["input_non_exceedance_probability"] == 0.9
        )
        means = [
            p["input_non_exceedance_probability"] for p in doc["results"] if p["meaning"] == "posterior_mean_quantile"
        ]
        coordinate = "gev.log_scale" if family == "gev" else "lp3.loge_sd_loge_flow"
        if (
            doc["method_qualification"] != "not_established_by_formatter"
            or doc["provenance"]["input_sha256"] != sha256(ams.read_bytes()).hexdigest()
            or doc["provenance"]["settings_sha256"] != sha256(settings.read_bytes()).hexdigest()
            or (target / "source-ams.csv").read_bytes() != ams.read_bytes()
            or (target / "source-settings.json").read_bytes() != settings.read_bytes()
            or doc["settings"]["schema_version"] != config["schema_version"]
            or doc["settings"]["fixed_log_scale"] is not None
            or doc["settings"]["fixed_location"] != config["fixed_location"]
            or doc["settings"]["fixed_shape"] != config["fixed_shape"]
            or len(doc["parameters"]) != 1
            or doc["parameters"][0]["coordinate"] != coordinate
            or any(row["precision_state"] != "not_assessed" for row in doc["results"])
            or not isclose(doc["parameters"][0]["mean"], mean_eta, abs_tol=0.025, rel_tol=0)
            or not isclose(aep["value"], reference, abs_tol=0.012, rel_tol=0)
            or not isclose(quantile["value"], predictive, abs_tol=tolerance, rel_tol=0)
            or means != ([0.2, 0.9] if family == "gev" else [0.2])
        ):
            msg = "installed scale-only posterior reference or source identity differs"
            raise RuntimeError(msg)
        plotted = output / f"scale-only-{family}-plot"
        _invoke([*args[:-1], str(plotted), "--frequency-report"], cwd=output, env=env, expected_code=0)
        _check_frequency_files(plotted, target, source=ams, settings=settings)
        label = (
            "fixed location=3.0, fixed EVT xi=-0.2, estimated log-scale"
            if family == "gev"
            else "fixed log-flow mean=0.5, fixed log-flow skew=1.0, estimated log-scale"
        )
        _check_issue63_plot_content(plotted, label=label, divergent=family == "lp3")


def _check_numerical_failure_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """The adverse GEV evaluation must report the application error, not a raw SciPy warning."""
    config = json.loads((output / "bayesian-fixed-shape-gev-estimated.json").read_bytes())
    config["fixed_shape"] = 0.0
    config["proposal"]["start"] = [1000.0, 0.0]
    settings = output / "adverse-gev-settings.json"
    settings.write_text(json.dumps(config), encoding="utf-8")
    destination = output / "adverse-gev-refused"
    completed = _invoke(
        [
            str(console),
            "fit",
            "--ams",
            str(output / "bayesian-fixed-shape-ams.csv"),
            "--settings",
            str(settings),
            "--output",
            str(destination),
        ],
        cwd=output,
        env=env,
        expected_code=2,
    )
    if (
        destination.exists()
        or "unresolved interior GEV log density" not in completed.stderr
        or "RuntimeWarning" in completed.stderr
    ):
        msg = f"installed GEV numerical refusal was not a clean diagnostic: {completed.stderr}"
        raise RuntimeError(msg)


def _check_multiple_thresholds_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    multiple = output / "multiple-threshold-report"
    _invoke(
        [
            str(console),
            "fit",
            "--ams",
            "classified-multiple-thresholds.json",
            "--settings",
            "classified-multiple-thresholds-settings.json",
            "--output",
            str(multiple),
            "--frequency-report",
        ],
        cwd=output,
        env=env,
        expected_code=0,
    )
    with (multiple / "exposure-positions.csv").open(encoding="utf-8", newline="") as handle:
        fractions = [(row["AEP_numerator"], row["AEP_denominator"]) for row in csv.DictReader(handle)]
    if fractions != [("9", "160"), ("3", "20"), ("39", "160"), ("87", "220"), ("61", "110"), ("33", "40")]:
        msg = "installed historical multiple-threshold coordinates disagree with the six exact reference positions"
        raise RuntimeError(msg)


def _check_systematic_censor_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    source, settings = output / "classified-censor-ranks.json", output / "classified-censor-ranks-settings.json"
    args = [str(console), "fit", "--ams", str(source), "--settings", str(settings), "--output"]
    plain, plotted = output / "censor-ranks-plain", output / "censor-ranks-plot"
    _invoke([*args, str(plain)], cwd=output, env=env, expected_code=0)
    _invoke([*args, str(plotted), "--frequency-report"], cwd=output, env=env, expected_code=0)
    for path in plain.iterdir():
        if path.read_bytes() != (plotted / path.name).read_bytes():
            msg = f"systematic censor plot changed {path.name}"
            raise RuntimeError(msg)
    if (plotted / "source-exposure.json").read_bytes() != source.read_bytes() or (
        plotted / "source-settings.json"
    ).read_bytes() != settings.read_bytes():
        msg = "systematic censor report changed source snapshots"
        raise RuntimeError(msg)
    with (plotted / "censor-rank-bounds.csv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    fractions = [(row["AEP_min"], row["AEP_max"]) for row in rows]
    if (
        fractions
        != [
            ("28/31", "28/31"),
            ("8/31", "18/31"),
            ("13/31", "23/31"),
            ("3/31", "13/31"),
            ("3/31", "23/31"),
            ("3/31", "23/31"),
        ]
        or rows[3]["svg_y_upper"]
    ):
        msg = "installed censor rank bounds differ from the independent six-year reference"
        raise RuntimeError(msg)
    _check_systematic_censor_graphics(plotted)


def _check_systematic_censor_graphics(plotted: Path) -> None:
    svg = (plotted / "frequency.svg").read_text(encoding="utf-8")
    html = (plotted / "report.html").read_text(encoding="utf-8")
    with (plotted / "frequency-coordinates.csv").open(encoding="utf-8", newline="") as handle:
        years = [row["year"] for row in csv.DictReader(handle) if row["series"] == "observed"]
    if (
        years != ["2000"]
        or svg.count('data-series="observed"') != 1
        or svg.count('data-series="censor-rank-bound"') != 5
        or "Up arrows: no upper discharge bound" not in svg
        or "Pointwise posterior quantile interval (mass=0.9)" not in svg
        or "not jointly feasible regions" not in html
    ):
        msg = "installed censor plot lost distinct empirical bounds or posterior limits"
        raise RuntimeError(msg)


def _check_exposure_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    source, settings = output / "classified-exposure.json", output / "classified-exposure-settings.json"
    plotted = output / "exposure-frequency"
    args = [str(console), "fit", "--ams", str(source), "--settings", str(settings), "--output"]
    _invoke([*args, str(plotted), "--frequency-report"], cwd=output, env=env, expected_code=0)
    doc = json.loads((plotted / "results.json").read_text(encoding="utf-8"))
    aep = next(point for point in doc["results"] if point["meaning"] == "expected_annual_exceedance_probability")
    if (
        doc["method_qualification"] != "not_established_by_formatter"
        or doc["provenance"]["input_sha256"] != sha256(source.read_bytes()).hexdigest()
        or doc["provenance"]["settings_sha256"] != sha256(settings.read_bytes()).hexdigest()
        or (plotted / "source-exposure.json").read_bytes() != source.read_bytes()
        or (plotted / "source-settings.json").read_bytes() != settings.read_bytes()
        or aep["precision_state"] != "not_assessed"
        or not isclose(aep["value"], 0.2835482191623322, rel_tol=0, abs_tol=0.019754)
    ):
        msg = "installed classified exposure reference, provenance or precision state differs"
        raise RuntimeError(msg)
    for name in (
        "results.csv",
        "report.txt",
        "frequency.svg",
        "frequency-coordinates.csv",
        "report.html",
        "exposure-positions.csv",
    ):
        if not (plotted / name).is_file():
            msg = f"classified exposure installed report missing {name}"
            raise RuntimeError(msg)

    estimated_settings = output / "classified-exposure-estimated-settings.json"
    estimated = output / "exposure-estimated-frequency"
    _invoke(
        [
            str(console),
            "fit",
            "--ams",
            str(source),
            "--settings",
            str(estimated_settings),
            "--output",
            str(estimated),
            "--frequency-report",
        ],
        cwd=output,
        env=env,
        expected_code=0,
    )
    doc = json.loads((estimated / "results.json").read_text(encoding="utf-8"))
    aep = next(point for point in doc["results"] if point["meaning"] == "expected_annual_exceedance_probability")
    if (
        len(doc["parameters"]) != 2
        or not isclose(aep["value"], 0.2587808893583806, rel_tol=0, abs_tol=0.018805)
        or any(point["precision_state"] != "not_assessed" for point in doc["results"])
        or (estimated / "source-exposure.json").read_bytes() != source.read_bytes()
        or (estimated / "source-settings.json").read_bytes() != estimated_settings.read_bytes()
        or not (estimated / "exposure-positions.csv").is_file()
    ):
        msg = "installed estimated-scale exposure reference, precision or source custody differs"
        raise RuntimeError(msg)


def _check_family_exposure_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    for family, reference, tolerance in (("gev", 0.5510901969, 0.012), ("lp3", 0.4218450001, 0.008)):
        source = output / f"classified-exposure-{family}.json"
        settings = output / f"classified-exposure-{family}-settings.json"
        destination = output / f"{family}-exposure-report"
        args = [str(console), "fit", "--ams", str(source), "--settings", str(settings), "--output"]
        _invoke([*args, str(destination)], cwd=output, env=env, expected_code=0)
        doc = json.loads((destination / "results.json").read_text(encoding="utf-8"))
        aep = next(point for point in doc["results"] if point["meaning"] == "expected_annual_exceedance_probability")
        if (
            doc["provenance"]["method_version"] != "explicit-classified-exposure-estimated-scale-family-posterior/1"
            or doc["provenance"]["input_sha256"] != sha256(source.read_bytes()).hexdigest()
            or doc["provenance"]["settings_sha256"] != sha256(settings.read_bytes()).hexdigest()
            or doc["settings"]["declared_year_count"] != 13
            or doc["settings"]["informative_year_count"] != 11
            or len(doc["parameters"]) != 2
            or not isclose(aep["value"], reference, rel_tol=0, abs_tol=tolerance)
            or any(point["precision_state"] != "not_assessed" for point in doc["results"])
            or (destination / "source-exposure.json").read_bytes() != source.read_bytes()
            or (destination / "source-settings.json").read_bytes() != settings.read_bytes()
        ):
            msg = f"installed {family} exposure reference, precision or source custody differs"
            raise RuntimeError(msg)
        replay = output / f"{family}-exposure-replay"
        _invoke(
            [
                str(console),
                "fit",
                "--ams",
                str(destination / "source-exposure.json"),
                "--settings",
                str(destination / "source-settings.json"),
                "--output",
                str(replay),
            ],
            cwd=output,
            env=env,
            expected_code=0,
        )
        if any(item.read_bytes() != (replay / item.name).read_bytes() for item in destination.iterdir()):
            msg = f"installed {family} classified exposure replay differs"
            raise RuntimeError(msg)
        refused = output / f"{family}-exposure-plot-refused"
        _invoke([*args, str(refused), "--frequency-report"], cwd=output, env=env, expected_code=2)
        if refused.exists():
            msg = "unadmitted family exposure plot created an output directory"
            raise RuntimeError(msg)


def _check_shared_rating_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Exercise the byte-pinned example against independent true-flow references."""
    ams = output / "bayesian-shared-rating-ams.csv"
    config = output / "bayesian-shared-rating-settings.json"
    target = output / "bayesian-shared-rating-report"
    args = [str(console), "fit", "--ams", str(ams), "--settings", str(config)]
    _invoke([*args, "--output", str(target)], cwd=output, env=env, expected_code=0)
    doc = json.loads((target / "results.json").read_text(encoding="utf-8"))
    if (
        doc["provenance"]["method_id"] != "correlated-rating-error"
        or doc["provenance"]["input_sha256"] != sha256(ams.read_bytes()).hexdigest()
        or doc["provenance"]["settings_sha256"] != sha256(config.read_bytes()).hexdigest()
        or doc["settings"]["prediction_quantity"] != "true_discharge"
        or doc["settings"]["measurement_law"] != "shared-log-multiplicative-epoch/1"
        or (target / "source-ams.csv").read_bytes() != ams.read_bytes()
        or (target / "source-settings.json").read_bytes() != config.read_bytes()
        or any(row["precision_state"] != "not_assessed" for row in doc["results"])
    ):
        msg = "installed rating report identity, source snapshots or precision labels differ"
        raise RuntimeError(msg)
    points = {row["meaning"]: row["value"] for row in doc["results"]}
    aep = points["expected_annual_exceedance_probability"]
    if not (
        abs(aep - 0.21565466861111127) <= 6 * sqrt(0.02254063937341085 / 4000)
        and 2.726356950510948 <= points["posterior_predictive_quantile"] <= 2.915868538192662
    ):
        msg = "installed rating example disagrees with independent true-flow reference"
        raise RuntimeError(msg)
    refused = output / "bayesian-shared-rating-plot-refused"
    _invoke([*args, "--output", str(refused), "--frequency-report"], cwd=output, env=env, expected_code=2)
    if refused.exists():
        msg = "unsupported shared rating frequency plot created a report bundle"
        raise RuntimeError(msg)

    # Derive the estimated-scale settings from the same packaged byte-pinned
    # synthetic record, preserving epoch and scenario declarations.
    estimated = json.loads(config.read_text(encoding="utf-8"))
    estimated["fixed_log_sd"] = None
    for key in ("prior", "proposal"):
        estimated[key]["coordinates"] = ["lognormal.mean_loge_flow", "lognormal.loge_sd_loge_flow"]
        estimated[key]["means"] = [0.1, log(0.6)]
        estimated[key]["covariance"] = [[0.64, 0.04], [0.04, 0.1225]]
    estimated["sampling"]["maximum_single_weight"] = 0.004
    estimated_config = output / "bayesian-shared-rating-estimated-settings.json"
    estimated_config.write_text(json.dumps(estimated), encoding="utf-8")
    estimated_target = output / "bayesian-shared-rating-estimated-report"
    estimated_args = [str(console), "fit", "--ams", str(ams), "--settings", str(estimated_config)]
    _invoke([*estimated_args, "--output", str(estimated_target)], cwd=output, env=env, expected_code=0)
    doc = json.loads((estimated_target / "results.json").read_text(encoding="utf-8"))
    points = {row["meaning"]: row["value"] for row in doc["results"]}
    if (
        doc["provenance"]["method_version"] != "explicit-shared-rating-lognormal-posterior/2"
        or doc["provenance"]["input_sha256"] != sha256(ams.read_bytes()).hexdigest()
        or doc["provenance"]["settings_sha256"] != sha256(estimated_config.read_bytes()).hexdigest()
        or doc["settings"]["prediction_quantity"] != "true_discharge"
        or doc["settings"]["rating_settings_sha256"]
        != sha256(
            json.dumps(estimated["rating"], sort_keys=True, ensure_ascii=True, separators=(",", ":")).encode()
        ).hexdigest()
        or (estimated_target / "source-ams.csv").read_bytes() != ams.read_bytes()
        or (estimated_target / "source-settings.json").read_bytes() != estimated_config.read_bytes()
        or len(doc["parameters"]) != 2
        or "posterior_mean_quantile" in points
        or any(row["precision_state"] != "not_assessed" for row in doc["results"])
    ):
        msg = "estimated shared-rating installed report source, model or undefined-mean identity differs"
        raise RuntimeError(msg)
    if not (
        abs(points["expected_annual_exceedance_probability"] - 0.1808009809220438)
        <= 6 * sqrt(0.038332535661485506 / 4000)
        and 2.471304938019021 <= points["posterior_predictive_quantile"] <= 2.7600209866982035
    ):
        msg = "estimated shared-rating installed posterior output disagrees with independent reference"
        raise RuntimeError(msg)


def _check_combined_exposure_rating_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Exercise the combined fixed-scale reference and its immutable JSON replay."""
    source = output / "classified-exposure-shared-rating.json"
    settings = output / "classified-exposure-shared-rating-settings.json"
    target = output / "combined-exposure-rating-report"
    args = [str(console), "fit", "--ams", str(source), "--settings", str(settings)]
    _invoke([*args, "--output", str(target)], cwd=output, env=env, expected_code=0)
    doc = json.loads((target / "results.json").read_text(encoding="utf-8"))
    config = json.loads(settings.read_text(encoding="utf-8"))
    rating = json.dumps(config["rating"], allow_nan=False, sort_keys=True, ensure_ascii=True, separators=(",", ":"))
    reported = doc["settings"]
    if (
        doc["provenance"]["method_version"] != "explicit-classified-exposure-shared-rating-lognormal-posterior/1"
        or doc["provenance"]["input_sha256"] != sha256(source.read_bytes()).hexdigest()
        or doc["provenance"]["settings_sha256"] != sha256(settings.read_bytes()).hexdigest()
        or reported["rating_settings_sha256"] != sha256(rating.encode()).hexdigest()
        or reported["rating"] != rating
        or reported["observation_frame"] != "measured_discharge"
        or reported["threshold_frame"] != "measured_discharge"
        or reported["prediction_quantity"] != "true_discharge"
        or (target / "source-exposure.json").read_bytes() != source.read_bytes()
        or (target / "source-settings.json").read_bytes() != settings.read_bytes()
        or (target / "source-ams.csv").exists()
        or any(row["precision_state"] != "not_assessed" for row in doc["results"])
    ):
        msg = "installed combined exposure-rating report identity, frames or source snapshots differ"
        raise RuntimeError(msg)
    counts = json.loads(reported["source_observation_counts"])
    if (
        reported["declared_year_count"] != 8
        or reported["informative_year_count"] != 7
        or counts["exact"] != 2
        or counts["right_censored"] != 1
        or counts["missing"] != 1
        or reported["counted_years_at_or_below"] != 2
        or reported["counted_years_above"] != 2
        or reported["epoch_count"] != 2
        or reported["scenario_count"] != 2
        or "likelihood_ledger_at_posterior_mean_coordinate" in reported
    ):
        msg = "installed combined exposure-rating report does not conserve source counts or scenario identity"
        raise RuntimeError(msg)
    mean = doc["parameters"][0]["mean"]
    points = {row["meaning"]: row["value"] for row in doc["results"]}
    if abs(mean - 0.24614045587506636) > 6 * sqrt(0.09191224988889826 / 4000) or not isclose(
        points["quantile_at_expected_parameters"],
        exp(mean + 0.6 * NormalDist().inv_cdf(0.9)),
        rel_tol=1e-12,
    ):
        msg = "installed combined exposure-rating fit disagrees with frozen posterior or true-flow reference"
        raise RuntimeError(msg)
    replay = output / "combined-exposure-rating-replay"
    _invoke(
        [
            str(console),
            "fit",
            "--ams",
            str(target / "source-exposure.json"),
            "--settings",
            str(target / "source-settings.json"),
            "--output",
            str(replay),
        ],
        cwd=output,
        env=env,
        expected_code=0,
    )
    if any(item.read_bytes() != (replay / item.name).read_bytes() for item in target.iterdir()):
        msg = "installed combined exposure-rating replay differs from original bundle"
        raise RuntimeError(msg)
    refused = output / "combined-exposure-rating-plot-refused"
    _invoke([*args, "--output", str(refused), "--frequency-report"], cwd=output, env=env, expected_code=2)
    if refused.exists():
        msg = "unsupported combined exposure-rating plot published an output bundle"
        raise RuntimeError(msg)


def _check_estimated_combined_rating_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Check estimated-scale example, independent true-discharge reference and replay."""
    source = output / "classified-exposure-shared-rating.json"
    settings = output / "classified-exposure-shared-rating-estimated-settings.json"
    target = output / "estimated-combined-rating-report"
    args = [str(console), "fit", "--ams", str(source), "--settings", str(settings)]
    _invoke([*args, "--output", str(target)], cwd=output, env=env, expected_code=0)
    doc = json.loads((target / "results.json").read_text(encoding="utf-8"))
    config = json.loads(settings.read_text(encoding="utf-8"))
    rating = json.dumps(config["rating"], allow_nan=False, sort_keys=True, ensure_ascii=True, separators=(",", ":"))
    reported = doc["settings"]
    if (
        doc["provenance"]["method_version"] != "explicit-classified-exposure-shared-rating-lognormal-posterior/2"
        or doc["provenance"]["input_sha256"] != sha256(source.read_bytes()).hexdigest()
        or doc["provenance"]["settings_sha256"] != sha256(settings.read_bytes()).hexdigest()
        or reported["rating_settings_sha256"] != sha256(rating.encode()).hexdigest()
        or reported["rating"] != rating
        or reported["prediction_quantity"] != "true_discharge"
        or reported["declared_year_count"] != 8
        or reported["informative_year_count"] != 7
        or reported["counted_years_at_or_below"] != 2
        or reported["counted_years_above"] != 2
        or reported["epoch_count"] != 2
        or reported["scenario_count"] != 2
        or (target / "source-exposure.json").read_bytes() != source.read_bytes()
        or (target / "source-settings.json").read_bytes() != settings.read_bytes()
        or (target / "source-ams.csv").exists()
        or len(doc["parameters"]) != 2
        or any(row["precision_state"] != "not_assessed" for row in doc["results"])
    ):
        msg = "installed estimated combined rating identity, coordinates or source custody differs"
        raise RuntimeError(msg)
    mean_levels = [row["input_probability"] for row in doc["results"] if row["meaning"] == "posterior_mean_quantile"]
    upper = {row["meaning"]: row["value"] for row in doc["results"] if row["input_probability"] == 0.9}
    aep = next(row["value"] for row in doc["results"] if row["meaning"] == "expected_annual_exceedance_probability")
    mu, eta = (parameter["mean"] for parameter in doc["parameters"])
    if (
        mean_levels != [0.2, 0.5]
        or abs(aep - 0.2630742651750567) > 6 * sqrt(0.03696216741801216 / 4000)
        or not 3.191921183544964 <= upper["posterior_predictive_quantile"] <= 3.591009636825832
        or not isclose(
            upper["quantile_at_expected_parameters"],
            exp(mu + exp(eta) * NormalDist().inv_cdf(0.9)),
            rel_tol=1e-12,
        )
    ):
        msg = "installed estimated combined rating posterior or divergent-moment disposition differs"
        raise RuntimeError(msg)
    replay = output / "estimated-combined-rating-replay"
    _invoke(
        [
            str(console),
            "fit",
            "--ams",
            str(target / "source-exposure.json"),
            "--settings",
            str(target / "source-settings.json"),
            "--output",
            str(replay),
        ],
        cwd=output,
        env=env,
        expected_code=0,
    )
    if any(item.read_bytes() != (replay / item.name).read_bytes() for item in target.iterdir()):
        msg = "installed estimated combined rating replay differs"
        raise RuntimeError(msg)
    refused = output / "estimated-combined-rating-plot-refused"
    _invoke([*args, "--output", str(refused), "--frequency-report"], cwd=output, env=env, expected_code=2)
    if refused.exists():
        msg = "unsupported estimated combined rating plot produced output"
        raise RuntimeError(msg)


def _check_arr_threshold_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Verify independent ARR examples, explicit atom and replay."""
    source = output / "bayesian-zero-threshold-ams.csv"
    for family, p0, aep, predictive, fitted, boundary in (
        ("ln", 0.4471257377925272, 0.2764371311037364, 2.772350317919988, 2.5071695361455504, 0.2),
        ("lp3", 0.25, 0.3258042445256427, 3.153059745364372, 2.901175899674888, 0.25),
    ):
        settings = output / f"bayesian-zero-threshold-{family}-settings.json"
        target = output / f"arr-threshold-{family}"
        args = [str(console), "fit", "--ams", str(source), "--settings", str(settings)]
        _invoke([*args, "--output", str(target)], cwd=output, env=env, expected_code=0)
        doc = json.loads((target / "results.json").read_text(encoding="utf-8"))
        report = doc["settings"]
        if (
            doc["provenance"]["input_sha256"] != sha256(source.read_bytes()).hexdigest()
            or doc["provenance"]["settings_sha256"] != sha256(settings.read_bytes()).hexdigest()
            or (target / "source-ams.csv").read_bytes() != source.read_bytes()
            or (target / "source-settings.json").read_bytes() != settings.read_bytes()
            or report["declared_year_count"] != 7
            or report["informative_year_count"] != 5
            or report["threshold_year_count"] != 2
            or report["positive_year_count"] != 3
            or report["missing_year_count"] != 1
            or report["excluded_year_count"] != 1
            or any(row["precision_state"] != "not_assessed" for row in doc["results"])
        ):
            msg = "ARR threshold report source, count or precision mismatch"
            raise RuntimeError(msg)
        p0_actual = report["expected_threshold_probability"]
        tail = {
            row["input_discharge"]: row["value"]
            for row in doc["results"]
            if row["meaning"] == "expected_annual_exceedance_probability"
        }
        design = {
            (row["meaning"], row["input_non_exceedance_probability"]): row["value"]
            for row in doc["results"]
            if row["meaning"] in ("posterior_predictive_quantile", "quantile_at_expected_parameters")
        }
        if (
            abs(p0_actual - p0) > (0.03 if family == "ln" else 1e-12)
            or not isclose(tail[0], 1 - p0_actual, abs_tol=1e-12)
            or abs(tail[1] - aep) > 0.04
            or design["posterior_predictive_quantile", boundary] != 0
            or abs(design["posterior_predictive_quantile", 0.9] - predictive) > 0.3
            or abs(design["quantile_at_expected_parameters", 0.9] - fitted) > 0.3
        ):
            msg = "ARR threshold report differs from independent quadrature or exact boundary"
            raise RuntimeError(msg)
        log_moments = {
            row["input_non_exceedance_probability"]
            for row in doc["results"]
            if row["meaning"] == "log10_quantile_posterior_moment"
        }
        if log_moments != ({0.9} if family == "lp3" else set()):
            msg = "ARR threshold report did not omit exactly the undefined log moments"
            raise RuntimeError(msg)
        replay = output / f"arr-threshold-{family}-replay"
        _invoke(
            [
                str(console),
                "fit",
                "--ams",
                str(target / "source-ams.csv"),
                "--settings",
                str(target / "source-settings.json"),
                "--output",
                str(replay),
            ],
            cwd=output,
            env=env,
            expected_code=0,
        )
        for filename in ("results.json", "results.csv", "report.txt"):
            if (target / filename).read_bytes() != (replay / filename).read_bytes():
                msg = f"ARR threshold replay differs: {filename}"
                raise RuntimeError(msg)
        plot = output / f"arr-threshold-{family}-plot"
        _invoke([*args, "--output", str(plot), "--frequency-report"], cwd=output, env=env, expected_code=2)
        if plot.exists():
            msg = "unsupported ARR threshold plot wrote an output directory"
            raise RuntimeError(msg)


def _check_positive_threshold_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Exercise both positive-threshold examples against independent #167 witnesses."""
    source = output / "bayesian-positive-threshold-ams.csv"
    for family, atom, expected_aep, predictive, boundary in (
        ("ln", 0.442466504, 0.158885871, 3.636482384, 0.2),
        ("lp3", 0.25, 0.244215756, 4.109680281, 0.25),
    ):
        settings = output / f"bayesian-positive-threshold-{family}-settings.json"
        target = output / f"arr-positive-threshold-{family}"
        args = [str(console), "fit", "--ams", str(source), "--settings", str(settings)]
        _invoke([*args, "--output", str(target)], cwd=output, env=env, expected_code=0)
        doc = json.loads((target / "results.json").read_text(encoding="utf-8"))
        report = doc["settings"]
        if (
            doc["provenance"]["method_version"] != "explicit-arr-positive-threshold-posterior/1"
            or report["threshold_discharge"] != 1
            or report["exact_exceedance_count"] != 3
            or report["threshold_year_count"] != 2
            or report["informative_year_count"] != 5
            or report["declared_year_count"] != 7
            or (target / "source-ams.csv").read_bytes() != source.read_bytes()
            or (target / "source-settings.json").read_bytes() != settings.read_bytes()
            or report["source_sha256"] != sha256(source.read_bytes()).hexdigest()
        ):
            msg = "positive-threshold fit changed the adopted source, settings or exposure"
            raise RuntimeError(msg)
        tail = {
            row["input_discharge"]: row["value"]
            for row in doc["results"]
            if row["meaning"] == "expected_annual_exceedance_probability"
        }
        design = {
            row["input_non_exceedance_probability"]: row["value"]
            for row in doc["results"]
            if row["meaning"] == "posterior_predictive_quantile"
        }
        logged = {
            row["input_non_exceedance_probability"]
            for row in doc["results"]
            if row["meaning"] == "log10_quantile_posterior_moment"
        }
        probability = report["expected_threshold_probability"]
        if (
            abs(probability - atom) > (0.03 if family == "ln" else 1e-12)
            or not isclose(tail[0], 1, abs_tol=1e-12)
            or not isclose(tail[1], 1 - probability, abs_tol=1e-12)
            or abs(tail[2.718281828459045] - expected_aep) > 0.03
            or design[boundary] != 1
            or abs(design[0.9] - predictive) > 0.3
            or logged != {boundary, 0.9}
        ):
            msg = "positive-threshold fit differs from independent reference or atom boundary"
            raise RuntimeError(msg)


def _check_low_flow_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    screened, adopted, fitted = (output / name for name in ("low-flow-screened", "low-flow-adopted", "low-flow-fitted"))
    screen_args = [
        str(console),
        "screen-low-flow",
        "--ams",
        "low-flow-source.json",
        "--settings",
        "low-flow-screen-settings.json",
        "--output",
        str(screened),
    ]
    _invoke(screen_args, cwd=output, env=env, expected_code=0)
    raw_report = (screened / "screening.json").read_bytes()
    report = json.loads(raw_report)
    if (
        report["candidate_years"] != [2000, 2001]
        or report["status"] != "advisory_only"
        or (screened / "source.json").read_bytes() != (output / "low-flow-source.json").read_bytes()
    ):
        msg = "installed advisory screening altered source evidence or selected unexpected years"
        raise RuntimeError(msg)
    _invoke(screen_args, cwd=output, env=env, expected_code=2)
    decision = json.loads((output / "low-flow-decision-template.json").read_bytes())
    decision["screening_sha256"] = sha256(raw_report).hexdigest()
    decision_path = output / "low-flow-decision.json"
    decision_path.write_text(json.dumps(decision), encoding="utf-8")
    adopt_args = [
        str(console),
        "adopt-low-flow",
        "--screening",
        str(screened),
        "--decision",
        str(decision_path),
        "--output",
        str(adopted),
    ]
    _invoke(adopt_args, cwd=output, env=env, expected_code=0)
    ledger = json.loads((adopted / "adoption.json").read_bytes())
    derived = adopted / "likelihood-source.json"
    digest = sha256(derived.read_bytes()).hexdigest()
    if (
        ledger["likelihood_source_sha256"] != digest
        or ledger["declared_year_count"] != 13
        or ledger["informative_year_count"] != 11
        or ledger["likelihood_group_count"] != 0
        or (adopted / "decision.json").read_bytes() != decision_path.read_bytes()
    ):
        msg = "installed paired-censor adoption did not conserve source exposure or approval identity"
        raise RuntimeError(msg)
    fit_settings = json.loads((output / "low-flow-fit-settings-template.json").read_bytes())
    fit_settings["source_sha256"] = digest
    fit_settings["low_discharge_warning_threshold"] = 30.0
    settings_path = output / "low-flow-fit-settings.json"
    settings_path.write_text(json.dumps(fit_settings), encoding="utf-8")
    _invoke(
        [str(console), "fit", "--ams", str(derived), "--settings", str(settings_path), "--output", str(fitted)],
        cwd=output,
        env=env,
        expected_code=0,
    )
    fit = json.loads((fitted / "results.json").read_bytes())
    observed = [
        warning for warning in fit["warnings"] if "Low-discharge advisory:" in warning and "exact annual" in warning
    ]
    if (
        fit["provenance"]["input_sha256"] != digest
        or (fitted / "source-exposure.json").read_bytes() != derived.read_bytes()
        or (fitted / "source-settings.json").read_bytes() != settings_path.read_bytes()
        or fit["settings"]["low_discharge_warning_threshold"] != 30.0
        or ledger["threshold_decimal"] != "10.00"
        or len(observed) != 1
        or "year 2002" not in observed[0]
        or "year 2000" in observed[0]
        or "year 2001" in observed[0]
        or not isclose(fit["parameters"][0]["mean"], -0.2651979344558593, abs_tol=0.02, rel_tol=0)
    ):
        msg = "installed low-flow-to-fit example does not reproduce the independent posterior reference"
        raise RuntimeError(msg)


def _check_selected_h_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    ams = output / "selected-h-ams.csv"
    config = output / "selected-h-settings.json"
    settings = json.loads(config.read_bytes())
    target = output / "selected-h-report"
    _invoke(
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
    _invoke(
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


def _check_exported_examples(console: Path, output: Path, env: dict[str, str], wheel: Path) -> Path:
    """Exercise the public export command and check every bundled example byte."""
    listing = _invoke([str(console), "examples"], cwd=output, env=env, expected_code=0)
    destination = output / "examples"
    args = [str(console), "examples", "--output", str(destination)]
    _invoke(args, cwd=output, env=env, expected_code=0)
    prefix = "ffa_methods/resources/examples/"
    with ZipFile(wheel) as archive:
        expected = {
            name.removeprefix(prefix): archive.read(name)
            for name in archive.namelist()
            if name.startswith(prefix) and not name.endswith("/")
        }
    listing_lines = listing.stdout.splitlines()
    listed = {line.strip().split()[0] for line in listing_lines if line.startswith("  ")}
    _invoke(args, cwd=output, env=env, expected_code=2)
    exported = {path.name: path.read_bytes() for path in destination.iterdir()}
    if not expected or listed != set(expected) or exported != expected:
        msg = "installed example listing/export differs from bundled wheel resources"
        raise RuntimeError(msg)
    for name in expected:
        if name.endswith("-template.json") and f"  {name} (template; analyst input required)" not in listing_lines:
            msg = f"installed example listing lacks analyst-input template label: {name}"
            raise RuntimeError(msg)
    print(f"Installed listing and export match all {len(expected)} approved example files", flush=True)
    return destination


def _check_exposure_and_selection(console: Path, output: Path, env: dict[str, str]) -> None:
    _check_exposure_installed(console, output, env)
    _check_systematic_censor_installed(console, output, env)
    _check_family_exposure_installed(console, output, env)
    _check_multiple_thresholds_installed(console, output, env)
    _check_shared_rating_installed(console, output, env)
    _check_combined_exposure_rating_installed(console, output, env)
    _check_estimated_combined_rating_installed(console, output, env)
    _check_arr_threshold_installed(console, output, env)
    _check_positive_threshold_installed(console, output, env)
    _check_low_flow_installed(console, output, env)
    _check_selected_h_installed(console, output, env)


def smoke_installed(dist_dir: Path) -> None:
    """Check version/help/rejection, import origin and offline packaged resources."""
    wheels = sorted(dist_dir.glob("ffa_toolkit-*.whl"))
    if len(wheels) != 1:
        msg = f"expected exactly one project wheel in {dist_dir}"
        raise ValueError(msg)
    wheel = wheels[0].resolve()
    repo_root = Path(__file__).resolve().parents[1]
    started = perf_counter()

    with tempfile.TemporaryDirectory(prefix="ffa-installed-") as folder:
        work = Path(folder)
        environment = work / "venv"
        output = work / "outside-checkout"
        output.mkdir()
        env = os.environ.copy()
        env.pop("PYTHONPATH", None)
        env["PYTHONNOUSERSITE"] = "1"
        _invoke(
            [sys.executable, "-m", "venv", str(environment)],
            cwd=output,
            env=env,
            expected_code=0,
            label="create clean virtual environment",
        )
        interpreter = environment / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
        console = environment / ("Scripts/ffa.exe" if os.name == "nt" else "bin/ffa")
        _invoke(
            [str(interpreter), "-m", "pip", "install", str(wheel)],
            cwd=output,
            env=env,
            expected_code=0,
            label="install wheel and dependencies",
        )

        probe = """
import json
import platform
import sys
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path
import ffa_methods
site_path = Path(ffa_methods.__file__).resolve()
assert site_path.is_relative_to(Path(sys.argv[1]).resolve()), site_path
assert not site_path.is_relative_to(Path(sys.argv[2]).resolve()), site_path
assert version("ffa-toolkit") == ffa_methods.__version__
root = files("ffa_methods")
registry = json.loads(root.joinpath("resources/method-registry.json").read_text(encoding="utf-8"))
assert registry["compatibility_profile"] == "tuflow-bmt-flike-5.0.306.0-file3.10"
assert "LEGACY_SAMPLES" in root.joinpath("resources/references.md").read_text(encoding="utf-8")
assert "TUFLOW/BMT" in root.joinpath("resources/compatibility-contract.md").read_text(encoding="utf-8")
print(f"wheel import: {site_path}")
print(f"environment: {platform.platform()}, Python {platform.python_version()}, "
      f"NumPy {version('numpy')}, SciPy {version('scipy')}")
"""
        origin = _invoke(
            [str(interpreter), "-c", probe, str(environment), str(repo_root)],
            cwd=output,
            env=env,
            expected_code=0,
            label="installed import origin and resource probe",
        )
        print(origin.stdout.strip(), flush=True)
        if not console.is_file():
            msg = f"wheel did not install the expected console entry point: {console}"
            raise RuntimeError(msg)
        version_result = _invoke(
            [str(interpreter), "-m", "ffa_methods", "--version"],
            cwd=output,
            env=env,
            expected_code=0,
        )
        metadata = _invoke(
            [str(interpreter), "-c", "from importlib.metadata import version; print(version('ffa-toolkit'))"],
            cwd=output,
            env=env,
            expected_code=0,
            label="installed distribution metadata",
        ).stdout.strip()
        if f"ffa {metadata}" not in version_result.stdout:
            msg = f"CLI version does not match installed distribution: {version_result.stdout!r}"
            raise RuntimeError(msg)
        help_result = _invoke(
            [str(interpreter), "-m", "ffa_methods", "--help"],
            cwd=output,
            env=env,
            expected_code=0,
        )
        if "--version" not in help_result.stdout:
            msg = "installed CLI help does not describe version option"
            raise RuntimeError(msg)
        console_version = _invoke([str(console), "--version"], cwd=output, env=env, expected_code=0)
        console_help = _invoke([str(console), "--help"], cwd=output, env=env, expected_code=0)
        if console_version.stdout != version_result.stdout or console_help.stdout != help_result.stdout:
            msg = "installed ffa console entry point differs from python -m ffa_methods"
            raise RuntimeError(msg)
        explain_result = _invoke(
            [str(console), "explain", "quantile-estimands", "--format", "json"],
            cwd=output,
            env=env,
            expected_code=0,
        )
        guidance = json.loads(explain_result.stdout)
        if (
            guidance["schema_version"] != "ffa-method-guidance/1"
            or len(guidance["methods"]) != 1
            or guidance["methods"][0]["method_id"] != "quantile-estimands"
        ):
            msg = "installed guidance output does not match bundled method register"
            raise RuntimeError(msg)
        _check_installed_method_pages(console, output, env)
        output = _check_exported_examples(console, output, env, wheel)
        second = shutil.copytree(output, work / "exposure-examples")
        destination = output / "fixed-gev-report"
        fit_args = [
            str(console),
            "fit",
            "--ams",
            "fixed-gev-ams.csv",
            "--settings",
            "fixed-gev-settings.json",
            "--output",
            str(destination),
        ]
        _invoke(fit_args, cwd=output, env=env, expected_code=0)
        published = json.loads((destination / "results.json").read_text(encoding="utf-8"))
        if (
            published["method_qualification"] != "not_established_by_formatter"
            or len(published["results"]) != 4
            or published["results"][0]["meaning"] != "deterministic_fitted_quantile"
            or published["parameters"][0]["summary_kind"] != "point_estimate"
            or not published["provenance"]["input_sha256"]
            or not published["provenance"]["settings_sha256"]
        ):
            msg = "installed wheel fixed-H mathematical fit has invalid quantities or provenance"
            raise RuntimeError(msg)
        _invoke(fit_args, cwd=output, env=env, expected_code=2)
        plotted = output / "fixed-gev-frequency-report"
        _invoke([*fit_args[:-1], str(plotted), "--frequency-report"], cwd=output, env=env, expected_code=0)
        _check_frequency_files(
            plotted,
            destination,
            source=output / "fixed-gev-ams.csv",
            settings=output / "fixed-gev-settings.json",
        )
        # Two disjoint workspaces share only the read-only wheel installation.
        # Within each group replays and deliberate collisions must stay ordered.
        with ThreadPoolExecutor(max_workers=1) as worker:
            independent = worker.submit(_check_exposure_and_selection, console, second, env)
            _check_ordinary_walkthrough(console, output, env)
            _check_ordinary_installed(console, output, env)
            _check_gev_support_report(console, output, env)
            _check_bayesian_installed(console, output, env)
            _check_regional_installed(console, output, env)
            _check_regional_plot_installed(console, output, env)
            _check_precision_installed(console, output, env, repo_root / "tests/fixtures/withdrawn-reference")
            _check_additional_installed(console, output, env)
            _check_gp_free_location_installed(console, output, env)
            _check_gp_shape_installed(console, interpreter, output, env)
            _check_fixed_shape_installed(console, output, env)
            _check_scale_only_installed(console, output, env)
            _check_numerical_failure_installed(console, output, env)
            independent.result()
        reference = _invoke([str(console), "references", "ARR3"], cwd=output, env=env, expected_code=0)
        if "### ARR3" not in reference.stdout or "2.6.3.6" not in reference.stdout:
            msg = "installed offline reference register lacks the pinned ARR citation"
            raise RuntimeError(msg)
        _invoke([str(console), "explain", "no-such-method"], cwd=output, env=env, expected_code=2)
        _invoke([str(console), "references", "no-such-source"], cwd=output, env=env, expected_code=2)
        for arguments in ([], ["fit"], ["--unknown-option"]):
            _invoke([str(interpreter), "-m", "ffa_methods", *arguments], cwd=output, env=env, expected_code=2)
            _invoke([str(console), *arguments], cwd=output, env=env, expected_code=2)
    print(f"smoke total including environment setup and cleanup: {perf_counter() - started:.2f}s", flush=True)
    print(f"installed wheel and console entry point passed outside checkout: {wheel.name}")


def main(args: list[str] | None = None) -> int:
    """Accept the build output directory as the sole argument."""
    argv = sys.argv[1:] if args is None else args
    if len(argv) != 1:
        msg = "usage: python scripts/smoke_installed.py DIST_DIRECTORY"
        raise SystemExit(msg)
    smoke_installed(Path(argv[0]).resolve())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
