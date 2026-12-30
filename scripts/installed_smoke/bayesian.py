"""Installed Bayesian examples, prior variants and numerical refusals."""

import csv
import json
from math import exp, isclose, sqrt
from pathlib import Path
from statistics import NormalDist

from .common import (
    FitCase,
    invoke,
    timed,
)


@timed
def check_regional_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    ams = output / "bayesian-censored-ams.csv"
    settings = output / "bayesian-regional-settings.json"
    destination = output / "bayesian-regional-report"
    case = FitCase(console, ams, settings, destination)
    doc = case.run(env)
    rows = {point["meaning"]: point for point in doc["results"]}
    if (
        doc["settings"]["prior_mode"] != "regional"
        or json.loads(doc["settings"]["prior_means"]) != [0.0, 0.0]
        or json.loads(doc["settings"]["prior_covariance"]) != [[0.16, 0.024], [0.024, 0.0144]]
        or json.loads(doc["settings"]["regional_prior_source"]) != json.loads(settings.read_bytes())["prior"]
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


@timed
def check_regional_plot_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Exercise the separate exact regional example, retaining prior and source custody."""
    ams = output / "bayesian-regional-exact-ams.csv"
    settings = output / "bayesian-regional-exact-settings.json"
    plain, plotted = output / "regional-exact", output / "regional-exact-plot"
    case = FitCase(console, ams, settings, plain)
    case.run(env)
    case.check_plot(env, plotted)
    _check_issue63_plot_content(plotted, label="supplied regional prior, estimated log SD", divergent=True)


@timed
def check_bayesian_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Check real console execution from admitted synthetic bytes outside checkout."""
    for kind in ("fixed", "censored", "shape"):
        ams = output / f"bayesian-{kind}-ams.csv"
        settings = output / f"bayesian-{kind}-settings.json"
        plotted = output / f"bayesian-{kind}-frequency-report"
        plot_supported = kind == "fixed"
        destination = plotted if plot_supported else output / f"bayesian-{kind}-report"
        case = FitCase(console, ams, settings, destination)
        doc = case.run(env, plotted=plot_supported)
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
        if plot_supported:
            replay = output / "bayesian-fixed-replay"
            case.check_replay(env, replay, plotted=True)
            FitCase(console, ams, settings, replay).invoke(env, expected_code=2)
            _check_fixed_plot_labels(plotted)
        else:
            case.check_plot_refused(env, plotted)
    bad_ams = output / "bayesian-invalid-ams.csv"
    bad_ams.write_bytes(b"Year,AMS\n2000,0\n")
    invalid_destination = output / "bayesian-invalid-report"
    invoke(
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


@timed
def check_precision_installed(console: Path, output: Path, env: dict[str, str], fixture_dir: Path) -> None:
    """Copy source-controlled refusal inputs, then exercise only the installed CLI."""
    ams = output / "bayesian-precision-ams.csv"
    settings = output / "bayesian-precision-settings.json"
    ams.write_bytes((fixture_dir / ams.name).read_bytes())
    settings.write_bytes((fixture_dir / settings.name).read_bytes())
    destination = output / "bayesian-precision-report"
    result = invoke(
        [str(console), "fit", "--ams", str(ams), "--settings", str(settings), "--output", str(destination)],
        cwd=output,
        env=env,
        expected_code=2,
    )
    if destination.exists() or "fixed_budget_reference/1 precision mode has been withdrawn" not in result.stderr:
        msg = "withdrawn precision settings must fail explicitly without publishing a report"
        raise RuntimeError(msg)


def _check_fixed_plot_labels(plotted: Path) -> None:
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


@timed
def check_additional_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Exercise the two new packaged schema examples with original source snapshots."""
    ams = output / "bayesian-additional-ams.csv"
    # Outward-rounded six reference SEs at the fixed 1600 draws.
    for kind, reference, tolerance in (("gumbel", 0.29331642628, 0.012244), ("gp", 0.27525059730, 0.006926)):
        settings = output / f"bayesian-{kind}-settings.json"
        destination = output / f"bayesian-{kind}-report"
        case = FitCase(console, ams, settings, destination)
        report = case.run(env)
        rows = {row["meaning"]: row for row in report["results"]}
        aep = rows["expected_annual_exceedance_probability"]
        if (
            not isclose(aep["value"], reference, rel_tol=0, abs_tol=tolerance)
            or aep["precision_state"] != "not_assessed"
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
        FitCase(console, exact, exact_settings, plotted).run(env, plotted=True)


@timed
def check_fixed_shape_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Run all four packaged fixed-shape settings through the actual installed executable."""
    ams = output / "bayesian-fixed-shape-ams.csv"
    for kind in ("gev-fixed", "gev-estimated", "lp3-fixed", "lp3-estimated"):
        settings = output / f"bayesian-fixed-shape-{kind}.json"
        destination = output / f"fixed-shape-{kind}"
        case = FitCase(console, ams, settings, destination)
        doc = case.run(env, plotted=True)
        if any(row["precision_state"] != "not_assessed" for row in doc["results"]):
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


@timed
def check_scale_only_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Check both installed scale-only examples and paired static reports."""
    ams = output / "bayesian-fixed-shape-ams.csv"
    cases = (
        ("gev", -0.07289117345123168, 0.2564915610616419, 4.706103517538547, 0.25),
        ("lp3", -0.07668118704733129, 0.3556770120802124, 11.500040208924501, 0.65),
    )
    for family, mean_eta, reference, predictive, tolerance in cases:
        settings = output / f"bayesian-scale-only-{family}.json"
        target = output / f"scale-only-{family}"
        case = FitCase(console, ams, settings, target)
        doc = case.run(env)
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
            doc["settings"]["schema_version"] != config["schema_version"]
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
        case.check_plot(env, plotted)
        label = (
            "fixed location=3.0, fixed EVT xi=-0.2, estimated log-scale"
            if family == "gev"
            else "fixed log-flow mean=0.5, fixed log-flow skew=1.0, estimated log-scale"
        )
        _check_issue63_plot_content(plotted, label=label, divergent=family == "lp3")


@timed
def check_numerical_failure_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """The adverse GEV evaluation must report the application error, not a raw SciPy warning."""
    config = json.loads((output / "bayesian-fixed-shape-gev-estimated.json").read_bytes())
    config["fixed_shape"] = 0.0
    config["proposal"]["start"] = [1000.0, 0.0]
    settings = output / "adverse-gev-settings.json"
    settings.write_text(json.dumps(config), encoding="utf-8")
    destination = output / "adverse-gev-refused"
    completed = invoke(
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
