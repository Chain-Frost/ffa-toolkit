"""Installed threshold models and analyst-approved low-flow treatment."""

import json
from hashlib import sha256
from math import isclose
from pathlib import Path

from .common import (
    FitCase,
    invoke,
    timed,
)


@timed
def check_arr_threshold_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Verify independent ARR examples, explicit atom and replay."""
    source = output / "bayesian-zero-threshold-ams.csv"
    for family, p0, aep, predictive, fitted, boundary in (
        ("ln", 0.4471257377925272, 0.2764371311037364, 2.772350317919988, 2.5071695361455504, 0.2),
        ("lp3", 0.25, 0.3258042445256427, 3.153059745364372, 2.901175899674888, 0.25),
    ):
        settings = output / f"bayesian-zero-threshold-{family}-settings.json"
        target = output / f"arr-threshold-{family}"
        case = FitCase(console, source, settings, target)
        doc = case.run(env)
        report = doc["settings"]
        if (
            report["declared_year_count"] != 7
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
        case.check_replay(env, replay)
        plot = output / f"arr-threshold-{family}-plot"
        case.check_plot_refused(env, plot)


@timed
def check_positive_threshold_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Exercise both positive-threshold examples against independent #167 witnesses."""
    source = output / "bayesian-positive-threshold-ams.csv"
    for family, atom, expected_aep, predictive, boundary in (
        ("ln", 0.442466504, 0.158885871, 3.636482384, 0.2),
        ("lp3", 0.25, 0.244215756, 4.109680281, 0.25),
    ):
        settings = output / f"bayesian-positive-threshold-{family}-settings.json"
        target = output / f"arr-positive-threshold-{family}"
        case = FitCase(console, source, settings, target)
        doc = case.run(env)
        report = doc["settings"]
        if (
            doc["provenance"]["method_version"] != "explicit-arr-positive-threshold-posterior/1"
            or report["threshold_discharge"] != 1
            or report["exact_exceedance_count"] != 3
            or report["threshold_year_count"] != 2
            or report["informative_year_count"] != 5
            or report["declared_year_count"] != 7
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
            or tail[0] != 1
            or not isclose(tail[1], 1 - probability, abs_tol=1e-12)
            or abs(tail[2.718281828459045] - expected_aep) > 0.03
            or design[boundary] != 1
            or abs(design[0.9] - predictive) > 0.3
            or logged != {boundary, 0.9}
        ):
            msg = "positive-threshold fit differs from independent reference or atom boundary"
            raise RuntimeError(msg)

    # Regression for a rounded weighted sum above 1 at Q=0, below the support.
    request = json.loads((output / "bayesian-positive-threshold-ln-settings.json").read_bytes())
    request["sampling"]["random_seed"] = 147
    config = output / "threshold-ln-seed147.json"
    config.write_text(json.dumps(request), encoding="utf-8")
    result = FitCase(console, source, config, output / "threshold-ln-seed147").run(env)
    aep = {
        row["input_discharge"]: row["value"]
        for row in result["results"]
        if row["meaning"] == "expected_annual_exceedance_probability"
    }
    if aep[0] != 1 or not 0 < aep[2.718281828459045] < aep[1] < 1:
        msg = "positive-threshold fit lost strict exceedance at the support boundary"
        raise RuntimeError(msg)


@timed
def check_low_flow_installed(console: Path, output: Path, env: dict[str, str]) -> None:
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
    invoke(screen_args, cwd=output, env=env, expected_code=0)
    raw_report = (screened / "screening.json").read_bytes()
    report = json.loads(raw_report)
    if (
        report["candidate_years"] != [2000, 2001]
        or report["status"] != "advisory_only"
        or (screened / "source.json").read_bytes() != (output / "low-flow-source.json").read_bytes()
    ):
        msg = "installed advisory screening altered source evidence or selected unexpected years"
        raise RuntimeError(msg)
    invoke(screen_args, cwd=output, env=env, expected_code=2)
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
    invoke(adopt_args, cwd=output, env=env, expected_code=0)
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
    invoke(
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
