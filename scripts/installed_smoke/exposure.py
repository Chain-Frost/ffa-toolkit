"""Installed censored, historical exposure and shared-rating workflows."""

import csv
import json
from dataclasses import replace
from hashlib import sha256
from math import exp, isclose, log, sqrt
from pathlib import Path
from statistics import NormalDist

from .common import (
    FitCase,
    invoke,
    timed,
)


@timed
def check_multiple_thresholds_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    multiple = output / "multiple-threshold-report"
    invoke(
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


@timed
def check_systematic_censor_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    source, settings = output / "classified-censor-ranks.json", output / "classified-censor-ranks-settings.json"
    plain, plotted = output / "censor-ranks-plain", output / "censor-ranks-plot"
    case = FitCase(console, source, settings, plain, snapshot="source-exposure.json")
    case.run(env)
    case.check_plot(env, plotted)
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


@timed
def check_exposure_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    source, settings = output / "classified-exposure.json", output / "classified-exposure-settings.json"
    plotted = output / "exposure-frequency"
    case = FitCase(console, source, settings, plotted, snapshot="source-exposure.json")
    doc = case.run(env, plotted=True)
    aep = next(point for point in doc["results"] if point["meaning"] == "expected_annual_exceedance_probability")
    if aep["precision_state"] != "not_assessed" or not isclose(
        aep["value"], 0.2835482191623322, rel_tol=0, abs_tol=0.019754
    ):
        msg = "installed classified exposure reference, provenance or precision state differs"
        raise RuntimeError(msg)
    if not (plotted / "exposure-positions.csv").is_file():
        msg = "classified exposure installed report missing exposure-positions.csv"
        raise RuntimeError(msg)

    estimated_settings = output / "classified-exposure-estimated-settings.json"
    estimated = output / "exposure-estimated-frequency"
    doc = replace(case, settings=estimated_settings, destination=estimated).run(env, plotted=True)
    aep = next(point for point in doc["results"] if point["meaning"] == "expected_annual_exceedance_probability")
    if (
        len(doc["parameters"]) != 2
        or not isclose(aep["value"], 0.2587808893583806, rel_tol=0, abs_tol=0.018805)
        or any(point["precision_state"] != "not_assessed" for point in doc["results"])
        or not (estimated / "exposure-positions.csv").is_file()
    ):
        msg = "installed estimated-scale exposure reference, precision or source custody differs"
        raise RuntimeError(msg)


@timed
def check_family_exposure_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    for family, reference, tolerance in (("gev", 0.5510901969, 0.012), ("lp3", 0.4218450001, 0.008)):
        source = output / f"classified-exposure-{family}.json"
        settings = output / f"classified-exposure-{family}-settings.json"
        destination = output / f"{family}-exposure-report"
        case = FitCase(console, source, settings, destination, snapshot="source-exposure.json")
        doc = case.run(env)
        aep = next(point for point in doc["results"] if point["meaning"] == "expected_annual_exceedance_probability")
        if (
            doc["provenance"]["method_version"] != "explicit-classified-exposure-estimated-scale-family-posterior/1"
            or doc["settings"]["declared_year_count"] != 13
            or doc["settings"]["informative_year_count"] != 11
            or len(doc["parameters"]) != 2
            or not isclose(aep["value"], reference, rel_tol=0, abs_tol=tolerance)
            or any(point["precision_state"] != "not_assessed" for point in doc["results"])
        ):
            msg = f"installed {family} exposure reference, precision or source custody differs"
            raise RuntimeError(msg)
        replay = output / f"{family}-exposure-replay"
        case.check_replay(env, replay)
        refused = output / f"{family}-exposure-plot-refused"
        case.check_plot_refused(env, refused)


@timed
def check_shared_rating_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Exercise the byte-pinned example against independent true-flow references."""
    ams = output / "bayesian-shared-rating-ams.csv"
    config = output / "bayesian-shared-rating-settings.json"
    target = output / "bayesian-shared-rating-report"
    case = FitCase(console, ams, config, target)
    doc = case.run(env)
    if (
        doc["provenance"]["method_id"] != "correlated-rating-error"
        or doc["settings"]["prediction_quantity"] != "true_discharge"
        or doc["settings"]["measurement_law"] != "shared-log-multiplicative-epoch/1"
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
    case.check_plot_refused(env, refused)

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
    case = FitCase(console, ams, estimated_config, estimated_target)
    doc = case.run(env)
    points = {row["meaning"]: row["value"] for row in doc["results"]}
    if (
        doc["provenance"]["method_version"] != "explicit-shared-rating-lognormal-posterior/2"
        or doc["settings"]["prediction_quantity"] != "true_discharge"
        or doc["settings"]["rating_settings_sha256"]
        != sha256(
            json.dumps(estimated["rating"], sort_keys=True, ensure_ascii=True, separators=(",", ":")).encode()
        ).hexdigest()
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


@timed
def check_combined_exposure_rating_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Exercise the combined fixed-scale reference and its immutable JSON replay."""
    source = output / "classified-exposure-shared-rating.json"
    settings = output / "classified-exposure-shared-rating-settings.json"
    target = output / "combined-exposure-rating-report"
    case = FitCase(console, source, settings, target, snapshot="source-exposure.json")
    doc = case.run(env)
    config = json.loads(settings.read_text(encoding="utf-8"))
    rating = json.dumps(config["rating"], allow_nan=False, sort_keys=True, ensure_ascii=True, separators=(",", ":"))
    reported = doc["settings"]
    if (
        doc["provenance"]["method_version"] != "explicit-classified-exposure-shared-rating-lognormal-posterior/1"
        or reported["rating_settings_sha256"] != sha256(rating.encode()).hexdigest()
        or reported["rating"] != rating
        or reported["observation_frame"] != "measured_discharge"
        or reported["threshold_frame"] != "measured_discharge"
        or reported["prediction_quantity"] != "true_discharge"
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
    case.check_replay(env, replay)
    refused = output / "combined-exposure-rating-plot-refused"
    case.check_plot_refused(env, refused)


@timed
def check_estimated_combined_rating_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Check estimated-scale example, independent true-discharge reference and replay."""
    source = output / "classified-exposure-shared-rating.json"
    settings = output / "classified-exposure-shared-rating-estimated-settings.json"
    target = output / "estimated-combined-rating-report"
    case = FitCase(console, source, settings, target, snapshot="source-exposure.json")
    doc = case.run(env)
    config = json.loads(settings.read_text(encoding="utf-8"))
    rating = json.dumps(config["rating"], allow_nan=False, sort_keys=True, ensure_ascii=True, separators=(",", ":"))
    reported = doc["settings"]
    if (
        doc["provenance"]["method_version"] != "explicit-classified-exposure-shared-rating-lognormal-posterior/2"
        or reported["rating_settings_sha256"] != sha256(rating.encode()).hexdigest()
        or reported["rating"] != rating
        or reported["prediction_quantity"] != "true_discharge"
        or reported["declared_year_count"] != 8
        or reported["informative_year_count"] != 7
        or reported["counted_years_at_or_below"] != 2
        or reported["counted_years_above"] != 2
        or reported["epoch_count"] != 2
        or reported["scenario_count"] != 2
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
    case.check_replay(env, replay)
    refused = output / "estimated-combined-rating-plot-refused"
    case.check_plot_refused(env, refused)
