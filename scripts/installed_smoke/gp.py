"""Installed generalised Pareto fits with free location or bounded shape."""

import csv
import json
from html import escape
from math import isclose, isfinite
from pathlib import Path

from .common import (
    FitCase,
    check_frequency_files,
    invoke,
    timed,
)


@timed
def check_gp_free_location_installed(console: Path, output: Path, env: dict[str, str]) -> None:
    """Exercise the packaged exact-record example and additive plot contract."""
    ams = output / "bayesian-fixed-shape-ams.csv"
    settings = output / "bayesian-gp-free-location-settings.json"
    plain = output / "bayesian-gp-free-location-report"
    plotted = output / "bayesian-gp-free-location-plot"
    case = FitCase(console, ams, settings, plain)
    report = case.run(env)
    rows = {row["meaning"]: row for row in report["results"]}
    aep = rows["expected_annual_exceedance_probability"]
    # Independent two-dimensional quadrature and outward-rounded six reference SEs.
    if (
        report["provenance"]["method_version"] != "gp-positive-free-location-fixed-shape-posterior/1"
        or not isclose(aep["value"], 0.5600659841214857, rel_tol=0, abs_tol=0.014411)
        or aep["precision_state"] != "not_assessed"
    ):
        msg = "installed free-location GP posterior reference or provenance differs"
        raise RuntimeError(msg)
    case.check_plot(env, plotted)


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


@timed
def check_gp_shape_installed(console: Path, interpreter: Path, output: Path, env: dict[str, str]) -> None:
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
        invoke([*args, str(destination)], cwd=output, env=env, expected_code=0)
        invoke(
            [str(interpreter), "-c", direct_probe, str(source), str(settings), str(destination)],
            cwd=output,
            env=env,
            expected_code=0,
            label=f"direct installed {location}-location estimated-shape GP report comparison",
        )
        replay = output / f"{stem}-replay"
        invoke([*args, str(replay)], cwd=output, env=env, expected_code=0)
        if any(item.read_bytes() != (replay / item.name).read_bytes() for item in destination.iterdir()):
            msg = "estimated-shape GP installed seeded replay differs"
            raise RuntimeError(msg)
        plotted = output / f"{stem}-plot"
        if location == "free":
            refusal = invoke([*args, str(plotted), "--frequency-report"], cwd=output, env=env, expected_code=2)
            if plotted.exists() or "requires exact systematic Year,AMS CSV" not in refusal.stderr:
                msg = "classified estimated-shape GP plot request was not explicitly refused"
                raise RuntimeError(msg)
        else:
            invoke([*args, str(plotted), "--frequency-report"], cwd=output, env=env, expected_code=0)
            check_frequency_files(plotted, destination, source=source, settings=settings)
            _check_gp_shape_plot_content(plotted, free=location == "free-exact")
            incomplete = output / f"{stem}-incomplete.csv"
            incomplete.write_bytes(source.read_bytes().replace(b"2002,3.8\n", b""))
            refused = output / f"{stem}-incomplete-plot"
            refusal = invoke(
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
