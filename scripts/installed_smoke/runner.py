"""Run installed smoke checks in two disjoint workspaces."""

import json
import os
import shutil
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import perf_counter

from .bayesian import (
    check_additional_installed,
    check_bayesian_installed,
    check_fixed_shape_installed,
    check_numerical_failure_installed,
    check_precision_installed,
    check_regional_installed,
    check_regional_plot_installed,
    check_scale_only_installed,
)
from .cli import (
    check_agent_commands,
    check_exported_examples,
    check_installed_method_pages,
)
from .common import check_frequency_files, invoke, report_total_time
from .exposure import (
    check_combined_exposure_rating_installed,
    check_estimated_combined_rating_installed,
    check_exposure_installed,
    check_family_exposure_installed,
    check_multiple_thresholds_installed,
    check_shared_rating_installed,
    check_systematic_censor_installed,
)
from .gp import check_gp_free_location_installed, check_gp_shape_installed
from .point_fits import (
    check_dwer_installed,
    check_gev_support_report,
    check_ordinary_installed,
    check_ordinary_walkthrough,
    check_selected_h_installed,
)
from .thresholds import (
    check_arr_threshold_installed,
    check_low_flow_installed,
    check_positive_threshold_installed,
)


def _check_exposure_and_selection(console: Path, output: Path, env: dict[str, str]) -> None:
    check_exposure_installed(console, output, env)
    check_systematic_censor_installed(console, output, env)
    check_family_exposure_installed(console, output, env)
    check_multiple_thresholds_installed(console, output, env)
    check_shared_rating_installed(console, output, env)
    check_combined_exposure_rating_installed(console, output, env)
    check_estimated_combined_rating_installed(console, output, env)
    check_arr_threshold_installed(console, output, env)
    check_positive_threshold_installed(console, output, env)
    check_low_flow_installed(console, output, env)
    check_selected_h_installed(console, output, env)


def smoke_installed(dist_dir: Path) -> None:
    """Check version/help/rejection, import origin and offline packaged resources."""
    wheels = sorted(dist_dir.glob("ffa_toolkit-*.whl"))
    if len(wheels) != 1:
        msg = f"expected exactly one project wheel in {dist_dir}"
        raise ValueError(msg)
    wheel = wheels[0].resolve()
    repo_root = Path(__file__).resolve().parents[2]
    started = perf_counter()

    with tempfile.TemporaryDirectory(prefix="ffa-installed-") as folder:
        work = Path(folder)
        environment = work / "venv"
        output = work / "outside-checkout"
        output.mkdir()
        env = os.environ.copy()
        env.pop("PYTHONPATH", None)
        env["PYTHONNOUSERSITE"] = "1"
        invoke(
            [sys.executable, "-m", "venv", str(environment)],
            cwd=output,
            env=env,
            expected_code=0,
            label="create clean virtual environment",
        )
        interpreter = environment / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
        console = environment / ("Scripts/ffa.exe" if os.name == "nt" else "bin/ffa")
        invoke(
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
from importlib.util import find_spec
from importlib.resources import files
from pathlib import Path
import ffa_toolkit
assert find_spec("ffa_methods") is None
site_path = Path(ffa_toolkit.__file__).resolve()
assert site_path.is_relative_to(Path(sys.argv[1]).resolve()), site_path
assert not site_path.is_relative_to(Path(sys.argv[2]).resolve()), site_path
distribution_version = version("ffa-toolkit")
assert distribution_version == ffa_toolkit.__version__
root = files("ffa_toolkit")
registry = json.loads(root.joinpath("resources/method-registry.json").read_text(encoding="utf-8"))
assert registry["compatibility_profile"] == "tuflow-bmt-flike-5.0.306.0-file3.10"
assert "LEGACY_SAMPLES" in root.joinpath("resources/references.md").read_text(encoding="utf-8")
assert "TUFLOW/BMT" in root.joinpath("resources/compatibility-contract.md").read_text(encoding="utf-8")
print(f"wheel import: {site_path}")
print(f"environment: {platform.platform()}, Python {platform.python_version()}, "
      f"NumPy {version('numpy')}, SciPy {version('scipy')}")
print(distribution_version)
"""
        origin = invoke(
            [str(interpreter), "-c", probe, str(environment), str(repo_root)],
            cwd=output,
            env=env,
            expected_code=0,
            label="installed import origin and resource probe",
        )
        diagnostics, metadata = origin.stdout.strip().rsplit("\n", 1)
        print(diagnostics, flush=True)
        recipe_probe = """
import json
from importlib import import_module
from importlib.resources import files

capabilities = json.loads(files("ffa_toolkit").joinpath("capabilities.json").read_text(encoding="utf-8"))
assert capabilities
for recipe in capabilities:
    assert recipe["scope"] == "recipe"
    if recipe["id"] == "flood_frequency.fit_gumbel_annual_maxima":
        evidence = recipe["qualification"]
        assert "native_comparison" not in evidence
        for axis in ("source_reference", "numerical_regression", "independent_comparison"):
            claim = evidence[axis]
            assert claim["status"] == "supported" and claim["scope"].strip() and claim["references"]
    assert callable(getattr(import_module(recipe["module"]), recipe["function"]))
    exec(compile(recipe["example"], recipe["id"], "exec"), {"__name__": "__main__"})
"""
        invoke(
            [str(interpreter), "-I", "-c", recipe_probe],
            cwd=output,
            env=env,
            expected_code=0,
            label="installed capability recipes",
        )
        if not console.is_file():
            msg = f"wheel did not install the expected console entry point: {console}"
            raise RuntimeError(msg)
        version_result = invoke(
            [str(interpreter), "-m", "ffa_toolkit", "--version"],
            cwd=output,
            env=env,
            expected_code=0,
        )
        if f"ffa {metadata}" not in version_result.stdout:
            msg = f"CLI version does not match installed distribution: {version_result.stdout!r}"
            raise RuntimeError(msg)
        help_result = invoke(
            [str(interpreter), "-m", "ffa_toolkit", "--help"],
            cwd=output,
            env=env,
            expected_code=0,
        )
        if "--version" not in help_result.stdout:
            msg = "installed CLI help does not describe version option"
            raise RuntimeError(msg)
        console_version = invoke([str(console), "--version"], cwd=output, env=env, expected_code=0)
        console_help = invoke([str(console), "--help"], cwd=output, env=env, expected_code=0)
        if console_version.stdout != version_result.stdout or console_help.stdout != help_result.stdout:
            msg = "installed ffa console entry point differs from python -m ffa_toolkit"
            raise RuntimeError(msg)
        explain_result = invoke(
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
        check_installed_method_pages(console, output, env)
        output = check_exported_examples(console, output, env, wheel)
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
        invoke(fit_args, cwd=output, env=env, expected_code=0)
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
        invoke(fit_args, cwd=output, env=env, expected_code=2)
        plotted = output / "fixed-gev-frequency-report"
        invoke([*fit_args[:-1], str(plotted), "--frequency-report"], cwd=output, env=env, expected_code=0)
        check_frequency_files(
            plotted,
            destination,
            source=output / "fixed-gev-ams.csv",
            settings=output / "fixed-gev-settings.json",
        )
        # Two disjoint workspaces share only the read-only wheel installation.
        # Within each group replays and deliberate collisions must stay ordered.
        with ThreadPoolExecutor(max_workers=1) as worker:
            independent = worker.submit(_check_exposure_and_selection, console, second, env)
            check_ordinary_walkthrough(console, output, env)
            check_ordinary_installed(console, output, env)
            check_dwer_installed(console, interpreter, output, env)
            check_agent_commands(console, output, env)
            check_gev_support_report(console, output, env)
            check_bayesian_installed(console, output, env)
            check_regional_installed(console, output, env)
            check_regional_plot_installed(console, output, env)
            check_precision_installed(console, output, env, repo_root / "tests/fixtures/withdrawn-reference")
            check_additional_installed(console, output, env)
            check_gp_free_location_installed(console, output, env)
            check_gp_shape_installed(console, interpreter, output, env)
            check_fixed_shape_installed(console, output, env)
            check_scale_only_installed(console, output, env)
            check_numerical_failure_installed(console, output, env)
            independent.result()
        reference = invoke([str(console), "references", "ARR3"], cwd=output, env=env, expected_code=0)
        if "### ARR3" not in reference.stdout or "2.6.3.6" not in reference.stdout:
            msg = "installed offline reference register lacks the pinned ARR citation"
            raise RuntimeError(msg)
        invoke([str(console), "explain", "no-such-method"], cwd=output, env=env, expected_code=2)
        invoke([str(console), "references", "no-such-source"], cwd=output, env=env, expected_code=2)
        for arguments in ([], ["fit"], ["--unknown-option"]):
            invoke([str(interpreter), "-m", "ffa_toolkit", *arguments], cwd=output, env=env, expected_code=2)
            invoke([str(console), *arguments], cwd=output, env=env, expected_code=2)
    report_total_time(perf_counter() - started)
    print(f"installed wheel and console entry point passed outside checkout: {wheel.name}")
