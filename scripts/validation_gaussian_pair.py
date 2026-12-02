"""Temporary evidence-only paired Windows CLI benchmark; never merge to production."""

import json
import math
import os
import platform
import statistics
import subprocess
import sys
import tempfile
from pathlib import Path
from time import perf_counter

import numpy
import scipy

root = Path.cwd()
sources = {name: root / name for name in ("baseline", "candidate")}
cases = (
    ("known_scale", "bayesian-fixed-ams.csv", "bayesian-fixed-settings.json"),
    ("estimated_scale", "bayesian-fixed-ams.csv", "bayesian-estimated-settings.json"),
    ("gumbel_correlated", "bayesian-additional-ams.csv", "bayesian-gumbel-settings.json"),
    ("shared_rating", "bayesian-shared-rating-ams.csv", "bayesian-shared-rating-settings.json"),
)


def run(command: list[str], cwd: Path) -> None:
    proc = subprocess.run(command, cwd=cwd, check=False, capture_output=True, text=True)
    if proc.returncode:
        raise RuntimeError(f"{command!r}: {proc.returncode}\n{proc.stdout}\n{proc.stderr}")


def compare(left: object, right: object, path: str = "") -> tuple[int, float]:
    if isinstance(left, bool) or isinstance(right, bool):
        assert left == right, (path, left, right)
    elif isinstance(left, (int, float)) and isinstance(right, (int, float)):
        assert math.isclose(left, right, rel_tol=2e-8, abs_tol=2e-10), (path, left, right)
        return 1, abs(left - right) / max(abs(left), abs(right), 1.0)
    elif isinstance(left, dict) and isinstance(right, dict):
        assert left.keys() == right.keys(), path
        results = [compare(left[k], right[k], f"{path}.{k}") for k in left]
        return sum(r[0] for r in results), max((r[1] for r in results), default=0.0)
    elif isinstance(left, list) and isinstance(right, list):
        assert len(left) == len(right), path
        results = [compare(a, b, f"{path}[{i}]") for i, (a, b) in enumerate(zip(left, right, strict=True))]
        return sum(r[0] for r in results), max((r[1] for r in results), default=0.0)
    else:
        assert left == right, (path, left, right)
    return 0, 0.0


print({"python": sys.version, "platform": platform.platform(), "numpy": numpy.__version__, "scipy": scipy.__version__, "cpu": os.environ.get("PROCESSOR_IDENTIFIER")}, flush=True)
with tempfile.TemporaryDirectory(prefix="ffa-gaussian-") as directory:
    work = Path(directory)
    consoles: dict[str, Path] = {}
    for label, source in sources.items():
        # Both wheels use the exact same installed numpy/scipy versions.
        dist = work / f"{label}-dist"
        run([sys.executable, "-m", "build", "--wheel", "--no-isolation", "--outdir", str(dist)], source)
        wheel, = dist.glob("*.whl")
        env = work / f"{label}-venv"
        run([sys.executable, "-m", "venv", "--system-site-packages", str(env)], work)
        python = env / "Scripts/python.exe"
        run([str(python), "-m", "pip", "install", "--no-deps", "--force-reinstall", str(wheel)], work)
        run([str(python), "-c", "import ffa_methods,sys; from pathlib import Path; assert Path(ffa_methods.__file__).is_relative_to(Path(sys.prefix))"], work)
        consoles[label] = env / "Scripts/ffa.exe"
    for name, data_name, settings_name in cases:
        examples = sources["baseline"] / "docs/examples"
        other = sources["candidate"] / "docs/examples"
        assert (examples / data_name).read_bytes() == (other / data_name).read_bytes()
        assert (examples / settings_name).read_bytes() == (other / settings_name).read_bytes()
        config = json.loads((examples / settings_name).read_bytes())
        # The fixed-scale sample contains an opt-in audit; compare ordinary fitting instead.
        if name == "known_scale":
            config["precision"] = {"mode": "not_assessed"}
        data_path = work / data_name
        data_path.write_bytes((examples / data_name).read_bytes())
        config_path = work / f"{name}.json"
        config_path.write_text(json.dumps(config), encoding="utf-8")
        reports: dict[str, list[dict[str, object]]] = {k: [] for k in consoles}
        timings: dict[str, list[float]] = {k: [] for k in consoles}
        for repetition in range(3):
            order = ("baseline", "candidate") if repetition % 2 == 0 else ("candidate", "baseline")
            for label in order:
                dest = work / f"{name}-{label}-{repetition}"
                start = perf_counter()
                run([str(consoles[label]), "fit", "--ams", str(data_path), "--settings", str(config_path), "--output", str(dest)], work)
                timings[label].append(perf_counter() - start)
                reports[label].append(json.loads((dest / "results.json").read_bytes()))
        comparisons = []
        for baseline, candidate in zip(reports["baseline"], reports["candidate"], strict=True):
            # Compare declared numerical output and parameter values, not textual derivation receipts.
            comparisons.append(compare(baseline["parameters"], candidate["parameters"], "parameters"))
            comparisons.append(compare(baseline["results"], candidate["results"], "results"))
            assert baseline["provenance"]["input_sha256"] == candidate["provenance"]["input_sha256"]
            assert baseline["provenance"]["settings_sha256"] == candidate["provenance"]["settings_sha256"]
        assert all(r == reports[label][0] for label in reports for r in reports[label]), "non-reproducible reports"
        print(json.dumps({"case": name, "draws": config["sampling"]["draw_count"], "elapsed_seconds": timings, "medians": {label: statistics.median(times) for label, times in timings.items()}, "numeric_comparisons": sum(n for n, _ in comparisons), "maximum_scaled_delta": max(delta for _, delta in comparisons)}), flush=True)
