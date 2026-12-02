"""Assignment E isolated validation; not production code."""
import hashlib
import json
import os
import platform
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

BASELINE = "3de9b9e07fc3d4631a08b3f7038f98d5dd56cf4e"
CANDIDATE = "19f47f0bc6f66830441d63de2bac9506114f2cc4"
ROOT = Path.cwd()
CASES = [
    ("fixed", "bayesian-fixed-ams.csv", "bayesian-fixed-settings.json"),
    ("censored", "bayesian-censored-ams.csv", "bayesian-censored-settings.json"),
    ("lp3", "bayesian-fixed-shape-ams.csv", "bayesian-fixed-shape-lp3-estimated.json"),
]

def run(args, **kwargs):
    return subprocess.run([str(a) for a in args], check=True, **kwargs)

def report_values(doc):
    def reduce(x):
        if isinstance(x, dict):
            return {k: reduce(v) for k, v in x.items()}
        if isinstance(x, list):
            return [reduce(v) for v in x]
        return x
    return {k: reduce(doc[k]) for k in ("parameters", "results", "diagnostics") if k in doc}

def main():
    print("PLATFORM", platform.platform(), platform.processor(), "CPU_COUNT", os.cpu_count(), sys.version, flush=True)
    with tempfile.TemporaryDirectory(prefix="ffa-e-") as raw:
        root = Path(raw)
        envs = {}
        for label, sha in (("before", BASELINE), ("after", CANDIDATE)):
            checkout = root / label
            run(["git", "worktree", "add", "--detach", checkout, sha], cwd=ROOT)
            wheels = root / (label + "-wheels")
            run([sys.executable, "-m", "build", "--wheel", "--no-isolation", "--outdir", wheels], cwd=checkout)
            venv = root / (label + "-venv")
            run([sys.executable, "-m", "venv", venv])
            py = venv / "Scripts" / "python.exe"
            run([py, "-m", "pip", "install", "numpy==2.4.6", "scipy==1.16.3", next(wheels.glob("*.whl"))], cwd=root)
            run([py, "-c", "import ffa_methods, scipy, numpy; print(ffa_methods.__file__, scipy.__version__, numpy.__version__)"], cwd=root)
            envs[label] = (checkout, py)
        failures = []
        for case, ams, settings in CASES:
            input_root = envs["before"][0] / "docs" / "examples"
            for f in (ams, settings):
                print("INPUT", case, f, hashlib.sha256((input_root / f).read_bytes()).hexdigest(), flush=True)
            times = {"before": [], "after": []}
            for rep in range(3):
                for label in (("before", "after") if rep % 2 == 0 else ("after", "before")):
                    py = envs[label][1]
                    out = root / f"{case}-{label}-{rep}"
                    start = time.perf_counter()
                    result = subprocess.run([str(py), "-m", "ffa_methods", "fit", "--ams", str(input_root / ams), "--settings", str(input_root / settings), "--output", str(out)], cwd=root, capture_output=True, text=True, timeout=120)
                    seconds = time.perf_counter() - start
                    print("FIT", case, label, rep, seconds, "exit", result.returncode, result.stdout[-400:], result.stderr[-1000:], flush=True)
                    if result.returncode != 0:
                        failures.append((case, label, rep, result.returncode))
                        continue
                    times[label].append(seconds)
                    if rep == 0:
                        doc = json.loads((out / "results.json").read_text(encoding="utf-8"))
                        print("REPORT", case, label, json.dumps(report_values(doc)), flush=True)
            print("MEDIANS", case, {k: statistics.median(v) if len(v) == 3 else None for k, v in times.items()}, flush=True)
        py = envs["before"][1]
        # This runtime-only environment is isolated from production and the strict typing toolchain.
        run([py, "-m", "pip", "install", "lmo==0.14.2", "numpy==2.4.6", "scipy==1.16.3"], cwd=root)
        run([py, ROOT / "reference" / "assignment-e-lmo.py"], cwd=root)
        if failures:
            raise RuntimeError(f"Installed fits failed: {failures!r}")

if __name__ == "__main__":
    main()
