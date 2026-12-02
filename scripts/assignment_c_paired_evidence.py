"""Validation-only Windows evidence; never merge this branch."""
import hashlib
import json
import math
import os
import platform
import statistics
import subprocess
import sys
import time
from pathlib import Path

BASE = "6f5fd65966c74d6c5459832ebe66643d0af8282b"
CANDIDATE = "42171dc8f31b1ecf37117f32a5459b0c2c651baa"
REPO = Path(__file__).resolve().parents[1]
ROOT = Path(os.environ["RUNNER_TEMP"]) / "assignment-c-evidence"
ROOT.mkdir()
INPUT = ROOT / "inputs"
INPUT.mkdir()
RECEIPT = ROOT / "receipt.json"
RECORD = {"hardware": {"processor": platform.processor(), "platform": platform.platform(),
                       "logical_cpu_count": os.cpu_count(), "python": platform.python_version()},
          "arms": {}, "cases": {}}


def save():
    RECEIPT.write_text(json.dumps(RECORD, indent=2, allow_nan=False), encoding="utf-8")


def run(args, cwd=ROOT):
    return subprocess.check_output([str(a) for a in args], cwd=cwd, text=True).strip()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(name, sha):
    source = ROOT / (name + "-source")
    run(["git", "-C", REPO, "worktree", "add", "--detach", source, sha])
    assert run(["git", "-C", source, "rev-parse", "HEAD"]) == sha
    tree = run(["git", "-C", source, "rev-parse", "HEAD^{tree}"])
    run([sys.executable, "-m", "build", "--wheel", "--no-isolation"], source)
    wheel = next((source / "dist").glob("*.whl"))
    env = ROOT / (name + "-venv")
    run([sys.executable, "-m", "venv", env])
    python = env / "Scripts" / "python.exe"
    console = env / "Scripts" / "ffa.exe"
    run([python, "-m", "pip", "install", "numpy==2.4.6", "scipy==1.16.3", wheel])
    versions = run([python, "-c", "import numpy, scipy, ffa_methods; print(numpy.__version__, scipy.__version__, ffa_methods.__file__)"])
    assert str(env).lower() in versions.lower(), versions
    RECORD["arms"][name] = {"sha": sha, "tree": tree, "wheel_sha256": digest(wheel), "versions": versions}
    print(name, RECORD["arms"][name], flush=True)
    save()
    return source, python, console


def cases(source):
    examples = source / "docs" / "examples"
    entries = []
    for label, csv, settings in (
        ("ln-fixed", "bayesian-fixed-ams.csv", "bayesian-fixed-settings.json"),
        ("ln-estimated", "bayesian-fixed-ams.csv", "bayesian-estimated-settings.json"),
        ("ln-censored", "bayesian-censored-ams.csv", "bayesian-censored-settings.json"),
        ("lp3-negative", "bayesian-fixed-shape-ams.csv", "bayesian-fixed-shape-lp3-fixed.json"),
        ("lp3-positive", "bayesian-fixed-shape-ams.csv", "bayesian-fixed-shape-lp3-estimated.json"),
    ):
        entries.append((label, examples / csv, examples / settings, 3))
    for label, reference, subnormal in (("ln-adjacent-100", 100., False),
                                        ("ln-adjacent-large", 1e100, False),
                                        ("ln-subnormal", 1., True)):
        s = json.loads((examples / "bayesian-fixed-settings.json").read_text(encoding="utf-8"))
        s["precision"] = {"mode": "not_assessed"}
        s["reference_discharge"] = reference
        s["fixed_log_sd"] = 0. if subnormal else math.log(1e-16)
        s["prior"]["means"] = [-745.05 if subnormal else 0.]
        s["prior"]["covariance"] = [[1e-10 if subnormal else 1e-32]]
        s["proposal"]["start"] = s["prior"]["means"]
        s["proposal"]["scales"] = [1e-5 if subnormal else 1e-12]
        q = 5e-324 if subnormal else math.nextafter(reference, math.inf)
        s["outputs"]["non_exceedance_probabilities"] = [0.5, 0.75]
        s["outputs"]["discharges"] = [q]
        csv, settings = INPUT / (label + ".csv"), INPUT / (label + ".json")
        csv.write_text(f"Year,AMS\n2001,{q if subnormal else reference!r}\n2002,{q!r}\n", encoding="utf-8")
        settings.write_text(json.dumps(s), encoding="utf-8")
        entries.append((label, csv, settings, 1))
    return entries


def fit(console, csv, settings, destination):
    start = time.perf_counter()
    p = subprocess.run([str(console), "fit", "--ams", str(csv), "--settings", str(settings),
                        "--output", str(destination)], cwd=ROOT, capture_output=True, text=True, timeout=120)
    wall = time.perf_counter() - start
    if p.returncode:
        return {"wall": wall, "code": p.returncode, "stdout": p.stdout[-4000:], "stderr": p.stderr[-4000:]}
    doc = json.loads((destination / "results.json").read_text(encoding="utf-8"))
    assert (destination / "source-ams.csv").read_bytes() == csv.read_bytes()
    assert (destination / "source-settings.json").read_bytes() == settings.read_bytes()
    for filename in ("results.csv", "report.txt"):
        assert (destination / filename).is_file()
    return {"wall": wall, "code": 0, "rows": doc["results"], "parameters": doc["parameters"],
            "diagnostics": doc["diagnostics"], "warnings": doc["warnings"],
            "qualification": doc["method_qualification"]}


def pair_metrics(old, new, keys):
    assert len(old) == len(new), (len(old), len(new))
    errors = []
    for a, b in zip(old, new, strict=True):
        assert {k:v for k,v in a.items() if k not in keys} == {k:v for k,v in b.items() if k not in keys}, (a,b)
        for k in keys:
            x, y = a.get(k), b.get(k)
            if x is None or y is None:
                assert x == y, (a,b)
            else:
                errors.append({"meaning": a.get("meaning", a.get("name")), "field": k, "base": x, "candidate": y,
                               "scaled_error": abs(y-x)/max(1.,abs(x))})
    return max(errors, key=lambda item:item["scaled_error"], default={})


def main():
    assert sys.platform == "win32" and sys.version_info[:2] == (3, 11)
    save()
    run([sys.executable, "-m", "pip", "install", "build==1.3.0", "hatchling==1.27.0"])
    baseline, bp, bc = prepare("base", BASE)
    candidate, cp, cc = prepare("candidate", CANDIDATE)
    failures = []
    for label, csv, settings, repeats in cases(baseline):
        data = {"input_sha256": digest(csv), "settings_sha256": digest(settings),
                "draw_count": json.loads(settings.read_text(encoding="utf-8"))["sampling"]["draw_count"],
                "base": [], "candidate": []}
        RECORD["cases"][label] = data
        for repeat in range(repeats):
            for arm, exe in ((("base", bc), ("candidate", cc)) if repeat % 2 == 0 else (("candidate", cc), ("base", bc))):
                result = fit(exe, csv, settings, ROOT / f"{label}-{arm}-{repeat}")
                data[arm].append(result)
                print("FIT", label, arm, repeat, result["code"], result["wall"], flush=True)
                save()
        for arm in ("base", "candidate"):
            data[arm+"_median_seconds"] = statistics.median(item["wall"] for item in data[arm])
            first = {k:v for k,v in data[arm][0].items() if k != "wall"}
            if any({k:v for k,v in item.items() if k != "wall"} != first for item in data[arm]):
                failures.append(label + " nonrepeatable " + arm)
        a, b = data["base"][0], data["candidate"][0]
        if a["code"] or b["code"]:
            failures.append(label + " refused")
            print("REFUSAL", label, a.get("stderr"), b.get("stderr"), flush=True)
        else:
            try:
                data["max_row_discrepancy"] = pair_metrics(a["rows"], b["rows"], {"value"})
                data["max_parameter_discrepancy"] = pair_metrics(a["parameters"], b["parameters"],
                                                                 {"mean", "point_estimate", "standard_deviation"})
                assert a["qualification"] == b["qualification"]
                if label.startswith("ln-adjacent"):
                    print("ADJACENT", label, [x for x in b["rows"] if x["meaning"] == "expected_annual_exceedance_probability"], flush=True)
                if label == "ln-subnormal":
                    median_rows = [x for x in b["rows"] if x["meaning"] == "quantile_at_expected_parameters" and x["input_non_exceedance_probability"] == 0.5]
                    assert median_rows and median_rows[0]["value"] == 5e-324, median_rows
            except AssertionError as exc:
                failures.append(label + " " + str(exc))
        print("PAIR", label, json.dumps({k:v for k,v in data.items() if k not in ("base","candidate")}), flush=True)
        save()
    RECORD["failures"] = failures
    save()
    if failures:
        raise RuntimeError(failures)


if __name__ == "__main__":
    main()
