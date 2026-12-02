"""Validation-only paired Windows evidence. Never merge to production."""
import hashlib
import json
import os
import platform
import statistics
import subprocess
import sys
import time
from pathlib import Path

BASE = "468a2d7dcc0287cf8a6f6afa67e371631575d722"
CANDIDATE = "90ea8b71c655213d0354a7dc79c8b4059083f65e"
TREES = {
    "base": "cf34fa464db6b28dd930b10bfa2db1b5f47a4bbc",
    "candidate": "59be1303cc79c35fb4f1b3a19402e34a562caf34",
}
REPO = Path(__file__).resolve().parents[1]
ROOT = Path(os.environ["RUNNER_TEMP"]) / "assignment-a-evidence"
INPUT = ROOT / "inputs"
INPUT.mkdir(parents=True)
RECEIPT = ROOT / "receipt.json"
RECORD = {
    "hardware": {
        "processor": platform.processor(),
        "platform": platform.platform(),
        "logical_cpus": os.cpu_count(),
        "python": platform.python_version(),
    },
    "arms": {},
    "cases": {},
}


def save():
    RECEIPT.write_text(json.dumps(RECORD, indent=2, allow_nan=False), encoding="utf-8")


def run(args, cwd=ROOT):
    return subprocess.check_output([str(arg) for arg in args], cwd=cwd, text=True).strip()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(name, sha):
    source = ROOT / (name + "-source")
    run(["git", "-C", REPO, "worktree", "add", "--detach", source, sha])
    assert run(["git", "-C", source, "rev-parse", "HEAD"]) == sha
    tree = run(["git", "-C", source, "rev-parse", "HEAD^{tree}"])
    assert tree == TREES[name], tree
    run([sys.executable, "-m", "build", "--wheel", "--no-isolation"], source)
    wheel, = (source / "dist").glob("*.whl")
    env = ROOT / (name + "-venv")
    run([sys.executable, "-m", "venv", env])
    python = env / "Scripts" / "python.exe"
    run([python, "-m", "pip", "install", "numpy==2.4.6", "scipy==1.16.3", wheel])
    versions = run([python, "-c", "import numpy, scipy, ffa_methods; print(numpy.__version__, scipy.__version__, ffa_methods.__file__)"])
    assert versions.startswith("2.4.6 1.16.3 ") and str(env).lower() in versions.lower(), versions
    RECORD["arms"][name] = {"sha": sha, "tree": tree, "wheel_sha256": digest(wheel), "versions": versions}
    print("ARM", name, RECORD["arms"][name], flush=True)
    save()
    return source, env / "Scripts" / "ffa.exe"


def cases(source):
    examples = source / "docs" / "examples"
    for label, csv, settings in (
        ("fixed-conjugate-audit", "bayesian-fixed-ams.csv", "bayesian-fixed-settings.json"),
        ("estimated", "bayesian-fixed-ams.csv", "bayesian-estimated-settings.json"),
        ("mixed-censor", "bayesian-censored-ams.csv", "bayesian-censored-settings.json"),
    ):
        yield label, examples / csv, examples / settings, 3
    # Exact historical installed reflection fixture from test_wp08_bayesian_cli.py.
    settings = json.loads((examples / "bayesian-fixed-settings.json").read_text(encoding="utf-8"))
    settings["source_format"] = "classified_systematic_csv"
    settings["source"] = "synthetic left and right thresholds at the reference discharge"
    settings["proposal"]["gamma"] = 2.5
    settings["outputs"]["discharges"] = [1.0]
    settings["precision"]["maximum_log_ratio"] = 15
    settings["precision"]["requests"][0].update(discharge=1.0, absolute_tolerance=0.2)
    data = INPUT / "reflection.csv"
    data.write_bytes(b"Year,Kind,Value,Lower,Upper\n2000,left_censored,,,1\n2001,right_censored,,1,\n")
    config = INPUT / "reflection.json"
    config.write_bytes(json.dumps(settings, allow_nan=False).encode())
    yield "reflection-audit-withdrawal", data, config, 3
    settings["precision"] = {"mode": "not_assessed"}
    migrated = INPUT / "reflection-ordinary.json"
    migrated.write_bytes(json.dumps(settings, allow_nan=False).encode())
    yield "reflection-explicit-migration", data, migrated, 1
    yield "withdrawn-versioned-mode", examples / "bayesian-precision-ams.csv", examples / "bayesian-precision-settings.json", 1


def fit(console, csv, settings, destination, refusal=False):
    start = time.perf_counter()
    result = subprocess.run(
        [str(console), "fit", "--ams", str(csv), "--settings", str(settings), "--output", str(destination)],
        cwd=ROOT, capture_output=True, text=True, timeout=120,
    )
    wall = time.perf_counter() - start
    if refusal:
        assert result.returncode == 2 and not destination.exists(), (result.returncode, result.stderr)
        assert "fixed_budget_reference/1 precision mode has been withdrawn" in result.stderr, result.stderr
        return {"seconds": wall, "exit": result.returncode, "refused": True}
    assert result.returncode == 0, result.stderr
    assert (destination / "source-ams.csv").read_bytes() == csv.read_bytes()
    assert (destination / "source-settings.json").read_bytes() == settings.read_bytes()
    assert (destination / "results.csv").is_file()
    assert (destination / "report.txt").is_file()
    doc = json.loads((destination / "results.json").read_text(encoding="utf-8"))
    return {"seconds": wall, "exit": 0, "report": doc}


def without_labels(rows):
    return [
        {key: value for key, value in row.items() if key not in ("precision_state", "mean_precision_state")}
        for row in rows
    ]


def compare(label, old, new):
    if label == "withdrawn-versioned-mode":
        assert old["refused"] and new["refused"]
        return 0, None
    a, b = old["report"], new["report"]
    for key in ("provenance", "diagnostics", "method_qualification", "legacy_comparison_status"):
        assert a[key] == b[key], (label, key, a[key], b[key])
    for key in ("results", "parameters"):
        assert without_labels(a[key]) == without_labels(b[key]), (label, key)
    audit = None
    if label == "reflection-audit-withdrawal":
        assert a["precision_audit"]["state"] == "conditional_pass"
        assert a["precision_audit"]["completed_count"] == 3
        assert b["precision_audit"]["state"] == "indeterminate"
        assert b["precision_audit"]["completed_count"] == b["precision_audit"]["attempted_count"] == 0
        assert "reflected reference audit withdrawn" in b["precision_audit"]["attempts"][0]["reason"]
        audit = {"old_state": "conditional_pass", "new_state": "indeterminate", "old_streams": 3, "new_streams": 0}
    else:
        for key in ("results", "parameters", "settings", "warnings", "precision_audit"):
            assert a.get(key) == b.get(key), (label, key)
    return len(a["results"]) + len(a["parameters"]), audit


def main():
    assert sys.platform == "win32" and sys.version_info[:2] == (3, 11)
    print("HARDWARE", RECORD["hardware"], flush=True)
    save()
    run([sys.executable, "-m", "pip", "install", "build==1.3.0", "hatchling==1.27.0"])
    source, base = prepare("base", BASE)
    _, candidate = prepare("candidate", CANDIDATE)
    for label, csv, settings, repeats in cases(source):
        data = {
            "input_sha256": digest(csv),
            "settings_sha256": digest(settings),
            "draw_count": json.loads(settings.read_text(encoding="utf-8"))["sampling"]["draw_count"],
            "base": [],
            "candidate": [],
        }
        RECORD["cases"][label] = data
        for repeat in range(repeats):
            arms = [("base", base), ("candidate", candidate)]
            if repeat % 2:
                arms.reverse()
            for arm, console in arms:
                result = fit(console, csv, settings, ROOT / f"{label}-{arm}-{repeat}", label == "withdrawn-versioned-mode")
                data[arm].append(result)
                print("FIT", label, arm, repeat, result["seconds"], flush=True)
                save()
            count, audit = compare(label, data["base"][-1], data["candidate"][-1])
            data["exact_result_and_parameter_records_per_pair"] = count
            data["audit_transition"] = audit
        for arm in ("base", "candidate"):
            data[arm + "_median_seconds"] = statistics.median(item["seconds"] for item in data[arm])
            first = {k: v for k, v in data[arm][0].items() if k != "seconds"}
            assert all({k: v for k, v in item.items() if k != "seconds"} == first for item in data[arm])
        print("PAIR", label, json.dumps({k: v for k, v in data.items() if k not in ("base", "candidate")}), flush=True)
        save()
    reflected = RECORD["cases"]["reflection-audit-withdrawal"]["candidate"][0]["report"]
    migrated = RECORD["cases"]["reflection-explicit-migration"]["candidate"][0]["report"]
    assert without_labels(reflected["results"]) == without_labels(migrated["results"])
    assert without_labels(reflected["parameters"]) == without_labels(migrated["parameters"])
    assert "precision_audit" not in migrated
    RECORD["passed"] = True
    save()
    print("ASSIGNMENT A PAIRED EVIDENCE PASSED", flush=True)


if __name__ == "__main__":
    main()
