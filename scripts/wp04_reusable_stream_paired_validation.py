"""Validation-only paired installed CLI benchmark. Not part of production PR #109."""

import hashlib
import json
import math
import os
import pathlib
import platform
import shutil
import statistics
import subprocess
import sys
import tempfile
import time

BASELINE = "163ca0604cb1473a5cda13c41b93cb4e52712ab4"
CANDIDATE = "1abeb9bde6621e1ccfd923b3a6b5e9984e72076c"
THREAD_VARS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS")
CHILD = r'''
import ctypes
import json
import os
import pathlib
import sys
from ffa_methods.cli import main
try:
    status = main(sys.argv[2:])
except SystemExit as exc:
    status = exc.code if isinstance(exc.code, int) else 1
finally:
    if os.name == "nt":
        from ctypes import wintypes
        class Memory(ctypes.Structure):
            _fields_ = [("cb", wintypes.DWORD), ("faults", wintypes.DWORD)] + [
                (name, ctypes.c_size_t) for name in (
                    "peak_working_set", "working_set", "quota_peak_paged",
                    "quota_paged", "quota_peak_nonpaged", "quota_nonpaged",
                    "pagefile", "peak_pagefile"
                )
            ]
        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        psapi = ctypes.WinDLL("psapi", use_last_error=True)
        kernel.GetCurrentProcess.restype = wintypes.HANDLE
        psapi.GetProcessMemoryInfo.argtypes = (wintypes.HANDLE, ctypes.POINTER(Memory), wintypes.DWORD)
        psapi.GetProcessMemoryInfo.restype = wintypes.BOOL
        memory = Memory()
        memory.cb = ctypes.sizeof(memory)
        if not psapi.GetProcessMemoryInfo(kernel.GetCurrentProcess(), ctypes.byref(memory), memory.cb):
            raise ctypes.WinError(ctypes.get_last_error())
        peak = memory.peak_working_set
    else:
        import resource
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * (1 if sys.platform == "darwin" else 1024)
    pathlib.Path(sys.argv[1]).write_text(json.dumps({"peak_rss_bytes": peak}), encoding="utf-8")
raise SystemExit(status)
'''


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def run(args, cwd, log):
    with log.open("w", encoding="utf-8") as f:
        subprocess.run([str(a) for a in args], cwd=cwd, stdout=f, stderr=subprocess.STDOUT, check=True)


def wheel_environment(label, ref, scratch, evidence, repo):
    source = scratch / f"source-{label}"
    run(["git", "worktree", "add", "--detach", source, ref], repo, evidence / f"{label}-checkout.log")
    actual = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=source, text=True).strip()
    if actual != ref:
        raise RuntimeError(f"wrong checkout: {actual} != {ref}")
    dist = evidence / f"wheel-{label}"
    dist.mkdir()
    run([sys.executable, "-m", "build", "--wheel", "--no-isolation", "--outdir", dist, source],
        repo, evidence / f"{label}-build.log")
    wheel, = dist.glob("*.whl")
    venv = scratch / f"venv-{label}"
    run([sys.executable, "-m", "venv", venv], repo, evidence / f"{label}-venv.log")
    executable = venv / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    scipy = "1.16.3" if sys.version_info[:2] == (3, 11) else "1.17.0"
    run([executable, "-m", "pip", "install", "numpy==2.4.6", f"scipy=={scipy}", "pytest==9.0.2", wheel],
        scratch, evidence / f"{label}-install.log")
    probe = "import ffa_methods,numpy,scipy,sys,json; print(json.dumps(dict(python=sys.version,numpy=numpy.__version__,scipy=scipy.__version__,package=ffa_methods.__file__)))"
    info = json.loads(subprocess.check_output([executable, "-I", "-c", probe], cwd=scratch, text=True))
    info.update(ref=ref, wheel=wheel.name, sha256=digest(wheel))
    write(evidence / f"{label}-environment.json", info)
    if label == "candidate":
        run([executable, "-I", "-m", "pytest", "-q", source / "tests/test_wp04_reusable_streams.py"],
            scratch, evidence / "candidate-focused-tests.log")
    return executable


def settings(cutoff=1.96, budget=None, confidence=0.8, failure=0.0, tolerance=1.0):
    result = dict(schema_version="ffa-gev-selected-h/1", estimator="gev_lh_selected_h",
                  critical_z=cutoff, calibration_seed=7, discharge_unit="m3/s",
                  year_definition="calendar", source_classification="caller_asserted_complete_exact_positive_annual_maxima",
                  non_exceedance_probabilities=[0.9])
    if budget is not None:
        result["bootstrap"] = dict(replications=budget, seed=42, confidence=confidence,
                                   maximum_failure_fraction=failure, endpoint_tolerance=tolerance)
    return result


def execute(executable, case, label, inputs, working, evidence):
    target = working / "report"
    peak = working / "peak.json"
    for p in (target, peak):
        if p.exists():
            raise RuntimeError(f"stale benchmark output: {p}")
    args = [executable, "-I", "-c", CHILD, peak, "fit", "--ams", inputs / "annual.csv",
            "--settings", inputs / "settings.json", "--output", target]
    started = time.perf_counter()
    result = subprocess.run([str(a) for a in args], cwd=working, capture_output=True, check=False)
    elapsed = time.perf_counter() - started
    dest = evidence / case / label
    dest.mkdir(parents=True)
    (dest / "stdout.bin").write_bytes(result.stdout)
    (dest / "stderr.bin").write_bytes(result.stderr)
    if not peak.exists():
        raise RuntimeError(f"{case}/{label} did not write a memory receipt; inspect stderr")
    memory = json.loads(peak.read_text(encoding="utf-8"))
    peak.unlink()
    if target.exists():
        shutil.move(target, dest / "report")
    manifest = {p.relative_to(dest).as_posix(): digest(p) for p in sorted(dest.rglob("*")) if p.is_file()}
    receipt = dict(status=result.returncode, elapsed=elapsed, **memory, manifest=manifest)
    write(dest / "receipt.json", receipt)
    return receipt


def attempts(report):
    raw = json.loads(report.read_text(encoding="utf-8"))["settings"]["bootstrap_attempts"]
    return json.loads(raw) if isinstance(raw, str) else raw


def main():
    evidence = pathlib.Path(sys.argv[1]).resolve()
    evidence.mkdir(parents=True, exist_ok=False)
    repo = pathlib.Path.cwd()
    for key in THREAD_VARS:
        os.environ[key] = "1"
    write(evidence / "host.json", dict(platform=platform.platform(), processor=platform.processor(),
                                      machine=platform.machine(), cpu_count=os.cpu_count(),
                                      python=sys.version, thread_env={k: os.environ[k] for k in THREAD_VARS}))
    with tempfile.TemporaryDirectory(prefix="wp04-paired-") as tmp:
        scratch = pathlib.Path(tmp)
        executables = {label: wheel_environment(label, ref, scratch, evidence, repo)
                       for label, ref in (("baseline", BASELINE), ("candidate", CANDIDATE))}
        working = scratch / "run"
        working.mkdir()
        values = [20 - math.log(-math.log((i - .35) / 50.3)) for i in range(1, 51)]
        cases = [
            ("point", settings(), values),
            ("no-pass", settings(cutoff=1e-6), values),
            ("domain", settings(), values[:10]),
            ("b4", settings(budget=4), values),
            ("b24-1", settings(budget=24, confidence=.5, failure=.25, tolerance=2), values),
            ("b24-2", settings(budget=24, confidence=.5, failure=.25, tolerance=2), values),
            ("b24-3", settings(budget=24, confidence=.5, failure=.25, tolerance=2), values),
            ("b48", settings(budget=48), values),
        ]
        summary = []
        for i, (case, configuration, record) in enumerate(cases):
            inputs = evidence / case / "inputs"
            inputs.mkdir(parents=True)
            (inputs / "annual.csv").write_text("Year,AMS\n" + "".join(f"{1951 + j},{q:.17g}\n" for j, q in enumerate(record)),
                                                encoding="utf-8")
            write(inputs / "settings.json", configuration)
            order = ("baseline", "candidate") if i % 2 == 0 else ("candidate", "baseline")
            paired = {label: execute(executables[label], case, label, inputs, working, evidence) for label in order}
            a, b = paired["baseline"], paired["candidate"]
            equal = a["status"] == b["status"] and a["manifest"] == b["manifest"]
            row = dict(case=case, identical=equal, baseline=a, candidate=b, speedup=a["elapsed"] / b["elapsed"])
            summary.append(row)
            write(evidence / "paired-summary.json", summary)
            print(case, "identical=", equal, "speedup=", row["speedup"], flush=True)
        prefix = {}
        for label in executables:
            series = [attempts(evidence / case / label / "report/results.json") for case in ("b4", "b24-1", "b48")]
            prefix[label] = len(series[0]) == 4 and len(series[1]) == 24 and len(series[2]) == 48 and series[0] == series[1][:4] and series[1] == series[2][:24]
        speedups = [row["speedup"] for row in summary if row["case"].startswith("b24-")]
        write(evidence / "disposition.json", dict(all_paired_reports_identical=all(row["identical"] for row in summary),
              exact_attempt_prefixes=prefix, median_b24_speedup=statistics.median(speedups),
              b24_speedup_range=[min(speedups), max(speedups)], meets_review_target=statistics.median(speedups) >= 1.5))
        if not all(row["identical"] for row in summary) or not all(prefix.values()):
            raise RuntimeError("paired output or attempt-prefix identity failed")


if __name__ == "__main__":
    main()
