"""Validation-only development sharding experiment; never a required CI substitute."""
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import re
from statistics import median
import subprocess
import sys
from time import perf_counter
import xml.etree.ElementTree as ET

repo = Path(sys.argv[1]).resolve()
output = Path(sys.argv[2]).resolve()
output.mkdir(parents=True, exist_ok=True)
env = {**os.environ, "PYTHONPATH": str(repo / "src")}
files = sorted(p.relative_to(repo).as_posix() for p in (repo / "tests").glob("test_issue13_*.py"))
assert len(files) == 5
heavy = next(p for p in files if "bounded_shape" in p)
groups = [[heavy], [p for p in files if p != heavy]]

def run(label, subset):
    log = output / (label + ".log")
    xml = output / (label + ".xml")
    timing = output / (label + ".time")
    argv = ["/usr/bin/time", "-f", "%e %U %S %M", "-o", str(timing), sys.executable, "-m", "pytest", "-s", "-q",
            "--basetemp", str(output / (label + "-tmp")), "--junitxml", str(xml), *subset]
    start = perf_counter()
    with log.open("w", encoding="utf-8") as stream:
        proc = subprocess.run(argv, cwd=repo, env=env, stdout=stream, stderr=subprocess.STDOUT, check=False)
    elapsed = perf_counter()-start
    if proc.returncode:
        print(log.read_text(encoding="utf-8"), flush=True)
        raise RuntimeError((label, proc.returncode))
    measured = tuple(float(x) for x in timing.read_text().split())
    return {"label": label, "wall_s": elapsed, "cpu_s": measured[1]+measured[2], "peak_rss_kib": measured[3]}

def identities(labels):
    receipts, tests = {}, set()
    for label in labels:
        root = ET.parse(output / (label + ".xml")).getroot()
        for case in root.iter("testcase"):
            key = (case.attrib["classname"], case.attrib["name"])
            assert key not in tests, key
            assert not any(case.find(tag) is not None for tag in ("failure", "error", "skipped")), key
            tests.add(key)
        for line in (output / (label + ".log")).read_text(encoding="utf-8").splitlines():
            match = re.search(r"(ISSUE13(?:_[A-Z]+)*_RECEIPT) (\{.*\})", line)
            if match:
                data = json.loads(match.group(2))
                case = data["case"]
                key = (match.group(1), case["name"] if isinstance(case, dict) else case)
                assert key not in receipts, key
                receipts[key] = data
    assert len(receipts) == 17
    assert sum(len(row["streams"]) for row in receipts.values()) == 34
    assert sum(len(stream["comparisons"]) for row in receipts.values() for stream in row["streams"]) == 514
    assert all(stream["status"] == "pass" for row in receipts.values() for stream in row["streams"])
    return tests, receipts

start = perf_counter()
serial = run("serial", files)
serial_elapsed = perf_counter()-start
start = perf_counter()
with ThreadPoolExecutor(max_workers=2) as pool:
    jobs = [pool.submit(run, f"shard-{i}", group) for i, group in enumerate(groups)]
    shards = [job.result() for job in jobs]
parallel_elapsed = perf_counter()-start
serial_id, serial_receipts = identities(["serial"])
parallel_id, parallel_receipts = identities(["shard-0", "shard-1"])
assert serial_id == parallel_id
assert serial_receipts == parallel_receipts
print("ISSUE81_SHARD", json.dumps({
    "tests": len(serial_id), "cases": 17, "streams": 34, "comparisons": 514, "identities_equal": True,
    "serial_wall_s": serial_elapsed, "parallel_wall_s": parallel_elapsed,
    "serial": serial, "shards": shards, "parallel_cpu_s": sum(s["cpu_s"] for s in shards),
    "parallel_rss_upper_bound_kib": sum(s["peak_rss_kib"] for s in shards),
    "parallel_speedup": serial_elapsed/parallel_elapsed,
    "serial_runner_minutes": serial_elapsed/60, "parallel_runner_minutes": parallel_elapsed/60,
}, sort_keys=True), flush=True)
