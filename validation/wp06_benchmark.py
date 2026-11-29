from dataclasses import asdict, replace
from importlib.metadata import version
from pathlib import Path
from resource import RUSAGE_SELF, getrusage
from time import perf_counter
from unittest.mock import patch
import json
import platform
import runpy
import subprocess
import sys

import ffa_methods.censored_reference as censor_reference
import ffa_methods.importance_precision as precision
from ffa_methods.deterministic_workflow import calculate_from_bytes
from ffa_methods.reporting import report_document

HEAD, case, level_text, destination = sys.argv[1:]
level = int(level_text)
assert subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip() == HEAD
calls = []
partitions = []
original_partition = censor_reference._partition

def count_partition(*args, **kwargs):
    start = perf_counter()
    result = original_partition(*args, **kwargs)
    partitions.append({"cells": len(result), "seconds": perf_counter() - start})
    return result


def timed(function, tag):
    def invoke(*args, **kwargs):
        start = perf_counter()
        result = function(*args, **kwargs)
        # A successful return can still represent a refused/unresolved reference.
        evidence = result.evidence if tag == "endpoint" else result.reference
        calls.append({
            "kind": tag,
            "seconds": perf_counter() - start,
            "cells": evidence.controls.cells,
            "reserved_cell_terms": evidence.reserved_cell_terms,
        })
        return result
    return invoke

if case == "fixed":
    fixtures = runpy.run_path("tests/test_wp06_bound_censor_reference.py")
    model, proposal, provenance, plan = fixtures["_audit_inputs"]()
    requests = fixtures["_inverse_requests"]()
    controls = replace(plan.censored_reference_controls, dyadic_level=level,
                       maximum_cells=24576, maximum_cell_terms=120000)
    plan = replace(plan, fixed_scale_inverse=True, maximum_scalar_evaluations=3000000,
                   censored_reference_controls=controls)
else:
    assert case == "estimated"
    root = Path("docs/examples")
    raw = (root / "bayesian-precision-ams.csv").read_bytes()
    settings = json.loads((root / "bayesian-precision-settings.json").read_bytes())
    settings["precision"]["reference_controls"]["dyadic_level"] = level
    controls = settings["precision"]["reference_controls"]
    settings_bytes = json.dumps(settings, sort_keys=True, allow_nan=False).encode()

start = perf_counter()
with patch.object(censor_reference, "_partition", count_partition), \
     patch.object(precision, "bound_fixed_scale_reference",
                  timed(precision.bound_fixed_scale_reference, "fixed")), \
     patch.object(precision, "fixed_scale_inverse_reference",
                  timed(precision.fixed_scale_inverse_reference, "endpoint")), \
     patch.object(precision, "bound_estimated_scale_reference",
                  timed(precision.bound_estimated_scale_reference, "estimated")):
    if case == "fixed":
        audit = precision.audit_lognormal_precision(model=model, proposal=proposal,
                    provenance=provenance, plan=plan, requests=requests)
    else:
        result, report_settings = calculate_from_bytes(raw, settings_bytes)
        audit = result.precision_audit
        assert audit is not None
        # Include canonical installed serialization, not a filesystem benchmark.
        json.dumps(report_document(result, settings=report_settings), allow_nan=False)
wall = perf_counter() - start

def bounds(value):
    if value is None:
        return None
    return {
        "lower": str(value.lower), "upper": str(value.upper),
        "width": float(value.upper - value.lower),
    }

outputs = []
for index, request in enumerate(audit.requests):
    first = audit.attempts[0].outputs[index]
    reference = first.inverse_reference
    endpoints = [] if reference is None else [
        {"q": e.discharge, "probability": bounds(e.probability), "reason": e.reason}
        for e in reference.endpoints
    ]
    outputs.append({
        "request": asdict(request), "state": audit.states[index],
        "estimate": first.estimate, "reference": bounds(first.reference_interval),
        "endpoints": endpoints,
        "attempts": [
            {"seed": attempt.seed, "state": attempt.outputs[index].state,
             "estimate": attempt.outputs[index].estimate,
             "reason": attempt.outputs[index].reason,
             "scalar_checks": asdict(attempt.outputs[index])["scalar_checks"],
             "endpoint_checks": asdict(attempt.outputs[index])["inverse_endpoint_checks"]}
            for attempt in audit.attempts
        ],
    })

normalizer = None
if audit.estimated_scale_reference is not None:
    normalizer = bounds(audit.estimated_scale_reference.reference.normalizer)
reservation = audit.inverse_reference_reservation
cpu = next((line.split(":", 1)[1].strip()
            for line in Path("/proc/cpuinfo").read_text().splitlines()
            if line.startswith("model name")), "unknown")
receipt = {
    "commit": HEAD, "case": case, "level": level,
    "python": platform.python_version(), "os": platform.platform(), "cpu": cpu,
    "numpy": version("numpy"), "scipy": version("scipy"),
    "scope": "fixed complete internal audit" if case == "fixed" else "estimated installed calculation and JSON",
    "seconds": wall,
    "peak_rss_kib": getrusage(RUSAGE_SELF).ru_maxrss,
    "reference_seconds": sum(c["seconds"] for c in calls),
    "reference_calls": calls,
    "logical_grid_cells": sum(c["cells"] for c in calls),
    "actual_partitions": partitions,
    "constructed_cells": sum(p["cells"] for p in partitions),
    "completed_grid_reserved_terms": sum(c["reserved_cell_terms"] for c in calls),
    "inverse_reservation": None if reservation is None else asdict(reservation),
    "plan": asdict(audit.plan), "reserved_scalar_evaluations": audit.reserved_evaluations,
    "source_sha256": audit.model.source_sha256,
    "proposal": {"coordinates": audit.proposal.coordinates,
                 "means": audit.proposal.means, "covariance": audit.proposal.covariance},
    "completed_attempts": audit.completed_count, "normalizer": normalizer,
    "outputs": outputs,
}
# Decimal intervals in the detailed ledger remain lossless.
Path(destination).write_text(json.dumps(receipt, default=str, allow_nan=False, indent=2) + "\n")
print("WP06_BENCHMARK " + json.dumps({
    key: receipt[key] for key in (
        "commit", "case", "level", "python", "os", "cpu", "seconds",
        "peak_rss_kib", "reference_seconds", "logical_grid_cells", "actual_partitions", "constructed_cells",
        "completed_grid_reserved_terms", "inverse_reservation", "completed_attempts",
        "normalizer",
    )
} | {"outputs": [{k: output[k] for k in ("request", "state", "estimate", "reference", "endpoints")}
                  for output in outputs]}, default=str, allow_nan=False), flush=True)
