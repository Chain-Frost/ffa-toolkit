import json
from pathlib import Path
import sys

root = Path(sys.argv[1])
for level in (4, 6, 8):
    baseline = json.loads((root / f"baseline-{level}.json").read_text())
    candidate = json.loads((root / f"candidate-{level}.json").read_text())
    for key in ("case", "level", "plan", "proposal", "source_sha256",
                "reserved_scalar_evaluations", "inverse_reservation",
                "completed_attempts", "normalizer", "outputs",
                "logical_grid_cells", "completed_grid_reserved_terms"):
        assert candidate[key] == baseline[key], (level, key)
    assert len(baseline["actual_partitions"]) == 6
    assert len(candidate["actual_partitions"]) == 1
    summary = {
        "level": level,
        "baseline_seconds": baseline["seconds"],
        "candidate_seconds": candidate["seconds"],
        "speedup": baseline["seconds"] / candidate["seconds"],
        "baseline_reference_seconds": baseline["reference_seconds"],
        "candidate_reference_seconds": candidate["reference_seconds"],
        "baseline_peak_rss_kib": baseline["peak_rss_kib"],
        "candidate_peak_rss_kib": candidate["peak_rss_kib"],
        "baseline_constructed_cells": baseline["constructed_cells"],
        "candidate_constructed_cells": candidate["constructed_cells"],
        "states": [output["state"] for output in candidate["outputs"]],
        "exact_numeric_identity": True,
    }
    print("WP06_PAIRED " + json.dumps(summary), flush=True)
