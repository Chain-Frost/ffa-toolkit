"""Validation-only suite timer and stage attribution; never merge this branch."""
from collections import defaultdict
from functools import wraps
import json
import os
from pathlib import Path
import resource
import sys
from time import perf_counter, process_time

import pytest


class StageProbe:
    def __init__(self):
        self.metrics = defaultdict(lambda: [0, 0.0])
        self.wrapped = set()
        self.collection_started = perf_counter()

    def wrap(self, owner, attr, label):
        key = (id(owner), attr)
        if key in self.wrapped or not hasattr(owner, attr):
            return
        original = getattr(owner, attr)
        if not callable(original):
            return
        self.wrapped.add(key)

        @wraps(original)
        def timed(*args, **kwargs):
            started = perf_counter()
            try:
                return original(*args, **kwargs)
            finally:
                result = self.metrics[label]
                result[0] += 1
                result[1] += perf_counter() - started

        setattr(owner, attr, timed)

    def pytest_collection_modifyitems(self, items):
        ids = sorted(item.nodeid for item in items)
        Path(os.environ["ISSUE81_NODEIDS"]).write_text(json.dumps(ids))
        modules = {item.module for item in items if isinstance(item, pytest.Function)}
        for module in modules:
            name = module.__name__.split(".")[-1]
            if name.startswith("test_issue13_"):
                for cls in ("Reference", "JointReference"):
                    if hasattr(module, cls):
                        owner = getattr(module, cls)
                        for attr in ("__init__", "matrix", "metrics", "_integral", "_grid", "design_probability"):
                            self.wrap(owner, attr, f"{name}.{cls}.{attr}")
                for attr in ("reference_receipt", "_verify_refinement", "_check_frozen_reference",
                             "_verify_references", "_stream", "independent_importance_sample",
                             "execute_shape_posterior", "execute_lognormal_posterior",
                             "quantile_outputs", "probability_outputs", "_compare", "_outputs",
                             "_sample_outputs"):
                    self.wrap(module, attr, f"{name}.{attr}")
            elif name in ("test_frequency_bayesian", "test_fixed_shape_cli", "test_wp08_classified_exposure",
                          "test_wp08_shared_rating_cli", "test_wp08_installed_precision"):
                self.wrap(module, "main", f"{name}.cli")

    def pytest_collection_finish(self, session):
        print("ISSUE81_COLLECTION", json.dumps({"count": len(session.items), "wall_s": perf_counter()-self.collection_started}), flush=True)

    def pytest_sessionfinish(self, session, exitstatus):
        for label, (count, elapsed) in sorted(self.metrics.items(), key=lambda x: -x[1][1]):
            print("ISSUE81_STAGE", json.dumps({"label": label, "calls": count, "inclusive_wall_s": elapsed}), flush=True)


probe = StageProbe()
started, cpu = perf_counter(), process_time()
status = pytest.main(["-s", "--durations=50"], plugins=[probe])
print("ISSUE81_SUITE", json.dumps({
    "checkout": os.environ["GITHUB_SHA"], "exit": int(status),
    "wall_s": perf_counter()-started, "cpu_s": process_time()-cpu,
    "rss_peak_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024,
}), flush=True)
sys.exit(int(status))
