"""Validation-only installed wheel stage measurements."""
import argparse
from collections import defaultdict
from functools import wraps
from hashlib import sha256
import json
from pathlib import Path
import resource
import tempfile
from time import perf_counter, process_time

import ffa_methods
import numpy
import scipy
import ffa_methods.cli as cli
import ffa_methods.bayesian_workflow as workflow
import ffa_methods.importance_precision as precision
import ffa_methods.reporting as reporting

parser = argparse.ArgumentParser()
parser.add_argument("wheel", type=Path)
parser.add_argument("examples", type=Path)
parser.add_argument("case")
args = parser.parse_args()
assert Path(ffa_methods.__file__).resolve().is_relative_to(args.wheel.resolve())
cases = {
    "ln-fixed-plot": ("bayesian-fixed-ams.csv", "bayesian-fixed-settings.json", True, False),
    "ln-reference-on": ("bayesian-precision-ams.csv", "bayesian-precision-settings.json", False, False),
    "ln-reference-off": ("bayesian-precision-ams.csv", "bayesian-precision-settings.json", False, True),
    "lp3-estimated-plot": ("bayesian-fixed-shape-ams.csv", "bayesian-fixed-shape-lp3-estimated.json", True, False),
}
ams, config, plot, disable = cases[args.case]
source = (args.examples / ams).read_bytes()
settings = (args.examples / config).read_bytes()
if disable:
    values = json.loads(settings)
    values["precision"] = {"mode": "not_assessed"}
    settings = json.dumps(values, sort_keys=True).encode()

stages = defaultdict(lambda: [0, 0.0])
def wrap(owner, name):
    if not hasattr(owner, name):
        return
    fn = getattr(owner, name)
    label = owner.__name__.rsplit(".", 1)[-1] + "." + name
    @wraps(fn)
    def timed(*a, **kw):
        start = perf_counter()
        try:
            return fn(*a, **kw)
        finally:
            stages[label][0] += 1
            stages[label][1] += perf_counter() - start
    setattr(owner, name, timed)

for owner, names in (
    (cli, ("calculate_from_bytes", "write_report_bundle")),
    (workflow, ("build_curvature_proposal", "independent_importance_sample", "execute_shape_posterior",
                "quantile_outputs", "probability_outputs", "audit_lognormal_precision")),
    (precision, ("_prepare_censored_reference", "_prepare_estimated_reference", "_run_attempts")),
    (reporting, ("render_report_files", "render_frequency_files")),
):
    for name in names:
        wrap(owner, name)
with tempfile.TemporaryDirectory(prefix="ffa-issue81-wheel-") as tmp:
    path = Path(tmp)
    ams_file, config_file, output = path / "input.csv", path / "settings.json", path / "report"
    ams_file.write_bytes(source)
    config_file.write_bytes(settings)
    argv = ["fit", "--ams", str(ams_file), "--settings", str(config_file), "--output", str(output)]
    if plot:
        argv.append("--frequency-report")
    start, cpu = perf_counter(), process_time()
    code = cli.main(argv)
    wall, cpu = perf_counter()-start, process_time()-cpu
    assert code == 0, code
    hashes = {p.name: sha256(p.read_bytes()).hexdigest() for p in sorted(output.iterdir())}
    print("ISSUE81_WHEEL", json.dumps({
        "case": args.case, "exit": code, "input_sha256": sha256(source).hexdigest(),
        "settings_sha256": sha256(settings).hexdigest(), "numpy": numpy.__version__, "scipy": scipy.__version__,
        "wall_s": wall, "cpu_s": cpu, "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
        "stages": stages, "hashes": hashes,
    }, sort_keys=True), flush=True)
