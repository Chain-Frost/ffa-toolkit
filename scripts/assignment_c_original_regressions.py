"""Validation-only diagnostic: report, do not replace, the original exact-input targets."""
import math
import subprocess
import runpy
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from scipy.stats import norm
from ffa_methods.distributions import Lognormal, LogCoordinates

BASE = "6f5fd65966c74d6c5459832ebe66643d0af8282b"

def ulps(actual, target):
    return abs(actual - target) / math.ulp(target)

with TemporaryDirectory() as tmp:
    path = Path(tmp) / "original.py"
    path.write_bytes(subprocess.check_output(["git", "show", BASE + ":tests/test_lognormal_coordinates.py"]))
    original = runpy.run_path(str(path))
    direct = original["test_direct_tails_and_density"].pytestmark[0].args[1]
    for ref, q, mu, eta, *targets in direct:
        try:
            law = Lognormal(LogCoordinates(mu, eta, reference_discharge=ref))
            observed = [law.cdf(q), law.sf(q), law.logcdf(q), law.logsf(q), law.logpdf(q)]
            print("DIRECT", ref, q, mu, eta, "ulps", [ulps(a,b) for a,b in zip(observed,targets)], "observed", observed)
        except ValueError as e:
            print("DIRECT REFUSED", ref, q, mu, eta, str(e))
    medians = original["test_median_rounds_in_discharge_units"].pytestmark[0].args[1]
    for ref, mu, encoded in medians:
        law = Lognormal(LogCoordinates(mu, 0., reference_discharge=ref))
        target = float.fromhex(encoded)
        actual = law.ppf(0.5)
        print("MEDIAN", ref, mu, "ulps", ulps(actual,target), "observed", actual.hex(), "target", encoded)
law = Lognormal(LogCoordinates(0.3, -0.2, reference_discharge=2.5))
standard = norm()
for flow, encoded in (
    (1e-200, "-0x1.19fb2de07a74bp+9"),
    (0.125, "-0x1.01a06c7b572adp+2"),
    (1.0, "-0x1.7c4f06e23968ap+0"),
    (2.5, "-0x1.77370579d9bdcp-2"),
    (17.0, "0x1.f993f25e353aep+0"),
    (1e200, "0x1.187eded9983b5p+9"),
):
    z = float.fromhex(encoded)
    targets = [float(standard.cdf(z)),float(standard.sf(z)),float(standard.logcdf(z)),float(standard.logsf(z)),
               math.fsum((-0.5*z*z,-0.5*math.log(2*math.pi),0.2,-math.log(flow)))]
    observed = [law.cdf(flow),law.sf(flow),law.logcdf(flow),law.logsf(flow),law.logpdf(flow)]
    print("REPEATED", flow, "ulps", [ulps(a,b) for a,b in zip(observed,targets)])
