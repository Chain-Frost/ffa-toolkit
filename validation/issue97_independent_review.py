"""Independent frozen-source review for #106; validation only, never merge."""
from fractions import Fraction as F
from math import fsum, inf, isclose, isfinite, log, nextafter, pi, sqrt, ulp
from pathlib import Path
from random import Random
import json
import platform
import subprocess
import sys

import mpmath as mp

root = Path(__file__).resolve().parents[1]
source = root / "review-source"
head = "76316f043296702373a42ea70c3d38e35700228a"
tree = "6036dbac5ba12e7704ab04a5a1a1b4c4a39f1757"
assert platform.system() == "Windows" and platform.python_implementation() == "CPython"
assert sys.version_info[:2] == (3, 11)

def git(path, ref):
    return subprocess.check_output(["git", "-C", str(path), "rev-parse", ref], text=True).strip()

assert git(source, "HEAD") == head and git(source, "HEAD^{tree}") == tree
print(json.dumps({"python": sys.version, "platform": platform.platform(),
                  "source_head": head, "source_tree": tree,
                  "validation_checkout": git(root, "HEAD"),
                  "validation_tree": git(root, "HEAD^{tree}")}), flush=True)
sys.path.insert(0, str(source / "src"))
from ffa_methods.importance_sampling import (
    ExplicitNormalProposal, SamplingError, _require_exact_covariance, _rounded_conditional_sd,
)
import ffa_methods.importance_sampling as production
assert Path(production.__file__).is_relative_to(source)
mp.mp.dps = 100

def determinant(matrix):
    # Independent row-pivoted determinant, not symmetric Schur/LDL.
    a = [[F(v) for v in row] for row in matrix]
    n = len(a)
    det = F(1)
    for j in range(n):
        k = next((i for i in range(j, n) if a[i][j]), None)
        if k is None:
            return F(0)
        if k != j:
            a[k], a[j] = a[j], a[k]
            det = -det
        p = a[j][j]
        det *= p
        for i in range(j + 1, n):
            ratio = a[i][j] / p
            for col in range(j + 1, n):
                a[i][col] -= ratio * a[j][col]
            a[i][j] = F(0)
    return det

def positive(matrix):
    return all(determinant([row[:k] for row in matrix[:k]]) > 0
               for k in range(1, len(matrix) + 1))

def mpf(value):
    v = F(value)
    return mp.mpf(v.numerator) / v.denominator

def reference(matrix, means, x):
    d = tuple(F(v) - F(m) for v, m in zip(x, means, strict=True))
    det = determinant(matrix)
    assert det > 0
    # Schur determinant identity with zero lower-right block: det = -det(C)*q.
    bordered = [list(row) + [v] for row, v in zip(matrix, d, strict=True)] + [list(d) + [F(0)]]
    half = -determinant(bordered) / (2 * det)
    val = -mp.mpf(len(x))/2 * mp.log(2*mp.pi) - mp.log(mpf(det))/2 - mpf(half)
    return float(val), half

def proposal(c, means):
    return ExplicitNormalProposal(coordinates=tuple("x"+str(i) for i in range(len(c))),
        means=tuple(means), covariance=tuple(tuple(row) for row in c), source="independent #106 review")

def compare(p, x):
    ref, half = reference(p.covariance, p.means, x)
    actual = p.logpdf(x)
    assert abs(actual-ref) <= 5e-12*(1+abs(ref)), (actual, ref, p.covariance, x)
    return abs(actual-ref)

def matrix(n, i, j, last, sign=1.0):
    rows = [[float(a == b) for b in range(n)] for a in range(n)]
    rows[i][i], rows[j][j] = 2.0, last
    rows[i][j] = rows[j][i] = sign * 2.0
    return tuple(tuple(row) for row in rows)

decisions, invalid, positive_count, refusals, max_error = 0, 0, 0, [], 0.0
rng = Random(97106)
for n in range(1, 9):
    cases = []
    # Independently exact SPD via strict diagonal dominance, then dyadic congruence.
    for case in range(4):
        a = [[0.0]*n for _ in range(n)]
        for i in range(n):
            for j in range(i):
                a[i][j] = a[j][i] = rng.randint(-3,3)/16
        for i in range(n):
            a[i][i] = 1 + sum(abs(v) for v in a[i])
        scales = [2.0**(-500+1000*i//max(n-1,1)) if case % 2 else 1.0 for i in range(n)]
        cases.append((f"diagonal-dominance-{case}",
                      tuple(tuple(a[i][j]*scales[i]*scales[j] for j in range(n)) for i in range(n))))
    if n > 1:
        for i,j in ((0,n-1),(n-1,0)):
            for last in (2.0, nextafter(2.0,0.0), nextafter(2.0,inf)):
                for sign in (1.0,-1.0):
                    cases.append((f"pair-{i}-{j}-{last!r}-{sign}",matrix(n,i,j,last,sign)))
    for name,c in cases:
        truth = positive(c)
        decisions += 1
        try:
            _require_exact_covariance(c)
        except SamplingError:
            assert not truth, (name, c)
        else:
            assert truth, (name, c)
        try:
            p = proposal(c,(0.0,)*n)
        except SamplingError as exc:
            if truth:
                refusals.append((n,name,str(exc)))
            else:
                invalid += 1
            continue
        assert truth, (name,c)
        positive_count += 1
        max_error = max(max_error, compare(p,(0.0,)*n))
        # Off-mean exact stored coordinates; correlated pair chosen by actual draw.
        x = p.draw(Random(101))
        max_error = max(max_error, compare(p,x))
    if n > 1:
        a = [list(row) for row in matrix(n,0,n-1,3.0)]
        a[0][-1] = nextafter(a[0][-1],inf)
        try:
            proposal(a,(0.0,)*n)
        except SamplingError as exc:
            assert "symmetric" in str(exc)
        else:
            raise AssertionError("asymmetric matrix admitted")

small = ulp(0.0)
p = proposal(((small,0.0),(0.0,2.0**1023)),(0.0,0.0))
max_error = max(max_error,compare(p,(0.0,0.0)),compare(p,p.draw(Random(101))))
print(json.dumps({"exact_admission_decisions":decisions,"invalid_constructor_refusals":invalid,
                  "positive_constructor_admissions":positive_count,"positive_conservative_refusals":refusals,
                  "asymmetric_refusals":7,"max_selected_abs_logpdf_error":max_error}),flush=True)

a,b,c = 1.0,nextafter(1.0,inf),nextafter(nextafter(1.0,inf),inf)
for lo,hi,expected in ((a,b,a),(b,c,c)):
    mid = (F(lo)+F(hi))/2
    assert _rounded_conditional_sd(mid**2) == expected
try:
    _rounded_conditional_sd((F(small)*3/2)**2)
except SamplingError:
    pass
else:
    raise AssertionError("poorly resolved subnormal scale admitted")
print("square-root midpoint ties: both parities correct; unresolved subnormal refused",flush=True)

p = proposal(((4.0,2.0),(2.0,10.0)),(0.25,-0.5))
assert p._conditional is None
a,b = Random(971),Random(971)
for i in range(32):
    z0,z1 = b.gauss(0,1),b.gauss(0,1)
    x = (0.25+2*z0,-0.5+fsum((z0,3*z1)))
    assert p.draw(a) == x
    r0 = (x[0]-0.25)/2
    r1 = (x[1]+0.5-r0)/3
    expected = -log(2*pi)-fsum((log(2),log(3)))-0.5*fsum((r0*r0,r1*r1))
    assert p.logpdf(x) == expected
    compare(p,x)
assert a.getstate() == b.getstate()
print("ordinary 32-draw seeded identity and density: exact",flush=True)

def remote(c,x):
    p = proposal(c,(0.0,)*len(c))
    ref,half = reference(c,p.means,x)
    assert isfinite(ref)
    try:
        actual = p.logpdf(x)
    except SamplingError as exc:
        return {"reference":ref,"refusal":str(exc),"conditional":p._conditional is not None}
    assert isclose(actual,ref,rel_tol=4e-15)
    return {"reference":ref,"actual":actual,"conditional":p._conditional is not None}

near = ((2.0,2.0),(2.0,nextafter(2.0,inf)))
print(json.dumps({"legacy_remote":remote(((1.0,),),(2.0**512,)),
                  "conditional_remote":remote(near,(2.0**512,2.0**512))}),flush=True)

class FixedNormal(Random):
    def __init__(self, z):
        super().__init__(0)
        self.z = iter(z)
    def gauss(self, mu=0.0, sigma=1.0):
        return mu + sigma*next(self.z)

findings=[]
for n in range(2,9):
    c=matrix(n,0,1,nextafter(2.0,inf))
    for far in (False,True):
        means=(3.0*2**51 if far else 0.25,0.0)+(0.0,)*(n-2)
        z=(0.25,0.5)+(0.0,)*(n-2)
        try:
            p=proposal(c,means)
            x=p.draw(FixedNormal(z))
        except SamplingError as exc:
            findings.append({"n":n,"far_mean":far,"refused":str(exc)})
            continue
        ref,half=reference(c,means,x)
        actual=p.logpdf(x)
        assert isclose(actual,ref,rel_tol=4e-15,abs_tol=5e-12)
        v0=F(x[0])-F(means[0])
        v1=F(x[1])-F(means[1])-v0
        recovered=(float(mpf(v0)/mp.sqrt(2)),float(mpf(v1)/mp.sqrt(mp.mpf(2)**-51)))
        mismatch=max(abs(u-v) for u,v in zip(z[:2],recovered,strict=True))
        if not far:
            assert mismatch < 1e-6
        else:
            assert x[0] == means[0] and half > 2**47
        findings.append({"n":n,"far_mean":far,"draw":x[:2],"recovered":recovered,
                         "innovation_error":mismatch,"half_q":float(half),"logpdf":actual,
                         "reference":ref,"conditional":p._conditional is not None})
print(json.dumps({"fixed_innovation_diagnostics":findings}),flush=True)
p=proposal(near,(3.0*2**51,0.0))
a,b=Random(97106),Random(97106)
max_mismatch=0.0
for _ in range(64):
    z0,z1=b.gauss(0,1),b.gauss(0,1)
    x=p.draw(a)
    v0=F(x[0])-F(p.means[0])
    v1=F(x[1])-F(p.means[1])-v0
    recovered=float(mpf(v1)/mp.sqrt(mp.mpf(2)**-51))
    max_mismatch=max(max_mismatch,abs(recovered-z1))
assert a.getstate()==b.getstate()
try:
    proposal(((near[1][1],near[1][0]),(near[0][1],near[0][0])),(0.0,3.0*2**51))
except SamplingError as exc:
    reverse=str(exc)
else:
    reverse="admitted"
print(json.dumps({"seeded_far_mean_max_conditional_innovation_error":max_mismatch,
                  "permuted_far_mean":reverse,
                  "scientific_disposition":"coordinate-rounding consistency defect if admitted; execution success is not approval"}),flush=True)
