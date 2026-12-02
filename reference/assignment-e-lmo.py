"""Isolated library evaluation, not production code."""
from importlib.metadata import version
from math import exp, log
from timeit import repeat
from unittest.mock import patch

import lmo
import numpy as np
from scipy.stats import gamma, genpareto, gumbel_r, lognorm

from ffa_methods.estimators import ordinary_lmoments as om
from ffa_methods.estimators.gev_lh import sample_lh_moments

def candidate(values, *, shift=0, order=4):
    assert shift == 0
    return tuple(float(x) for x in lmo.l_moment(np.array(list(values)), np.arange(1, order+1), trim=0))

def main():
    print("LMO_VERSIONS", {p: version(p) for p in ("lmo","numpy","scipy","optype")}, flush=True)
    for values in ([1.,2.,3.,4.,5.], [1.,2.,4.], [1.,1.,2.,3.], [1e12,1e12+1,1e12+2], [1e12]*4):
        n = min(4,len(values))
        print("MOMENTS",values,sample_lh_moments(values,order=n),candidate(values,order=n),flush=True)
    p = (np.arange(200)+0.5)/200
    for name, fn, values, kw in [
        ("gumbel", om.fit_gumbel_lmoments, gumbel_r.ppf(p,loc=10,scale=2), {}),
        ("lognormal",om.fit_lognormal_lmoments,lognorm.ppf(p,0.4,scale=10),{}),
        ("lp3-positive",om.fit_lp3_lmoments,np.exp(1+gamma.ppf(p,4,scale=0.1)),{}),
        ("lp3-negative",om.fit_lp3_lmoments,np.exp(2-gamma.ppf(p,4,scale=0.1)),{}),
        ("gp-free",om.fit_gp_lmoments,genpareto.ppf(p,0.2,loc=1,scale=2),{}),
        ("gp-fixed",om.fit_gp_lmoments,genpareto.ppf(p,-0.2,loc=1,scale=2),{"location":1.0}),
    ]:
        try:
            original = fn(values,**kw)
            with patch.object(om,"sample_lh_moments",candidate):
                alternative = fn(values,**kw)
            probs = (0.5,0.9,0.99)
            a,b = [original.quantile(q) for q in probs],[alternative.quantile(q) for q in probs]
            print("FIT_COMPARE",name,repr(original),repr(alternative),a,b, "max_abs",max(abs(x-y) for x,y in zip(a,b)),flush=True)
        except Exception as exc:
            print("FIT_COMPARE_FAILURE",name,repr(exc),flush=True)
    for n in (30,100,1000):
        values = list(lognorm.ppf((np.arange(n)+0.5)/n,0.4,scale=10))
        print("LMO_TIMING",n,"existing",min(repeat(lambda: sample_lh_moments(values),number=100,repeat=3))/100,"lmo",min(repeat(lambda: candidate(values),number=100,repeat=3))/100,flush=True)

if __name__ == "__main__":
    main()
