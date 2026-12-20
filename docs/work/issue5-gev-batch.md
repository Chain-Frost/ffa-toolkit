# Fixed-shape GEV posterior probabilities

[Issue #5 profiling](https://github.com/Chain-Frost/ffa-toolkit/issues/5#issuecomment-7884817193)
found 40,000 scalar CDF and survival evaluations in one 1,600-draw fit. For each
trial discharge, the [weighted output calculation](../../src/ffa_methods/bayesian_outputs.py)
can call SciPy once for the interior components. The predictive root solver,
weights, likelihood, tail choice and draw order are unchanged.

## Eligibility and checks

Only ordinary estimated-scale GEV components with the same fixed EVT shape
use this path. It includes scale-only fits. Different shapes, specialised
kernels, other laws and heterogeneous sequences retain scalar dispatch.

Each draw uses the [existing standardisation and support checks](../../src/ffa_methods/estimated_scale_kernel.py).
Exterior observations supply the appropriate exact probability of zero or one.
SciPy `genextreme` evaluates the remaining standardized coordinates with
`c = -xi`. Survival is evaluated directly. Each finite interior coordinate
must give a probability in (0, 1], even if its particle weight is zero.
If a coordinate fails, scalar dispatch preserves the original order of
failures. An earlier component might already have an unresolved probability.
See the [GEV convention](../distribution-kernels.md) and
[posterior quantities](../methods/quantile-estimands.md).

The [output regressions](../../tests/test_bayesian_outputs.py) compare
component results and predictive inverses with scalar evaluation at both
shape signs and zero. They exercise both tails, exact support boundaries,
an unresolved moving endpoint, refusal order, and underflow in both tails.
Run `python -m pytest tests/test_bayesian_outputs.py tests/test_family_coordinates.py`.

## Source CLI comparison

The baseline was `a21e00e2860e15e7491868e3068fe70b3e0271d8`. Both source
runs used Linux CPython 3.11.18, NumPy 2.4.6 and SciPy 1.16.3. The elapsed
times below include in-process CLI fitting and report writing, excluding
interpreter startup. These are individual observations on a shared host.
Use them to identify expensive cases, with no guaranteed speedup.

| Synthetic fit | EVT shape | Probability vectors | Values | Files | Scalar (s) | Batched (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Multiple historical thresholds | 0.12 | 25 | 40,000 | 9 | 10.19 | 2.49 |
| Single historical threshold | 0.12 | 26 | 41,600 | 9 | 6.21 | 2.15 |
| Informative-year ranks | 0.12 | 25 | 40,000 | 9 | 4.85 | 1.17 |
| Estimated location and log-scale | -0.2 | 27 | 6,912 | 8 | 1.10 | 0.50 |
| Scale only | -0.2 | 26 | 26,624 | 8 | 3.28 | 0.89 |
| Combined exposure and shared rating | -0.2 | 15 | 24,000 | 5 | 4.43 | 2.07 |
| Estimated location and log-scale at zero shape | 0 | 26 | 6,656 | 8 | 1.03 | 0.45 |

For each fit the digest over the ordered query discharges, tail flags and
float64 component arrays matched the baseline. All 56 file digests also
matched, including the numerical results, source snapshots and graphics
where requested. Together the fits checked 170 vectors with 185,792 values.

To repeat the file comparison, run `ffa fit` twice per row with the indicated
[example files](../examples) and fresh output directories. Use
`--frequency-report` except for shared rating. Compare corresponding files
byte for byte under the same Python and dependency versions.

| Source | Settings |
| --- | --- |
| `classified-multiple-thresholds.json` | `classified-history-gev-multiple.json` |
| `classified-exposure.json` | `classified-history-gev-single.json` |
| `classified-informative-ranks.json` | `classified-informative-ranks-gev.json` |
| `bayesian-fixed-shape-ams.csv` | `bayesian-fixed-shape-gev-estimated.json` |
| `bayesian-fixed-shape-ams.csv` | `bayesian-scale-only-gev.json` |
| `classified-exposure-shared-rating.json` | `classified-exposure-shared-rating-gev.json` |
| `bayesian-fixed-shape-ams.csv` | A copy of `bayesian-fixed-shape-gev-estimated.json` with `fixed_shape` set to 0.0 |

The [separate low-flow probe](https://github.com/Chain-Frost/ffa-toolkit/issues/5#issuecomment-7884624575)
with non-exceedance probability 0.000001 retained exit 2, the unresolved
interior probability diagnostic and no output directory. This optimisation
introduces no new precision claim or native qualification.
