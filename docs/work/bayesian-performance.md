# Bayesian runtime and regression cost (Refs #81)

## Baseline and scope

Owner authorised stacking on #70 before its integration. Freeze base
`7b4f7aa01ca63a10d298d611d5c5be69c650edd4`, tree
`1439fb75bb3c85cd87aa51d8e4489dbcb6da2b1f`. Do not merge the performance
work until #70 is accepted and its tree reconciled against main.

[Exact baseline run 46423604603](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46423604603),
job 141864782660, Python 3.11.18, NumPy 2.4.6, SciPy 1.16.3,
Ubuntu Azure Linux x86-64, four logical CPUs, OMP/OpenBLAS/MKL one thread.
The validation-only branch is not a merge candidate. The driver uses
actual production output functions with seeded synthetic equal-weight
particles; it does not execute posterior fitting or independent reference
construction. Each case has three timed repeats and a separate cProfile
run. All timed outputs were identical within a case.

| Workload | Draws | F | Wall median (s) | Range (s) | Peak RSS (MiB) | Frozen construction / profiled total (s) |
| --- | ---: | ---: | ---: | --- | ---: | --- |
| LN fixed scale inverse | 1600 | .99 | .5944 | .5928–.6109 | 110.6 | .749 / 1.317 |
| LN estimated scale inverse | 3200 | .01 | 1.1911 | 1.1742–1.2076 | 110.3 | 1.490 / 2.598 |
| GEV fixed shape/scale inverse | 96 | .99 | 1.7998 | 1.7944–1.8081 | 109.5 | 2.268 / 3.085 |
| LP3 negative skew fixed scale inverse | 96 | .01 | 1.6751 | 1.6710–1.6818 | 109.4 | 2.302 / 2.944 |
| Checked Gumbel inverse | 64 | .99 | 1.2994 | 1.2982–1.3268 | 109.3 | 1.584 / 2.305 |
| GEV estimated scale inverse | 64 | .01 | 1.3405 | 1.3355–1.3546 | 109.6 | 1.577 / 2.376 |
| LP3 estimated shape inverse | 64 | .99 | 1.6341 | 1.6292–1.6681 | 109.6 | 1.656 / 2.696 |
| Checked GP negative shape inverse | 64 | .99 | .06748 | .06737–.06810 | 109.0 | .033 / .184 |
| GEV fixed scale repeated probability | 96 | — | .2038 | .2028–.2042 | 109.5 | .269 / .361 |

Profiler times are inclusive, instrumented and not interchangeable with
wall time. Frozen constructors consume 57–78% of profile time for
the main families; GP's checked probability kernel instead spends
more time on exact standardized coordinate calculation. The initial
source-excerpt measurements in #81 are superseded for these exact
workloads by the hosted baseline.

## First candidate

Use public parameterized calls to the same SciPy continuous laws rather
than constructing a fresh frozen distribution for each scalar evaluation.
Preserve the shape/scale/coordinate transforms, stable LP3 gamma lower
endpoint quadrature and log-tail continuation, direct survival, explicit
support and refusal checks, and binary64 generalized inverse. No new
numerical formulas, global cache, new dependency or changed tolerances.
The frozen SciPy oracle is retained in new exact-equivalence tests;
existing independent scientific regressions remain unchanged.

Local SciPy 1.17.0/NumPy 2.3.5 microbenchmark, not a Toolkit timing:
14,139 exact scalar comparisons across support, density, CDF/SF/log tails
and PPF/ISF (including extreme scales and probabilities). Median of three
alternating 1,000-call repeats: Normal PPF .4543 -> .04734 s;
GEV SF .5378 -> .08005 s; gamma SF .4177 -> .03711 s. These
justify the candidate, not an extrapolation to full fitting or CI speedup.

## Acceptance outstanding

Run alternating exact baseline/candidate output-stage pairs with matching
input and output identities, profile new hotspots, complete existing
scientific/installed workflows at Python 3.11 and 3.14, and obtain
independent review. Record process peak RSS, all decisions and actual
runtime differences. Wider sampler/reference/report/full-suite profiling
and safe regression-cost reuse remain in #81. No CI gate or frozen
reference changes are authorised or made here.
