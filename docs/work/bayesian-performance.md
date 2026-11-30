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

## Paired first-increment receipt

[Run 46424472324](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46424472324),
job 141867777823, baseline `7b4f7aa01ca63a10d298d611d5c5be69c650edd4`,
candidate `eb842a8cc79115db320a7f7dad49c1951cb7fdee` (tree
`8a3e7c63687fbaab4ecb5503a4482ff85983d51e`). #70 was squash-merged while
this ran; accepted main `b3309893ac728feeaf2f757205607957ab528f4b` has
the identical baseline tree. The candidate was replayed with the
identical tree on that main at `1fd74af539761540dfe1ca39b3e62c5860c8f546`.

All 16 workload pairs used the same runner, Python/NumPy/SciPy and
thread settings, with three fresh-process runs in alternating order.
The run asserted identical input hashes and **exact matching output
hashes and statuses** across all six executions per workload. All were
successful. RSS includes the interpreter and imports. These timings
are the paired data, not ratios computed from separate runner jobs.

| Workload | Draws | F | Base median s | Candidate median s | Speedup | Peak RSS MiB (base → candidate) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| gev-estimated-positive / inverse | 64 | 0.01 | 1.5869 | 0.3596 | 4.41 | 109.6 → 109.0 |
| gev-fixed-negative / inverse | 96 | 0.01 | 2.1970 | 0.3869 | 5.68 | 109.5 → 108.9 |
| gev-fixed-positive / inverse | 96 | 0.99 | 2.1340 | 0.3723 | 5.73 | 109.6 → 108.8 |
| gev-fixed-positive / probability | 96 | 0.99 | 0.2379 | 0.0426 | 5.59 | 109.2 → 108.7 |
| gev-shape-negative / inverse | 64 | 0.99 | 1.6147 | 0.3646 | 4.43 | 109.6 → 109.0 |
| gp-estimated-negative / inverse | 64 | 0.99 | 0.0779 | 0.0542 | 1.44 | 109.1 → 108.8 |
| gp-estimated-positive / inverse | 64 | 0.99 | 0.0600 | 0.0367 | 1.63 | 109.0 → 108.8 |
| gp-estimated-zero / inverse | 64 | 0.01 | 0.0583 | 0.0347 | 1.68 | 109.0 → 108.7 |
| gumbel-estimated-zero / inverse | 64 | 0.99 | 1.5636 | 0.3267 | 4.79 | 109.8 → 109.2 |
| ln-estimated-zero / inverse | 3200 | 0.01 | 1.4217 | 0.3177 | 4.47 | 110.6 → 110.2 |
| ln-fixed-zero / quantile | 10000 | 0.99 | 8.4833 | 1.5213 | 5.58 | 116.0 → 115.4 |
| ln-fixed-zero / inverse | 1600 | 0.99 | 0.7123 | 0.1682 | 4.23 | 110.6 → 109.9 |
| lp3-estimated-negative / inverse | 64 | 0.01 | 2.0005 | 0.5364 | 3.73 | 109.6 → 108.9 |
| lp3-fixed-negative / inverse | 96 | 0.01 | 1.9314 | 0.2219 | 8.70 | 109.4 → 108.8 |
| lp3-fixed-positive / inverse | 96 | 0.99 | 1.9333 | 0.2123 | 9.10 | 109.4 → 108.7 |
| lp3-shape-positive / inverse | 64 | 0.99 | 2.0574 | 0.5631 | 3.65 | 109.5 → 109.1 |

The exact per-repetition wall/CPU/RSS and full SHA-256 output identities
are retained in the job log. All 279 focused distribution/output tests and
strict Pyright passed. The job itself failed on ten Ruff findings and
formatting in the new development script/test, not on numerical checks.
Those findings are addressed in the subsequent scaffolding-only commit.
No production kernel changes are made in that correction. Remaining
profile: LN mixture scans 0.433/0.603 s inclusive; checked GEV
standardization 0.235/0.743 s; checked LP3 standardization 0.624/0.986 s
(including repeated transform bounds, 0.360 s inclusive). Further work
must preserve the exact directed bounds and scalar refusal contract.

## Acceptance outstanding

Complete existing scientific/installed workflows at Python 3.11 and 3.14,
obtain independent review and confirm post-reconciliation quality.
Wider sampler/reference/report/full-suite profiling and safe
regression-cost reuse remain in #81. No CI gate or frozen
reference changes are authorised or made here.
