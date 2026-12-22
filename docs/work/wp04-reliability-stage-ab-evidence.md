# WP04 reliability extension — Stage A/B evidence

Status: partial prospective execution, isolated source-core checks, **not operational acceptance**.
Base `163ca0604cb1473a5cda13c41b93cb4e52712ab4`. Protocol frozen at
`249faaf46da34e983700005aa32ffa3b7b0d3614` before any new records were generated.
Reference runner `b730c64f542695be224a263e0d7f0b5ed3d369e8`; fitter audit
`f40c935ff1d2dd5cf7ade09d2abd4a63f8c6f00d`. No #66 cohort repeated.
No changes to production code or gates.

## Refusal mechanism disposition

The accepted #66 study's 120-record cohort had 11/120 records outside the fitted
domain; four paired settings per record gave 44 domain and 8 cutoff refusals out
of 480 selection calls. Neither rank-deficient covariance nor numerical
failure occurred in that cohort. The retained 600-record evidence includes
substantial short-record positive-shape refusal; the independent scientific
review is #66 comment 7266350532. These are not new independent trials.

- Fitted-domain: distinct from a mathematical nonexistence or invalid fit.
  For finite GEV LH moments k > -1 is required; the estimator itself supports
  a larger numerical domain than the deliberately provisional selection envelope.
  n=19/61 is a structural admission refusal, not necessarily a fixed-H fit failure.
  The all-five-H requirement and finite-sample LH skew scatter account for the
  observed out-of-envelope cases; changing floating-point precision cannot
  generally cure this. Do not widen the envelope.
- Covariance conditioning: the residual-variance/Schur comparison below checks
  the actual algebra on unit-scale synthetic data; the 32-epsilon relative
  rank guard remains unchanged. No numerical rank failure in the new cases.
- Calibration: the 2% variance bracket rule and cutoff straddling are separate
  from the fitted-domain decision and the normal approximation. Precision
  refusal can occur for a mathematically valid fitted shape. Higher independent
  simulation budget estimates the same Wang projection variance, but does not
  guarantee all decisions resolve.
- Bootstrap: a failed fit/reselection/quantile is an outcome, not an extreme
  numerical draw. Zero allowed failures and finite endpoint brackets are distinct
  gates. The prior pilot produced 8/20 published and 8/8 conditional coverage;
  joint covering publication was 8/20, not 100%. The outer sample is too small
  for nominal coverage. No policy change warranted by this evidence.

## Environment and reproduction

Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, Linux x86-64, AMD EPYC 9V74,
five exposed logical CPUs, 4-CPU cgroup quota, 4 GiB memory, five BLAS/thread
environment limits each set to 1. Direct git ls-remote failed with GitHub DNS
resolution. Authenticated file reads and Git blob readback verified exact local
copies of both new scripts, accepted reference and all three production modules:

| File | Git blob |
| --- | --- |
| wp04_reliability_reference.py | 55fbf9c17303b6dc344568b05404224736c34cee |
| wp04_reliability_fit_audit.py | bf98f7145c953b3fc1202e4261b1555974c04018 |
| wp04_operational_reference.py | c8d8ac4f68fcbaf63c307cf54112bde4268ddad4 |
| gev_lh.py | a5656c5e568fb66ee3f36136de2a20c508631f61 |
| gev_lh_calibration.py | 7f133d8a8756eaa0d821bef448113fc5af9c5c69 |
| gev_lh_diagnostics.py | baf20b4345fef604e7dbbe94b42ebe06124257cd |

From a full checkout, install the exact pinned project in a suitable venv,
set the five thread limits before interpreter start, then execute (use absolute
external output paths; the scripts create new directories):

```sh
python scripts/wp04_reliability_reference.py --stage a --output /external/stage-a
python scripts/wp04_reliability_reference.py --stage b --output /external/stage-b
python scripts/wp04_reliability_fit_audit.py --stage-a /external/stage-a --stage-b /external/stage-b --output /external/fit-audit
```

All three isolated commands completed exit 0 (2.09, 3.79, 6.10 s total respectively,
including process setup and output). The runtime is indicative shared-container
evidence, not dedicated physical machine or installed-wheel qualification.
No Python 3.11/3.14 executables or pinned Ruff/Pyright were available; do not
interpret successful execution as full quality/build/installed acceptance.

## Stage A: all-five-H fitted-envelope screen

2,048 records per cell. All 24,576 inputs valid positive finite. Record counts are
independent within cells; five H are paired. Values below are *independent boundary
screens*, not full selection refusal estimates. H counts combine both outside directions.

| n | Generating k | Any H outside | Wilson 95% % | H=0/1/2/3/4 outside |
| ---: | ---: | ---: | ---: | --- |
| 20 | -0.8 | 369 | 16.41–19.74 | 277/266/270/282/302 |
| 20 | -0.6 | 223 | 9.61–12.31 | 119/134/147/170/201 |
| 20 | +0.45 | 1066 | 49.89–54.21 | 434/496/566/636/735 |
| 20 | +0.6 | 1619 | 77.24–80.76 | 1008/1043/1022/1032/1038 |
| 30 | -0.8 | 339 | 15.01–18.22 | 293/285/276/272/272 |
| 30 | -0.6 | 155 | 6.50–8.79 | 101/101/114/127/139 |
| 30 | +0.45 | 918 | 42.68–46.99 | 349/422/485/532/592 |
| 30 | +0.6 | 1591 | 75.83–79.44 | 995/1000/1015/1017/1019 |
| 60 | -0.8 | 326 | 14.40–17.57 | 303/287/273/259/248 |
| 60 | -0.6 | 111 | 4.52–6.49 | 79/86/89/95/102 |
| 60 | +0.45 | 559 | 25.41–29.27 | 175/209/272/310/350 |
| 60 | +0.6 | 1596 | 76.08–79.67 | 1008/1037/1027/1024/1026 |

No boundary ties; minimum observed absolute skew distance 2.5571706278176842e-6.
All joint patterns, both outside directions and all raw records retained. At
generating k=+0.6 the roughly 78% any-H outside frequency is not an individual
candidate rate. On all 1,200 predeclared first-100 records, all 6,000 actual
production fixed-H fits succeeded and all 1,200 joint patterns matched the
reference exactly; 434/1,200 had at least one out-of-envelope fit. This validates
the reference classification on that subset, not all cutoffs or installed
reporting. n=30/60,k=-0.6 domain-only upper Wilson limit below 10% does not establish
all-record low refusal after calibration, cutoff and quantile checks.

## Stage B: independent same-stream calibration budget comparison

Each row 20x10,000 independent records followed by another 60x10,000 (exact prefix).
Pooled residual variance and Schur complement compared at each batch and both
budgets. Maximum relative algebra disagreement 3.155e-13 (criterion 1e-9).
All six admitted original production variances match the 200,000-draw independent
reference (max relative difference 5.973e-16); both production precision refusals
match reference half-width rounded to the production message (2.099%, 2.095%).
The refused public calls do not return their covariance and are not counted as
variance identity comparisons.

| n | k | H | Seed | 200k half-width % | 800k half-width % | 200k / 800k admitted |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| 20 | -0.8 | 4 | 2026122100 | 2.0990 | 0.8069 | no / yes |
| 20 | -0.8 | 4 | 2026122101 | 2.0949 | 0.8181 | no / yes |
| 20 | +0.6 | 4 | 2026122110 | 1.2728 | 0.6247 | yes / yes |
| 20 | +0.6 | 4 | 2026122111 | 1.0548 | 0.5343 | yes / yes |
| 60 | -0.8 | 0 | 2026122120 | 1.4651 | 0.6406 | yes / yes |
| 60 | -0.8 | 0 | 2026122121 | 1.3508 | 0.6241 | yes / yes |
| 60 | +0.6 | 4 | 2026122130 | 1.0788 | 0.4663 | yes / yes |
| 60 | +0.6 | 4 | 2026122131 | 1.0175 | 0.5110 | yes / yes |

The 80-batch candidate took about four times the simulation budget and measured
0.193–0.477 seconds per stream versus 0.046–0.124 seconds for the prefix.
This is a candidate same-estimand precision improvement, not an approved change
to production budget or a certified cutoff decision. No seed retry, interpolated
calibration or alternate variance definition was introduced.

## Operational bottleneck and exploratory optimization

On the predeclared first n=20/60,k=-0.6 records the actual point procedure selected
H=0 in both unprofiled/profiled runs. Unprofiled 0.2575/0.8246 s;
profiled 0.2637/0.8565 s. `_simulate_pairs` cumulative 0.240/0.806 s
(91–94%); sorting alone 0.058/0.100 s. Five fixed-H fits only 0.005/0.008 s.
Full independent Stage B profile retained. The Bayesian #83 improvements do not
remove this separate simulation cost.

Execution-notes commit `eb0bbe4587e787b4844aee6c688226042671eea6` predeclared
an in-place binary64 ufunc probe before execution: maximum, log, negate, log,
multiply by shape, expm1, negate, divide by shape (or Gumbel negate), unchanged
sort, gaps, rank weights, and ratio division. Same PCG64 stream; all 24 paired
200k-record repetitions (eight cases x three alternating repeats) were bitwise
identical for both simulated ratios, after warm-up. Median original/in-place
stream timings by seed: 1.026, 1.103, 1.012, 1.024, 1.267, 1.417, 1.350, 1.144x.
Mixed improvement; no production change proposed until installed end-to-end
benchmark, more varied shape/seed/record lengths, Python endpoints and review.
External probe script is research-only, not a quality-validated package script.

## Bootstrap implication independent of simulation

For a single originating fitted law, fixed seed and iid refit records, a
1% conditional failure probability gives zero-failure probabilities about
61.7% at B=48 and 13.4% at B=200. At 5% they are about 8.53% and 0.00351%.
Publication also requires endpoint rank and width admission. For an 80% central
interval and one F, m=42 is the minimum number of successful refits for finite
binomial endpoint brackets at alpha=0.0125; this does not guarantee width.
Neither increasing B nor discarding failed refits automatically improves
operational reliability. A positive failure allowance changes the estimand to
the conditional distribution of successful refits; no statistical change
authorized. Complete the frozen outer-record study before adopting a policy.

## Custody and remaining work

External archive `wp04-reliability-stage-ab-evidence.zip`: 9,390,790 bytes,
SHA-256 `35d3ecc68b087ef040c539d0c8043be6a6d91c384616747f98cbcb943cac2b47`.
58 files including manifest; all 57 payload hashes and archive CRCs independently
read back in the execution container. Manifest SHA-256
`62bf867d023ab7fa23925013f0298606bf30dea9adcf77201c3a9d499d1f9c56`.
Retain the supplied archive outside Git/public distributions. Full original
PCG-generated record values in hexadecimal binary64, all shape flags, batch
covariance summaries, fit audit rows, logs and profiles are preserved.
No restricted data, published coefficients or vendor evidence used.

Stage C installed selection/cutoff study and Stage D outer-record/bootstrap
study are **not executed**. Installed B=24/48 profiling, independent review,
Python 3.11/3.14 quality/build/distribution/clean installed checks remain.
Do not repeat completed Stage A/B or exact isolated fit checks absent an
identified discrepancy; use these ledgers for Stage C. Independent review of
this increment is required; retain old #66 acceptance separately. No closure,
merge, release, production policy change or native qualification.

Subsequent installed selection and the owner-stopped bootstrap study are recorded in the [Stage C/D evidence register](wp04-reliability-stage-cd-evidence.md).
