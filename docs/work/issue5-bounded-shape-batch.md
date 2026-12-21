# Posterior probabilities with a different shape per draw

[Issue #5](https://github.com/Chain-Frost/ffa-toolkit/issues/5) asks for
practical runtime without changing the statistical model. In a 1,600-draw
GEV example, scalar CDF and survival evaluations during posterior prediction
used 3.37 of 4.84 seconds of process CPU time. The same queries can share
SciPy calls while retaining a separate shape for every draw.

## Evaluation

The [kernel conventions](../distribution-kernels.md) apply. The checked
inverse used by the bounded-shape and Gumbel workflows still checks the
conditional quantile against the requested log tail. Its CDF and survival
methods have always used the same standardisation as the fixed-shape
estimated-scale posterior.

1. For each trial discharge, evaluate support and the standardised
   coordinate in the original draw order. Set exterior components to their
   original structural probabilities. Keep all weights, including zeros.
2. For each interior GEV draw, pair its coordinate with SciPy shape
   `c = -xi`. This includes the Gumbel case at zero.
3. For each interior LP3 draw, pair its scalar gamma argument with
   `(2 / abs(skew)) ** 2`. Admitted bounded-skew priors stay on one side
   of zero, outside the normal approximation band. Positive skew uses
   gamma CDF for F and gamma survival for AEP. Negative skew reverses the
   two operations. A lower tail needing the existing exceptional quadrature
   sends the entire query back to scalar evaluation.
4. Check interior probabilities and restore them to their original
   positions before the unchanged weighting and inversion. If a coordinate
   fails, repeat the query in scalar order so an earlier probability
   failure retains precedence. The exact kernel type checks preserve
   alternate distribution implementations.

The [output tests](../../tests/test_bayesian_outputs.py) cover moving
endpoints, shifted and rescaled laws, both LP3 signs, GEV shapes on either
side of zero, the Gumbel limit, direct upper-tail inversion, fallback,
underflow and zero-weight draws. The [earlier fixed-skew comparison](issue5-lp3-batch.md)
documents the LP3 scalar and gamma reference checks.

## Source CLI comparison

Compared with `4306848ee75a1a21288f5a2d581afb4c8b3a9319` on the same
Linux host, AMD EPYC 9V74, CPython 3.11.18, NumPy 2.4.6, SciPy 1.16.3,
one numerical thread. The table records one run per version of each
in-process fit and report, excluding interpreter startup. These shared-host
timings are illustrative. All five comparisons used 1,600 draws at seed 87.

| Case | Probability vectors | Output files | Scalar wall (s) | Batched wall (s) | Scalar probability CPU (s) | Batched probability CPU (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Bounded GEV | 25 | 8 | 5.005 | 1.350 | 3.372 | 0.050 |
| Bounded positive LP3 | 25 | 8 | 3.632 | 0.998 | 1.937 | 0.086 |
| Bounded negative LP3 | 25 | 8 | 2.656 | 0.914 | 1.397 | 0.103 |
| Gumbel | 25 | 5 | 5.041 | 1.891 | 3.270 | 0.034 |
| Classified LP3, probability only | 2 | 5 | 1.372 | 1.490 | 0.110 | 0.007 |

SHA-256 digests matched for all 34 files and the 102 ordered vectors
(163,200 component probabilities), including the trial discharge and tail
flag in each digest. The probability-only case illustrates why a faster
component operation need not reduce end-to-end elapsed time in every fit.

Reproduce from the exported synthetic examples in a common environment.
Use fresh output directories and identical input bytes for each pair.

- With `ordinary-ams.csv`, request `--frequency-report` for
  `bayesian-gev-plot.json` and `bayesian-lp3-plot.json`. For negative skew
  replace only the latter's `prior.shape_bounds` by `[-1.25, -0.55]`.
- Use `bayesian-additional-ams.csv` with `bayesian-gumbel-settings.json`,
  setting `outputs.non_exceedance_probabilities` to `[0.2, 0.9]`. For
  an adverse case set `outputs.discharges` to `[100000.0]` as well.
  Both versions refused the unresolved interior probability with exit 2
  and no report directory.
- Pair `bayesian-shape-ams.csv` with `bayesian-shape-settings.json`
  for the classified case.

Three further annual-maximum GP examples retained 21 identical output
files and 89,600 ordered component values. The fixed-shape free-location,
bounded-shape fixed-location and bounded-shape free-location examples
each completed within 0.8 seconds on both passes. Their existing endpoint
and log-survival calculations remain separate. This comparison establishes
neither integration precision nor native agreement.
