# Fixed-skew LP3 posterior probabilities

For [issue #5](https://github.com/Chain-Frost/ffa-toolkit/issues/5), a single
3,200-draw classified exposure fit made 83,200 component probability queries.
The [posterior outputs](../../src/ffa_methods/bayesian_outputs.py) now evaluate
ordinary interior LP3 probabilities with one SciPy array call per trial discharge
and requested tail. The likelihood, proposal, samples, weights, inverse solver
and returned estimands are unchanged.

## Applicability and failure handling

All components must be ordinary estimated-scale LP3 kernels with exactly equal
skew. This includes scale-only fits. Each retains its original log-ratio, mean,
scale, reference discharge and moving-support checks. Exterior points contribute
their exact zero or one. Mixed families, different shapes and subclasses retain
scalar dispatch. The [GEV batches](issue5-gev-batch.md) use the same eligibility
and support checks for their own family.

For a finite standardised log flow, the [unit LP3 law](../distribution-kernels.md)
selects the normal approximation at absolute skew below 0.000016 and the gamma
transform otherwise. Each gamma argument uses the original scalar arithmetic.
At positive skew, F and AEP use SciPy gamma CDF and survival respectively.
Negative skew reverses those calls. The normal approximation uses the corresponding
normal functions. No small tail is evaluated by subtraction.

A single component requiring the documented large-shape lower gamma correction
returns the entire query to the scalar path, including its existing SciPy quadrature.
A coordinate failure also triggers scalar evaluation to preserve the first reported
error. An interior probability outside (0, 1] still fails, even at zero particle weight.

The [output tests](../../tests/test_bayesian_outputs.py) check both signs, the
transition to normal, moving support, zero weights, failure order, ordered values
and predictive inverses. At absolute skew one, gamma shape is four. The direct
rare tail at gamma argument 54 agrees with the independent Erlang survival
`exp(-54) * (1 + 54 + 54^2 / 2 + 54^3 / 6)`. At absolute skew 0.0001, the
applicable tail at absolute standardised log flow 37 retains the
[existing independent integral reference](../../tests/test_distributions.py).

## Source CLI comparison

Baseline `0a8f4880af7c5275bf92514a147ccafbbd4e0e10` and candidate used Linux,
Intel Xeon Platinum 8573C, CPython 3.11.18, NumPy 2.4.6 and SciPy 1.16.3.
The table records one paired run on the same shared host, including in-process
CLI fitting and reporting and excluding interpreter startup. Timings can vary
with concurrent workloads.

| Settings | Draws | Vectors | Values | Files | Scalar (s) | Batched (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `classified-history-lp3-multiple.json` | 1,600 | 25 | 40,000 | 9 | 3.96 | 2.08 |
| `classified-history-lp3-single.json` | 1,600 | 26 | 41,600 | 9 | 3.76 | 1.73 |
| `classified-informative-ranks-lp3.json` | 1,600 | 26 | 41,600 | 9 | 4.53 | 1.18 |
| `bayesian-fixed-shape-lp3-estimated.json` | 256 | 27 | 6,912 | 8 | 0.57 | 0.40 |
| `bayesian-scale-only-lp3.json` | 1,024 | 26 | 26,624 | 8 | 1.85 | 0.92 |
| `classified-exposure-shared-rating-lp3.json` | 1,600 | 16 | 25,600 | 5 | 4.97 | 3.70 |
| Estimated scale with skew 0 | 256 | 27 | 6,912 | 8 | 0.57 | 0.25 |
| Estimated scale with skew -0.5 | 256 | 27 | 6,912 | 8 | 0.65 | 0.37 |
| `classified-exposure-lp3-settings.json` | 3,200 | 26 | 83,200 | 5 | 10.30 | 5.73 |

For each of the nine fits, SHA-256 digests over the ordered query discharges,
tail flags and float64 component arrays matched across versions. These checks
covered 226 vectors with 279,360 values. The individual hashes of all 69 output
files matched, including original snapshots, numerical results and graphics
where requested.

To repeat, use `ffa fit` with seed 87 as supplied in the [examples](../examples).
The first three rows use `classified-multiple-thresholds.json`,
`classified-exposure.json` and `classified-informative-ranks.json` respectively.
The two exposure rows use `classified-exposure-shared-rating.json` and
`classified-exposure-lp3.json` respectively. Use `bayesian-fixed-shape-ams.csv`
for all other rows. For the skew variants change only `fixed_shape` in a copy
of `bayesian-fixed-shape-lp3-estimated.json`. Request `--frequency-report` for
all rows except the two exposure rows. Compare corresponding files from fresh
output directories under matching Python and dependency versions.

With `outputs.discharges` set to `[1e75]` in the zero-skew variant and plotting
off, both versions reported an unresolved interior family probability, returned
exit 2 and created no output directory. The checks establish regression evidence
for the optimisation. Native compatibility and output-specific sampling precision
remain separate.
