# How much does the refit budget help a 1% AEP estimate?

More refits made more intervals available. They did not change the fitted flood.
In the 20-year heavy-tail case, 192 refits produced 22 intervals from 64 records.
**Only one of the 22 included the known design flow.** The other 21 upper limits
fell below it. This count is conditional on the reporting rule. It cannot
estimate coverage for the records on which the interval was withheld.

## Paired experiment

We fixed H at zero to isolate refitting from the cost and variability of choosing
H. This follows the [selection and tail experiment](wp04-tail-coverage.md).
The four independent cells each contain 64 synthetic stationary annual-maximum
records with GEV location 20 and scale 1 m³/s. Negative ARR shape k denotes
the heavy tail. Each record is reused with identical simulation seed in all six
designs. We request the 0.99 non-exceedance quantile and 80% central percentile
limits with zero failed refits allowed. The absolute endpoint simulation tolerance
is initially 1 m³/s. We also multiply all flows by ten in the same units, first
holding that tolerance fixed, then multiplying the tolerance by ten.

The table gives **hits / intervals issued**. Each entry has 64 possible intervals.
A dash means zero intervals, with coverage undefined. The absolute errors in
the second column use all point estimates at the original scale.

| Years and k | Median absolute error (m³/s) | 48 refits | 192 refits | 10× flows, 48 refits | 10× flows, 192 refits |
| --- | ---: | ---: | ---: | ---: | ---: |
| 20, −0.2 | 2.933 | 0 / 8 | 1 / 22 | — | — |
| 20, +0.3 | 0.449 | 26 / 40 | 47 / 62 | — | 0 / 2 |
| 60, −0.2 | 1.313 | 1 / 3 | 8 / 18 | — | — |
| 60, +0.3 | 0.221 | 49 / 64 | 51 / 64 | — | 1 / 8 |

At the original flow scale, increasing the budget gained 51 intervals and
lost none across the 256 records. Five of the 115 records with intervals
at both budgets changed coverage status. All refusals were for endpoint
precision. At ten times the flow and unchanged tolerance, just 10 of 256
intervals were issued with 192 refits. Scaling the tolerance with the flows
reproduced every original issue/refusal and hit/miss decision at each budget.

Use a tolerance justified by the engineering decision and flow units. Retain
the failed cases. Reporting only intervals that pass can preferentially select
records where the tail looks short. For example, the Wilson 95% interval for
the fraction 1/22 is about 0.8% to 21.8%. These small cells do not establish a
minimum record length, a preferred budget or a correction factor. The results
apply to this fixed-H protocol only. No selection, precision or failure rule
changed. Compare plausible models and the influence of the largest events
before adopting a rare design flood.

## Reproduction

From the repository root with the development dependencies installed, set
OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS, BLIS_NUM_THREADS and
NUMEXPR_NUM_THREADS to 1 before starting Python. Choose a new path outside the
checkout with an existing parent.

```console
python -m scripts.wp04_budget_scale run ../paired-gev
python -m scripts.wp04_budget_scale report ../paired-gev
```

The run used Linux CPython 3.11, NumPy 2.4.6 and SciPy 1.16.3 at the #179
baseline. The 1,536 in-process CLI fits and 184,320 refit attempts are opt-in.
The reporter regenerates the inputs and controls, checks file hashes, attempt
counts, failure ledgers, interval decisions and fitted quantiles, and compares
the point estimates in original units. The JSON includes the issue rate,
coverage among issued intervals, and hits per planned record with Wilson
intervals for each. Paired comparisons record gains, losses and changed hits.
The six runs on each record are dependent.
