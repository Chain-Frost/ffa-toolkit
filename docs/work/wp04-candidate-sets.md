# Selected-H sensitivity to the declared candidate set

## Question and design

[Issue #2](https://github.com/Chain-Frost/ffa-toolkit/issues/2) remains open.
The [record length study](wp04-length-risk.md) found many domain refusals
at H=4. Would restricting the possible shifts **before** fitting help,
and which point estimates would be gained or lost? This exploratory
reanalysis reuses those records. It is informed by the earlier outcomes
and cannot serve as independent validation.

Wang's shifted order statistics place more weight on upper observations
as H increases. Compare three nested sets with a common starting estimator
and the same preference for lower shifts. H=0..1 retains ordinary L-moments
and the first upper-tail alternative. H=0..2 also retains the middle shift.
The installed H=0..4 search is the control. These research contrasts keep
the estimator definitions in [the method guide](../methods/lh-moments-gev.md)
(ARR Book 3, Wang 1997 and 1998). The two caps are study choices. No cap
is inferred from Flike or recommended for use.

Fix the following before running the paired comparisons on production base
`0a8f4880af7c5275bf92514a147ccafbbd4e0e10`.

1. Regenerate the six cells, seeds, 64 independent blocks of 48 records
   per cell and first record of each of the first 24 blocks exactly as in
   the length study. Stop on a nonpositive record or failed point fit,
   since every original record was positive and all five fits succeeded.
   No resampling, replacements or adaptive stopping.
2. For every set, count records and blocks with any included fitted shape
   outside [-0.8, 0.6]. Count each affected unit once. Give marginal 95%
   Wilson limits and the paired count of blocks freed of domain failures.
   Nesting precludes new domain failures. Other publication gates still
   apply and could prevent an interval.
3. For each of the 24 designated records per cell and each set, check all
   included shapes before calibration. Retain seed 7 + H, the existing
   simulation size, five-way variance precision allocation, cutoff 1.96,
   refusal rules and lowest passing H. Even a later unresolved candidate
   prevents selection. Never drop an offending H, switch sets on failure
   or pool evidence across cells. Check the control against production
   selection and use independent rank-based moment checks.
4. Compare paired selections, including all refusals and resolved no-pass
   outcomes. Both sets must select the identical H and estimate whenever
   both succeed. A lost estimate requires a winning H beyond the smaller
   set. For each set report median absolute error in the 1% AEP discharge
   against the fixed generating law, in m3/s, conditional on selection.
   Separately show errors for newly available and lost estimates. Changing
   the admitted population can change this conditional metric even when
   every shared estimate agrees.

This is a point-selection and domain-risk study. It does not simulate a
second level of fitted bootstrap populations, test all interval gates,
or measure interval coverage. The records are synthetic GEV draws with
location 20 and scale 1 m3/s. In particular neither cell shape represents
a heavy unbounded upper tail. No production selection change is in scope.

## Reproduction

Run with development dependencies in the checkout. Set each of
`OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`, `MKL_NUM_THREADS`,
`BLIS_NUM_THREADS` and `NUMEXPR_NUM_THREADS` to 1 before starting
Python. Use a new directory outside the checkout. This optional study
runs separately from the routine tests.

```console
python -m scripts.wp04_candidate_sets EXTERNAL_DIRECTORY
```

Each cell file records the first H outside the domain for every record
(5 means none), then a decision per cap for each designated record.
For a selected H it also records the fitted discharge and signed error
(estimate minus truth). The common reference is the SciPy GEV inverse
survival function at 0.01 using the ARR shape sign. The point estimates
use the fitted quantile at F=0.99. The summary records the paired counts,
Wilson limits, conditional errors and separate signed errors for estimates
gained or lost relative to the control.

## Results

**Retain the installed search.** At 60 years and k=+0.3 the narrowest
search reduced blocks with a domain failure from 53 to 18, but lost a
valid H=3 estimate. At 20 years with the same shape every block still
had a failure. Even when the narrowest search removed all observed
domain failures (40 and 60 years, Gumbel), zero of 64 still allows a
5.7% upper Wilson limit on this risk.

The run took 160.01 s on a shared Linux host using CPython 3.11.18,
NumPy 2.4.6 and SciPy 1.16.3. Each first violation matched the original
record ledger. All 144 control outcomes matched both the original
decisions and fresh production calls. On the 15 control refusals,
replaying both shorter searches using production ratios also agreed
with the rank-based decisions. A separate check rebuilt location and
scale using rank moments at the fitted shape, then evaluated the SciPy
inverse survival function. All selected points agreed within
1.1e-14 m3/s in this run.

### Fitted shapes outside the calibration domain

The cap is the highest included H. Entries are counts followed by
marginal 95% Wilson limits in percent. The last column counts blocks
that failed under the control and cleared the domain check under this
cap. Clearing that check does not guarantee a publishable interval.

| Years | ARR k | Cap | Records / 3,072 [limits %] | Blocks / 64 [limits %] | Blocks cleared |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 0 | 1 | 42 [1.0, 1.8] | 33 [39.6, 63.4] | 31 |
| 20 | 0 | 2 | 104 [2.8, 4.1] | 49 [64.9, 85.3] | 15 |
| 20 | 0 | 4 | 300 [8.8, 10.9] | 64 [94.3, 100.0] | 0 |
| 20 | +0.3 | 1 | 370 [10.9, 13.2] | 64 [94.3, 100.0] | 0 |
| 20 | +0.3 | 2 | 548 [16.5, 19.2] | 64 [94.3, 100.0] | 0 |
| 20 | +0.3 | 4 | 880 [27.1, 30.3] | 64 [94.3, 100.0] | 0 |
| 40 | 0 | 1 | 0 [0.0, 0.1] | 0 [0.0, 5.7] | 29 |
| 40 | 0 | 2 | 5 [0.1, 0.4] | 5 [3.4, 17.0] | 24 |
| 40 | 0 | 4 | 41 [1.0, 1.8] | 29 [33.7, 57.4] | 0 |
| 40 | +0.3 | 1 | 80 [2.1, 3.2] | 47 [61.5, 82.7] | 17 |
| 40 | +0.3 | 2 | 146 [4.1, 5.6] | 58 [81.0, 95.6] | 6 |
| 40 | +0.3 | 4 | 321 [9.4, 11.6] | 64 [94.3, 100.0] | 0 |
| 60 | 0 | 1 | 0 [0.0, 0.1] | 0 [0.0, 5.7] | 5 |
| 60 | 0 | 2 | 1 [0.0, 0.2] | 1 [0.3, 8.3] | 4 |
| 60 | 0 | 4 | 5 [0.1, 0.4] | 5 [3.4, 17.0] | 0 |
| 60 | +0.3 | 1 | 20 [0.4, 1.0] | 18 [18.6, 40.1] | 35 |
| 60 | +0.3 | 2 | 49 [1.2, 2.1] | 31 [36.6, 60.4] | 22 |
| 60 | +0.3 | 4 | 111 [3.0, 4.3] | 53 [71.8, 90.1] | 0 |

### Point selections and conditional 1% AEP errors

Each row covers 24 decisions. The four nonselection counts are domain,
variance precision, cutoff precision and no passing H, in that order.
There were no numerical failures. Errors use true discharges of 24.600
and 22.495 m3/s for k=0 and +0.3 respectively, shown rounded. Medians
are conditional on the selected count. Gained and lost counts are
relative to cap 4.

| Years | ARR k | Cap | H=0,1,2,3,4 | Nonselection | Selected | Gained / lost | Median absolute error (m3/s) |
| ---: | ---: | ---: | --- | --- | ---: | ---: | ---: |
| 20 | 0 | 1 | 20, 2, 0, 0, 0 | 1, 0, 1, 0 | 22 | 3 / 0 | 1.531 |
| 20 | 0 | 2 | 20, 2, 0, 0, 0 | 1, 0, 1, 0 | 22 | 3 / 0 | 1.531 |
| 20 | 0 | 4 | 18, 1, 0, 0, 0 | 3, 1, 1, 0 | 19 | 0 / 0 | 1.623 |
| 20 | +0.3 | 1 | 23, 0, 0, 0, 0 | 1, 0, 0, 0 | 23 | 5 / 0 | 0.395 |
| 20 | +0.3 | 2 | 23, 0, 0, 0, 0 | 1, 0, 0, 0 | 23 | 5 / 0 | 0.395 |
| 20 | +0.3 | 4 | 18, 0, 0, 0, 0 | 5, 1, 0, 0 | 18 | 0 / 0 | 0.638 |
| 40 | 0 | 1 | 24, 0, 0, 0, 0 | 0, 0, 0, 0 | 24 | 0 / 0 | 0.680 |
| 40 | 0 | 2 | 24, 0, 0, 0, 0 | 0, 0, 0, 0 | 24 | 0 / 0 | 0.680 |
| 40 | 0 | 4 | 24, 0, 0, 0, 0 | 0, 0, 0, 0 | 24 | 0 / 0 | 0.680 |
| 40 | +0.3 | 1 | 23, 1, 0, 0, 0 | 0, 0, 0, 0 | 24 | 4 / 0 | 0.227 |
| 40 | +0.3 | 2 | 22, 0, 0, 0, 0 | 2, 0, 0, 0 | 22 | 2 / 0 | 0.227 |
| 40 | +0.3 | 4 | 20, 0, 0, 0, 0 | 4, 0, 0, 0 | 20 | 0 / 0 | 0.227 |
| 60 | 0 | 1 | 22, 2, 0, 0, 0 | 0, 0, 0, 0 | 24 | 0 / 0 | 0.557 |
| 60 | 0 | 2 | 22, 2, 0, 0, 0 | 0, 0, 0, 0 | 24 | 0 / 0 | 0.557 |
| 60 | 0 | 4 | 22, 2, 0, 0, 0 | 0, 0, 0, 0 | 24 | 0 / 0 | 0.557 |
| 60 | +0.3 | 1 | 23, 0, 0, 0, 0 | 0, 0, 0, 1 | 23 | 0 / 1 | 0.212 |
| 60 | +0.3 | 2 | 23, 0, 0, 0, 0 | 0, 0, 0, 1 | 23 | 0 / 1 | 0.212 |
| 60 | +0.3 | 4 | 23, 0, 0, 1, 0 | 0, 0, 0, 0 | 24 | 0 / 0 | 0.220 |

All shared points were identical. At 20 years both shorter sets
gained the same estimates. Signed errors in m3/s were -1.102, -1.439,
-1.827 (Gumbel) and -0.015, -0.047, +0.390, +0.175, +1.036 (k=+0.3).
At 40 years and k=+0.3, both gained +0.317 and -0.186, with two
additional points at -0.262 and +0.062 for cap 1. The lost 60-year
H=3 point had error +0.356. A smaller conditional median can therefore
arise simply by excluding an estimate. The small, reused subsets give
no basis for switching the production rule. An independent test would
need new records including heavy upper tails and the complete interval
procedure before any operational recommendation.
