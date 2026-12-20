# Selected-H bootstrap availability by record length

## Prospective design

[Issue #2](https://github.com/Chain-Frost/ffa-toolkit/issues/2) asks how often
selection can support an interval. The [25-year pilot](wp04-short-record-study.md)
published one interval from 32 requests. Here the question is narrower. Given
a **fixed generating law**, how often would the fitted-shape restriction alone
prevent publication under the pilot's zero-failure rule?

Use the production source at `a21e00e2860e15e7491868e3068fe70b3e0271d8`.
The new unit of observation is an entire independent block of 48 refits.
Keep these blocks separate from the original studies on individual records.
Use no native data or inferred defaults.

1. Use six cells in order of record length 20, 40 and 60, with ARR GEV
   k = 0 and +0.3 within each length. Set location to 20 and scale to
   1 m3/s. In each cell use Python MT19937 seed 2026122060 + zero-based
   cell index. Draw 64 independent blocks of 48 records in order from
   `synthetic_record` in `scripts.wp04_operational_reference`. No replacement,
   exclusions or adaptive enlargement. These are hypothetical fitted laws,
   without the extra randomness of fitting an outer sample.
2. Apply the existing `eligibility` check to all 18,432 records. Record
   nonpositive inputs, failed fits, lower and upper domain violations
   separately. A domain failure requires at least one fitted H=0 through 4
   outside [-0.8, 0.6]. Record which H violated the gate. Count each record
   and block only once even if multiple H values fail.
3. Report per-cell marginal 95% Wilson intervals for domain failures per
   record and for blocks containing one or more domain failures. The latter
   estimates one mechanism of nonpublication under the zero-failure rule.
   The complement is an upper bound on availability under the fixed law.
   Other failures can only lower availability. With 64 blocks even zero
   events leave an upper Wilson limit above 5%.
4. To separate calibration effects, also run full production reselection
   for the first record of each of the first 24 blocks per cell, including
   ineligible records. Use the original base seed 7, cutoff 1.96, five
   fitted candidates and unchanged simulation precision and stream cache.
   Check eligibility against actual domain refusals. For evaluated candidates
   in admitted records independently check rank-based ratios, variance
   arithmetic, cutoff brackets and the lowest passing H. Separate domain,
   numerical, variance, cutoff and no-pass outcomes. Report the conditional
   cutoff rate over eligible records. This small subset cannot determine
   full-block interval availability or coverage.
5. Run sequentially with one numerical thread. Retain the synthetic audit
   outside the repository. Do not change selection, failure thresholds,
   endpoint rules or draw counts. No pooling across generating laws,
   extrapolation beyond the six cells or claim of native compatibility.

## Reproduction

Use an editable checkout with the development dependencies. Before starting
Python set `OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`, `MKL_NUM_THREADS`,
`BLIS_NUM_THREADS` and `NUMEXPR_NUM_THREADS` to 1. Supply a new directory
outside the checkout. This opt-in experiment is separate from routine CI.

```console
python -m scripts.wp04_length_risk EXTERNAL_DIRECTORY
```

The output consists of `summary.json` and six cell files. The cell files
retain the fitted-domain classifications for every block in generation
order and the ordered full selection outcomes. The deterministic seed,
record length and generating shape identify the original input stream.

## Results

The design was fixed before simulation. The source run took 92.65 s on
a shared Linux host with CPython 3.11.18, NumPy 2.4.6 and SciPy 1.16.3.
All records were positive and all five point fits succeeded. A record
counts once if any candidate violated the fitted-shape domain. A block
counts once if at least one of its 48 records did so. Brackets give
marginal 95% Wilson limits in percent.

| Years | ARR k | Domain failures per 3,072 records | Percent [limits] | Affected blocks per 64 | Percent [limits] |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 0 | 300 | 9.77 [8.77, 10.87] | 64 | 100 [94.34, 100] |
| 20 | +0.3 | 880 | 28.65 [27.07, 30.27] | 64 | 100 [94.34, 100] |
| 40 | 0 | 41 | 1.33 [0.99, 1.81] | 29 | 45.31 [33.73, 57.43] |
| 40 | +0.3 | 321 | 10.45 [9.42, 11.58] | 64 | 100 [94.34, 100] |
| 60 | 0 | 5 | 0.16 [0.07, 0.38] | 5 | 7.81 [3.38, 17.02] |
| 60 | +0.3 | 111 | 3.61 [3.01, 4.33] | 53 | 82.81 [71.79, 90.12] |

At 60 years with k = +0.3, 111 of 3,072 records failed the domain gate.
Those records occurred in 53 separate blocks. Only 11 blocks could proceed
without a domain failure under the zero-failure policy. When the record
failure probability is p, independent sampling from a fixed law gives a
probability of 1 - (1 - p)^48 of at least one failure. The table counts
actual blocks directly. Increasing the replicate count alone increases
this risk when 0 < p < 1 and the permitted number of failures remains zero.

The only lower-bound violation was at H=4 for one 20-year Gumbel record.
Upper-bound violations at H=4 occurred on 276, 673, 41, 256, 5 and 94
records in table order. A record can violate several H bounds. Even when
a low H would pass, dropping another candidate changes the selection rule.

### Full reselection subset

Each row has 24 complete decisions or explicit refusals. The cutoff
denominator includes every domain-eligible record, including any that
failed the variance check first. Brackets give marginal 95% Wilson limits
on that conditional percentage.

| Years | ARR k | Domain | Variance | Cutoff per eligible [limits] | Selected H=0,1,2,3,4 |
| ---: | ---: | ---: | ---: | ---: | --- |
| 20 | 0 | 3 | 1 | 1/21 [0.85, 22.67] | 18, 1, 0, 0, 0 |
| 20 | +0.3 | 5 | 1 | 0/19 [0, 16.82] | 18, 0, 0, 0, 0 |
| 40 | 0 | 0 | 0 | 0/24 [0, 13.80] | 24, 0, 0, 0, 0 |
| 40 | +0.3 | 4 | 0 | 0/20 [0, 16.11] | 20, 0, 0, 0, 0 |
| 60 | 0 | 0 | 0 | 0/24 [0, 13.80] | 22, 2, 0, 0, 0 |
| 60 | +0.3 | 0 | 0 | 0/24 [0, 13.80] | 23, 0, 0, 1, 0 |

Across the 144 records, 129 selected a fit. There were no numerical errors,
no resolved all-candidate rejections and no discrepancies in the admitted
candidate checks. The 24-record subsets are too small to rule out cutoff
issues, including in cells with no observed refusals.

Use the [failure diagnostics](../methods/lh-moments-gev.md#interpreting-selected-h-bootstrap-failures)
to examine a specific fitted law. No outer-sample uncertainty, publication
probability after all gates or nominal interval coverage is estimated here.
Calibrating a wider fitted-shape range would require independent evidence
for the conditional variance and selection decisions across that range.
The current range and publication policy remain unchanged.

The [paired candidate-set study](wp04-candidate-sets.md) reuses the same
records to measure the effect of two narrower, predeclared searches on
domain failures and 1% AEP point estimates. Both are research cases only.
