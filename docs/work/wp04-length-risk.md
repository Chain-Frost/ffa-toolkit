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
