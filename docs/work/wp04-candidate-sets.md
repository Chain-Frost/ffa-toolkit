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
