# WP04 prospective operational reliability extension

Status: protocol frozen before new execution; no changed statistical policy admitted.
Base: `163ca0604cb1473a5cda13c41b93cb4e52712ab4` (grouped #83 performance integration). Refs #2, #1, #7, #81.
Reuse the reviewed #66/80/70 evidence and the accepted #32/40 algorithm; never repeat the
600-record, 120-record or 20-record pilot as a new study.

## Questions and design

1. Separate mathematical feasibility (nonconstant observations, positive LH scale, finite
   mean k > -1), estimator inversion/representability, fitted-domain admission (all five
   k in [-0.8, 0.6], n=20..60), calibration covariance conditioning, 2% variance precision,
   cutoff ambiguity, stable all-rejected/no-pass, quantile failure, and bootstrap gates.
   Record the first production refusal and, in independent diagnostic analysis, all
   five candidates' counterfactual fitted-domain classifications without admitting them.
   An out-of-envelope fitted k is not automatically an invalid GEV or failed fit.
2. Stage A: new independent shape-domain screen. n in {20, 30, 60}, generating ARR
   k in {-0.8, -0.6, +0.45, +0.6}, location 20, scale 1, 2,048 independent complete
   records per cell (24,576 total). PCG64 seed 2026121100 + 10*n + zero-based shape index.
   No resampling; keep nonpositive/nonfinite inputs as separate outcomes. At each H=0..4
   derive exact sample rank weights and population LH skew at the two fitted boundaries
   by expanding expected order statistics into maxima (or independent beta integration).
   Compare the sample skew to the closed interval of boundary skews (decreasing in k);
   retain both directions and all joint outside patterns. This is a reference *screen*,
   not an installed fit, cutoff evaluation or proof of monotonicity over the entire GEV
   domain. Record ties, minimum absolute distance to boundary and candidate status.
   Compare the first 100 records per cell against actual five production fits, with
   any discrepancy and near-boundary uncertainty retained; independently investigate
   any numerical failure. n=19 and n=61 are structurally outside admitted selection;
   do not mistake that fact for an inability to compute fixed-H moments.
3. Stage B: variance-budget experiment, independent ordered-rank simulation. Frozen
   cases (n,k,H): (20,-0.8,4), (20,0.6,4), (60,-0.8,0), (60,0.6,4).
   Two independent streams per case, seed 2026122100 + 10*case_index + stream_index.
   80 independent batches of 10,000 records per stream; compare the exact first 20
   batches (200,000) with all 80 (800,000). Both use pooled sample residual variance
   (B-1), independent sample covariance/Schur comparison, Student t half-width at
   1-0.01/10 plus absolute batch-mean/pooled discrepancy. The 80-batch candidate
   is research only. Record covariance components, each batch variance, precision
   half-width, failure, timing, and agreement; require <=1e-9 relative algebraic
   disagreement on these unit-scale cases and preserve the 2% target. Compare
   half-width ratios, runtime and whether the two budgets change the precision
   disposition. No retry, fallback, seed substitution, changed fitted domain or
   claimed exact 99% coverage; a larger budget can still straddle a cutoff.
   On production, compare the original 200,000-draw same-stream reference values
   and separately profile selection and bootstrap on the post-#83 baseline.
4. Stage C: installed selection on the first 100 Stage A records per cell, with
   both calibration seeds 2026123100 and 2026123101 and both explicit cutoffs
   1.96 and 2.5758293035489004 (4,800 calls maximum). Retain each generating input,
   fit, five-H flags if computable, exact first-refusal reason and selected H.
   Keep paired denominators; record disagreement including admission differences
   separately from H differences conditional on joint admission. Compare direct
   rank/population residual and z reconstruction at least for the first 3 records
   of each cell/seed, including refusals. Independent fit/quantile tolerance as
   in #66 (1e-9 ratios and 1e-8 m3/s point for these unit-scale cases).
5. Stage D: fresh bootstrap reliability study. n=20,k=+0.45 and n=60,k=-0.6;
   location 20, scale 1, 100 independent outer records per cell generated with
   Python MT19937 seed 2026124100 + cell_index; bootstrap seed 2026124200 +
   100*cell_index + outer_index; selected-H calibration seed 2026123100; cutoff
   1.96, F=0.9, 80% central interval, zero failure fraction, endpoint tolerance
   1 m3/s. B=48 for all 200 outer records; predeclared first 20 in each cell
   also B=200, using exact ordered prefixes (may execute B=200 once and audit
   the B=48 result from its prefix, independently verify gate order against CLI).
   Maximum unique attempted refits 15,680; fewer only on outer refusal. Record
   all outer inputs, point outcomes, attempts, refit failures, H transitions,
   interval gate, endpoint brackets, covering indicator when published and
   runtimes. No replacement or selective extension. Retain attempted B even
   when an early failure implies eventual refusal. Compare the two B values
   only on the predeclared paired subset. If an infrastructure interruption
   occurs, resume exact missing indexed work, not a different cohort.

## Estimands, criteria and interpretation

All rates use explicit denominators. With P=interval publication and
C=coverage of the true generating F-quantile when published, report Pr(P),
Pr(C|P) (undefined if no publication) and Pr(P and C) separately, each with
marginal 95% Wilson bounds. C is not defined on nonpublication; the joint
event is defined on all outer records. Report conditional point admission,
candidate H rejection, joint outside-pattern counts, H selection, no-pass,
per-origin attempt failure fractions and their distribution across outer records.
Do not treat correlated H, seed/cutoff pairs or refits of differing origin records
as independent observations from one law. A 100-record cell is a screen (worst
case marginal Wilson half-width about 9.6 percentage points); it does not certify
nominal 80% coverage. Report all counts even with zero denominator or successes.
Retain #66's 10% upper/lower Wilson refusal classification, and zero paired H
disagreements with upper Wilson bound <=5% only on jointly admitted records.
These are review screens, not new product gates. No general low-refusal claim
from pooling. Coverage, publication and joint event must never substitute for
one another. A future equivalence criterion and target precision need approval.

For a fixed originating fitted law and fixed calibration seed, let f be its
probability of failed refit/quantile under independent bootstrap draws. At B
attempts the zero-failure probability is (1-f)^B; publication cannot exceed it
and additional endpoint gates can only decrease it. Conditional across outer
records, integrate this expression over the admitted fitted-law distribution,
not (1-average f)^B. For 80% central limits and one F, the lower and upper
binomial rank brackets cannot both be finite unless 0.9^m <= 0.0125 at m
successful draws (boundary equality subject to the existing rank convention).
This yields m>=42; verify exact rank indices by independent binomial sums.
Increasing B trades endpoint rank precision against publication probability
under zero failures. An allowed positive failure fraction produces a successful-
refit conditional quantile law; it does not recover a missing unconditional law.
Do not classify failed refits as extreme quantiles, redraw until successful,
drop H values or publish unconditional coverage from successful intervals.

## Calibration alternatives and performance

Wang's equation (3) uses the population linear-projection residual variance
V=Var(Y)-Cov(X,Y)^2/Var(X) of the sample LH kurtosis and skew. Increasing
independent complete-record simulation estimates the same target; it does not
alter the rank/shape convention or resolve fitted-domain refusals. Its
approximate independent-batch precision interval is not a mathematical
certificate. Deterministic high-dimensional integration, antithetic/control
variates or randomized quasi-Monte Carlo are research options only; independent
units and bias/variance assessment must be explicit if investigated. Do not
reuse a naive iid variance interval on correlated draws. No interpolation,
published coefficient redistribution, endpoint tolerance relaxation, implicit
adaptive resampling or new production budget in this assignment without a
separate reviewed owner-approved policy.

Record actual post-#83 source and wheel identity; pin Python/NumPy/SciPy, single
BLAS thread and worker count. Profile an independent Stage B stream and actual
production n=20/60 selected-H point and B=24/48 on fresh new inputs (not previous
#66 cohort). Keep unprofiled elapsed, per-stage self/cumulative time and peak
memory, environment and thread count. Coordinate any production change with H;
same-stream identities and gates are prerequisites for a performance-only
increment. Workload caps are fixed by counts, not an arbitrary elapsed-time
cutoff. Keep raw input and result ledgers outside the repo, with hashes and
complete manifest; commit reproducible code, compact results and receipts.

## Acceptance

Freeze this document before executing. A Stage A/B reference run alone does not
complete operational qualification. Require independent review of prospective
design, actual production and installed results, refit conditioning and any
proposed algorithm/policy. Keep Python 3.11 primary quality/build/clean installed
checks and coordinate 3.14 endpoint qualification with #1; report checks actually
run. No native qualification, merge, release or issue closure authorized.
