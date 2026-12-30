# Scientific evidence index

Use the [calculation matrix](../initial-delivery-matrix.md) for workflow eligibility and
the [engineering guide](../engineering-guide.md) for running an analysis. This index
routes each original record under `docs/work/` to its current location. The filename
in each row is relative to that directory. **Guidance** describes current practice.
**Evidence** applies to the recorded revision and settings. **Research** marks an open
question. **Historical** identifies superseded proposals or handoffs.

At [9088503](https://github.com/Chain-Frost/ffa-toolkit/tree/9088503d65071a598a8fb0bbea7a765e8c2b4c70/docs/work)
there were 67 records. Of the 15 WP06 investigations, 13 now have topic sections with
immutable links to their original derivations and receipts. The GP endpoint test and
centred SD fixture still cite two original paths. The remaining 52 records retain
their individual purposes and paths. Add each new record to its subject below.

For open work, consult [accuracy and performance #5](https://github.com/Chain-Frost/ffa-toolkit/issues/5),
[posterior combinations #63](https://github.com/Chain-Frost/ffa-toolkit/issues/63)
and [external evidence #13](https://github.com/Chain-Frost/ffa-toolkit/issues/13).
The [selection study #99](https://github.com/Chain-Frost/ffa-toolkit/pull/99) and
[calibration study #105](https://github.com/Chain-Frost/ffa-toolkit/pull/105) retain
their separate research scopes. Their experimental settings are outside routine acceptance.

## How should an analysis be prepared and reported?

| Original file | Role | Current record |
| --- | --- | --- |
| `ams-qa.md` | Guidance | [Hydrological QA for annual maxima](../work/ams-qa.md) |
| `depth.md` | Guidance | [Annual maximum depth and water elevation](../work/depth.md) |
| `dwer.md` | Guidance | [Convert DWER daily cross-tabs to annual maxima](../work/dwer.md) |
| `installed-classified-exposure.md` | Guidance | [Installed classified exposure, version 1](../work/installed-classified-exposure.md) |
| `installed-low-flow.md` | Guidance | [Installed advisory low-flow screening and analyst adoption (#84)](../work/installed-low-flow.md) |
| `installed-model-comparison.md` | Guidance | [Choosing a flood model from the installed CLI](../work/installed-model-comparison.md) |
| `issue150-discharge-advisory.md` | Evidence | [Issue #150 — practical discharge and numerical failure diagnostics](../work/issue150-discharge-advisory.md) |
| `ryan-integration.md` | Guidance | [Shared engineering libraries](../work/ryan-integration.md) |
| `issue7-structured-report-flow.md` | Historical | [FFA2-E — structured report flow](../work/issue7-structured-report-flow.md) |
| `engineering-beta.md` | Research | [Engineering beta assessment](../work/engineering-beta.md) |

## Which fitting assumptions are supported?

| Original file | Role | Current record |
| --- | --- | --- |
| `historical-exposure-posterior.md` | Historical | [Classified historical and grouped exposure — first posterior increment](../work/historical-exposure-posterior.md) |
| `ffa-f67.md` | Evidence | [Regional information and counts spanning multiple rating epochs](../work/ffa-f67.md) |
| `ffa2-a-bounded-shape-prior.md` | Evidence | [FFA2-A2 — bounded-shape prior](../work/ffa2-a-bounded-shape-prior.md) |
| `ffa2-a-family-coordinates.md` | Evidence | [FFA2-A1 — ordinary family coordinates](../work/ffa2-a-family-coordinates.md) |
| `issue-62-gp-free-parameters.md` | Evidence | [GP annual-maxima free-parameter admissions](../work/issue-62-gp-free-parameters.md) |
| `issue-63-arr-zero-threshold.md` | Evidence | [T1 ARR zero-threshold validation](../work/issue-63-arr-zero-threshold.md) |
| `issue-63-positive-threshold-propriety.md` | Evidence | [Which threshold and flat-prior fits have well-defined outputs?](../work/issue-63-positive-threshold-propriety.md) |
| `issue-63-regional-prior.md` | Guidance | [Issue #63: regional prior contract and family-combination inventory](../work/issue-63-regional-prior.md) |
| `issue-63-scale-only.md` | Guidance | [Issue #63: fixed-location and fixed-shape GEV and LP3, estimated log-scale](../work/issue-63-scale-only.md) |
| `issue-63-threshold-flat-prior-spec.md` | Evidence | [Issue #63: ARR threshold mixture and explicit no-information prior specification](../work/issue-63-threshold-flat-prior-spec.md) |

## How sensitive are LH estimates to sample length and refitting?

| Original file | Role | Current record |
| --- | --- | --- |
| `ffa-f4.md` | Evidence | [Selected H and sensitivity of design flows](../work/ffa-f4.md) |
| `wp04-budget-scale.md` | Evidence | [How much does the refit budget help a 1% AEP estimate?](../work/wp04-budget-scale.md) |
| `wp04-candidate-sets.md` | Evidence | [Selected-H sensitivity to the declared candidate set](../work/wp04-candidate-sets.md) |
| `wp04-length-risk.md` | Evidence | [Selected-H bootstrap availability by record length](../work/wp04-length-risk.md) |
| `wp04-paired-selection.md` | Evidence | [How often does selection withhold an interval at 40 years?](../work/wp04-paired-selection.md) |
| `wp04-reusable-stream-qualification.md` | Research | [WP04 exact-stream bootstrap acceleration — prospective qualification](../work/wp04-reusable-stream-qualification.md) |
| `wp04-short-record-study.md` | Evidence | [Selected-H reliability for 25-year records](../work/wp04-short-record-study.md) |
| `wp04-tail-coverage.md` | Evidence | [Record length and uncertainty in the 1% AEP flow](../work/wp04-tail-coverage.md) |

## Which comparisons have independent references?

| Original file | Role | Current record |
| --- | --- | --- |
| `ffa-f3.md` | Evidence | [FFA-F3 · Published examples and posterior admission](../work/ffa-f3.md) |
| `issue13-additional-family-comparator.md` | Evidence | [Issue #13 — additional-family inverse and moment comparator](../work/issue13-additional-family-comparator.md) |
| `issue13-bounded-shape-comparator.md` | Evidence | [Issue #13 — bounded estimated-shape inverse comparison](../work/issue13-bounded-shape-comparator.md) |
| `issue13-installed-exposure-rating-comparator.md` | Evidence | [Issue #13 — frozen installed exposure/rating posterior comparison](../work/issue13-installed-exposure-rating-comparator.md) |
| `issue13-joint-lognormal-comparator.md` | Evidence | [Issue #13 — frozen joint estimated-scale lognormal comparison, increment 2](../work/issue13-joint-lognormal-comparator.md) |
| `issue13-posterior-comparator.md` | Evidence | [Issue #13 — matched posterior comparator, frozen increment 1](../work/issue13-posterior-comparator.md) |
| `issue13-published-posterior-admission.md` | Research | [Issue #13 — published posterior comparison admission and evidence request](../work/issue13-published-posterior-admission.md) |

## What limits numerical accuracy and runtime?

| Original file | Role | Current record |
| --- | --- | --- |
| `library-first-numerics.md` | Guidance | [Library-first numerical strategy](../work/library-first-numerics.md) |
| `lmoment-library-assessment.md` | Evidence | [Assignment E — ordinary L-moment library assessment](../work/lmoment-library-assessment.md) |
| `lognormal-numerical-coordinates.md` | Evidence | [Scalar lognormal numerical coordinates](../work/lognormal-numerical-coordinates.md) |
| `issue-120-weighted-expectations.md` | Evidence | [Issue #120 — bounded raw-quantile mean product recovery](../work/issue-120-weighted-expectations.md) |
| `issue-121-prior-covariance.md` | Evidence | [Issue #121 — joint Gaussian prior covariance](../work/issue-121-prior-covariance.md) |
| `issue-97-proposal-covariance.md` | Evidence | [Issue 97 — exact Gaussian proposal admission (first increment)](../work/issue-97-proposal-covariance.md) |
| `issue5-bounded-shape-batch.md` | Evidence | [Posterior probabilities with a different shape per draw](../work/issue5-bounded-shape-batch.md) |
| `issue5-exposure-replay.md` | Evidence | [Mixed-exposure Monte Carlo error at rare probabilities](../work/issue5-exposure-replay.md) |
| `issue5-gev-batch.md` | Evidence | [Fixed-shape GEV posterior probabilities](../work/issue5-gev-batch.md) |
| `issue5-lp3-batch.md` | Evidence | [Fixed-skew LP3 posterior probabilities](../work/issue5-lp3-batch.md) |
| `issue5-mcse-workflows.md` | Evidence | [Sampling errors for systematic fixed-shape families and classified lognormal exposure](../work/issue5-mcse-workflows.md) |
| `issue5-prepared-likelihood.md` | Evidence | [FFA2-B — Prepare classified likelihood data once](../work/issue5-prepared-likelihood.md) |
| `issue5-tail-replay.md` | Evidence | [Numerical error in GEV and LP3 tail estimates](../work/issue5-tail-replay.md) |
| `bayesian-performance.md` | Evidence | [Bayesian runtime and regression cost](../work/bayesian-performance.md) |
| `ci-runtime-budget.md` | Evidence | [Routine CI budget and scientific qualification history](../work/ci-runtime-budget.md) |
| `assignment-e-optimization-validation.md` | Evidence | [Assignment E — SciPy proposal optimization acceptance receipt](../work/assignment-e-optimization-validation.md) |
| `advanced-numerical-review.md` | Historical | [Numerical correctness and scaling after the Bayesian optimisation](../work/advanced-numerical-review.md) |
| `certified-coordinate-screen.md` | Historical | [Certified LP3 coordinate precision screening](../work/certified-coordinate-screen.md) |

## What did the WP06 reference investigations establish?

| Original file | Role | Current record |
| --- | --- | --- |
| `wp06-censored-precision-admission.md` | Historical | [Gaussian envelopes](lognormal-reference-enclosures.md#gaussian-envelopes) |
| `wp06-estimated-scale-reference.md` | Historical | [Joint reference enclosures](lognormal-reference-enclosures.md#joint-reference-enclosures) |
| `wp06-fixed-scale-partition-reuse.md` | Historical | [Partition reuse and cost](lognormal-reference-enclosures.md#partition-reuse-and-cost) |
| `wp06-estimated-scale-transforms.md` | Historical | [Transformation and estimands](lognormal-design-moments.md#transformation-and-estimands) |
| `wp06-estimated-scale-lower-means.md` | Historical | [Finite lower raw means](lognormal-design-moments.md#finite-lower-raw-means) |
| `wp06-estimated-scale-log-moments.md` | Historical | [Centred log moments](lognormal-design-moments.md#centred-log-moments) |
| `wp06-estimated-scale-sd-audit.md` | Historical | [Opt-in centered log10 design SD precision audit](../work/wp06-estimated-scale-sd-audit.md) |
| `wp06-fixed-scale-moments.md` | Historical | [Fixed scale moments](lognormal-design-moments.md#fixed-scale-moments) |
| `wp06-estimated-design-inverse.md` | Historical | [Posterior design limits](lognormal-inverse-estimands.md#posterior-design-limits) |
| `wp06-estimated-predictive-inverse.md` | Historical | [Predictive mixture inverse](lognormal-inverse-estimands.md#predictive-mixture-inverse) |
| `wp06-return-period-inverse.md` | Historical | [Posterior return period inverse](lognormal-inverse-estimands.md#posterior-return-period-inverse) |
| `wp06-gp-endpoint-tail.md` | Evidence | [WP06 — GP moving-endpoint tail accuracy](../work/wp06-gp-endpoint-tail.md) |
| `wp06-gp-probability-precision.md` | Historical | [Expected probability and extreme tails](gp-tail-and-inverses.md#expected-probability-and-extreme-tails) |
| `wp06-gp-posterior-inverse.md` | Historical | [Posterior design and return period inverses](gp-tail-and-inverses.md#posterior-design-and-return-period-inverses) |
| `wp06-gp-predictive-inverse.md` | Historical | [Predictive inverse](gp-tail-and-inverses.md#predictive-inverse) |
