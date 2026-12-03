# Estimated-scale posterior design inverse precision

**Historical certificate investigation — superseded by #104 (2 December 2026).**
The directed reference engine, its versioned settings and certificate ledgers are retired.
The derivations, original acceptance criteria, sources and test receipts below are retained as
scientific evidence, not current installed controls or outstanding certificate development.
Ordinary calculations, genuine moment/support restrictions and independent mathematical
verification remain required. See the [current library-first policy](library-first-numerics.md)
and [delivery matrix](../initial-delivery-matrix.md).

Refs #5. Separate candidate stacked on #72. Preserve the earlier
source PRs and all established numerical criteria.

## Scope

For design non-exceedance p and score z=Phi^-1(p), let
D=mu+z exp(eta). Then Q_p=R exp(D), so the posterior design CDF
at finite positive q is P(D<=ln(q/R)), and its direct survival
is P(D>ln(q/R)). The full-rank Gaussian target with positive
likelihood has a continuous conditional location law at each scale;
every positive discharge interval has positive posterior mass and
there are no atoms. A strictly oriented probability bracket therefore
contains the population design inverse.

The existing 2D cell model supplies directed location and scale
enclosures. Bound the complete D expression using the certified
Normal score (identically zero at p=.5), and independently bound
ln(q/R). If D.upper<=threshold.lower, CDF indicator is one, SF zero.
If D.lower>threshold.upper, CDF is zero, SF one. Otherwise a
reference cell contributes [0,1]; an individual sampled comparison
must refuse as unresolved, not pick a side. All sampled coordinates
are interpreted as their exact stored binary64 values. The bounded
indicators use the same tilted Gaussian tail and complementary
numerator bounds as the predictive CDF/SF. The entire independent
reference interval and each audit interval must obey strict
orientation and complete containment. Four one-sided error slots
per inverse/audit; no adaptive refinement, stopping or recycled alpha.

The explicit estimated_scale_inverse route admits predictive
quantiles and design medians/equal-tail limits only. Existing
estimated_scale_predictive_inverse stays narrower. Return-period
limits and other exposure/rating/family models are not admitted.
Preserve schema /1-/3 when the new route is disabled, and use /4
for the new opt-in ledger, including both endpoint comparison parameters.

## Work reservation

Retain the initial grid and one grid per predictive or design inverse,
with two probabilities and two complements in each endpoint grid.
Each design pair also reserves 129 shared certified Normal calls,
64 setup/tail terms for each endpoint and 160 additional terms for
the independently retained stochastic comparison score and thresholds.
The total is the existing predictive formula with all endpoint pairs
plus 417 terms per design pair. Reserve before any audit draw. The
sample scalar evaluation reservation for a design inverse is 16
per draw per stream, including both log-space comparisons and
weighted checks. Do not reduce the prior predictive reservation.

## Frozen numerical checks

Issue #5 predeclaration 7265889606: existing single left-censor
narrow-prior case, R=2, prior proposal; 400 draws, seeds 51/52/53,
alpha=.05, minimum side count and ESS=8, max log ratio=2.
p=.9 median, central .8 lower and upper design limits. Independent
conditional location quadrature and eta Gauss-Hermite orders 96/128
gave the following values (not certified bounds or engineering criteria):

| Output | Population | Independently replayed primary | Absolute tolerance |
| --- | ---: | ---: | ---: |
| Median | 7.201213417029973 | 7.233579277080046 | .6 |
| Lower .1 | 6.471923388822171 | 6.501496717936133 | .35 |
| Upper .9 | 8.070085425680325 | 7.9771455242005365 | .5 |

At extent6 level3 the aggregate is 36,864 cells and 186,651 terms:
18,690 initial plus three pairs of 55,827 endpoint-grid terms
and 160 comparison-parameter terms. Independently checked binary64
range approximations and replicate residual intervals predicted all
three passes at level3. Actual production directed enclosure and
sampler gates must pass, not merely match the point references.

Correlated mixed exact/three-censor fixture, independent conditional
prior location integration and eta Gauss-Hermite 64/96/128:
p=.1, q=.2/.5 CDF .12266472752432336/.9768067876593839;
p=.9, q=3/5 direct SF .6489579098151508/.17053471690268207;
p=.5, q=.8/1.2 CDF .2419300257522817/.7377667779824156.
Tests retain complete enclosures, score sign/equality, unresolved
draw refusal, aggregate budget-minus-one refusal, independent
replicate containment and installed predictive/design output identity.
No native qualification or broader model claim.
