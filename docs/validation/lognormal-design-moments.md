# Lognormal design-quantile moments

Posterior means of design discharges, design quantiles at posterior mean parameters, and moments on the log scale have different estimands. At estimated scale, an upper raw design mean can diverge while the log-coordinate moments are finite. The sign of the Normal quantile controls the finite lower raw mean argument. Historical precision audit settings were retired by #104.

These records support investigation of specific numerical questions. See the [library-first numerical policy](../work/library-first-numerics.md), [issue #5](https://github.com/Chain-Frost/ffa-toolkit/issues/5) and the [installed workflow matrix](../initial-delivery-matrix.md) for current requirements. The pinned sources preserve the full derivations, revisions, inputs, criteria, failed cases and receipts.

## Transformation and estimands

The reference uses bounded inverse Normal transforms and checks distinct estimands at F=.2 and .9. At .9 the expected-coordinate quantile is 7.198829371758733 and the mean log10 design quantile is 0.858349994499808.

Independent 420-digit mpmath checks treated the supplied binary64 probabilities exactly. High-precision rectangle checks enclosed 120 transform-corner evaluations. The proposed single-censor integration used 40 draws per stream, seeds 51/52/53, 2304 cells and a 5220-evaluation refusal boundary. Its replay used separate conditional SciPy quadrature, with actual repository execution still pending in this snapshot.

[Original evidence at `9088503`](https://github.com/Chain-Frost/ffa-toolkit/blob/9088503d65071a598a8fb0bbea7a765e8c2b4c70/docs/work/wp06-estimated-scale-transforms.md)

## Finite lower raw means

At F=.001 the independent reference means are .0920989886649177 for the narrow single-censor case and .05084409295314997 for the correlated mixed case.

The fixed 40-draw synthetic check used alpha .001 and absolute tolerances .1, .25 and .5 at F=.001, .2 and .5. The undefined upper request preserved its error allocation. One term below the 46,941-term reservation for 9216 cells had to refuse before audit draws.

[Original evidence at `9088503`](https://github.com/Chain-Frost/ffa-toolkit/blob/9088503d65071a598a8fb0bbea7a765e8c2b4c70/docs/work/wp06-estimated-scale-lower-means.md)

## Centred log moments

The F=.9 centred-moment reference gives SD(log10 Q)=0.16359902868092452. The source states tail control, resource limits and outstanding gates.

Independent tensor Gauss–Legendre orders 64, 96 and 128 checked the centred moments. A separate 100-digit tilted-Gaussian computation checked mixed moments with covariance. All 400 comparisons passed across 200 combinations. These calculations verified the analytical bound on the tested combinations.

[Original evidence at `9088503`](https://github.com/Chain-Frost/ffa-toolkit/blob/9088503d65071a598a8fb0bbea7a765e8c2b4c70/docs/work/wp06-estimated-scale-log-moments.md)

## Centred SD reproduction

The synthetic F=.9 design has SD(log10 Q)=0.037452678472623686. The original path is retained because a fixture README cites it.

Independent Gauss–Hermite orders 64, 96 and 128 used a .08 log10-unit absolute criterion with three 40-draw streams (51/52/53, alpha .001). The first two second-moment reference intervals straddled the seed 53 integration interval and were required to remain indeterminate. The third was predicted to pass. This source records independent arithmetic and proposed regression outcomes.

[Original evidence at `9088503`](https://github.com/Chain-Frost/ffa-toolkit/blob/9088503d65071a598a8fb0bbea7a765e8c2b4c70/docs/work/wp06-estimated-scale-sd-audit.md)

## Fixed-scale moments

Synthetic raw design mean 5.69556394322275 and design at expected location 4.0980414422184 had separate absolute test tolerances .6 and .45. These are case-specific numerical tolerances.

The remaining absolute criteria were .08 for log10 design mean, .1 for log10 design SD and .4 for reciprocal expected AEP. The independent replay used the population and actual seed-51 estimates separately. These numerical comparisons carry no installation timing claim.

[Original evidence at `9088503`](https://github.com/Chain-Frost/ffa-toolkit/blob/9088503d65071a598a8fb0bbea7a765e8c2b4c70/docs/work/wp06-fixed-scale-moments.md)
