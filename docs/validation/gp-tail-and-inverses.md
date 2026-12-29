# Annual-maximum GP tail and inverse evidence

The moving endpoint is a numerical issue in ordinary probability evaluation. Its tail regression remains relevant. The separate GP probability and inverse certificate candidates were withdrawn. Their source reports identify the actual #93/#107/#112 merges at 0ed5aa05f4f6e9f5d040c3c07a098d8dbdb8f60d. Fixed-location, fixed-shape numerical comparisons do not establish coverage for other parameter modes or native compatibility.

These records support investigation of specific numerical questions. See the [library-first numerical policy](../work/library-first-numerics.md), [issue #5](https://github.com/Chain-Frost/ffa-toolkit/issues/5) and the [installed workflow matrix](../initial-delivery-matrix.md) for current requirements. The pinned sources preserve the full derivations, revisions, inputs, criteria, failed cases and receipts.

## Moving endpoint tail accuracy

The frozen binary64 inputs include a negative-shape case whose direct survival reference is 4.3563141094845475666191520063273166841e-143 with old relative error -5.5903152%, and a separate probability underflow case. The original path is retained because a regression test cites it.

The frozen independent arithmetic preserves the original hexadecimal queries and tests direct survival as well as log survival. The difficult underflow case has reference survival 2.035559301159686081171630316481737783e-1425. A valid log survival therefore need not imply representable binary64 survival. Frozen criteria required relative error at most 2e-13 for representable direct survival and left log-CDF and absolute error at most 4e-13 for joint log likelihood. Run [46539658223](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46539658223) passed 31 focused tests in 27.67 s on Ubuntu 3.11.18. Whole-tree static checks still found issues on that revision.

[Original evidence at `9088503`](https://github.com/Chain-Frost/ffa-toolkit/blob/9088503d65071a598a8fb0bbea7a765e8c2b4c70/docs/work/wp06-gp-endpoint-tail.md)

## Expected probability and extreme tails

Separate probability, complement and inverse criteria were exercised. For xi=.2 at discharge 100000 the direct expected AEP reference is 1.442633290401730834183205911600980179e-20.

Independent 65-digit mpmath calculations and the predeclared 1600-draw streams used seeds 87/51/123, alpha .05 and probability tolerance .03. The first focused run was 15/17 with indeterminate moving support and a refusal-message failure. After directed complementary intersection, run [46520629249](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46520629249) passed 17 tests in 23.91 s on Ubuntu 3.11.18. Both frozen probabilities passed with exact report identity. Formatting still failed on that run.

[Original evidence at `9088503`](https://github.com/Chain-Frost/ffa-toolkit/blob/9088503d65071a598a8fb0bbea7a765e8c2b4c70/docs/work/wp06-gp-probability-precision.md)

## Posterior design and return-period inverses

In the negative-shape example at discharge 8 the positive-infinite period mass is .79158149490675496300507271947737199. The upper limit is positive infinity. The positive-shape comparison has zero infinite mass.

Independent defining-law quadrature preceded the production run. The positive-shape finite tolerances in output order were (1, 1, 1.35, .16, .7), and the negative-shape predeclared list was (.25, 1, 2, 5, 1). The infinite limit had no finite tolerance assertion. The 6400-draw and 988800-evaluation caps retained its allocated slots. Run [46545845487](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46545845487) passed 14 tests in 83.39 s on Ubuntu 3.11.18, including the nine finite outputs and infinite classification. Static checks still reported diagnostics.

[Original evidence at `9088503`](https://github.com/Chain-Frost/ffa-toolkit/blob/9088503d65071a598a8fb0bbea7a765e8c2b4c70/docs/work/wp06-gp-posterior-inverse.md)

## Predictive inverse

For xi=.2 the F=.99 predictive discharge reference is 16.8155870674174940325936002008820197733622325696303603. Its event and criteria are separate from those for the posterior design inverse.

Independent SciPy quadrature and 55/65-digit mpmath reproduction used standardised Normal extents 12/16. Positive-shape criteria were .025 and .5 discharge units and the negative-shape criterion was .3, with 1600 draws per stream. Run [46542059382](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46542059382) passed 26 tests in 118.87 s on Ubuntu 3.11.18. Nonfinite or nonpositive inverse fault injection remained indeterminate. The receipt records Ruff failures and outstanding exact-head installed and independent checks.

[Original evidence at `9088503`](https://github.com/Chain-Frost/ffa-toolkit/blob/9088503d65071a598a8fb0bbea7a765e8c2b4c70/docs/work/wp06-gp-predictive-inverse.md)
