# Censored lognormal normalisers and numerical enclosures

With known log-SD, exact terms and a Gaussian prior give a Normal reference law; censor likelihood factors reweight it. With unknown log-SD, the exact observations tilt the joint Gaussian before bounding the residual. Direct and complementary numerator bounds address different tails. Normalisation needs a positive lower bound. Historical deterministic enclosure and budget settings were retired by #104.

These records support investigation of specific numerical questions. See the [library-first numerical policy](../work/library-first-numerics.md), [issue #5](https://github.com/Chain-Frost/ffa-toolkit/issues/5) and the [installed workflow matrix](../initial-delivery-matrix.md) for current requirements. The pinned sources preserve the full derivations, revisions, inputs, criteria, failed cases and receipts.

## Gaussian envelopes

The all-censored L=3, R=2 case gives exact normaliser 1/60 and expected F=4/7 at flow 1. The separate mixed-record and tilted-Gaussian author calculations use independent reference methods. The historical focused reference implementation receipt reports 7.03 s on Linux CPython 3.13.5.

Exact Beta identities and independent mixed-censor integrations tested the reweighting. The seven focused core tests covered dyadic refinement, rare direct survival and unresolved intervals. Eligibility was withheld for an unresolved normaliser, narrower proposal, displaced equal base variance or exceeded ratio ceiling.

[Original evidence at `9088503`](https://github.com/Chain-Frost/ffa-toolkit/blob/9088503d65071a598a8fb0bbea7a765e8c2b4c70/docs/work/wp06-censored-precision-admission.md)

## Joint reference enclosures

The mixed-case tilted normaliser is 0.0455818189049154 and direct expected AEP at exp(0.35) is 0.359282656993573. Four focused tests ran in 7.77 s on local CPython 3.13.5.

SciPy quadrature and separately replayed 40-draw Gaussian streams (seeds 51/52/53) supported the proposed four-output narrow single-censor case. The source records this as independent numerical work pending actual sampler regression. The larger mixed case needed tighter bounds. Complementary intersection narrowed one interval to [0.226602723, 0.517987975], still too wide for the requested precision.

[Original evidence at `9088503`](https://github.com/Chain-Frost/ffa-toolkit/blob/9088503d65071a598a8fb0bbea7a765e8c2b4c70/docs/work/wp06-estimated-scale-reference.md)

## Partition reuse and cost

The Ubuntu Python 3.11 baseline at fixed-scale levels 4, 6 and 8 took 19.78, 37.12 and 106.59 s elapsed (6.09, 23.44 and 93.03 s in the reference work), with 0/5, 5/5 and 5/5 conditional passes. Level 4 remained indeterminate even with all five primary estimates unchanged. Estimated-scale levels 1 and 2 took 1.21 and 3.08 s, with 2/5 and 5/5 conditional passes and an undefined divergent upper design mean in both. These timings apply to the measured configuration.

The five primary estimates were identical across the measured levels. At 0.1% AEP the lower-endpoint probability enclosure widths were 7.40277e-4, 1.83991e-4 and 4.59809e-5. The nine installed precision regressions took 17.68 s. The independent processes include interpreter and imports in peak memory.

[Original evidence at `9088503`](https://github.com/Chain-Frost/ffa-toolkit/blob/9088503d65071a598a8fb0bbea7a765e8c2b4c70/docs/work/wp06-fixed-scale-partition-reuse.md)
