# Lognormal inverse estimands

Design limits invert the distribution of the design quantile across posterior parameters. Predictive discharge inverts the mixture of annual-maximum distributions. Posterior return-period limits invert the distribution of a transformed probability at a specified flow. The sources separately specify event directions, probability or discharge criteria, and budgets. The historical certificate routes were retired by #104.

These records support investigation of specific numerical questions. See the [library-first numerical policy](../work/library-first-numerics.md), [issue #5](https://github.com/Chain-Frost/ffa-toolkit/issues/5) and the [installed workflow matrix](../initial-delivery-matrix.md) for current requirements. The pinned sources preserve the full derivations, revisions, inputs, criteria, failed cases and receipts.

## Posterior design limits

The independent synthetic median is 7.201213417029973, and the absolute comparison tolerance is .6. Separate limits and criteria are frozen in the source.

The independent narrow single-left-censor example used conditional location quadrature and Gauss–Hermite orders 96/128 on log-SD. Lower and upper synthetic probability-side design limits used .35 and .5 discharge-unit tolerances. The prior proposal used 400 draws per stream and seeds 51/52/53.

[Original evidence at `9088503`](https://github.com/Chain-Frost/ffa-toolkit/blob/9088503d65071a598a8fb0bbea7a765e8c2b4c70/docs/work/wp06-estimated-design-inverse.md)

## Predictive mixture inverse

Population inverses at F=.1 and .999 are .5535351784990095 and 46.310957013289396. The independent primary-seed values differ and remain recorded.

SciPy Gauss–Hermite orders 64/96/128 checked the single-left-censor case. The 40-draw seeds 51/52/53 replay predicted both passes at absolute .15 and 12 discharge units. The bounded schedule used 6912 cells and 32774 terms. Budget-minus-one refusal, an unsupported design median and an undefined upper mean are distinct cases.

[Original evidence at `9088503`](https://github.com/Chain-Frost/ffa-toolkit/blob/9088503d65071a598a8fb0bbea7a765e8c2b4c70/docs/work/wp06-estimated-predictive-inverse.md)

## Posterior return-period inverse

Compare the fixed and estimated log-SD cases separately. The fixed-scale upper population limit is 19.486832980505127 with historical absolute tolerance 10. The estimated-scale upper limit is 4.502214840792863 with tolerance .25.

Independent location quadrature split at the exact conditional threshold. The fixed and estimated lower limits used .15 and .22 years of absolute tolerance. The separate 400-digit mpmath checks used exact binary64 inputs. Invalid or saturated draws and aggregate budget-minus-one requests were explicit refusal cases.

[Original evidence at `9088503`](https://github.com/Chain-Frost/ffa-toolkit/blob/9088503d65071a598a8fb0bbea7a765e8c2b4c70/docs/work/wp06-return-period-inverse.md)
