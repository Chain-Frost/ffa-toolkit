# WP06 — Bounded GP predictive inverse precision (Refs #5)

**Historical research/qualification record — 2 December 2026.** The unreleased GP-specific certificate routes described below were withdrawn under the [library-first numerical policy](library-first-numerics.md); the original code, tests and scientific receipts are preserved in the actual #93/#107/#112 merges at `0ed5aa05f4f6e9f5d040c3c07a098d8dbdb8f60d`. Do not treat the earlier settings/ledgers or audit requirements as installed admissions.

## Dependencies and admission

The first scalar GP candidate #93 at `8e492634a101e06466b1382b4ff29ba8d1f89c5f`
and the shared endpoint correction #104 at
`76449d3d0690464eefb82e279a23be697820665e` have clear independent
scientific and automated reviews in combination (run 46540047050).
The corrected scalar pair has been integrated by an actual PR #93 squash into
#104. Preserve the archived original heads and historical qualification receipts;
qualify the combined tree on Windows CPython 3.11 only, under the current
15-minute routine CI policy and explicit applicable deferred-test qualification
(#113, #116, #117). The coordinator retains responsibility for final acceptance.

Only the same fixed-location/fixed-shape GP systematic annual-maxima
binding and supplied-prior gamma=1 proposal is admitted. No new prior,
location, shape, exposure, rating or POT model. The distinct installed
route `gp_fixed_location_shape_predictive_inverse` in existing
`fixed_budget_reference/1` settings adds selected predictive quantiles to
the already admitted expected CDF/AEP scalars. Ledger schema
`ffa-precision-reference/8` records inverse endpoint probability
intervals, stream checks and aggregate reservation; /7 and preceding
schemas remain unchanged. No posterior design or return-period inverse,
unbounded moment or adaptive stopping admission.

## Proof and implementation

Use the #93 dimensionless likelihood W in [0,1], independently bounded
positive Z=E_prior W and normalized ratio <=1/Z_lower. Probability
integrands are bounded and hence their ratio-product moments exist. The
predictive mixture is continuous; the target has positive mass at all
sufficiently large scales and, at each q>a, some interior density is
positive. Consequently its CDF is strictly increasing on (a,infinity),
with endpoints 0 and 1. This also holds for negative shape with a moving
upper endpoint. For p in (0,1) the quantile is finite and unique.

The fixed primary actual sampler computes the production predictive
inverse with direct upper-tail evaluation. Form its inward-rounded
tolerance window [L,U]. Both endpoints must be finite and strictly above
the fixed GP location. For p<=.5 evaluate expected CDF and require
F(L)<p<F(U). Otherwise evaluate direct SF, requiring S(L)>1-p>S(U);
the subtraction of the encoded p from one is exact in this range.
This verifies a discharge bracket, not a density or inverse-MCSE
approximation. The primary must orient its actual sampled endpoint
probabilities too. Keep its original inverse value (exact report-row
identity required); every independent audit inverse must lie in that
same window. Each independent audit evaluates the same two endpoints
with its actual weights and bounded integrands, full reference
containment in each stochastic interval and strict orientation of the
entire interval. Unresolved or saturated tails, inadequate residual
side count/ESS, missing primary or ambiguous reference, failed sampler
or failed orientation cannot pass. True out-of-support likelihood
zeros remain distinct from lost positive weight. No recentering,
adaptive stopping, selection of favorable streams or alpha recycling.

The primary defines endpoint positions only. Prepare the immutable
one-dimensional partition once before any precision sampler attempt,
reuse its weighted cell intervals for scalar and all reserved inverse
numerators, keep the independently bounded normalizer and omitted
mass, and discard the working partition before serialization.
Every bounded numerator includes [0,2*SF(extent)] omitted mass,
and division uses the complete positive normalizer interval. For a
cumulative probability on this partition use directed 1-SF interval
arithmetic, never binary64 subtraction for rare AEP. The ordinary
scalar-only route continues streaming its partition.

Reserve cells and cell terms before precision sampling:
N_cells*(1+2*N_classified_rows+N_scalar+2*N_inverse).
Each inverse reserves 260 scalar evaluations per draw/stream (existing
production bracket expansion/search, component quantiles and endpoint
checks) and four one-sided statistical bounds per independent audit.
Scalar reservations and the separate installed report reserve are
unchanged. Any budget-minus-one or unresolved ratio bound refuses
before precision attempts; the installed report's separate primary
sampler is still counted. These are fixed high-level arithmetic
budgets, not a wall-time guarantee. Both reference and stochastic
acceptance retain the established conditional/asymptotic interpretation
of the MCSE policy, not a distribution-free finite-sample guarantee.

## Independent frozen references and regression policy

Executed independent Python/SciPy direct defining-law quadrature and
nominal seeded Gaussian sampling without production imports; refined
using mpmath 55/65 digits over standardized Normal extents 12/16,
with all negative-shape observation/query support crossings split.
The 55-to-65 digit refinements agree at the displayed accuracy.
Exact stored binary64 constants used: location 1, eta mean ln(2)
as binary64, prior variance .0256 (positive shape) or .8**2 (negative
shape), existing tied exact 3.2, left 3.8, right 2.8 and interval
[2.7,4.1], missing/excluded retained. These independent numerical
checks corroborate, not replace, the rigorous deterministic enclosure.

| xi | F | Predictive inverse |
| ---: | ---: | ---: |
| .2 | .2 | 1.459183637826883468070552062197637310163527534103115338 |
| .2 | .99 | 16.8155870674174940325936002008820197733622325696303603 |
| -.5 | .8 | 4.02903362704387158043164153505969548810228898246999988 |

Positive-shape W normalizer .00652467958021758728378143762192497103144599917795;
negative-shape W normalizer .00931633313519623888905937900659680235812981652402.
The independent positive-shape direct survival values at q=16.3,17.3
are .0110236471442754700491052469561016080 and
.00914088193351707826336221329147749488. These values are independent
probability checks on the shared partition, not evaluations at a
randomly chosen primary window.

Frozen #5 preimplementation comment 7295760787: 1600 draws per stream,
seeds 87/51/123, alpha .05, original global and side criteria; positive
shape tolerances .025/.5 discharge units, extent 8 level 10,
16384 cells / 311296 cell terms, 6400 total installed draws /
3472000 total scalar evaluations; negative shape tolerance .3,
extent 8 level 9, 8192 cells / 139264 terms, 6400 draws /
1744000 scalar evaluations. Both cases require actual sampler and
complete interval orientation/containment, independent quantile inside
the primary window, exact report-row identity and all audit states
conditional_pass. No weakened criteria. Test fixed resource boundaries,
unsupported old route, fixed-location boundary and no audit attempts
after reference-budget refusal. All original scalar #93 and lognormal
precision schemas must remain compatible. Candidate implementation and
validation only; independent scientific disposition still required.

## First actual focused receipt

[Run 46542059382](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46542059382), job 142283023252, exact source `71c05641b4bddc584abb2b6cc986bf2607fe850b`, validation-only #95. Ubuntu CPython 3.11.18: 26 focused tests passed in 118.87 s. Both positive-shape predictive inverse requests and the negative-shape moving-support request met every frozen primary/audit criterion, reference quantile containment and exact report-row identity. Retained #93 scalar and #104 endpoint tests passed. Strict Pyright zero diagnostics. Ruff reported exception-style, unused noqa, compound assertion and formatting diagnostics; fix only these without adjusting the numerical criteria or reference values. Final exact-head focused/installed wheel qualification and independent review remain separate. Independent reference arithmetic used Python 3.13.5, SciPy 1.17.0 and mpmath 1.3.0; no production imports.

Nonfinite/nonpositive inverse fault injection additionally verifies that the audit retains all attempts as indeterminate without serializing nonfinite estimates. The report sampler and fixed reference partition still execute. This is a refusal regression, not an accuracy comparison or modification of the frozen positive acceptance cases.
