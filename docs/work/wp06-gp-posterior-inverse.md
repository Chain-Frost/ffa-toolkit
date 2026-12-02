# WP06 — GP posterior design and return-period inverse precision (Refs #5)

**Historical research/qualification record — 2 December 2026.** The unreleased GP-specific certificate routes described below were withdrawn under the [library-first numerical policy](library-first-numerics.md); the original code, tests and scientific receipts are preserved in the actual #93/#107/#112 merges at `0ed5aa05f4f6e9f5d040c3c07a098d8dbdb8f60d`. Do not treat the earlier settings/ledgers or audit requirements as installed admissions.

## Scope

Dependent on exact #107 head `ae070e7f6941151b0054f8f295aa9b74262c9055`
and its reviewed #93/#104 parents. Preserve those source heads and #108
coordinator integration. The opt-in route
`gp_fixed_location_shape_posterior_inverse` under
`fixed_budget_reference/1` admits selected posterior design medians and
central probability limits and posterior return-period limits for the
same fixed-location, fixed-shape GP annual-maxima law and supplied-prior
gamma=1 proposal. It includes the prior scalar and predictive outputs.
Ledger `ffa-precision-reference/9` adds typed indicator enclosures,
structural infinity classification and mass audit; earlier ledgers and
default settings remain unchanged. No new model, raw or log moment,
reciprocal expected-AEP precision, adaptive policy or native claim.

## Mathematical events

Use the already reviewed dimensionless likelihood W in [0,1], positive
bounded Z=E_prior W and normalized ratio <=1/Z_lower. Indicators are
bounded; their ratio product moments are finite. This does not establish
finite moments of the indicated variable.

For a conditional non-exceedance p, write
c_p=expm1(-xi*ln(1-p))/xi (zero shape: -ln(1-p)).
The design quantile is D_p=a+exp(eta)*c_p, where eta is the sole sampled
log-scale coordinate, c_p>0. Thus for x>a,
D_p<=x iff eta<=ln((x-a)/c_p); its complement is strict >. Evaluate the
posterior probability of the indicator, not the flood CDF or predictive
quantile. The continuous posterior eta and positive coefficient justify
a continuous increasing quantile on the feasible posterior domain.

For q>a, define component return period T=1/S(q|eta), with T=+infinity
at genuine zero survival. For t>1,
T<=t iff eta>=ln((q-a)/c_t), c_t=expm1(xi*ln(t))/xi
(zero shape: ln(t)); its strict complement is eta< threshold, including
the infinite atom. This avoids unstable formation of 1-1/t or reciprocal
AEP in indicator comparisons. For xi<0 the atom is exactly
eta<=ln(-xi*(q-a)). For xi>=0 or q<=a it is absent. It is also absent
on posterior support when any exact value or right/interval-censor lower
bound is >=q: that observation requires strictly interior upper support.
A left censor, missing or excluded value does not imply that restriction.

Let b be the requested posterior inverse level. If the entire independent
atom-mass interval is strictly below 1-b the period limit is finite; if
strictly above, the limit is positive infinity. Equality or overlapping
bounds are indeterminate; no rounded equality is used to make an
admission. Compare the exact rational complement of encoded b, even for
b<.5. q<=a gives an exact period of one year. For each positive-weight
sampled component check actual zero survival against its independent
directed original-coordinate atom indicator. A positive finite survival
whose reciprocal overflows is a numerical refusal, not proof of infinity.
An unresolved comparison must not be treated as exterior support.

## Reference, resource and stochastic policy

Retain the eta interval as well as the scale/weighted mass interval in
each immutable prepared GP likelihood cell. Form all coefficients and
thresholds with directed interval arithmetic; a coefficient interval
that is not strictly positive refuses (including extreme cancellation).
A cell indicator is [1,1] if all comparisons prove the event, [0,0]
if all prove its complement, and [0,1] otherwise. Inclusive and strict
ties are distinguished; an ambiguous positive-weight *sample* comparison
refuses rather than rounding an indicator. Use direct tail integrands,
full omitted Normal mass bounds and the same positive normalizer.
Analytic structural absence has exact zero probability and needs no
stochastic side-resolution claim.

The actual empirical weighted inverse of the existing component quantiles
or return periods is the estimate, preserving report identity. Primary
uses an inward finite tolerance window; for finite design limits require
both endpoints >a, and for finite period limits both >1. Each deterministic
endpoint probability interval and independent audit interval must be
strictly oriented about b (CDF) or 1-b (direct SF), with complete reference
containment in every audit interval and actual replicate estimates inside
the primary window. Nonconstant indicator checks retain centered-residual
MCSE, side count and ESS gates; sampled collapse is not structural zero.
The infinity-mass check likewise requires full containment and strict
classification orientation in every independent audit. Structural infinity
requires the actual empirical limit to be infinite in each stream; export
no finite surrogate, no numeric infinity and no fictitious tolerance
window. The ledger records `positive_infinity` and a null estimate,
actual sample-infinity flag, mass enclosure and mass audit. It is not
`undefined` or numerical failure. A finite row for a certified infinite
limit is an identity mismatch. Aggregate `positive_infinity` means no
failure or indeterminacy and at least one classified infinite limit; per
output states remain authoritative. If the population class is unresolved
or sampled class disagrees, refuse. The existing report's explicit omitted
infinite-row warning is preserved.

Reserve the entire schedule before precision sampling: one shared
partition, 2 endpoint terms per design/predictive inverse, 3 per period
limit (two finite endpoints and atom mass), 1 per scalar. Each design
inverse reserves 16 per-draw evaluation slots and four one-sided bounds
per audit; each period inverse 24 and six. Reserve unused slots for
analytic constants, infinite cases and failures; never recycle alpha or
evaluate a different stream to obtain a pass. The separate installed
report and primary replay are both reserved. Statistical acceptance is
the existing conditional/asymptotic integration criterion, not a
distribution-free finite-sample confidence theorem.

## Frozen independent evidence

Before production edits, independent Python 3.13.5, SciPy 1.17.0
defining-law quadrature, nominal Python Random.gauss sampling and mpmath
1.3.0 35/45-digit refinement over standard Normal extents 12/16 were
executed without production imports. The existing synthetic mixed record
has exact tied 3.2, left 3.8, right 2.8, interval [2.7,4.1] plus missing
and excluded rows, a=1, eta mean encoded ln2, variance .0256 or .8**2.
All inputs and posterior interval levels are exact stored binary64;
split all negative-shape support crossings. Independent eta CDF
inversion used Newton refinement of SciPy roots; design/period transforms
used the defining law. The two multiprecision refinements agree at
displayed regression accuracy. These are independent numerical
crosschecks, not substitutes for the rigorous deterministic enclosure.

| Quantity | xi=.2 | xi=-.5 |
| --- | ---: | ---: |
| Design F=.99 lower central .9 limit | 12.93176470291739733416164383385047 | 3.9632578120333258201913024511492567 |
| Design median | 16.339886116397155577899069593911213 | 5.6738520396016259243270427702037613 |
| Design upper central .9 limit | 20.742307936355314310870269249662719 | 9.9808549945877036532347643206749978 |
| Query discharge | 4 | 8 |
| Lower period limit | 2.812367018537559060022886285623442 | 11.222476914174122787937302022272866 |
| Upper period limit | 5.0073152737840176898286156473190484 | positive infinity |
| Infinite period mass | 0 exactly | .79158149490675496300507271947737199 |

The #5 preimplementation receipt 7296286012 freezes tolerances (in the
five output units respectively) (1,1,1.35,.16,.7) for positive shape and
(.25,1,2,5,1) for negative shape, selected using independent nominal
sample and reference calculations, not production pass selection.
Primary 87 and audit seeds 51,123, 1600 draws each; original global and
side-count20/ESS10 criteria, alpha .05 across 48 one-sided slots.
6400 installed draws and 988800 total scalar evaluations, extent 8
level 10 positive (16384 cells/442368 terms), level 9 negative
(8192/221184). Negative upper period limit has no finite tolerance
assertion; its reserved slots remain. Require all finite quantities
conditional_pass and the infinite quantity positive_infinity, full
reference/replicate containment, exact source/report identities and
retained refusal states. Do not change criteria after production execution.
Validation and independent scientific disposition pending.

## First actual focused receipt

[Run 46545845487](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46545845487), job 142296208883, source `8d5c9e148f55f9c94e9960344694b711c4cad3de`, Ubuntu Python 3.11.18: 14 focused tests passed in 83.39 s. Both actual installed-workflow synthetic cases met all frozen criteria, including nine finite outputs and the structural infinite upper period limit, exact report identity, budget and support refusal checks; scalar regressions retained. Static-only failures: two complexity checks, five formatting diffs, 21 strict typing diagnostics in older lognormal tests due to expanded typed reference unions. Separate GP reservation/route validation helpers, exact formatting changes and explicit lognormal reference type assertions address these without changing any numerical assertion, tolerance, seed or budget. Final focused installed-wheel and independent review required.
