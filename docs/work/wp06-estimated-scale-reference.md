# Estimated-scale reference enclosures — issue #5

**Historical certificate investigation — superseded by #104 (2 December 2026).**
The directed reference engine, its versioned settings and certificate ledgers are retired.
The derivations, original acceptance criteria, sources and test receipts below are retained as
scientific evidence, not current installed controls or outstanding certificate development.
Ordinary calculations, genuine moment/support restrictions and independent mathematical
verification remain required. See the [current library-first policy](library-first-numerics.md)
and [delivery matrix](../initial-delivery-matrix.md).

**Acceptance update (29 November 2026):** #41 was accepted via [#53](https://github.com/Chain-Frost/ffa-toolkit/pull/53) at `703f0c7e9ca96db54bbbc0efbc2f6cb038bb5746` (bounded internal reference contribution). Earlier candidate narrative and receipts remain historical evidence. Installed controls and broader inverse-output qualification remain #5 work.

This candidate adds a deterministic reference component and an explicit opt-in
internal scalar audit. It leaves PR #39's exact-record, fixed-scale censor and
reflection decisions unchanged when the new controls are absent. No CLI,
random seed, accepted scientific tolerance or CI policy changes.

## Mathematical construction

Let theta=(mu, eta), sigma=exp(eta). The supplied prior is N(m,P) in
these coordinates, including the covariance off-diagonal. For n positive
exact records, the lognormal density contributes exp(-n eta) times
constant observed-discharge factors and the product of
exp(-((log(q/reference)-mu)/sigma)^2/2). Each classified censor probability
is a factor in [0,1]. Excluded/missing observations have no factor.

Completing the Gaussian square absorbs exp(-n eta) into a tilted Gaussian
with mean m* = m - n P e_eta and unchanged covariance P. The remaining
likelihood W is in [0,1], and the normalized posterior is proportional to
the tilted Gaussian density times W. Its normalizer is Z=E*[W], not the
original marginal likelihood including discarded constants.

Use exact rational SPD and determinant checks on stored binary64 values,
and outward Decimal arithmetic from the accepted fixed-scale reference.
Whiten with independent standard Normals z0,z1 using the lower Cholesky
factor of P. On each dyadic cell, enclose both coordinates, sigma, every
exact residual and censor probability. The cell Gaussian probability is
the product of two enclosed one-dimensional masses. The integral of
W h on that cell is enclosed by the probability mass multiplied by the
interval range of W h. Sign-changing h is handled by interval products.
The finite grid covers a square [-a,a]^2 in independent coordinates.

Omitted Gaussian mass T is bounded by min(1,4 SF(a)). Since W<=1, the
omitted normalizer is in [0,T], and any probability/indicator numerator
has the same omitted bound. For coordinate means, exponentials of either
coordinate, and centered coordinate second moments, use Cauchy–Schwarz:

    E*[|h| 1_outside W] <= sqrt(E*[h^2] T).

For a tilted marginal N(M,V), the required second moments are
M^2+V for h=X, exp(2M+2V) for h=exp(X), and
(M-c)^4+6(M-c)^2 V+3V^2 for h=(X-c)^2. Include a signed tail
interval for coordinate means and a nonnegative interval otherwise.
Normalize only when the lower bound on Z is strictly positive.
The result concerns the full Gaussian target, not a truncated prior.

Supported scalar reference requests: both coordinate means, both
exponential coordinate means, both centered coordinate second moments,
direct expected F and AEP at fixed positive discharge, and mu CDF/SF at
a declared threshold. The output retains model inputs, fixed grid controls,
reserved cell terms, tilted means, normalizer and omitted Gaussian mass
enclosures. Cell/term caps and duplicate requests are checked before
the reference calculation. Output arithmetic failure retains the reason
instead of yielding an invented value.

## Independent numerical checks

Synthetic correlated case: prior mean (0,0), covariance
((0.16,0.02),(0.02,0.0144)); reference discharge 1; exact log flows
(-0.4,0.5), left censor -0.2, right censor 0.1, interval (-0.5,0.5).
An independent SciPy/NumPy Gauss-Legendre calculation integrated over
[-10,10] in each independent Gaussian coordinate, splitting the first
axis at mu=0. Orders 64, 96, 128 agreed to about 6e-15 absolute across
the normalizer and ten integrands. This is a numerical cross-check,
not the omitted-tail proof.

| Quantity | Independent numerical reference |
|---|---:|
| Tilted normalizer | 0.0455818189049154 |
| E(mu) | -0.00827612383713244 |
| E(eta) | -0.0222234418867801 |
| E(exp(mu)) | 1.03928232666411 |
| E(exp(eta)) | 0.984394213479628 |
| E(mu squared) | 0.0928259626422699 |
| E(eta squared) | 0.0134669252021155 |
| Expected F at exp(0.35) | 0.640717343006427 |
| Direct expected AEP at exp(0.35) | 0.359282656993573 |
| P(mu <= 0) | 0.516776416243289 |
| P(mu > 0) | 0.483223583756711 |

With extent 4, 64 versus 1024 cells, all ten enclosures narrowed and
contained the independent references. The normalizer narrowed from
[0.01118965,0.11382479] to approximately [0.03400252,0.05944271].
The original 1024-cell expected AEP enclosure was broad, approximately
[0.19443837,0.66457238]. The complementary-numerator tightening below
addresses some of the shared-normalizer dependency. Do not claim that
this grid supplies useful engineering precision. The omitted Gaussian
mass upper bound is 0.000126685. The original coarse/fine cell-term
reservations were 1192 and 16600; the new reservations are 1448 and 20696.

Four focused pytest tests passed in 7.77 seconds on local Python 3.13.5
against a locally transcribed excerpt of the accepted interval arithmetic,
not a repository checkout. They exercise the correlated mixed case,
reflected analytic identities, deliberately large omitted tails, ambient
Decimal context isolation, exact-only unit scaling and direct rare AEP,
invalid covariances, duplicate requests, and both resource caps.
The independent quadrature and this focused harness do not replace
testing the complete repository on Python 3.11 and 3.14.

## Complementary numerator tightening

For a bounded probability integrand h in [0,1], let N=E*[W h] and
C=E*[W(1-h)]. They share exactly the same positive normalizer Z=N+C.
The ratio N/(N+C) is increasing in N and decreasing in C. Given
nonnegative enclosures [Nlo,Nhi] and [Clo,Chi], it therefore lies in

    [Nlo/(Nlo+Chi), Nhi/(Nhi+Clo)].

Use zero for the lower endpoint if Nlo=0, and one for the upper
endpoint if Clo=0. Intersect this bound with the existing interval
N/Z, using the same directed Decimal arithmetic. This is valid
even if the interval estimates of N and C are dependent: optimizing
over their containing rectangle is conservative. The primary
integrand is still evaluated directly (SF for AEP), never as
1 minus a rounded CDF. The complementary integrand is computed
from the enclosed primary range with outward subtraction. Both
omitted contributions are separately in [0,T]; no tail mass is
discarded. Reserve a further cell term per bounded request per cell
before evaluating the partition. No new Normal probability calls
or adaptive refinement are needed.

Independent local binary64 evaluation of the synthetic 1024-cell
case gives N/Z in [0.194438368,0.664572379] before tightening and
[0.226602723,0.517987975] after intersecting the complementary ratio:
a reduction in width of 38.02%, not a claim that the interval is
sufficient for a requested precision tolerance. A separate local
exact-Fraction test with 10,000 fixed-seed nonnegative numerator
and complement intervals verified that their interior ratios lie
in the derived bounds. The revised committed tests also require
both the direct AEP and the CDF enclosures to retain the independent
reference and complement identity, enforce the new resource
reservation and reject the previous insufficient budget. These
updated repository tests still require execution and independent
review; the earlier four-test harness receipt refers to the
original candidate before this change.

## Required next checks

Review the finite-cell and tail argument independently; run the committed
tests with the repository's actual interval arithmetic and all pinned
quality tools. Assess tighter partitions or analytic conditioning without
silently changing a fixed budget. The typed model/proposal binding, ratio
enclosure and opt-in scalar route below are candidates pending acceptance.
General inverse endpoints for design quantiles, two-coordinate transforms
and installed precision settings remain open. In particular do not evaluate
a divergent upper design mean merely because the finite box has finite values.

The branch has been composed with accepted main at
8dffc5b5c770ec59b3e797bbc2a69e1a6e6dfd49 and the method registry now records
the candidate. Keep #5 open; no merge, native qualification,
publication, or release is authorized.


## Bound model and opt-in fixed-budget scalar audit

The new adapter binds the complete classified source, supplied two-coordinate
Gaussian prior and exact proposal to its reference. Missing/excluded records
remain in source identity but have no likelihood factor. The already reviewed
Gaussian ratio algebra from the reflection route is reused: for tilted prior
density f and proposal g, let B enclose log(sup f/g). Then log(sup posterior/g)
is at most B - ln(Z_lower), using the positive deterministic tilted normalizer
lower bound, not an estimated normalizer or a rounded midpoint. This is the
same tilt and W as in the integration; the helper refuses unresolved covariance
dominance, nonpositive lower normalizer or a cap above the declared ceiling.
For bounded probability integrands and the location coordinate the posterior
second moments are finite; a bounded normalized ratio then bounds
E_g[(p/g)^2 h^2] by exp(cap) E_p[h^2]. This is a sufficient moment condition,
not a finite-sample error guarantee.

A new optional `PrecisionPlan.estimated_scale_reference_controls` selects this
route for the estimated-scale model. No existing settings/defaults enable it.
The implementation maps location mean, expected F, direct AEP, and reciprocal
expected AEP to deterministic scalar identities. F and AEP use distinct direct
kernel evaluations. Period is 1/E[S], with a directed Decimal reciprocal of
the complete reference interval and outward-rounded stochastic interval.
For every output, the entire reference must fit in the primary tolerance
window and the scalar reference must fit in each audit's scalar integration
interval. The whole (possibly transformed) audit interval and replicate
estimate must fit in the primary window. No precision passes are possible
from a midpoint alone. Nonpositive reference/stochastic expected AEP refuses
the reciprocal route. Retain every scheduled attempt, per-side diagnostics
and complete reference identity; divergent upper means stay undefined.
Non-opt-in behavior and the fixed-scale reference criteria remain unchanged.

Tests add a small, declared synthetic single-censor schedule with an analytic
tilted normalizer of 1/2, complete source identity, ratio ceiling rejection,
fixed resource reservation refusal, narrow proposal refusal and mixed
supported/unsupported outputs. Full repository execution and independent
review of this new audit path are pending. This route is internal only;
the installed settings and reports must not implicitly claim it.


### Independent scalar-audit regression calculation

For the declared single-left-censor case the untruncated normalizer is
1/2 by symmetry of the location prior conditional on each eta (the
posterior itself is not reflection symmetric). Given eta, let
v=Var(mu) and s=exp(eta). Integrating the conditional Normal density
gives E_prior[mu F | eta] = -v / sqrt(2*pi*(v+s^2)).
The bivariate Normal orthant identity gives
E_prior[F^2 | eta] = 1/4 + asin(v/(v+s^2))/(2*pi).
Integrating both over the eta prior and normalizing yields E(mu)
=-0.0007803205570087061, E(F)=0.5003129746914993,
direct E(AEP)=0.49968702530850073 and reciprocal expected AEP
=2.001252682882074. An independent local SciPy 1D quadrature and
binary64 cell-range calculation enclosed all four. Using separately
computed actual Python Random Gaussian streams at the declared
40 draws and seeds 51/52/53, all four quantities met the proposed
primary window, whole reference containment, stochastic interval
and replicate checks. This verifies the planned synthetic test
numerically; the repository sampler regression itself still awaits
execution. The test now requires all four conditional passes, and
checks the independent reference values rather than allowing vacuous
success. The earlier large mixed-censor example still requires much
tighter enclosures for practical budgets.

Existing report JSON omits the new unset internal plan field and
explicitly refuses serialization when the experimental controls are
enabled. No new CLI option or silent change to default report content.
