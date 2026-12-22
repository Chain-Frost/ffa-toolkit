# GP annual-maxima free-parameter admissions (Refs #62)

## Installed annual-maximum models

All four systematic models estimate scale. These are separate choices with supplied
priors. In the table, m is the lower endpoint and xi is the EVT shape. Export the
files with `ffa examples --output examples` and use each pair with `ffa fit`.

| m | xi | Annual maxima | Settings |
| --- | --- | --- | --- |
| Fixed | Fixed | `bayesian-additional-ams.csv` | `bayesian-gp-settings.json` |
| Estimated, positive | Fixed | `bayesian-fixed-shape-ams.csv` | `bayesian-gp-free-location-settings.json` |
| Fixed | Estimated, bounded | `bayesian-gp-fixed-location-estimated-shape-ams.csv` | `bayesian-gp-fixed-location-estimated-shape-settings.json` |
| Estimated, positive | Estimated, bounded | `bayesian-gp-free-location-estimated-shape-ams.csv` | `bayesian-gp-free-location-estimated-shape-settings.json` |

Check the lower endpoint and, for negative xi, the finite upper endpoint for
each parameter draw. A fixed m permits structural exceedance probabilities at
or below m. A positive estimated m moves with the draw. The [fixed GP
reference](../wp06-additional-family-posterior.md) and the three extensions below
separate interior design quantiles from raw predictive moments. At order h > 0
a fixed shape requires h·xi < 1. The admitted logit-normal shape law requires
h times the upper bound to be at most 1, including equality by the integrability
argument below. The examples retain `not_assessed` numerical precision.
A finite design quantile, successful fit or large effective sample does not certify
the precision of a rare AEP.

The [scientific receipt](https://github.com/Chain-Frost/ffa-toolkit/issues/62#issuecomment-7434508396)
covers likelihood and inverse comparisons. [#163](https://github.com/Chain-Frost/ffa-toolkit/pull/163)
integrated the estimated-shape exact-record plots. This completes the systematic
parameter combinations in #62. Additional graphics (#7), exposure (#9),
rating (#10), precision (#5), new priors (#63) and POT (#29) have their own
requirements. A separate likelihood or report needs its own checks.

## Status and source convention

The independent fixed-shape and bounded estimated-shape GP laws below have passed the applicable
[39-test, two-seed scientific acceptance](https://github.com/Chain-Frost/ffa-toolkit/pull/92#issuecomment-7434505124)
on `4aaabf5d7ae35a1af85b7bb7307f684c1a9c9eae`. The estimated-shape numerical CLI bindings passed
[installed acceptance](https://github.com/Chain-Frost/ffa-toolkit/pull/156#issuecomment-7433875548)
on `9ac6fb9c82b465a5589088059324d0a3adaf7017`. See tracker [#1](https://github.com/Chain-Frost/ffa-toolkit/issues/1)
for current composed-tree review and integration. Native qualification and quantity-specific precision
remain separate. The original proposal base `163ca0604cb1473a5cda13c41b93cb4e52712ab4` includes #83;
existing fixed-location/fixed-shape GP is unchanged. Historical staging and reference notes below
retain their original qualification context; the receipts above supersede their pending statuses.
See [ARR Book 3 v4.2](https://www.arr-software.org/pdfs/ARR_190514_Book3_V4.2.pdf),
Chapter 2, Table 3.2.1 and Eq. 3.2.18. Use EVT xi = -ARR kappa.
For location m, scale s > 0, z = (q-m)/s, the survival is
(1+xi*z)^(-1/xi) inside support, exp(-z) at xi=0. Lower endpoint m;
upper endpoint b=m-s/xi for xi<0. GP here is the distribution of one
annual maximum, not a POT event law or event-rate annualization.
The following prior choices are independent explicit models, not ARR or
native Flike defaults.

## Admission A: positive free location, fixed shape

Free source coordinates lambda=ln(m), eta=ln(s), with both real;
m=exp(lambda)>0, s=exp(eta)>0. Fixed finite xi>-1, either zero or a
normal binary64 value. Require a supplied full-rank, exactly symmetric
joint Gaussian on (lambda, eta). The prior is normalized in source
coordinates. Raw-coordinate density is pi(ln(m),ln(s))/(m*s); no
extra Jacobian is used when evaluating the likelihood and sampling
in log coordinates. The expected-parameter quantile uses exp(E[lambda])
and exp(E[eta]), not E[m] or E[s]. This is a new declared coordinate
choice, not a claim about unknown native source coordinates.

The Gaussian prior proposal has gamma=1. Retain all draws and density
terms; an exterior observation has zero likelihood, not a redraw.
For xi>-1 every interior exact density is at most exp(-eta). The
censor probabilities are at most one. For n exact observations,
L<=exp(-n*eta); all finite positive moments of L under the Gaussian
exist by completing the square. Positive evidence follows by choosing
a positive m smaller than all included exact values and finite positive
censor bounds, and sufficiently large finite s so all relevant values
are strictly below b if xi<0. This open set has positive prior mass.
This proves propriety even with tied observations and censor-only
records; it does not prove numerical integration adequacy.

At fixed p in (0,1), Q_p=m+s*c_p(xi), where
c_p=expm1(-xi*log(1-p))/xi or -log(1-p) at xi=0.
All positive polynomial moments of Q_p are finite under the posterior:
use the likelihood envelope and the Gaussian exponential moments.
Since log(Q_p) is bounded below by lambda and above by
log(2)+max(lambda,eta+log(c_p)), all its absolute polynomial moments
are finite too. A positive raw predictive moment of order h exists
iff h*xi<1. For xi<=0 this holds for all positive h. For xi>0 and
h*xi>=1, the conditional GP moment is infinite at every admissible
parameter value, hence the predictive mixture moment is infinite
by Tonelli. This does not imply divergent fixed-p design quantile
moments or an infinite interior predictive quantile.

For a positive unit change c, shift both prior means by ln(c),
leave covariance and shape unchanged and multiply data/queries by c.
The likelihood changes by c^(-n), evidence by the same factor,
normalized weights and probabilities are invariant, and all discharge
quantiles scale by c. Log10 design means shift by log10(c) and
their SDs are invariant.

The checked kernel encloses both exponential transforms using the
existing Decimal/rational machinery. A lower or upper support decision
must be resolved; ambiguity, unrepresentable interior coordinates and
inverse failures stop execution. At exact lower equality the existing
GP density convention is retained (the boundary is a posterior-null
set). Positive likelihood weights rounded to zero and unresolved
coordinate variance are refused. Global ESS/weight controls do not
admit quantity-specific precision (#5).

## Moving upper endpoint and ties

For xi=-k, k>1, the conditional density is proportional to
(b-q)^(1/k-1) at the upper endpoint. With r tied largest exact
observations q_max, and on a compact strip of the remaining parameters
where other likelihood factors and prior density are positive,
the endpoint-normal integral is proportional to the integral of
d^[r*(1/k-1)] as d=b-q_max decreases to zero. For r>=2, it diverges
when k>=r/(r-1); equality is logarithmic divergence. Even a proper
posterior may have an infinite second importance-weight moment
when 2*r*(1/k-1)<=-1 for a locally positive finite proposal.
For r=1 and finite k the first exponent is >-1, which alone does
not establish global propriety. Censor contributions vanishing at
the endpoint can alter the exponent; no blanket claim is made for
those records. At xi=-1 the conditional density is uniform on the
support, not singular, but the existing domain restriction excludes it.
Concentration near either support boundary can occur for proper
models and must be assessed numerically, not confused with divergence.

## Admissions B and C: separate internal candidates

B: fixed m>=0, estimate eta and a bounded shape xi. Choose explicitly
a finite open interval (a,b) with -1<a<b and a proper supplied joint
Gaussian in (eta,t), with t=log((xi-a)/(b-xi)).
C: estimate positive m, s and bounded xi, using a proper supplied
joint Gaussian in (lambda,eta,t). Both bounds and full correlation
are explicit; no inferred default or silent clipping. Transform
xi=a+(b-a)*logistic(t), with derivative
J=(xi-a)*(b-xi)/(b-a). In physical shape/source-log coordinates the
density is Gaussian(eta,t)/J (and include lambda for C). If sampling
in latent coordinates the Jacobian cancels between target/proposal;
if reporting physical shape as a source coordinate, use the
transformed density and physical-shape posterior mean explicitly.
Raw m,s densities add 1/m and 1/s where appropriate.
The candidates use physical EVT shape in the source/reporting vector, consistent with existing bounded-shape GEV and LP3. The density is therefore the transformed logit-Normal density including the Jacobian, and the expected-parameter estimand uses the weighted physical shape mean. These choices still require independent review.

For B the fixed endpoint must lie strictly below all exact data
and upper censor bounds, as in the accepted fixed GP. For C the
open positive-evidence construction from A applies. For both,
L<=exp(-n*eta) uniformly over xi in (a,b), so propriety and positive
weight moments follow. Finite fixed-p design and log-design moments
follow from bounded positive c_p(xi) on the closed finite shape
interval and Gaussian exponential moments. For predictive raw moment
order h, if b>1/h the open divergent-shape subset has positive
posterior mass, so the mixture moment diverges. If b<1/h a uniform
conditional moment bound follows from monotonicity in xi. At
b=1/h the conditional moment grows at most as a constant/(b-xi)
near b (from the GP beta-integral moment); its expectation is finite
under the proposed logit-Normal transform, since 1/(b-xi) is
(1+exp(t))/(b-a), absorbed by the Gaussian tilt. This equality case
requires independent numerical/analytic review and is not an output
admission. The two estimated-shape configurations need separately
reviewed shape transform, density, support and inverse references.

## Qualification

Source classifications, censor semantics, missing/excluded years and
hashes are retained. No historical/grouped exposure, rating errors,
zero-mixture, no-prior/default law, native equivalence, precision
extension or publication is admitted. #13 owns independent comparator
review; #5 owns precision admission; #7 owns exact-record graphics.


### Independent reference execution

Independent Python/NumPy 2.3.5 scalar-law quadrature executed outside
the production package. Independent standard-Normal axes with
log-location mean ln(2.8), log-scale mean ln(2), marginal SD .16,
zero correlation; 2-SD panels split at all moving lower and upper
support transitions. Refinements: radius 10/order 24 and radius
12/order 32. Tied exact and censored inputs reuse the synthetic
additional-family example. The exact example has 3.2, 3.2, 3.5.

| Record | EVT xi | Evidence | Expected AEP at q=4 | Six reference SEs (1600 draws) |
| --- | ---: | ---: | ---: | ---: |
| Classified | -.2 | .026442787586154592 | .4804374976902158 | .016922786846634383 |
| Classified | 0 | .0219748076354864 | .511236932964021 | .015185781379382424 |
| Classified | .2 | .018566333562803593 | .5372555239087704 | .013843891280188175 |
| Exact | -.2 | .051678149430071735 | .5069156844499497 | .01727640825735458 |
| Exact | 0 | .045146851431032094 | .5357229012668573 | .015665010145564588 |
| Exact | .2 | .039920055006455665 | .5600659841214857 | .014410105872649872 |

The two refinements agree to approximately binary64 rounding for
these values. The test recomputes independent quadrature and compares
actual production posterior evidence, log-coordinate means, raw design
mean and AEP, plus probability-space checks at the posterior median,
equal-tail and predictive quantile endpoints. It splits the integration
at each moving design-indicator boundary. No comparison is made to
native Flike. The installed exact-only smoke uses the outward-rounded
six-SE AEP tolerance 0.014411. Actual source/installed qualification
must be recorded from the candidate CI; the independently executed
oracle does not establish production execution.


### Estimated-shape reference execution and candidate scope

The stacked internal candidates use the existing transformed-Normal
proposal and sampler with the same full-rank lower-factor convention as
the accepted shape bindings. The fixed-location and joint GP models have
separate types, ordered source coordinates, validation and provenance
method versions. No CLI or report admission for these two candidates is
implied. The shape-prior and executor generalization must preserve
all existing GEV and LP3 results and gates.

Independent Python 3.13.5 / NumPy 2.3.5 quadrature was executed outside
the package for the same classified synthetic record as admission A.
Fixed-location model B uses m=2 and independent eta~N(ln(2), .16^2)
and t~N(0,.8^2); C additionally has lambda~N(ln(2.8),.16^2).
Both use open shape bounds (-.4,.4), xi=.4*tanh(t/2).
Quadrature in independent Normal axes uses 2-SD panels and splits
location at observations/query and scale at the moving upper endpoints.
Refinements used radius/order (10,20) and (12,28). The production
regression recomputes the independent integral, also splitting scale at
each reported design quantile and evaluating direct predictive survival.
The independent reference and six-SE thresholds are not precision claims.

| Quantity | B | C |
| --- | ---: | ---: |
| Evidence | .010831866167189638 | .022237924946578003 |
| Mean log location | fixed | 1.0007272630580015 |
| Mean log scale | .66069522629227573 | .62089724643628608 |
| Mean EVT xi | -.029364945623840809 | -.017595876841992906 |
| Expected AEP at q=4 | .34877324319877911 | .50752864990303537 |
| Mean Q(.9) | 6.4407143454184279 | 7.0620042585990586 |
| Mean log10 Q(.9) | .80372118663006342 | .84445035004817504 |
| Evidence six SEs (1600 draws) | .00048602228658343246 | .0027791616410890682 |
| AEP six SEs (1600 draws) | .010298577908760358 | .016429312422584608 |

Largest absolute refinement differences across evidence and means
were 4.44e-16 (B) and 5.33e-15 (C). The full predictive moment
boundary equality is classified analytically in the candidate; numerical
regression includes exact-bound and immediately-above-bound tests.
Production candidate tests, CI and independent comparator review remain
required before either admission can be accepted.

## FFA3-F rebind staging

The current main reference is `1d09ee1c74463064c0333fd5f21ebaa5035ee290`, including #104, #147 and #151.
The free-location kernel now uses the accepted fixed GP standardized interface
and retains the original log-location and log-scale for the exceptional lower
support, negative-shape endpoint, and subnormal paths. Ordinary coordinates
use float64 with a practical cancellation screen; no universal error bound is
claimed. The fixed GP implementation is unchanged from the current main
reference. The additional-family binding uses the current prepared likelihood
interface. Original independent targets, draw counts and acceptance tolerances
are unchanged; the comparator checks seed 87 in routine mode and both 51/87 in
full qualification. New tests cover original-coordinate tails and subnormal
and overflow decisions.

This is a core-only staging commit on the existing PR branch, not a synchronized
or qualified candidate. FFA3-A owns reconciliation of the old shared
workflow/report/registry/package/smoke changes and the current main base.
Windows CPython 3.11 checks, full applicable comparators, installed outputs,
runtime measurements and independent exact-head review remain pending. Do not
run historical platform CI or interpret the old science receipt as new acceptance.

The focused endpoint ledger uses a tied exact pair and left-, right- and
interval-censored observations near the moving upper endpoint, with an
independent defining-law reference evaluated from the stored source
coordinates. The installed source-level report test also checks the explicit
#151 advisory on the two retained tied observations for both input formats.
These checks are added but not yet executed.

### Internal bounded-shape rebind

The child retains its original separate GP model laws and reference integrals.
The shared bounded-shape prior now accepts the two or three explicitly named
GP dimensions using the same normalized float64 triangular solve, practical
conditional-logit screen, log-Jacobian, and per-fit inversion cache as the
current GEV/LP3 bindings. The original shape bounds, correlations, proposal
scaling and moment-existence conditions remain. The inherited likelihood
uses the prepared observation plan. The existing tests retain their targets
and six-SE criteria; full mode checks both seeds 51 and 87, routine mode 87.
A correlated nonunit-gamma check additionally tests prior/proposal ratios.
No installed estimated-shape route is added. Exact synchronized Windows
acceptance and review remain pending; this is not a qualification receipt.
