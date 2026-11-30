# Issue #13 — bounded estimated-shape inverse comparison

Refs #13, #1. Workstream F, separate test-only increment on #70 exact
8ab8d2eb6fa76eb37b954c5b23f895387a12c08b. Preserve #61/#71/#74 and the
combined candidate. No new production method, external data, dependency,
precision admission, or native equivalence.

## Frozen case, proposal and output definitions

Use the existing original WP06 synthetic bounded-shape cases
(`tests/test_wp06_shape_reference.py`, `tests/family_posterior_cases.py`):
GEV EVT xi in (-.35,.35), positive LP3 skew (.55,1.25), and negative
LP3 skew (-1.25,-.55). Location/prior center is 3 for GEV, 0 for LP3;
eta and logit centers are 0. Prior in latent (mu,eta,z) coordinates,
lower factor ((.25,0,0),(.08,.14,0),(.20,-.15,.60)).
Shape = a+(b-a) logistic(z); raw scale/SD exp(eta). The actual sampler
uses physical shape, prior and proposal both include the same
scaled-logit density Jacobian; gamma=1, so the independent weight is
the raw annual likelihood. LP3 reference R=2. No change of source model.

Offsets .2 (two tied exact years), .8 (left censor), -.2 (right),
(-.3,1.1] (interval), missing and excluded zero. Raw flows are 3+offset
for GEV and 2 exp(offset) for LP3. Fixed probability query offset 1.
No contribution from omitted rows. Raw density includes scale factor,
plus 1/Q for LP3. Support is strict at each exact density and censor
mass must be positive: positive shape lower endpoint must be below
the exact value, left upper bound and interval upper bound; negative
shape upper endpoint must exceed the exact value, right lower bound
and interval lower bound. The GEV endpoint is mu-scale/xi; LP3 log
endpoint mu-2*scale/g. Use no finite surrogate for failed or zero
mathematical likelihoods.

Run actual execute_shape_posterior with both seeds 51/87, 1600 draws
per seed, ESS>=300, max weight .03, gamma=1, no retries. Retain every
case, refusal and stream. Design F=.9 and central posterior mass .8.
Compare evidence, 3 physical-coordinate means, 6 centered covariance
entries, expected F and direct AEP, at-expected-parameter quantile,
posterior design median and .1/.9 limits, and the predictive inverse.
GEV raw design mean finite, real log10 design moments undefined.
LP3 upper raw design mean divergent; log10 design mean and variance
finite. Additionally compare the finite LP3 F=.1 raw posterior mean
using actual component PPFs and actual weights, separately checking
the model's moment-domain decisions. This is not an installed adapter
or a family-specific precision certificate. Existing installed
identity tests remain part of combined CI.

## Independent numerical references

Original latent Gaussian: factor B, covariance BB'. Reorder to
(eta,z,mu), factor the reordered covariance, condition mu on the first
two innovations. Independent prior-normal integration uses probabilist
Gauss-Hermite nodes for eta/logit axes and Gauss-Legendre on conditional
location innovation w, extents [-14,14]/[-16,16]. Coarse 32 outer
nodes/64 inner, refined 56 outer/96 inner. No Toolkit kernel, prior
density, likelihood or sampler in the oracle. Direct EVT GEV and
reflected-Gamma formulas, stable CDF/SF and raw density Jacobians.
For each p conditional standardized design k_p(s), threshold in
location for Q<=q is q-scale*k (GEV) or log(q/2)-scale*k (LP3).
Integrate the inner coordinate only up to the conditional threshold
with a split interval. For inverse influence coefficients integrate
L^2 on this segment and its complement; do not use a discontinuous
tensor-node indicator. Predictive inverse uses direct averaged SF.
Bracket roots in raw q or log(q/2) using Brent xtol 1e-10.

Compare both refinements and the existing independently integrated
original-coordinate WP06 scalar evidence/means/covariance/AEP reference
(56 Hermite nodes per axis). Require 3e-7*(1+abs(ref)) absolute value
agreement and 1% relative influence coefficient agreement for the
two refinements; all positive coefficients must be finite. Use
independent reference-only execution and retain refined numeric
receipts before actual sampling. Conditional-location omitted region
bounded analytically: two exact densities imply L^2<=exp(-4 eta)
(the standardized maxima <1 on these intervals; LP3 raw exact Q>1).
For the admitted polynomial and ordinary-exponential scores with
centers <1000, a conservative envelope 1e8 exp(3 sum |innovation|)
dominates the first/squared influence numerators; k_p bounded (<10
at .1/.9). Gaussian integration and union over the two w tails
give 8e8 exp(13.5) SF(radius-3), require /Z^2<5e-8. Outer Hermite
quadrature covers the full Gaussian with numerical, not certified,
refinement checks. If the oracle is underresolved, record it and
refine before sampling without altering the case or criteria.

For scalar h, influence coefficient E_prior[L^2(h-E_pi h)^2]/Z^2;
evidence coefficient E_prior[L^2]-Z^2. Screen actual results with
6 sqrt(V/1600)+3e-7*(1+abs(reference)). Compare covariance and log
variance after recentering actual sample estimates at reference means.
For inverse q compare population CDF (design) or SF (predictive)
at the actual sampled inverse to the prescribed level; use the
indicator or probability influence coefficient at the true inverse
and the analogous probability tolerance. Refuse indeterminate if
tolerance spans (0,1) boundary. At-expected-parameter quantity
must match independent physical plug-in at the sampled means;
coordinate mean checks separately bound those means. No replacement
of design or predictive outputs. Numerical and support refusals
separate from mismatch; retain available partial stream evidence.
These are finite synthetic numerical screens, not uncertainty
intervals or general precision certification.

Validation: focused hosted Python 3.11 quality/test, then Python 3.14
same exact source tree. Avoid duplicate combined full suite; coordinator
owns combined full quality/build/installed/platform gate. No merge
authorization. Existing archived-result provenance gaps remain open.
