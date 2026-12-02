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

## Actual reference-only receipt

The original specification was frozen at
8bcb5a29c605b5e12d3193f31c64a98fe42944dc before calculation.
[Hosted reference-only run 46344397981](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46344397981/job/141603206956)
checked out exact source eb40057bcbfaab1d35403b8485725c3e8a909cc3,
tree b87962cc00c744e851d6b839a3e88c5173e40a31. Pinned Ruff/format/strict
Pyright passed; all three independent references passed refinement
and the existing original-coordinate scalar crosscheck. CPython
3.11.18, NumPy 2.4.6, SciPy 1.16.3. The earlier reference job stopped
on a formatter diagnostic before calculation; no scientific change.

| Case | Raw normalizer | Max absolute refinement difference | Max relative influence difference |
| --- | ---: | ---: | ---: |
| GEV | .026623014878148443 | 2.030e-6 | 8.232e-6 |
| LP3 positive | .003840262404186396 | 6.819e-8 | 3.403e-8 |
| LP3 negative | .008066158677271756 | 7.009e-8 | 2.575e-7 |

All differences satisfy the predeclared absolute-plus-relative value
criteria and 1% influence refinement criterion. The largest coarse
conditional-axis normalized omitted-tail bound is 7.561e-9.
The full 58 reference values and coefficients, including both
refinements, are retained in tests/issue13_shape_reference_v1.json
(commit cf9e15b68323c9c82abec655219dc725a2f18c82). The reference-only
step does not call the Toolkit sampler; the existing independent
scalar comparison is a crosscheck, not a substitute for this new
inverse computation.

## Routine regression versus reference requalification (2 December 2026)

Full Windows run [46799819786](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46799819786)
on the integrated library-first repair passed 1,364 tests with zero
deselections. The positive/negative LP3 cases took 75.70/51.81 seconds
and GEV 15.72 seconds. The repeated coarse/refined root integrations
reconstructed independent answers already frozen and independently
verified in the reference-only receipt above. This is test oracle
generation, not installed engineering fit/report runtime.

Retain all three cases, both seeds, 1,600 draws, ESS and support gates,
moment-existence rules, all 58 scalar and inverse reference targets,
influence coefficients and the original comparison formula. Routine
tests load the immutable refined targets and coefficients from the
existing JSON receipt. Construct one fresh independent refined grid
per case, verify its evidence and evidence influence against the
frozen targets, retain the original omitted-tail guard, and evaluate
the population design CDF and predictive SF at each actual sampled
inverse exactly as before. The original-coordinate WP06 scalar and
density-integration tests remain unchanged. Do not substitute sample
discharge differences for probability-space comparisons. No frozen
reference values, scientific tolerances, production code, dependencies,
test exclusions or CI workflows are changed.

Run the ordinary regression:

```console
python -m pytest -q tests/test_issue13_bounded_shape.py --durations=3
```

Reconstruct and requalify the frozen independent references explicitly
when the mathematical reference, case or relevant numerical library
changes, or when investigating a discrepancy:

```console
python -m tests.test_issue13_bounded_shape
```

The reference-only command executes the original coarse/refined root
integrations, original-coordinate crosscheck and frozen-value/variance
checks, and prints `ISSUE13_SHAPE_REFERENCE_VERIFIED` receipts without
writing the fixture or invoking production sampling. Routine
`ISSUE13_SHAPE_RECEIPT` records identify the frozen reference source and
live probability evaluations separately, including elapsed setup and
sampling/comparison time. Do not claim a fresh reference reconstruction
from a routine pass. The combined Windows quality check on the owning
PR measures actual test durations; no separate validation PR is needed.
