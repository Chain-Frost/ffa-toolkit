# Issue #13 — frozen joint estimated-scale lognormal comparison, increment 2

Refs #13, #1. Workstream F. Stack on the unchanged accepted comparator candidate
#61, head 52ddb7ca5c1df47400f00cad591a8f2c94153688. Do not delay composition of
#61, or alter the production precision controls in #5. This is a separate
synthetic regression, not a new model, native comparison, or engineering
precision audit. No additional dependency or external raw input.

## Frozen case and settings

Use the existing correlated mixed-observation reference case from
[WP06](../validation/lognormal-reference-enclosures.md#joint-reference-enclosures): R=1 m3/s, Y=ln(Q/R), Y|mu,eta
~ N(mu,exp(2 eta)). Prior N(0,P) in the exact free source coordinates
(mu,eta=ln(SD[Y])), P=((0.16,0.02),(0.02,0.0144)). Full untruncated R^2
support; no parameter Jacobian in the supplied source coordinates; a raw SD
density would require a change of variable. The prior is also the explicitly
specified Gaussian proposal, not a fitted optimizer. Calendar-year systematic
observations: 2000 exact Y=-0.4, 2001 exact Y=0.5, 2002 left <=-0.2,
2003 right >0.1, 2004 interval (-0.5,0.5], 2005 missing and 2006 excluded
zero. Use physical flows R*exp(Y), exact densities with 1/Q Jacobians and
the three censor probabilities, no implied exposure from omitted rows.
Likelihood is the product of both raw densities, CDF, SF and interval
probability. Prior density uses all covariance entries.

Both fixed seeds 51 and 87; 3,200 independent proposal draws per seed;
minimum ESS 300, maximum single weight .03. No redraw, seed selection,
tolerance adaptation or removal of nonpasses. Positive mathematical support
for every finite parameter vector; distinguish numerical weight losses from
support rejection. Use the actual ClassifiedLognormalPosterior,
independent_importance_sample, posterior_moments (as returned by the sampler),
quantile_outputs and probability_outputs. The existing moment-domain
assessment should classify upper raw design mean as divergent, not estimate
it from a finite sample. No production changes.

## Estimands and independent integration

Compare both coordinate means, the two variances and cross covariance,
expected F and direct AEP at q=exp(.35), and the design outputs at F=.2 and
F=.99, posterior mass .8 (lower and upper levels .1/.9). For each design
F=p, c=Phi^-1(p), conditional q=exp(mu+c*exp(eta)), compare the quantile at
expected coordinates, posterior median and equal-tail limits, predictive
inverse and base-10 log design mean and SD. Compare the raw mean at p=.2;
withhold it at p=.99. The upper raw mean diverges: on a positive-width bounded
mu strip as eta increases, the likelihood decreases at most exponentially
(one scale factor per exact observation or finite interval); the full
Gaussian density decays as exp(-O(eta^2)), while q grows as
exp(c*exp(eta)) for c>0. Lower raw q<=exp(mu) when c<=0. The log design
moments and coordinate moments are finite: Gaussian tilting absorbs
polynomials and ordinary linear exponentials. The predictive inverse is
well-defined even though an upper raw mean diverges.

For independent reference, whiten the prior eta-first:
eta=.12*v, mu=(.02/.12)*v + sqrt(.16-(.02/.12)^2)*u with independent
standard Normal u,v. Use actual stored prior covariance in arithmetic.
Direct vectorized normal density and stable Normal CDF/SF probability
products; no Toolkit distribution/likelihood/output functions in the
reference. Two tensor Gauss-Legendre refinements: 96 nodes per axis over
[-14,14]^2 and 128 over [-16,16]^2. For the posterior design CDF at log q=t,
split the inner u integration exactly at
u=(t-c*exp(eta)-(.02/.12)*v)/sqrt(.16-(.02/.12)^2);
integrate only the part below the threshold, not a discontinuous grid
indicator. Use bracketed root solving in log flow over [-12,12] with
absolute tolerance 1e-12. Predictive upper inverse uses direct SF.
Cross-check scalar and inverse reference values against a separately
calculated immutable Hermite-outer/split-Legendre-inner reference using
orders 96/192, with the same input law. Previously independently verified
finite lower mean and correlated moments are retained, not replaced.

For this case L<=exp(.24*abs(v)) (constant from the exact-density maxima
and discharge Jacobians <1). On the omitted region, a conservative
envelope 1e6*exp(3*(abs(u)+abs(v))) dominates the likelihood, all admitted
scalar numerators and squared centered influence numerators (reference
centers must have magnitude <100). Indeed |mu|<=.4(|u|+|v|),
|eta|=.12|v|, lower raw q<=exp(mu), log design grows at most linearly
in mu plus |c|exp(.12|v|) with |c|<3. The largest centered moment square
is fourth-order; polynomial factors are dominated by the exponential
envelope. Union bound for omitted standard-Normal mass with this envelope:
8e6 exp(9) SF(radius-3). Check bound divided by Z^2 <5e-8. Reference
agreement within 5e-8*(1+abs(value)); influence agreement within
1e-6*(1+abs(coefficient)). These are numerical refinement/cross-method
screens plus an analytic omitted-tail bound, not certified quadrature
intervals.

## Predeclared sampled criteria

For scalar functional h, coefficient V=E_prior[L^2*(h-E_pi h)^2]/Z^2.
Use absolute tolerance 6 sqrt(V/3200) + 5e-8*(1+abs(reference)).
Compare posterior covariance and log SD via centered second moments
relative to the reference means: add the product of sampled-minus-reference
mean errors to the sample covariance or variance. For inverses evaluate
the independently integrated population probability at the *actual sampled*
inverse; compare to the prescribed level with the analogous probability
influence tolerance at the true inverse. Refuse indeterminate precision
if the tolerance spans a boundary of (0,1). Use conditional-split
integration for design limits and direct SF for the high predictive inverse.
The expected-coordinate quantile must match the independent plug-in at
sampled mu/eta, and lie inside the monotone transform of the rectangular
mean tolerances. No substitution of an output estimand. These are fixed
synthetic numerical regression criteria, not a confidence guarantee or
hydrological uncertainty interval.

Retain the full per-seed receipt, both refinements and cross-reference
values, software versions and exact checkout; verify all planned metrics,
do not suppress failures. Source basis: ARR Book 3 Chapter 2 sections 2.5,
2.6.3.6–7; Kuczera (1999) DOI 10.1029/1999WR900012; ratio estimator
influence derivation in [WP06 precision](../wp06-output-precision.md).
Use focused hosted Python 3.11 and 3.14 qualification, preserve #61's
already accepted full CI and coordinate combined-tree full endpoint
qualification rather than duplicating full suites. No release or merge
authorization is implied.

## Immutable reference-only receipt and reproduction

The frozen specification commit is 46735d76ede7701a8f7f961fdfe7905e9b3a6500.
The separate independent Hermite-outer/Legendre-inner calculation used
CPython 3.13.5, NumPy 2.3.5 and SciPy 1.17.0; no production imports. For
each Hermite v node use the conditional u segment [-radius,radius] or
[-radius,clip(u_threshold,-radius,radius)]; map Legendre nodes to that
interval, multiply by its half-width, standard Normal u density, and
the normalized Hermite weight. Evaluate L and L^2 with both raw-density
Jacobians before independent normalization. For indicator level b and
split squared-likelihood integral I2, the influence coefficient is
((1-b)^2*I2+b^2*(E_prior[L^2]-I2))/Z^2. Smooth inverse and expectation
coefficients follow the scalar formula above.

The full numerical values and influence coefficients are stored in
tests/issue13_joint_reference_v1.json (commit
bd4f35bc247744abf6822874229a064abbd46679). The coarse/refined maximum
absolute difference over all reference values and coefficients was
1.567e-12. The raw normalizer was 0.00675600583336667. This is a
reference-only calculation before actual Toolkit sampling, not a pass
of the new sampler regression. Reproduction:

```console
python -m pytest -q tests/test_issue13_joint_lognormal.py
```

Retain ISSUE13_JOINT_RECEIPT from the execution logs. The full test
file independently recalculates all reference values with its
two Gauss-Legendre refinements and checks the frozen independent
reference before sampling. No sampled tolerance or model was selected
from actual Toolkit results. Full CI on the combined integration tree
remains required; do not merge validation-only workflow branches.
