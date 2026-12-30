# Sampling errors for systematic fixed-shape families and classified lognormal exposure

[Issue #5](https://github.com/Chain-Frost/ffa-toolkit/issues/5) owns the
[optional single-run standard errors](../wp08-bayesian-cli.md#single-run-monte-carlo-standard-errors).
The two quantities are expected AEP at an input flow and the inverse posterior
predictive CDF at an input probability. Standard errors are computed from the
original sample and weights in probability units and discharge units,
respectively. The option applies to the supplied Gaussian priors and the
specified fixed-shape systematic or lognormal classified exposure settings.

## Sufficient condition

Write the free log-scale coordinate as eta, with eta constant when scale is
fixed. For each admitted fixed shape, the standardized GEV or LP3 density is
bounded. This follows from EVT shape greater than −1 for GEV and gamma shape
greater than one for nonzero LP3 skew. The Gaussian density for zero LP3 skew
and lognormal log flow is also bounded. Every exact observation therefore
contributes at most a constant times exp(−eta). The log-flow Jacobian at a
fixed observed discharge is constant as a function of the parameters. The
same bound applies to dated historical densities. Censor and count factors
contribute only probabilities and fixed multiplicities. The likelihood is
bounded by a constant times exp(−k eta), where k counts exact densities.

Let C be the prior covariance and B the actual proposal covariance.
The squared prior density divided by the proposal density has a quadratic
term with precision `2 inverse(C) - inverse(B)`. If it is positive definite,
the likelihood bound leaves a Gaussian integral with an added linear term.
The prior and proposal means affect that linear term. The code checks the
equivalent condition that the smallest generalized eigenvalue of `(B, C)`
exceeds one half with numerical separation. This is sufficient for the
normalized ratio's variance because probability integrands are bounded.
The prior-only envelope for classified lognormal does not require treating
dated or grouped observations as exact systematic peaks.

At an interior predictive root with positive mixture density, implicit
differentiation divides the probability error by that density. The admitted
conditional densities are continuous across moving support ends and have the
same exp(−eta) bound on compact discharge neighborhoods. For log laws the
neighborhood must stay positive. Integration over the Gaussian prior with the
likelihood bound justifies differentiating the population mixture there.
The estimate uses resolved contributions on both sides, a resolved numerical
root and a finite positive standard error. The admitted lognormal likelihoods
are mathematically positive on all draws, so a zero numerical weight prevents
assessment. Fixed-shape families may have genuine zero likelihoods outside
support. The guard provides no claim of
finite-budget coverage or tail mass capture.

## Independent checks

Run `python -m pytest -q tests/test_family_mcse_workflows.py`.
The tests reconstruct proposal draws from the declared Gaussian or the
reported curvature proposal. They evaluate fixed-shape GEV and integer-shape
gamma likelihoods directly and use univariate Normal densities for the
classified lognormal. The classified example uses four systematic peaks, one
dated historical peak and five threshold counts. The fixed and estimated
lognormal checks use 512 and 1,024 draws, respectively, with the example's
seed and weight gates. The test compares both
error formulas independently and checks reported values, parameters and
sampling diagnostics against the same run without the option. A separate
case exercises refusal at the Gaussian-envelope boundary.

The checks establish the computation on the sampled draws. They do not
calibrate frequentist coverage, assign tolerances, qualify native Flike
compatibility or extend precision to design-flow means or intervals.
