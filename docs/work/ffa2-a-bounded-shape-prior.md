# FFA2-A2 — bounded-shape prior (Refs #5, #8)

Base: `0dc2019cb76afe60fa0383a36201f08e00df08dc` (merged #104). Independently reviewable
from coordinate-only PR #144.

The correlated factor B remains the declared lower triangular source
factor. With s strictly between a and b, form z=log((s-a)/(b-s))
using the stable log-ratio helper, then solve B u=(mu,eta,z)-m with
SciPy triangular linear algebra after dividing each row by its norm.
The physical-coordinate Jacobian is still
det(B) (s-a)(b-s)/(b-a). Proposal covariance is still gamma^2 I
in innovation coordinates. The RNG, sampler, physical forward
transform, inverse probability, moments and estimands are unchanged.

The row-normalized factor condition must be less than 1e4, consistent
with the 1e8 correlation-condition cap of shared Gaussian geometry.
A conditional-logit spacing check refuses when the larger of the
relative spacing of either endpoint distance, logit spacing or
conditional-center contribution spacing exceeds 1e-6 of the
conditional SD. These are practical binary64 domain checks rather
than rigorous certificates. Extreme ill-conditioned factors or logit
inputs are refused, not rescued with escalating arithmetic.

The historical near-degenerate witness (bounds 0 and 1, shape .75,
center binary64 log(3), conditional SD 1e-16) had frozen 110-digit
density 35.34708015423365. Float64 cannot resolve that conditional
innovation accurately; both inversion and density now explicitly
refuse. The correlated physical density/Jacobian, normalization,
prior/proposal density ratio and all independent comparator criteria
remain intact. A new correlated near-singular factor refusal exercises
the condition screen.

A one-entry per-fit cache shares the recovered innovations of the
exact stored physical tuple across draw validation and the two
densities. It does not substitute the initial latent random draws,
alter the RNG stream, or persist between fits.

FFA2-B #147 head `332ce1b686568f512a68a6d7a7bfb7e44d495a83` synchronized by a
real two-parent commit, then A-owned shape hook uses the inherited
prepared_likelihood.log_value(self.kernel(values)). No B file edited;
PR #148 targets #147's branch for a scoped diff. Combined acceptance
remains pending the applicable tests, review and exact integrated tree.

Pending Windows CPython 3.11 routine gate, full applicable independent
two-seed scientific comparators, installed paired GEV/LP3 comparisons,
and independent review. No timing, native equivalence or merge claim.
