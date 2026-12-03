# Estimated-scale finite lower raw design means

**Historical certificate investigation — superseded by #104 (2 December 2026).**
The directed reference engine, its versioned settings and certificate ledgers are retired.
The derivations, original acceptance criteria, sources and test receipts below are retained as
scientific evidence, not current installed controls or outstanding certificate development.
Ordinary calculations, genuine moment/support restrictions and independent mathematical
verification remain required. See the [current library-first policy](library-first-numerics.md)
and [delivery matrix](../initial-delivery-matrix.md).

Refs #5. Separate scientific increment on the #65/#68 sequence.
Only explicitly configured estimated-scale systematic lognormal with the
existing supplied full Gaussian prior and normalized ratio envelope is
admitted. No new prior, likelihood, sampling, adaptive or native policy.

Let eta=ln(sigma), R be the positive reference discharge, and
z=Phi^-1(p). For 0<p<=0.5, z<=0 and the per-parameter design flood is
q=R exp(mu + z exp(eta)), with 0<q<=R exp(mu). Exact-observation factors
supply exp(-n eta), absorbed by the existing Gaussian tilt. Remaining
likelihood W is in [0,1], and A=E_base[W]>0. For finite k>0,

    E_pi[q^k] <= R^k exp(k m_mu + k^2 v_mu/2) / A.

Here m_mu and v_mu are the tilted Gaussian marginal location mean and
variance. This uses neither independence of mu and eta nor a bounded
log-SD prior. The admitted bound pi/g<=exp(cap) gives
E_g[(pi/g)^2 q^2] <= exp(cap) E_pi[q^2], sufficient for the existing
scalar SNIS large-sample interval, not a finite-sample guarantee.

The directed grid encloses the complete q integrand, with certified
Normal score for the exact stored p. For the omitted region O,
Cauchy-Schwarz and W<=1 give

    0 <= E_base[W q 1_O]
      <= R exp(m_mu + v_mu) sqrt(P_base(O)).

Use the existing full omitted Gaussian mass bound, not a truncated
posterior; divide by the full positive normalizer interval. Refuse
unresolved positive lower endpoints. Reserve one existing cell integrand
per output and 129 Normal calls per distinct p plus 64 setup/tail terms
per design request, retaining all existing centered-moment reservations.
The actual sampler uses its existing positive raw per-draw quantile,
strict weight/product/interval resolution and whole-reference containment
on each independent replicate. No new sampler or sample replacement.
At p>0.5, the previously derived divergence remains UNDEFINED and no
finite primary or audit mean may substitute.

## Independent numerical checks

Independent tensor Gauss-Legendre integration over original prior
standard Normal coordinates (10 SD on each axis; orders 64,96,128,192)
included exp(-eta) for exact flows and the appropriate censor
probabilities. Values agreed within 1e-15 absolute.

| p | Single left censor, R=2, narrow prior | Correlated mixed exact/three-censor case |
| ---: | ---: | ---: |
| .001 | .0920989886649177 | .05084409295314997 |
| .2 | .8615455485281986 | .4515097088512131 |
| .5 | 1.999415397877335 | 1.0392823266641158 |

See the existing test fixtures for exact models. A separate binary64
cell range and independently sampled Random Gaussian streams with
the predeclared prior proposal predicted complete containment for the
single-censor level-3 extent-6 grid at seeds 51/52/53, N=40,
alpha=.001 and tolerances .1/.25/.5. The fourth upper-mean request
retains its error allocation but is undefined. Reference reservation
46,941 terms, 9,216 cells; one below the term reservation must refuse
before audit draws. These are synthetic numerical checks, not
engineering tolerances. Tests also check mixed correlated prior,
rescaling, omitted region and installed output identity.

The explicit existing estimated_scale reference mode can identify
these additional raw design-mean requests without changing the
settings or report schema; the reference kind carries non-exceedance
p and raw discharge units. Old non-reference workflows remain
unassessed, and no wider inverse/family/rating admission is implied.
Exact-head code review, full Python 3.11 gate and coordinated
platform endpoints remain required before acceptance.
