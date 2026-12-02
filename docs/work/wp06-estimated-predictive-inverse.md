# Estimated-scale predictive inverse precision

**Historical certificate investigation — superseded by #104 (2 December 2026).**
The directed reference engine, its versioned settings and certificate ledgers are retired.
The derivations, original acceptance criteria, sources and test receipts below are retained as
scientific evidence, not current installed controls or outstanding certificate development.
Ordinary calculations, genuine moment/support restrictions and independent mathematical
verification remain required. See the [current library-first policy](library-first-numerics.md)
and [delivery matrix](../initial-delivery-matrix.md).

Refs #5. Separate candidate stacked on #69 at 9cff7a2. Preserve all
previously accepted source heads. Native comparison is deferred separately
under the owner decision in #1.

## Scope and mathematical criteria

In the existing explicitly bound estimated-scale lognormal posterior,
Y=ln(Q/R) | mu,eta is Normal(mu, exp(eta)^2). For finite positive q,
H(q)=E_pi[Phi((ln(q/R)-mu)/exp(eta))] is strictly increasing and continuous,
with limits zero and one at the support ends. Each component has this
property; bounded convergence justifies the mixture limits and
continuity. The unique predictive inverse therefore lies in a primary
positive discharge window [L,U] if H(L)<b<H(U). For b>.5 evaluate
K(q)=E_pi[Phi((mu-ln(q/R))/exp(eta))] directly and require
K(L)>1-b>K(U), not a near-one averaged CDF subtraction.

Use the existing tilted full Gaussian reference, bounded likelihood,
positive normalizer, omitted-region bounds and normalized ratio
admission. Both probability integrands are bounded by one; the bounded
normalized ratio suffices for finite product second moments. No normal
approximation to the population predictive distribution is used.
The deterministic interval must lie strictly on the required side of
the level at each endpoint. Each independent replicate must enclose
the ENTIRE corresponding deterministic interval, have both stochastic
endpoint intervals strictly oriented, and give an estimate in [L,U].
Four one-sided allocation slots per audit per predictive inverse are
required. Unresolved probabilities, zero/underflow contributions,
insufficient side resolution, incomplete/failed streams and resource
refusals cannot pass. Conditional/asymptotic numerical precision is
not a hydrological uncertainty interval.

The explicit route requires the existing free log-SD systematic
lognormal binding and controls. It admits predictive quantiles ONLY
as a new inverse type. The existing scalar/transform/lower-mean routes
remain unchanged; design and return-period inverses stay unadmitted,
and divergent upper raw means stay undefined.

## Declared resource work

Let M=(2 extent 2^level)^2, A=sqrt(M), E/C exact/censor counts, S initial
scalar requests, B number of their complementary integrands, D the
existing certified design transform work, and P number of predictive
inverse requests. The exact conservative reservation is

    cells = M(1+P)
    terms = M((1+P)(1+E+C)+S+B+4P)
            +(1+P)(2A+E+2C+64)+8(S+2P)+D.

No endpoint needs to be known to reserve these terms; the complete
aggregate is checked before any audit sampling. The initial normalizer
can be evaluated with no scalar requests when P>0. Each endpoint pair
uses the same full reference calculation and complement tightening.
No grid refinement, increased draw budget, adaptive stopping or global
cache occurs. The installed workflow's separately reserved report
sample may still produce unassessed estimates when audit admission
is refused. All attempt records and source identities are retained.
Reference ledger /3 distinguishes the new opt-in route; /1 and /2
retain their existing serialization when the new mode is disabled.

## Predeclared synthetic tests and independent numerical evidence

See issue #5 comments 7265764346 and 7265766993. Independent Python
3.13/SciPy Gauss-Hermite (orders 64,96,128) over the full original
Gaussian prior with no Toolkit imports: single left-censor R=2,
mu=u/32, eta=v/16, L=Phi(-mu/exp(eta)). Normalize weighted
conditional CDF/SF directly. The following are numerical crosschecks,
not rigorous reference enclosures.

| F | Independent population inverse | Independent primary seed 51 |
| ---: | ---: | ---: |
| .1 | .5535351784990095 | .5619874508380731 |
| .999 | 46.310957013289396 | 46.41005196960327 |

Prior proposal, 40 draws per stream, seeds 51/52/53, alpha=.001,
minimum side count and ESS=2, log ratio ceiling=2. Absolute synthetic
tolerances .15 and 12 respectively. Unsupported design median and
undefined upper mean at F=.9 retain their two allocation slots each;
24 one-sided bounds across the two audit streams. Extent6 level2:
6912 cells and 32774 terms, comprising 4770 initial terms and two
14002 endpoint grids. Budget-minus-one refusal is tested. Independently
replayed endpoint probabilities and intervals predicted both passes.

A correlated mixed exact/censor case (existing test fixture) checked
full original-prior Gauss-Hermite orders 64/96/128/192, including both
exact densities and all three censor factors. Direct expected CDF at
q=.2/.5 is .05886303835176779/.2530213632534273; direct expected SF at
q=15/50 is .005881582098064003/.00024224856168963385. The independently
computed predictive inverse at F=.999 is 30.039702404247013. The
directed reference tests cover complete endpoint evidence; these
numeric values do not substitute for the directed intervals.

No universal engineering tolerances, wall-time or general model
admission inferred. Full CI, exact-head review and independent
scientific disposition required. The remaining estimated-scale design
and return-period inverse scopes require separate derivation and
acceptance.
