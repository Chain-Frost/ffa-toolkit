# Posterior return-period inverse precision

**Historical certificate investigation — superseded by #104 (2 December 2026).**
The directed reference engine, its versioned settings and certificate ledgers are retired.
The derivations, original acceptance criteria, sources and test receipts below are retained as
scientific evidence, not current installed controls or outstanding certificate development.
Ordinary calculations, genuine moment/support restrictions and independent mathematical
verification remain required. See the [current library-first policy](library-first-numerics.md)
and [delivery matrix](../initial-delivery-matrix.md).

Refs #5. Separate bounded candidate on #73 exact c7540fc. Preserve
the source PR histories and coordinator integration candidate #70.

## Mathematical law and admission

For fixed physical discharge q>0, let S(q|mu,eta)=Phi((mu-ln(q/R))/sigma)
with sigma=exp(eta)>0 (fixed or estimated). The posterior return period
T=1/S has support (1,infinity). This is distinct from the point
estimand 1/E_pi[S], and we do not admit a raw posterior mean of T.

For finite t>1 the event T<=t is S>=1/t, equivalently

    mu >= ln(q/R) + sigma Phi^-1(1/t).

Its direct survival event T>t is the strict opposite inequality.
For admitted continuous conditional location densities, there is no atom
at any finite t, and every interval of periods above one has positive
posterior mass. The same strict inverse bracket criterion therefore
applies, now in years. No delta-method approximation to the return
period distribution is used.

Use the exact stored binary64 t interpreted as a real number. Directed
arithmetic encloses 1/t and the smaller tail 1/t (t>2) or (t-1)/t
(t<2), without subtracting a rounded near-one number. At t=2 the
Normal score is exactly zero. The bounded Normal inversion uses the
existing 64-step searches, with the upper tail-probability bound
for the lower positive score and lower tail-probability bound for
the upper score, reversing sign for t>2. This is a full score interval,
including very large t and t immediately above one. Unresolved scores
or comparisons refuse.

The fixed-scale reference evaluates two outward location thresholds per
endpoint. CDF(T) is location SF; SF(T) is location CDF; equality has
zero population mass. The independent sample comparator uses the
inclusive CDF and strict survival inequalities even at equality.
The estimated-scale reference bounds the complete threshold on every
tilted Gaussian cell, retaining [0,1] when unresolved, with the existing
full omitted-tail and complementary numerator enclosures. Individual
sampled comparisons must be resolved, not arbitrarily classified.
The existing primary and replicate weighted step ECDF of direct
component reciprocal survival remains the estimator. Saturated,
underflowed, nonfinite and out-of-support values refuse.

Require a complete positive finite primary window strictly above one,
the whole deterministic endpoint enclosure on the required side,
both complete independent replicate intervals containing their
respective references and strictly oriented, and the replicate
estimate inside the primary window. Four one-sided error allocations
per output per audit, no recycling. Probability indicators are bounded;
the established normalized ratio admission suffices for the finite
product second-moment requirement. Conditional/asymptotic precision
remains distinct from posterior hydrological uncertainty.

## Resource and settings policy

Explicit fixed_scale_censored_period_inverse and estimated_scale_period_inverse
routes extend the full inverse route for the matching model. The
older routes do not gain new admissions; retain their report schemas.
Ledger /5 uses separate return_period_reference and
return_period_endpoint_checks fields; periods are in years and the
fixed physical discharge is recorded separately. Keep full reciprocal,
score, probability and attempt evidence, including failures.

Pre-reserve 16 scalar evaluation terms per draw per period inverse.
Initial grid plus one endpoint grid per inverse request. Fixed scale:
four threshold requests and 386 score/setup terms per period pair,
including the complete two-endpoint reference; retain logical
reservations despite partition reuse. Estimated scale: two indicators
and two complementary integrands per cell per pair, plus 386 terms
for the endpoint reference setup and 386 for the retained score and
comparison parameters. Each score reservation uses 129 bounded Normal
calls and 64 setup terms. All terms are reserved before audit sampling;
no refinement, adaptive stopping, or changed seeds.

## Independent frozen verification

Issue #5 comment 7267481672 records the predeclaration. Independent
CPython 3.13.5, NumPy 2.3.5, SciPy 1.17.0 calculations, no Toolkit imports.
Single censor at R=2; fixed sigma=1, mu~N(0,1), prior proposal.
U=Phi(mu) has Beta(1,2) posterior, so at q=2,
H_T(t)=(1-1/t)^2 and SF_T(t)=2/t-1/t^2. Estimated-scale fixture
mu=u/32, eta=v/16 with independent standard Normals and censor
likelihood Phi(-mu/exp(eta)), q=4. Eta Gauss-Hermite orders 64/96/128
and location quadrature split at the exact conditional threshold
(12 standard deviations, epsabs 1e-13). Independent Random.gauss
prior-proposal replays at seeds 51/52/53. Central 80% limits:

| Scale | Side | Population (years) | Primary (years) | Tolerance (years) |
| --- | --- | ---: | ---: | ---: |
| Fixed | lower | 1.4624752955742646 | 1.461173230784279 | .15 |
| Fixed | upper | 19.486832980505127 | 19.99903316677823 | 10 |
| Estimated | lower | 3.7727926671645857 | 3.7991462366388498 | .22 |
| Estimated | upper | 4.502214840792863 | 4.486210380617866 | .25 |

Both alpha=.05, 16 one-sided allocations. Fixed N=1800,
side count/ESS8, ratio ceiling1.2, extent8 level6, aggregate 3072
cells/15162 terms. Estimated N=400, side count/ESS4, ratio ceiling2,
extent6 level3, aggregate 27648 cells/131374 terms. Independent
binary64 cell-range and fixed-seed residual checks predicted both
outputs in each case pass. These are synthetic tolerances only.

Correlated mixed exact/three-censor fixture, q=2; independent eta-first
split-location Gauss-Legendre (64/96/128/192) including all exact
and censor factors gave CDF at t2/4 =
.012549736931297557/.445316111275312; direct SF at t5/100 =
.3660658995394131/.000022975312459378334. Extreme score references
computed independently with mpmath at 400 decimal digits and exact
float inputs; neither mpmath nor those research scripts are runtime
dependencies. Tests check exact reciprocal Fraction containment,
near-one and maximum finite endpoints, strict equality semantics,
invalid/ambiguous/saturated draws, aggregate budget-minus-one refusal,
full replicate containment and installed years/discharge identities.
Actual production execution, review and platform qualification remain
separate from independent numerical references. No native claim.
