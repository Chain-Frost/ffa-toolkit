# Issue #63: regional prior contract and family-combination inventory

**Candidate**, based on main `163ca0604cb1473a5cda13c41b93cb4e52712ab4`.
This increment is independently specified, not native Flike qualification. See
[WP05](../wp05-likelihood-priors-rating.md), [lognormal binding](../wp06-lognormal-binding.md),
[estimated scale](../wp06-estimated-scale.md), [estimated shape](../wp06-estimated-shape.md)
and [delivery matrix](../initial-delivery-matrix.md).

## Installed regional lognormal law

Run:

```console
ffa fit --ams docs/examples/bayesian-censored-ams.csv --settings docs/examples/bayesian-regional-settings.json --output regional-fit
```

The schema `ffa-regional-lognormal-bayesian/1` keeps the explicit lognormal
workflow and adds an exact local annual-source SHA-256 and regional prior object.
No previous settings schema changes. Source settings bytes, annual bytes,
their hashes and the effective prior mean/covariance are retained in the report.
The report separately records the original regional prior object. Required prior fields:

| Field | Meaning |
| --- | --- |
| mode | Exactly regional |
| source | Identity/description of supplied regional prior law |
| coordinates | Ordered lognormal.mean_loge_flow, lognormal.loge_sd_loge_flow |
| means, covariance | Full normalized bivariate Gaussian, in source coordinates; symmetric SPD covariance |
| reference_discharge, discharge_unit | Positive physical reference and exact canonical flow unit |
| analysed_gauge, training_gauges | Canonical case-sensitive local ID and complete unique regional training IDs |
| gauge_id_namespace, training_source | Declared shared identifier namespace and training data provenance |
| site_in_regional_estimate | Boolean false required; true or unknown refused |
| overlap_policy | Exactly disjoint_training_gauges_only |

The caller must establish that the prior can be multiplied by the local likelihood
without counting local evidence twice: no local records used in regional fitting,
hyperparameter selection, calibration, or other construction of the supplied law.
The complete training-gauge list must exclude the analysed gauge. Aliases must be
resolved by the caller before constructing this input. Gauge disjointness alone
does not prove the conditional independence of the likelihood and prior. The
policy is an explicit modelling assertion, not a verified external data custody
receipt. The toolkit checks identities and assertions for internal consistency;
it does not fit a regional model or independently authenticate training evidence.
Overlapping or unknown evidence requires a separately specified joint law or
a demonstrably leave-one-gauge-out prior and is rejected in this increment.

Write X=ln(Q/r), mu=E[X], eta=ln(SD[X]). The source prior is a full Gaussian
on (mu_s,eta), including covariance c12. If the model reference is r_t in
the same units, mu_t=mu_s+ln(r_s/r_t); eta and covariance are invariant.
The Jacobian determinant of this translation is one. Evaluating density in
(mu, raw SD) instead would multiply by 1/SD. Reuse the named JointGaussianPrior
density and coordinate machinery. Exact discharge density has the separate
1/Q data Jacobian, but censor probabilities do not. With all discharges
and both references multiplied by c>0 and both declared units changed
consistently, the log-flow coordinates and probabilities are unchanged,
the n exact likelihood terms gain -n ln(c) in log density, and predicted
discharges scale by c. No silent unit conversion; mismatched units are refused.

Propriety, finite coordinate moments and divergence of the raw upper design
mean follow from the identical estimated-scale lognormal posterior law already
admitted for correlated Gaussian priors. If n exact years are included, the
likelihood is bounded by C exp(-n eta), which is integrable against every
full-rank Gaussian. Finite positive data and valid censor intervals have
positive likelihood on an open parameter region. For p>0.5, q_p=r exp(mu+z_p
exp(eta)) and its positive raw moments diverge on a bounded mu strip as eta
increases; finite samples are not evidence of existence. For p<=0.5, raw
positive design moments are bounded by Gaussian location tilts. Expected AEP
and inverse predictive CDF remain defined. Global ESS is not output precision.

The regional schema admits estimated log-SD and classified systematic exact,
left/right/interval censoring with missing/excluded years retained by the
existing binding. No historical/grouped exposure, rating error, zero-threshold
law, native default, fixed-scale regional prior, regional model estimation,
or precision audit is admitted here. Exact consecutive positive Year,AMS records admit the optional
[regional frequency report](../methods/frequency-plots.md#regional-prior-lognormal-and-scale-only-gevlp3-examples).
Classified/censored records remain excluded from this plot route. No implicit
marginalization or conditioning of a larger regional prior.

## Independently calculated reference

The example's prior has source r_s=2, model r_t=1, source mean (-ln(2),0)
and covariance ((0.16,0.024),(0.024,0.0144)); correlation=0.5. Use independent
standard Normal innovations u,v; mu=.4u, eta=.12(.5u+sqrt(.75)v).
Two exact log flows -0.4 and 0.5 and censor thresholds -0.2 (left) and 0.1
(right) give the following unnormalized posterior integrand:

```text
exp(-(u²+v²)/2 - 2eta - ((-.4-mu)² + (.5-mu)²)/(2 exp(2eta)))
  * Phi((-.2-mu)/exp(eta)) * Phi((mu-.1)/exp(eta))
```

Independently evaluated rectangular midpoint grids on [-9,9]², using 161,
321 and 641 points per axis, give the following converged values. This
is a numerical reference, not a certified enclosure. Fixed-seed production
comparisons predeclared in #63 are separate from convergence of these grids.

| Quantity | Reference | Candidate absolute tolerance |
| --- | ---: | ---: |
| Posterior mean mu | -0.0002880384933485 | 0.04 |
| Posterior mean eta | -0.010156406669205 | 0.02 |
| Expected AEP at exp(.35) | 0.363161965604434 | 0.02 |
| Predictive quantile F=.9 | 3.84626757278005 | 0.25 |

These tolerances are synthetic seeded regression criteria, not general
integration-precision or hydrological-uncertainty guarantees. Independent
review and pinned Python endpoint validation are required before acceptance.

## Family × free-coordinate × prior × exposure inventory

Location L denotes raw GEV/Gumbel/GP location or log-flow LN/LP3 mean.
S denotes log-scale or log-SD; H denotes EVT shape (ARR kappa = -xi) or LP3
log-flow skew. Every coordinate not in the free set is an explicit fixed
assumption. The table enumerates nonempty free sets, not an instruction to
improvise priors for every combination. The all-fixed model is probability
evaluation, not parameter inference.

| Family | Supplied independent prior, systematic AMS | Regional systematic AMS | Historical/grouped; shared rating |
| --- | --- | --- | --- |
| LN | L, LS accepted; S-only pending | LS candidate; L and S pending | L admitted bounded routes, other combinations pending #9/#10 |
| Gumbel | LS accepted; L or S pending | Pending | Pending #9/#10 |
| GEV | L, LS, LSH accepted (bounded H where estimated); S, H, LH, SH pending | Pending shared contract acceptance | Pending #9/#10 |
| LP3 | L, LS, LSH accepted (bounded H where estimated); S, H, LH, SH pending | Pending shared contract acceptance | Pending #9/#10 |
| GP annual maxima | S accepted with fixed L/H; LS, SH, LSH owned by #62; L, H, LH at fixed S require separate scope/admission | Pending | Pending #9/#10 |

For every additional row, explicit prior density, shape bounds, support,
positive evidence, moment existence, quantity-specific precision and actual
posterior references are required. All regional + grouped/historical/rating
combinations remain pending. Zero-threshold, unknown-year historical and
unmapped native controls are separate unsupported laws. No POT exposure is
inferred. Precision #5 and graphics #7 are distinct from model admission.

### Prospective GEV/LP3 admissions

First follow-up: fixed L and H, estimated S, one-coordinate Gaussian on S.
For admitted fixed shapes (GEV xi>-1; LP3 |g|<2 excluding the nonzero
near-Normal band), standardized density has finite maximum. The same
C exp(-n eta) bound gives finite evidence; at sufficiently large scale
all finite data bounds are interior and likelihood positive. GEV interior
design quantiles have all positive absolute moments; predictive absolute
moments require h xi<1. LP3 log design moments are finite; raw design
moments diverge exactly when the standardized quantile is positive and
predictive raw positive moments diverge for unbounded Gaussian log-SD.
Use the maintained estimated-scale kernel and its existing support checks,
not a new endpoint approximation. The one-coordinate prior is
explicitly supplied, not silently extracted from a larger prior.

Shape-estimated, fixed-S (LH or H), and fixed-L estimated-S/H (SH) need
a new explicitly normalized reduced-coordinate bounded-logit shape law.
Retain the accepted shape limits, correlations and Jacobians; for H-only,
both location and scale are fixed and one must establish that a nonempty
shape interval has positive likelihood. Do not infer positive evidence
from the three-coordinate proof with an unbounded scale/location.
These are prospective specifications, not delivered bindings.

## Owner decision requested

Existing evidence (WP05, compatibility contract, regional prior and legacy
no-prior entries in method registry) does not identify the effective
native no-prior/default density, parameter bounds, reference coordinates
or treatment of local information. Maintain fail-closed settings. Decide
whether independent, explicitly named alternative prior laws are needed
for initial mathematical delivery, or defer those until settings-matched
native evidence is admitted. No broad Gaussian or implicit flat prior is
substituted.

## FFA3-E reconciliation

Domain changes prepared against `1d09ee1c74463064c0333fd5f21ebaa5035ee290` after #104, #147 and #151.
Reuse the maintained Gaussian geometry (including exact symmetry and
positive-definiteness checks), shared float64 log-ratio translation and
prepared likelihood. The original source law, example bytes, four independent
reference quantities and tolerances are unchanged. Additional checks exercise
nearby large references, a singular covariance and mismatch of the effective
prior with the declared evidence. The shared workflow, source/report custody,
package and installed smoke composition and CPython 3.11 validation
remain to be completed on the coordinated PR tree. The historical independent
scientific review and completed hosted gate are retained; the historical full
Windows installed smoke was stopped, not passed.
The existing paired source/CLI test also verifies the explicit low-discharge
advisory override, exact numerical-report identity and exclusion of censor
bounds from measured-year warnings, without increasing the number of fits.
The owner policy of 3 December 2026 permits any supported CPython 3.11
qualification environment; the required combined hosted gate remains Windows.

### Supplemental development verification (3 December 2026)

The owner authorized available-runtime checks; formal Python 3.11 qualification
is assigned to FFA3-A. Direct Git HTTPS failed DNS resolution, and the connector
could not deliver a complete source archive. Reconstructed 11 exact source
files from authenticated reads, checking every Git blob hash against the
regional/scale-only proposals 83128bf0 and 4e1e009d. The kernel's sole dependency
on the unrecovered lognormal-posterior module in this probe was its verbatim
PosteriorBindingError definition. This is an isolated production numerical
component probe, not a full checkout, binding, sampler or installed CLI test.

Linux CPython 3.13.5, NumPy 2.3.5, SciPy 1.17.0, pytest 9.0.2 (available,
not asserted to match repository pins). Separate local pytest probes passed
22 prior/refusal/translation cases in 0.88 s and 17 likelihood/kernel/reference
cases in 1.68 s. These include the eight scale-only references. Evaluated
production JointGaussianPrior, RegionalPriorEvidence, Lognormal and
PreparedLikelihood on the retained example with a 48-by-48 Gauss-Legendre
quadrature on the independent Normal innovation domain [-9,9]^2, normalized
weights and root solving of the predictive mixture CDF. Against the four
existing frozen targets, errors in mu, eta, AEP and predictive F=.9 discharge
were 5.77e-13, 2.38e-13, 2.04e-12 and 8.31e-12 m3/s respectively (only the
last quantity is a discharge). Density/Jacobian, nearby reference, full
covariance, disjoint membership and refusal probes passed. No targets,
tolerances, repository regression cases or sampler settings changed.

Full binding, advisory/CLI/source snapshots, sampler, repository tests,
static tools and wheel acceptance remain for the composed 3.11 tree. The
probe timings are not installed fit/report timings.
