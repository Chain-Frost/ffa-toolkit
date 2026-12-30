# Issue #63: regional prior contract and family-combination inventory

The original joint prior work began at `163ca0604cb1473a5cda13c41b93cb4e52712ab4`.
The fixed-scale extension starts from `a21e00e2860e15e7491868e3068fe70b3e0271d8`.
Both laws are independently specified. Native Flike qualification remains separate. See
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
| coordinates | `lognormal.mean_loge_flow` alone for known log-SD. Append `lognormal.loge_sd_loge_flow` for estimated log-SD. |
| means, covariance | Full Gaussian in the specified coordinates. Supply one mean and a positive 1 by 1 covariance for fixed scale, or two means and a symmetric positive definite 2 by 2 covariance for estimated scale. |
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

Write X=ln(Q/r), mu=E[X], eta=ln(SD[X]). With estimated scale the source prior is a full Gaussian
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

The systematic schema admits fixed or estimated log-SD with classified systematic exact,
left/right/interval censoring with missing/excluded years retained by the
existing binding. Historical/grouped exposure requires the separate classified
schema below. Both exclude rating error, zero-threshold laws, native defaults,
regional model estimation and precision audits. Exact consecutive positive Year,AMS records admit the optional
[regional frequency report](../methods/frequency-plots.md#regional-prior-lognormal-and-scale-only-gevlp3-examples).
Classified/censored records remain excluded from this plot route. No implicit
marginalization or conditioning of a larger regional prior.

## Fixed scale with a location-only regional prior

Use the same exact peaks as the joint regional example. Supply a separate
location-only law and identify its training cohort. Choose one regional prior per fit.

```console
ffa fit --ams docs/examples/bayesian-regional-exact-ams.csv --settings docs/examples/bayesian-regional-fixed-settings.json --output fixed-regional --frequency-report
```

Here `fixed_log_sd` is eta = ln(s), where s = SD[ln(Q/r)]. The example sets
s = 0.5, hence eta = ln(0.5). The regional law directly specifies a Normal
density on mu_s with mean m_s and variance v. It must be appropriate for the
stated fixed scale. The toolkit never extracts a marginal or conditional law
from a bivariate regional covariance. The location translation above has unit
Jacobian, so m = m_s + ln(r_s/r_t) and v stays fixed. There is no prior
density on scale. This uses the prior and likelihood principles in ARR Book 3,
sections 2.6.3.5 and 3.9, and the [known-scale model](../wp06-lognormal-binding.md).

For n positive exact peaks let x_i = ln(q_i/r_t). Completing the square gives
a Normal posterior with variance V = 1/(1/v + n/s²) and mean
M = V (m/v + sum(x_i)/s²). The predictive log flow has mean M and
variance s² + V. At F, write z for the standard Normal quantile. The posterior
mean design flow is r_t exp(M + s z + V/2). The predictive quantile instead
uses r_t exp(M + sqrt(s² + V) z). For censored records the corresponding
probability factors lie in [0,1]. The posterior remains proper with positive
evidence for valid informative data. All positive design-flow moments are
finite because the known-scale likelihood is bounded in mu and the Gaussian
prior has finite exponential moments.

The location-only example has r_s = 2, r_t = 1 m³/s, m_s = ln(0.75) and
v = 0.25. With 0.8, 1.2 and 2.0 m³/s, M = 0.264447574 and V = 0.0625.

| Quantity | Analytic reference | Seed 87, 1,600 draws |
| --- | ---: | ---: |
| Location mean | 0.264448 | 0.267892 |
| Location SD | 0.250000 | 0.244551 |
| Expected AEP at exp(0.35) m³/s | 0.439183 | 0.441208 |
| Posterior mean design flow at F = 0.9 (m³/s) | 2.550969 | 2.556467 |
| Predictive discharge at F = 0.9 (m³/s) | 2.666740 | 2.667992 |

[Regression checks](../../tests/test_regional_fixed_lognormal.py) use five
nominal standard errors for the Normal parameter moments, 4% relative for
the design mean and predictive quantile and 0.03 absolute for AEP. These are
seeded regression criteria only. With a separate censored source the tests
integrate the two exact densities and both censor probabilities using SciPy
quadrature. Precision remains `not_assessed`. The exact-source plot reuses all
canonical numerical rows and preserves both source files.

## Independently calculated joint reference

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

## Classified exposure with a supplied regional prior

Issues #63 and #9, base `0a8f4880`. This combines the disjoint-gauge contract above (ARR Book 3
sections 2.6.3.5 and 3.9, WP05) with the [classified likelihood](installed-classified-exposure.md).
The caller supplies an applicable prior independent of all local observations
conditional on the parameters. The analysed gauge names **all** the exposure
in the pinned local source, including the historical and count-only data.
A training record cannot reuse those observations, even via another gauge
name. The application verifies declared IDs and the assertion of no contribution.
The caller must establish independence and resolve aliases and any shared data.

The posterior density in mu or (mu, eta) is proportional to the reference-translated
regional Gaussian times the local likelihood. Each dated exact peak contributes
its density. For a counted span with b non-exceedances and a exceedances, multiply
by choose(a+b, a) F(t)^b (1-F(t))^a. A historical span uses the same count term
only for the remaining years after removing dated measured exceedances. Censor
intervals contribute probability mass. Missing or excluded years contribute one.
The single regional factor is independent of the number of years or groups.
Translation leaves covariance and the unit Jacobian intact. A fixed-scale fit
requires a separately supplied one-coordinate law. Neither slicing a joint
covariance nor conditioning it on an assumed scale is part of the binding.

Count and censor probabilities are bounded. On any compact mu strip with
eta tending to infinity, positive threshold CDFs approach one half, interval
probabilities decay as exp(-eta), and exact densities decay as exp(-eta).
Thus the positive-evidence, integrable Gaussian bound and the moment arguments
above hold for the combined data. Fixed-scale design means are finite.
Estimated-scale upper design means (F > 0.5) and all positive predictive
moments diverge even with nonzero prior correlation.

The synthetic examples use the same local source as the classified workflow,
r_s = 20, r_t = 10 m3/s and prior location mean -ln(2) in the source frame.
With independent standard Normal variates u, v, take mu = 0.4 u and
eta = 0 (fixed) or 0.12 (0.5 u + sqrt(0.75) v) (estimated).
The likelihood is the product of densities for 13, 8, 6, 3 and 15 m3/s
times Phi(-mu/exp(eta))^5. Integrate directly over u and, where applicable,
v using Gauss-Hermite quadrature. The proposal equals the translated prior
for these tests. For each independent reference mean M of g, compare the
seed-87 sample with M using six nominal standard errors from
E_prior[L^2 (g-M)^2] / E_prior[L]^2 divided by draw count under the square
root. These are regression checks only. Calculation precision remains
`not_assessed`.

The [numerical regressions](../../tests/test_regional_exposure.py) use
orders 48 and 80 per dimension. Values below are from the finer rule.

| Scale | E[mu] | E[eta] | Expected AEP at 10 m3/s | Posterior mean of the F=0.5 design flow (m3/s) |
| --- | ---: | ---: | ---: | ---: |
| Fixed | -0.37320400 | Fixed at 0 | 0.35925195 | 7.13566200 |
| Estimated | -0.39790951 | -0.09618129 | 0.33305871 | 6.93938580 |

The `ffa-classified-exposure-regional-lognormal/1` settings keep
`classified_exposure_lognormal_bayesian` and the explicit model-coordinate
proposal of the classified workflow. Use the regional prior fields above,
`precision: null` and the SHA-256 of the exact source bytes. Reports preserve
the original regional law, translated prior, source and settings files,
year counts and individual likelihood terms. Unrated exposure fits admit
frequency reports for eligible plotting inputs. Undated peaks are excluded. The [installed examples](../methods/censored-historical-likelihood.md#regional-priors-for-classified-lognormal-exposure)
show both commands.

## Original family inventory with updated regional lognormal scope

For current admissions across other families, use the [delivery matrix](../initial-delivery-matrix.md).

Location L denotes raw GEV/Gumbel/GP location or log-flow LN/LP3 mean.
S denotes log-scale or log-SD; H denotes EVT shape (ARR kappa = -xi) or LP3
log-flow skew. Every coordinate not in the free set is an explicit fixed
assumption. The table enumerates nonempty free sets, not an instruction to
improvise priors for every combination. The all-fixed model is probability
evaluation, not parameter inference.

| Family | Supplied independent prior, systematic AMS | Regional systematic AMS | Historical/grouped; shared rating |
| --- | --- | --- | --- |
| LN | L, LS accepted; S-only pending | L and LS admitted with matching supplied prior dimensions. S pending. | L and LS with supplied regional prior and classified exposure. Measured shared rating admits regional priors with explicit independent training. |
| Gumbel | LS accepted; L or S pending | Pending | LS for classified exposure or systematic rating separately (#9/#10) |
| GEV | L, S, H, LS, LH, SH and LSH implemented with bounded H where estimated. | Pending shared contract acceptance | LS with fixed H. Other combinations tracked in #9/#10 |
| LP3 | L, S, H, LS, LH, SH and LSH implemented with bounded H where estimated. | Pending shared contract acceptance | LS with fixed H. Other combinations tracked in #9/#10 |
| GP annual maxima | S, LS, SH and LSH implemented; L, H, LH at fixed S require separate scope/admission | Pending | S with fixed L/H for classified exposure or systematic rating separately (#9/#10) |

For every additional row, explicit prior density, shape bounds, support,
positive evidence, moment existence, quantity-specific precision and actual
posterior references are required. The [shared rating workflow](../methods/correlated-rating-error.md#regional-training-and-multiple-rating-epochs) requires a separate independence assertion. The independently specified threshold and
undated-history fits are separate workflows. Unmapped native controls remain
unsupported. No POT exposure is inferred. Precision #5 and graphics #7 are distinct from model admission.

### GEV/LP3 admissions

The [scale-only binding](issue-63-scale-only.md) fixes L and H with a Gaussian prior on S.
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

The [SH binding](../wp06-estimated-shape.md#fixed-location-with-estimated-log-scale-and-bounded-shape)
fixes L with a supplied bivariate law in log-scale and logit shape fraction.
The [H and LH bindings](../wp06-estimated-shape.md#bounded-shape-at-fixed-scale)
fix log-scale. The H binding also fixes location and checks for positive likelihood
over an open interval of shapes. Both require a separately specified prior in
the free coordinates.

## Native defaults remain unresolved

Existing evidence (WP05, compatibility contract, regional prior and legacy
no-prior entries in method registry) does not identify the effective
native no-prior/default density, parameter bounds, reference coordinates
or treatment of local information. The separate exact-record lognormal
flat measures require explicit settings. An omitted regional prior never
selects them or an arbitrarily broad Gaussian.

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

## Regional information with undated measured peaks

For either marked lognormal scale choice, start with the corresponding
[marked settings](installed-classified-exposure.md) and keep its reporting
declaration and explicit proposal. Replace the supplied prior with the
regional object described above, then add `"independent_regional_training": true`
at the top level. This asserts that regional training is independent of the
local systematic years, monitored history and calibration of the reporting
probabilities. Gauge identifiers alone cannot establish independence.
Omitting this assertion, supplying a non-boolean value or including the
analysed gauge in the training cohort prevents the regional fit.

The posterior is proportional to the translated Gaussian density times
the existing marked likelihood. Changing the reference from R to r adds
ln(R/r) to the location mean. The log-SD and covariance stay unchanged and
the translation has unit Jacobian. No event year is imputed. Keep precision
null and plotting disabled. The report records the original regional law,
translated parameters, assertion, monitored periods and reporting law.
In [the translation test](../../tests/test_regional_exposure.py), a prior
at 20 m³/s with location mean −ln(2) reproduces the supplied-prior fit at
10 m³/s with mean zero, including every parameter and numerical result.
The [marked workflow tests](../../tests/test_marked_history_workflow.py)
check the underlying likelihood and posterior independently.
