# Issue #63: ARR threshold mixture and explicit no-information prior specification

Historical specification. T1 was subsequently [installed](../methods/legacy-zero-threshold.md).
See the [P1, P2 and T2 findings](issue-63-positive-threshold-propriety.md)
for the remaining candidates. Native qualification is outstanding. Refs [#63](https://github.com/Chain-Frost/ffa-toolkit/issues/63),
[#8](https://github.com/Chain-Frost/ffa-toolkit/issues/8) and
[#1](https://github.com/Chain-Frost/ffa-toolkit/issues/1).
Reviewed software baseline `25dee1a706cc707ffb9f490f5aeb878c35cc0e31`.
The current refusals of `legacy-zero-threshold`, `no_prior` and `default`
remain in force. This note refines the distinction between a known published
law and unidentified target-specific controls; it does not change the method
registry implementation/qualification status.

## Source basis and evidence boundary

- Kuczera and Franks, ARR Book 3, Chapter 2, version 4.2, 2019,
  [printed p30, section 2.4.2.4, equations 3.2.21–22](https://www.arr-software.org/pdfs/ARR_190514_Book3_V4.2.pdf#page=47):
  the threshold atom and truncated continuous component. The official rendered
  equations were checked, corroborating the earlier #63 scientific disposition.
- [Printed p40, section 2.6.3.5, equations 3.2.50–51](https://www.arr-software.org/pdfs/ARR_190514_Book3_V4.2.pdf#page=57):
  Gaussian prior and the limiting non-informative covariance. [Printed p63,
  section 2.8.3.5](https://www.arr-software.org/pdfs/ARR_190514_Book3_V4.2.pdf#page=80)
  describes default LP3 Bayesian/no-information selection in the illustrated workflow.
  [Printed p75, Figure 3.2.32](https://www.arr-software.org/pdfs/ARR_190514_Book3_V4.2.pdf#page=92)
  illustrates a separate finite Gaussian prior with supplied skew information.
  Its labels and large finite scale entries do not determine a target-build
  density or log-coordinate Jacobian.
- Kuczera (1999), *Comprehensive at-site flood frequency analysis using Monte
  Carlo Bayesian inference*, Water Resources Research 35(5), 1551–1557,
  [DOI 10.1029/1999WR900012](https://doi.org/10.1029/1999WR900012):
  posterior/exposure equations (1)–(5), predictive law and quantile estimands
  (6)–(11), importance sampling (12)–(17). The paper's non-informative
  lognormal example supplies a Student-t predictive reference, not a blanket
  modern program prior definition. See [reference register](../references.md).
  The derivations below are original, not transcribed source tables.
- Existing [compatibility contract](../compatibility-contract.md),
  [threshold evidence](../methods/legacy-zero-threshold.md), and
  [prior specification](../wp05-likelihood-priors-rating.md) establish the
  observed source-coordinate conventions and the current fail-closed boundary.
  The existing source-coordinate replay of positive expected-parameter
  quantiles is evidence about an output identity, not about a complete fit.

ARR attribution: Commonwealth of Australia (Geoscience Australia), 2019,
Australian Rainfall and Runoff, Book 3, version 4.2. No private research,
station data, native output, executable, or third-party implementation is
redistributed here.

## 1. Explicit ARR threshold model

Let R>0 be an explicit discharge reference with the same physical units as
the observations. The base law is X=R exp(Y), where Y has mean mu, SD s>0,
and is Normal for LN or Pearson III with standardized log-flow skew g for
LP3. Define eta=ln(s), z=logit(p0), and p0=expit(z). The LN source vector
is (mu,eta,z), LP3 is (mu,eta,g,z); fixed coordinates are not random.
A unit conversion preserving the physical R leaves the log coordinates
unchanged. Resetting R translates mu and its prior. The base CDF G, survivor
S=1-G, and density f are those of X; for x>0, f(x)=f_Y(ln(x/R))/x.
Do not confuse g with an EVT shape or raw-flow skew.

The ARR model describes a *threshold-represented* annual maximum Q, not
the unresolved distribution of actual subthreshold magnitudes. For a finite
declared q0>=0, 0<p0<1 and S(q0)>0, its law is:

```text
G_mix(q) = 0                               for q < q0
           p0                              for q = q0
           1 - (1-p0)*S(q)/S(q0)           for q > q0

P(Q=q0) = p0
f_mix(q) = (1-p0)*f(q)/S(q0)                for q > q0
P(Q>q) = 1                                 for q < q0
         (1-p0)*S(q)/S(q0)                 for q >= q0
```

Its continuous density integrates to 1-p0, so the total probability is one.
At q0=0 the base survivor is one for LN/LP3. At positive q0 the normalizer is
essential; it is not an ordinary censored base distribution and p0 need not
equal G(q0). The fixed probability in the distribution definition is fixed
conditional on parameters; fitting or fixing that parameter is a separate
explicit choice. The limiting p0=0 at q0=0 gives the continuous base law;
p0=1 gives the degenerate atom. These boundaries are not finite logit values
and are not admitted as a fitted-coordinate setting. Require positive base
survivor; a threshold at or above a finite upper support endpoint is invalid
for an active continuous component.

### Observation likelihood and source conservation

Define atomic membership explicitly, preserving each original year, original
discharge, source classification and threshold. Do not turn missing or
excluded years into zeros. At q0=0 a confirmed genuine zero is an atom.
For q0>0 a raw below-threshold measurement may be mapped to the threshold
category only by explicitly adopted coarsening; a measured positive low
flow is not inherently a true zero. A detection-limit observation remains
a censor statement, not an inferred point measurement. Do not silently
discard a recorded value, insert an epsilon, or apply MGBT. Annual source
kinds and threshold-category membership must be auditable and disjoint.

For n0 labelled threshold-category years and n1 labelled exact exceedances
x_i>q0, the log likelihood in discharge coordinates is

```text
ell = n0*log(p0) + n1*log(1-p0)
      + sum_i log(f(x_i)) - n1*log(S(q0)).
```

The labelled-year likelihood has no binomial coefficient. For an unlabelled
count-only group at h, k of n years exceed h strictly, the contribution is
C(n,k)*S_mix(h)^k*G_mix(h)^(n-k). At h=q0 this is a binomial trial for
threshold-category membership; at h>q0 it involves the continuous law.
The group cannot duplicate annual, historical or other count exposure.
The base-kernel left censor is not a threshold category by default.

For a known interval (l,u], use G_mix(u)-G_mix(l); for [l,u], replace
the second term by G_mix(l-). Left censor Q<=u uses G_mix(u), right
censor Q>l uses S_mix(l); Q>=l uses 1-G_mix(l-). In particular the left
limit at q0 is zero, while G_mix(q0)=p0. A point event at q0 is probability
mass, not a continuous density. These equations define probabilities but
do not by themselves admit ambiguous historical detection processes,
overlapping counts, rating-error composition or mixed censor endpoint rules.

### Prior and propriety

Proposed first fitted p0 density: **caller-supplied** proper Gaussian on z,
either independent or as an explicitly supplied full covariance joint
Gaussian with the free log-flow parameters. No default. A Gaussian
density pi_z(z) corresponds to pi_p(p)=pi_z(logit(p))/(p*(1-p)).
Similarly pi_s(s)=pi_eta(ln(s))/s. Preserve cross-covariance, not merely
marginal means. A separately declared fixed p0 in (0,1) needs no p0 prior.

For q0=0, fixed s, fixed LP3 |g|<2 (or LN), and exact positive labelled
records, the log-space density for each fixed s/g is bounded as a function
of mu. The physical density adds only the positive fixed 1/x_i factor.
The Bernoulli factors are bounded by one. Thus a proper Gaussian prior on
the free mu/z coordinates produces finite evidence; positive evidence
requires some admissible parameter set of positive prior measure. Restrict
this first fit to at least one exact positive and, for fitted p0, at least
one threshold year, with strict support and no all-threshold, all-positive
fitted-p0, or endpoint-singular LP3 case. The data restrictions are practical
admission choices, not claims that proper priors become improper otherwise.
A positive q0 introduces S(q0) in the density; the bounded-likelihood
argument above no longer suffices. Estimated scale/shape and singular support
need separate analysis, not an inherited propriety assertion.

### Outputs and moment existence

For annual exceedance probability a in (0,1), use the generalized inverse:

```text
q_a = q0                                            if a >= 1-p0
      base.isf(a*S(q0)/(1-p0))                      otherwise
```

The equality branch is intentional: strict survival at q0 is 1-p0 and
the generalized inverse can land at a jump. Never force a continuous root
or log(0) there. Above q0 use log-survival differences, not 1-CDF in the tail.

Distinguish E[p0|D] from expit(E[z|D]); report source-coordinate means,
covariance and threshold-category counts. At a fixed q, posterior expected
AEP is E[S_mix(q)|D]. For fixed q0 its predictive survivor jumps from
one below q0 to 1-E[p0|D] at q0; the predictive design quantile is q0
when a>=1-E[p0|D], otherwise invert the averaged survivor above q0.
The expected-parameter curve uses the mean source vector (then transform),
not mean raw scale or mean probability. Posterior quantile median/limits
are weighted generalized inverses of q_a across particles, preserving
any zero/threshold ties. The mean of q_a is a different estimand.

For the bounded q0=0 fixed-s/g supplied-Gaussian fit, raw design quantile
positive moments exist: q_a is bounded above by the base design quantile
at the same a, proportional to exp(mu), with a Gaussian-dominated
posterior. This does not establish raw predictive moments: for LN they
exist at any finite positive order r under this fixed-scale admission;
for LP3 with g>0 the conditional rth raw moment exists iff r*s*g/2<1
(the log-flow gamma MGF). At equality or above it diverges, also in the
predictive mixture because the continuous weight is positive. Negative
skew and zero skew have finite positive-order moments under these fixed
scale and Gaussian-location assumptions. All bounded probabilities and
interior generalized quantiles exist for a proper posterior. Numerical
representability and precision remain separate.

For q0=0 and p0>0, predictive log discharge has a negative infinite log
mean and no finite log variance. With a fitted unbounded Gaussian z
and positive posterior density on both sides of z=logit(1-a), the
posterior design quantile has positive probability of exactly zero for
every interior a. Its unconditional log mean is then not finite and
log SD is undefined. Report unavailable log moments with reasons,
never calculate logs only over positive particles and label them
unconditional. With fixed p0 the same issue occurs at a>=1-p0.
At positive q0 the atom has a finite log; existence for the continuous
part and parameter tails must still be checked. Raw mean, median,
posterior intervals and predictive quantiles have different existence
conditions; a finite Monte Carlo sample does not prove a moment exists.

### Proposed increment T1 (not implementation yet)

- Versioned independent ARR-threshold settings; declared q0=0, units and
  reference, exact systematic years and explicit threshold-category years,
  original source snapshots and classifications; no inferred threshold
  from source flags. Fit LN with fixed s or LP3 fixed s and |g|<2; proper
  supplied Gaussian free mu, optionally jointly with z; alternatively fixed
  interior p0. Require nonzero positive cohort and mixed cohort for fitted z.
- Reuse the existing distribution kernels, Gaussian density, posterior
  proposal/importance sampler and weighted reports. Distinguish atom
  probability and continuous density before any generic likelihood
  integration. Use SciPy logcdf/logsf/isf, special.log_expit/expit and
  NumPy vectorized weights. Do not introduce arbitrary probability floors,
  custom statistics, or alter ordinary continuous-censor semantics.
- Include atom-aware predictive/design inverse and output-moment refusal,
  independent quadrature and deterministic references below, replay with
  explicit seed/proposal/budget and precision not assessed until #5
  admission. Expose source classification and p0 summaries; refuse
  continuous-only frequency graphics unless separately specified by #7.
- T2, only after T1 acceptance: positive q0 normalized kernel and
  explicit coarsening/interval semantics, exposure and propriety checks.
  Other censor/historical/rating/estimated-scale/shape/regional combinations
  require their own admission. Test q0>0 normalization now as a reference
  without exposing a positive-threshold fit. No change to native flags,
  default modes or evidence ledgers.

## 2. No prior information versus default inference

ARR equation 3.2.51 specifies an infinite diagonal covariance limit in
a named vector. After dropping a parameter-independent constant, its
Gaussian kernel tends to one in those coordinates. This is not a
normalized uniform distribution over an unbounded domain, a unique
finite Gaussian, or a uniquely specified parameter support. The
illustrated defaults identify an inference mode, not a current target
prior density. The prior editor example supplies large finite SDs for
some coordinates while setting a skew prior; finite and limiting laws
are not equivalent. The source paper's local uniform assumption does
not prove the global effective native bounds or all coordinate measures.

For example, with a base measure dmu ds dp:

| Explicit law | Kernel in dmu ds dp (other coordinates held fixed) |
| --- | --- |
| Flat in mu,s,p | 1 |
| Flat in mu,eta,z | 1/[s*p*(1-p)] |
| Flat in mu,eta,p | 1/s |
| Supplied Gaussian in mu,eta,z | phi(mu,ln(s),logit(p))/[s*p*(1-p)] |

A flat logit prior is improper before observations; a flat physical
p prior on (0,1) is proper. In a labelled threshold-only binomial
factor with independent continuous parameters, flat z gives
p|D~Beta(n0,n1) only if both counts are positive. If either is zero,
the flat-z posterior is improper. Flat p gives Beta(n0+1,n1+1).
For the former law the mode in z is logit(n0/(n0+n1)); a mode in p
depends on the measure. This is an independent mathematical discriminator,
not a selected native prior. Supplied proper Gaussian z has different
posterior density. Finite truncation of any improper prior changes the
law and may change moment existence. Every bound and its coordinate
must be explicit. Maximum likelihood, MAP and posterior mean need not agree.

### Exact-only LN independent flat-coordinate law

Let y_i=ln(q_i/R), n exact positive independent years, ybar their mean,
A=sum_i (y_i-ybar)^2. No threshold component, censoring, historical
exposure, rating, missing-year imputation or estimated shape is assumed.

With fixed s and flat location dmu, the posterior is
Normal(ybar,s^2/n) for n>=1. The predictive log discharge is
Normal(ybar,s^2*(1+1/n)). All positive-order raw design and predictive
moments exist.

With free s and flat (mu,eta), equivalently pi(mu,s) proportional to 1/s,
the density in dmu deta is

```text
pi(mu,eta|D) proportional to
  exp(-n*eta - [A+n*(mu-ybar)^2]*exp(-2*eta)/2).
integrating mu gives exp((1-n)*eta - A*exp(-2*eta)/2).
```

This is integrable iff n>=2 and A>0. Repeated identical observations
and n<=1 are improper, not merely numerical convergence failures.
An exact flat-in-physical-s density would instead lead after integrating
mu to s^(1-n)*exp(-A/(2*s^2)) ds, requiring n>2 and A>0.
The measures are not interchangeable.

For flat (mu,eta), nu=n-1, s_sample^2=A/nu:
s^2|D is inverse-gamma(shape=nu/2, scale=A/2);
mu|s,D is Normal(ybar,s^2/n). The predictive law of ln(Q/R) is
Student-t with nu degrees of freedom, location ybar and scale
s_sample*sqrt(1+1/n). Thus the expected-probability design quantile is
R*exp(ybar+s_sample*sqrt(1+1/n)*t.isf(a,nu)). The marginal mu is also
Student-t, with scale s_sample/sqrt(n).

Posterior log-scale moments exist; E[s^r] and absolute mu moments of
order r>0 exist iff r<nu. E[mu] requires n>2; its variance requires
n>3. Expected-parameter quantiles requiring E[mu] cannot be reported
when it is undefined. For fixed design probability a, ln(q_a/R)=
mu+s*norm.isf(a), so finite absolute log moments of order r require
r<nu. Any positive raw design moment E[q_a^r] diverges: conditional
on s its integrand contains exp(r^2*s^2/(2*n)+r*s*norm.isf(a)),
and the posterior s tail is polynomial. Every positive raw predictive
moment also diverges (Student-t log discharge). Median/credible limits
and predictive generalized inverses still exist at interior probability;
explicitly omit non-existent means/SDs. Propriety is not precision.
Gaussian importance proposals can badly underrepresent heavy posterior
tails, so finite sampled moments, ESS, or a modal Hessian are insufficient
to admit this route. The exact posterior and Student-t law are tractable
independent references; no new production inference engine is proposed.

### Proposed increment P1 (owner/coordinator admission required)

After T1 coordination, a separately named *explicit* flat-location
fixed-scale LN exact-only route is the narrowest valid likelihood-only
Bayesian fit. No implicit default, no missing prior object, no change to
the legacy no_prior/default enum. Use the conjugate Normal calculation
as reference and reuse the accepted importance sampler if admitted.
Consider P2 exact-only flat (mu,eta) separately with n>=4 and A>0 if
the initial reporting contract requires mean and covariance; reject
n<4 for that contract without calling every n<4 posterior improper.
Validate tail-sensitive outputs against the exact inverse-gamma,
Student-t and conditional Normal laws, and output refusals. Assess
practical proposal support/finite integration precision with #5 before
delivery. Any unrestricted LP3 (including estimated skew), threshold
plus flat-coordinate inference, censored-only data, historical/grouped,
rating and other family modes require a separate specified density,
support and propriety/moment proof. Do not generalize the LN proof.
Do not substitute a broad Gaussian for the unidentified native law.

## 3. Independent reference calculations

Executed independent NumPy 2.3.5 / SciPy 1.17.0 on Linux CPython 3.13.5.
These are synthetic analytic/quadrature witnesses, not Toolkit tests or
native output. The production qualification remains Python 3.11.

- LN, R=1, q0=0, s=1, y=(-1,0,1), two explicitly classified threshold
  years; independent mu~N(0,1), z~N(0,1). The posterior mu is N(0,1/4).
  Integrate exp(2*log_expit(z)+3*log_expit(-z)-z^2/2) over z in [-15,15]
  using scipy.integrate.quad (Gaussian tail bound negligible for the
  quoted digits), normalizing all z expectations by the same integral.
  E[z]=-0.23562868896263556, SD[z]=0.6879111447072787,
  E[p0]=0.4471257377925272. Expected AEP at q=1 is 0.2764371311037364.
  Conditional positive predictive log flow is N(0,1.25). Generalized
  predictive quantiles at a=0.1,0.5,0.8 are 2.772350317919988,
  0.231985530344724, 0 respectively. Expected-parameter quantiles
  at the same a are 2.5071695361455504, 0.2854270220400183, 0.
  At q0 the expected strict AEP is 1-E[p0]; no log moments of
  predictive flow or unconditional posterior design quantile exist.
- LP3 fitted reference, same observations, fixed s=1 and independent
  mu/z Gaussian priors as the LN witness, g=+1 or -1. Integrate the
  location posterior with gamma density of g*(y_i-mu)+2, shape 4,
  scale 0.5, times norm.pdf(mu). The support is mu<1 for positive g
  and mu>-1 for negative g; integrate on [-15,1] or [-1,15].
  The logit posterior is the same as for LN. Use gamma.sf for g=+1,
  gamma.cdf for g=-1, adaptive quadrature and scipy.optimize.brentq
  on the averaged log-discharge survivor, independently of pearson3
  and the Toolkit kernel. Results:

  | g | E[mu] | SD[mu] | Expected AEP at q=1 | Predictive q at 10% AEP | Expected-parameter q at 10% AEP |
  | --- | ---: | ---: | ---: | ---: | ---: |
  | +1 | -0.0404568493011228 | 0.4172271277566111 | 0.24017170842157046 | 2.4166147018124664 | 2.258257729561356 |
  | -1 | 0.0404568493011228 | 0.4172271277566110 | 0.31270255378590245 | 2.7174435688276700 | 2.571871284174684 |

  For g=+1 the predictive raw first moment exists but the second
  diverges, whereas g=-1 has finite positive-order predictive moments.
  Both have finite raw design moments for fixed interior AEP but
  undefined unconditional log design moments due to the atom.
- LP3 analytic base check: R=1, mu=0, s=1, g=-2, so Y=1-E,
  E~Exponential(1), and X is Uniform(0,e). This is a deterministic
  kernel witness (not an admitted fitted g=-2 endpoint case).
  At q0=e/2, p0=1/4 the continuous density is 3/(2e), CDF at
  3e/4 is 0.625, and 10% AEP q=2.537063039895109. Integration of
  atom plus continuous density gives one. At a=0.75 or higher
  the design is e/2. Below q0 the CDF is zero. Without truncation
  normalization the integral would be wrong.
- Flat (mu,eta) LN with R=1, y=(-1,0,1), nu=2 and sample SD=1:
  Student-t predictive 10% and 1% AEP discharges are
  8.822667093027038 and 3108.754400538602. mu mean exists but
  variance does not; raw design and predictive means diverge.
  A tied exact series y=(0,0,0) is improper. A single observation
  with fixed s remains a proper flat-location posterior.
- Implementation acceptance: independently reproduce these references,
  include the nonzero-skew fixed-s LP3 posterior quadrature and support
  rejection (both skew signs), atom-side and equality checks, group/censor refusal,
  unit/reference translation, source exposure/zero/positive distinction,
  extreme but representable logit/AEP, and finite-moment classifications.
  Choose quantity-specific tolerances before actual posterior runs,
  distinguish deterministic identities from stochastic comparisons and
  report precision separately. Require normal installed source/replay,
  quality/build/distribution/clean-wheel acceptance and independent review
  under the current 3.11 policy. No routine fixture may depend on vendor data.

## 4. Native evidence and decision gate

The independent ARR law is established; the following target-build
questions are not resolved by the published model, report labels or
a positive-quantile replay:

| Unknown | Minimum evidence for later qualification |
| --- | --- |
| LN/LP3 activation, threshold and membership | Controlled build and saved controls; both families, q0=0 and q0>0; exact values below/equal/above, no/all/mixed threshold years; missing/excluded flags and explicit censored/count exposure; demonstrate whether raw values are coarsened, excluded or retained. |
| p0 fixed/fitted law and prior | Parameter order, full prior covariance/measure and bounds, no-information vs explicit Gaussian, fixed/estimated p0, zero-count behavior; likelihood or matched posterior summaries with independent repeatability. |
| Positive-flow and atom output | Exact quantiles/AEPs on both sides of threshold including equality, positive-threshold normalization, expected-parameter and predictive inverses, posterior quantile ties, log moments and undefined/conditional/floored values. |
| No-information/default density | Target version/control files, prior editor mapping including scale/log-scale, p/logit, shape, units, explicit support/bounds and any transformations; likelihood-only vs finite-density vs bounded density; controlled changes of settings and repeatable matched outputs. |
| Solver/default and qualification | Explicit proposal, constraints, initialization, weights, numerical controls and reproducible output custody; distinguish posterior propriety, numerical precision and uncertainty. |

Do not schedule native work while the controlled environment is deferred.
Keep legacy mode refusals and all native requirements open. The recommended
disposition is T1 independent implementation after scientific review and
coordinator agreement; T2 and wider combinations are separate. P1/P2 need
explicit owner admission as independently named flat-coordinate modes
rather than silently satisfying the native default requirement. No shared
inference code, schemas, registry, packaging, or release is changed by this
specification. Coordinate T1/P1 with #1, the exposure/rating/report owners
and #5 before editing shared inference or report contracts.
