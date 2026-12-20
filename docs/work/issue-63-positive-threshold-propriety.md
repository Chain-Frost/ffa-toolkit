# Which threshold and flat-prior fits have well-defined outputs?

This supplements the [original specification](issue-63-threshold-flat-prior-spec.md)
at main `e825a6608d989c0549a1e400fcccac3829e44960`. See the
[installed T1 and T2 workflows](../methods/legacy-zero-threshold.md). These are independent
scientific recommendations under [#63](https://github.com/Chain-Frost/ffa-toolkit/issues/63)
and [#8](https://github.com/Chain-Frost/ffa-toolkit/issues/8). No native
defaults or compatibility claims follow.

| Candidate | Scientific finding | Proposed disposition |
| --- | --- | --- |
| T2, known positive threshold | Proper for the fixed-scale, fixed-skew model below. All positive design moments exist. Predictive moments depend on skew. | Separate explicit ARR fit. T1 retains its zero-only schema. |
| P1, exact lognormal with flat location | Proper for one or more observations. A Gaussian proposal has a precise minimum variance condition. | Explicit analytic [P1 workflow](../methods/quantile-estimands.md#analytic-lognormal-fits-with-an-explicit-flat-prior), without sampling. |
| P2, exact lognormal flat in location and log-SD | Proper for nonconstant data with at least two observations. Raw means diverge and Gaussian importance weights have infinite second moment. | Explicit analytic [P2 workflow](../methods/quantile-estimands.md#analytic-lognormal-fits-with-an-explicit-flat-prior) requires n ≥ 4 for parameter covariance. Omit divergent means. Gaussian importance sampling remains disabled. |

## Analytic admission superseding the P1 and P2 recommendations

The explicit exact-record workflows supersede the earlier P1 proposal and
the recommendation to keep P2 disabled **only for analytic inference**.
Both require the named prior and positive systematic observations. Gaussian
importance sampling remains disabled for these measures. There is no new
legacy default. P1 uses Normal laws. P2 uses central and noncentral Student t
laws and retains finite parameter means and covariance, design medians and
limits, log moments, predictive quantiles, probabilities and return periods.
It omits the divergent raw posterior design mean at every probability.

The new calculations use SciPy distribution functions and numerical inversion.
The central design and return-period limits have dedicated analytic result
meanings. The noncentral t inverse checks use a relative residual of 1e-7 in
the smaller tail. Unrepresentable flows, probabilities or periods are refused.
Independent synthetic quadrature checks exercise the likelihood and the
conditional Normal mixtures. These checks give no general error bound or
native qualification. Output precision remains `not_assessed`.

## T2. A positive threshold with a proper Gaussian prior

The basis is Kuczera and Franks, *Australian Rainfall and Runoff*, Book 3
(© Commonwealth of Australia, Geoscience Australia, 2019),
[§2.4.2.4, equations 3.2.21–22](https://www.arr-software.org/pdfs/ARR_190514_Book3_V4.2.pdf#page=47).
The following proofs and operational restrictions are independent derivations.

Use fixed threshold q0 > 0, reference R > 0, c = ln(q0/R) and
log flow Y = mu + X. Fix s = SD(X) > 0. Use a centred Normal X or centred
Pearson III X with fixed log skew g in the supported T1 range |g| < 2.
Write h and H for the **density and survivor** of X. Conditional on a
non-atom year, Y has the base law restricted to Y > c. Represent the
other years by a point mass p0 at q0. Keep the original observations and
the analyst's explicit coarsening decision. A reported subthreshold design
discharge of q0 represents a category, with no estimate inside the category.

Use a supplied nonsingular Gaussian on mu or jointly on (mu, logit p0),
restricted to H(c − mu) > 0. For negative skew this truncates the prior
to mu > c + 2s/g because the upper endpoint of X is −2s/g. Condition
the **joint** density, retaining correlation. The normalising probability
is constant for fixed hyperparameters and threshold, so cancels from
posterior ratios. Never clip invalid samples to a support boundary.
The ordinary Gaussian has full support for LN and positive skew in mu.
The probability coordinate may instead be fixed in (0,1).

For n0 labelled atom years and n exact years q_i > q0, y_i = ln(q_i/R),
the likelihood is

```text
p0^n0 (1 − p0)^n  product_i [ h(y_i − mu) / (q_i H(c − mu)) ].
```

### Why the normaliser cannot make this posterior improper

For each observation put x = y_i − mu, d = y_i − c > 0. Let m denote
the mode of h. Both allowed densities are unimodal, bounded and continuous
when extended by zero outside support. For LP3 this follows from the
shifted or reflected Gamma density with shape 4/g² > 1.

- If x − d/2 <= m, then H(x − d) >= H(m) > 0. The ratio
  h(x)/H(x − d) is at most h(m)/H(m).
- Otherwise h is nonincreasing on [x − d/2, x]. Integration over that
  interval gives H(x − d) >= (d/2) h(x). The ratio is at most 2/d.

The labelled likelihood is bounded by a finite product for each fixed
dataset. Its integral against the proper prior is finite and positive
because an open interval of locations places every exact observation inside
support. This interval extends towards negative infinity for positive skew
and positive infinity for negative skew. A strictly positive gap d matters.
This argument gives no uniform conditioning guarantee for observations
arbitrarily close to q0.

### Moments and quantiles

The conditional residual X − t given X > t, with t = c − mu, has survivor
H(t + v)/H(t) at v >= 0. This ratio is nonincreasing in t for these
log-concave densities. To see why, on the interior of support
H(t)/h(t) is the integral over v >= 0 of h(t + v)/h(t). Each integrand
is nonincreasing in t by concavity of log h. Thus the hazard h/H is
nondecreasing, also below the lower endpoint where it is zero. Integrating
the hazard over [t,t + v] gives the ratio claim, including zero survival
past an upper endpoint.

For t >= 0 the conditional log excess is stochastically bounded by
X given X > 0. For t < 0 the conditional X is also bounded in stochastic
order by X given X > 0. Thus for every location the represented discharge
is dominated in distribution by

```text
max(q0, R exp(mu)) exp(X_positive),    X_positive distributed as X given X > 0.
```

For each fixed interior AEP the corresponding quantile on the right is
a finite constant times max(q0, R exp(mu)). Bounded likelihood and the
Gaussian prior give every positive posterior design moment. Since q0 > 0,
all absolute log moments of design and predictive discharges exist as
well, using the exponential or faster upper tail of X. **Raw predictive**
moments of positive order r exist for LN and negative skew. For positive
skew they exist exactly when r s g / 2 < 1. The Gamma exponential tail
gives sufficiency and divergence at and above the boundary for every
admissible location, even after truncation below and adding the atom.

At AEP a >= 1 − p0 return q0, including equality. Otherwise solve
H(ln(q/R) − mu) = a H(c − mu)/(1 − p0) above q0. For the predictive
quantile use the jump at 1 − E[p0] then invert the posterior-averaged
survivor. Preserve the separate expected-parameter curve and posterior
design limits. Use log survival differences and fail on unrepresentable
results. A floating-point survivor of zero alone cannot prove a support
violation.

### Eligibility and refusal checks for the installed fit

- Require explicit threshold, units, reference, year convention, source hash,
  fixed scale/skew, supplied prior, proposal and budget. Keep the T1
  near-normal exclusion. Use a separate positive-threshold schema.
- Require at least one exact exceedance, and at least one category year
  when fitting p0. Accept only explicitly adopted category years with
  raw magnitudes in [0,q0] or an explicit category without a magnitude.
  Handle equality as category only. Reject contradictory classifications.
  Preserve missing/excluded years separately without likelihood.
- Refuse censor intervals, grouped or historical data, rating models,
  estimated scale/skew, flat or inferred priors, and plots. Report any
  divergent moment as unavailable. Preserve the source and replay settings.
- Test both support directions, equality and below-threshold jumps, unit
  conversion, reference translation, fixed and correlated fitted p0,
  refusal before writing output, and independent tail-precision checks.
  The fixed-p0 and correlated fitted-p0 witnesses below have separate roles.

## P1 and P2. Which quantities can be estimated?

ARR [§2.6.3.5, equations 3.2.50–51](https://www.arr-software.org/pdfs/ARR_190514_Book3_V4.2.pdf#page=57)
describes an infinite covariance limit. This alone cannot choose coordinates
for a flat density. The exact lognormal reference in
[Kuczera (1999)](https://doi.org/10.1029/1999WR900012) motivates a separate
predictive check. The laws below specify their own measures. Retain the
[original derivation](issue-63-threshold-flat-prior-spec.md) and all
legacy refusals. Neither route permits implicit omitted priors, censoring,
zero or threshold categories, historical/grouped data, rating error or LP3.

Write b for mean log flow, A for its sum of squared deviations, n for the
positive exact sample size and z for the standard Normal inverse survivor
at desired AEP a. All log flows use the declared reference R.

**P1.** At fixed s and prior measure dmu, the location posterior is Normal
with mean b and variance V = s²/n for n >= 1. Log design flow has mean
b + s z and variance V. Predictive log flow has mean b and variance V + s².
For Gaussian proposal variance W the squared-weight integral is proportional
to the integral of exp(−(mu−b)²/V + (mu−proposal_mean)²/(2W)).
It is finite exactly for W > V/2. Equality gives either a constant or an
exponential of a linear term over the real line, both nonintegrable.
Require that strict inequality for any candidate finite-variance sampler.
Proposal separation still affects practical precision. Check against the
exact Normal results irrespective of sample ESS.

**P2.** For prior dmu dln(s), integrating location yields a kernel
s^(1−n) exp(−A/(2s²)) in dln(s). Require n >= 2 and A > 0 for propriety.
With nu = n−1, sample SD D = sqrt(A/nu), independent standard Normal Z
and chi-square U with nu degrees of freedom,

```text
s = D sqrt(nu/U),    mu = b + s Z/sqrt(n)
ln(q_a/R) = b + (D/sqrt(n)) (Z + sqrt(n) z)/sqrt(U/nu).
```

The last factor is **noncentral t** with nu degrees of freedom and
noncentrality sqrt(n) z. It gives posterior design limits directly.
Predictive log flow is instead central Student t with location b and
scale D sqrt(1+1/n). For n=2 even the location mean is undefined.
For n=3 it exists but its variance diverges. Require n>=4 for a contract
that reports parameter means and covariance. Every positive raw predictive
or posterior design moment diverges at every proper sample size, as shown
in the original specification. Never report a finite sample average as such
a moment.

No nonsingular joint Gaussian proposal in (mu, ln s) has finite weight
variance for P2. On any bounded location interval of positive width and
as eta = ln s tends to infinity, the posterior density is bounded below
by a positive constant times exp(−n eta). A Gaussian proposal there decays
at least quadratically in its log density, so the squared posterior divided
by the proposal is nonintegrable. A covariance inflation cannot fix this.

## Reproducible independent checks

Run `python scripts/check_threshold_priors.py` with the repository scientific
dependencies. This development script checks independent distributions and
quadratures without importing Toolkit. Linux CPython 3.11.18, SciPy 1.16.3,
NumPy 2.4.6 produced the following synthetic results with R = 1.

- P1, log observations (−0.75, −0.75, 0.25, 1.25, 1.25), s = 1.2.
  Integrating the likelihood confirms predictive 1% discharge 27.33215088.
- P2, b = 0.25 and D = 1. At n = 5 the predictive 1% log discharge is
  4.354575212. The upper 95th percentile of posterior 1% log design discharge
  is 5.991084517. Integrating the conditional Normal CDF against the
  inverse-SD density checks both inverses at n = 2, 3, 4, 5 and 20.
- T2, q0 = 1, s = 1, p0 = 0.25, log exceedances (0.25, 0.75, 1.25),
  two category years, standard Normal location prior restricted to support.
  Fixed category factors and data Jacobians cancel in these posterior ratios.

| Log skew | E[mu] | Expected AEP at exp(1) | Predictive 10% discharge |
| ---: | ---: | ---: | ---: |
| 0 | −0.141480874 | 0.233469844 | 4.69120803 |
| +1 | −0.194863753 | 0.267915034 | 6.11255566 |
| −1 | 0.164794110 | 0.244215756 | 4.10968028 |

For T2 the script integrates Normal or signed Gamma densities over mu on
[−12,12] intersected with data support. Reference constants were computed
separately with SciPy `pearson3` and 1,200 Gauss–Legendre points on
[−16,16] intersected with the same support, multiplying weights by the
Normal prior and conditional densities, then inverting the averaged survivor
in discharge space. The adaptive calculation inverts in log space.
These intervals are numerical integration choices only. Cross-check
tolerances (relative 2e−9, absolute 2e−10) apply to deterministic identities
and reference comparisons. They do not certify integration error, sampling
precision, a production fit or native equivalence.

## Positive-threshold implementation checks

The installed T2 binding retains the T1 importance sampler, labelled source
format and continuous exact-row likelihood. It subtracts one log survivor
per exact exceedance. For negative skew the supplied joint Gaussian log
density is adjusted by the log marginal location probability of support.
The original run retains all proposal draws. Only draws outside the prior
domain are omitted from component evaluation because their conditional
distribution is undefined and they have exactly zero posterior weight.

For the [correlated reference](https://github.com/Chain-Frost/ffa-toolkit/pull/167)
keep the T2 data above but use standard Normal location and logit marginals
with correlation 0.6 before conditioning. Integrate over mu on the intersection
of [−15,15] and the exact data support using Gauss–Legendre nodes, and over
a standard Normal t using Gauss–Hermite nodes. Set z = 0.6 mu + 0.8 t,
p0 = expit(z). Multiply node weights by the location density, p0²(1−p0)³,
and the product of the three conditional Pearson III densities on the log
scale. Normalize jointly. The data Jacobians and prior normalizer cancel.
The original 384 × 96 and 1,024 × 256 calculations agreed at the displayed
precision. The following references use discharge units with q0 = R = 1.

| Skew | E[mu] | E[p0] | E[AEP at e] | Predictive 10% | Expected-parameter 10% |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | −0.197371509 | 0.442466504 | 0.158885871 | 3.636482384 | 3.465957046 |
| +1 | −0.258589306 | 0.437894403 | 0.190811712 | 4.593872953 | 4.412800195 |
| −1 | 0.128310312 | 0.467880714 | 0.160327001 | 3.384343761 | 3.350544021 |

The synthetic posterior tests use seed 87, 1,600 draws, proposal mean
(0,−0.25) and covariance with diagonal 0.8 and off-diagonal 0.2.
Absolute regression tolerances are 0.08 for location, 0.03 for expected
probabilities and 0.3 for the two design estimates. They check the named
synthetic experiment only. They do not quantify numerical uncertainty at
another AEP, establish vendor behaviour or certify a fit. The installed
smoke checks the correlated LN and fixed-probability negative-skew LP3
examples, including the exact predictive jump, finite log design moments,
source preservation and explicit exposure counts.
