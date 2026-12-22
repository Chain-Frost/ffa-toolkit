# WP06 — Gumbel and fixed-location GP annual-maximum posterior bindings

Partial issue [#8](https://github.com/Chain-Frost/ffa-toolkit/issues/8), based on
[PR #43](https://github.com/Chain-Frost/ffa-toolkit/pull/43) at
`d23f5b25b00f6b377cb4eae47f89c5bc164ecce6`. Gumbel estimates location and log-scale. GP estimates log-scale
with explicitly fixed nonnegative location and fixed nonsingular EVT shape.
This original systematic schema excludes historical and grouped exposure, shared rating,
zero-threshold and POT models. Separate schemas support [historical and grouped exposure](methods/censored-historical-likelihood.md#gumbel-and-fixed-location-gp-with-historical-exposure)
or [systematic shared rating](methods/correlated-rating-error.md#systematic-gumbel-and-gp-with-shared-rating)
for Gumbel and fixed-location, fixed-shape GP.
No native prior, parameter mapping, default proposal or equivalence is inferred.

## Mathematical model

ARR Book 3 v4.2, Chapter 2, sections 2.4.2.1 and 2.4.2.3, Table 3.2.1 and
equation 3.2.18 (printed pages 26–29) and section 2.6.3 supply the distribution
and likelihood context. The Gumbel law is exactly the zero-shape GEV;
the GP shape convention here is EVT xi = -ARR kappa. See the official
[ARR book](https://www.arr-software.org/pdfs/ARR_190514_Book3_V4.2.pdf)
and the [reference register](references.md).
GP is frequently used for threshold-event magnitudes. The present binding
is instead an explicitly selected distribution of one systematic annual maximum
per included year, consistent with the existing explicit ordinary GP annual-maximum fit.
The caller must not select a sample of peaks exceeding the fixed location and
treat those peaks as complete annual maxima. There is no event rate, exposure
conversion, threshold-exceedance selection or annualization of event probabilities.
The GP upper endpoint for negative xi is location - scale/xi, not scale/(-xi)
when location is nonzero. This follows directly from the CDF and equation 3.2.18.

Write eta=ln(scale), beta=exp(eta), z=(q-location)/beta. Gumbel has
F=exp(-exp(-z)) and f=F*exp(-z)/beta, untruncated on the real line.
The free coordinates are (gumbel.location, gumbel.log_scale).
Use the checked existing GEV xi=0 implementation, including stable right tails.
The GP has lower endpoint a, fixed EVT xi > -1, excluding nonzero subnormal xi.
For z>=0 and 1+xi*z>0 its log survival is -log1p(xi*z)/xi, or -z at xi=0.
Its log density is (1+xi)*log survival - eta. Negative xi has zero survival
and density at and beyond the upper endpoint; below the lower endpoint
CDF and density are zero. At the lower endpoint the right-continuous
density convention is 1/beta, but exact observations at that fixed endpoint
are refused by this initial binding. An interval ending at or below a
has zero mass for every parameter and is refused at source validation.
A right censor bound at or below a contributes survival one.
The only free coordinate is gp.log_scale; a and xi are fixed assumptions,
not estimated quantities with falsely zero posterior uncertainty.

Both models use explicitly supplied Gaussian density in their free
coordinates, including full Gumbel covariance. No parameter Jacobian is
added in these coordinates. A density in physical scale would require
the change-of-variable factor exp(eta). Exact observations use the density
and all three censor types use the existing stable probability differences.
Missing/excluded years remain in the classified input. For the GP kernel,
enclose exp(eta) as in the existing estimated-scale kernel; compare the
standardized bounds with the exact upper endpoint before rounding.
Refuse unresolved interior coordinates and distances within 32 binary64
spacings of the endpoint. For the cancellation-prone negative-shape tail,
retain the original rational coordinate enclosure through the endpoint
residual and certify the rounded log survival and density as described in
[the #98 correction](work/wp06-gp-endpoint-tail.md). Use the log1p ratio
form away from cancellation, including the exponential limit; forward-check
finite conditional quantiles in the smaller log tail.
These are representability checks, not integration-precision claims.

## Propriety and proposal

For Gumbel the standardized density is bounded by exp(-1), and for the
admitted GP shapes it is at most one. For n exact years the likelihood is
bounded by C*exp(-n eta); all censor factors are at most one.
The bound has finite positive powers integrated against the supplied
Gaussian, by completing the square. A bounded location strip and a
sufficiently large finite scale put the observed values and all nontrivial
censor intervals in the interior for either law. Exact GP observations
are above the fixed lower endpoint. This establishes positive normalizing mass.
The Gumbel Gaussian prior in location/log-scale has unbounded support;
no numerical truncation is imposed.

The explicitly selected proposal for this increment is the supplied Normal
prior (gamma=1), not the locally optimized legacy-style proposal.
The actual sampler evaluates both proposal and prior densities and retains
the actual importance weights; for a nominal identical density the weight
is L. Thus all finite positive weight moments exist under the exact model
and bounded likelihood envelope, though concentration and output-specific
precision can still fail. The existing Normal proposal factorization and
the supplied Gaussian evaluator must agree to 1e-10 in log density on
every retained draw; reject unresolved numerical discrepancies and
positive weights rounded to zero. This diagnostic is not a universal
factorization accuracy proof; nearly singular proposals may be refused.

Gumbel and fixed-shape GP design quantiles are affine in exp(eta), with
Gumbel also affine in location; all their absolute polynomial posterior
moments exist. Gumbel predictive absolute moments of every positive order
exist. GP predictive moments of order h>0 exist if and only if h*xi<1:
the positive-shape conditional survival has power-law tail, and the
finite moments at each scale are bounded by constants times powers of
scale and fixed location. The Gaussian tilt absorbs those powers.
Gumbel real log-discharge design summaries are undefined because
the population assigns positive mass to nonpositive design values,
even when a finite sample contains only positive design values.
GP interior quantiles are positive (a>=0); log-quantile moments exist
by the same Gaussian envelope. Neither these existence facts nor
ESS qualify numerical precision. Issue #5 owns per-output admission.

## Independent synthetic references and tests

Two tied exact flows 3.2, left bound 3.8, right bound 2.8, interval
[2.7,4.1], missing and excluded years. Evaluate expected AEP at 4.
Gumbel prior center (3,0), marginal SDs (.25,.16), correlation .45.
GP location 1; eta prior center ln(2), SD .16. Fixed proposal=prior,
1,600 draws, seed 87, six reference standard errors for each output.
Midpoint integration on one or two standard Normal prior axes uses
10 and 12 SDs, 101 and 161 points per axis. Prior whitening absorbs
the Jacobian of the Gaussian. Evidence uses Var(L), and each normalized
posterior statistic uses E_prior[(L/Z)^2 (h-E_posterior[h])^2].
For these examples the density bound gives L²<=exp(-4 eta), with
the Gaussian tilt shifting any standardized coordinate by at most .64 SD.
Thus the omitted prior-envelope mass outside 12 SDs is extremely small;
coordinate polynomial factors are integrable under the same tilt.
Check both integral refinements and each variance coefficient separately.

The following independent Python 3.13.5 standard-library calculation
was executed without the repository kernels or sampler. Both refinements
agree to 5e-16 absolute on the reference values, and to 8e-15 relative
on the variance coefficients. A separate standard-library Gaussian draw
calculation with the predeclared seed produced discrepancies below 1.08
reference SE. This is oracle evidence, not execution of the new production
code.

| Model | Evidence | E[location] | E[eta] | Expected AEP |
| --- | ---: | ---: | ---: | ---: |
| Gumbel | .0262742110474 | 2.9958792671654 | -.0620669893630 | .2933164262803 |
| GP xi=+.2 | .0013480742934 | fixed 1 | .7078552734899 | .2752505973006 |
| GP xi=0 | .0017405551071 | fixed 1 | .7126156200418 | .2314863180647 |
| GP xi=-.2 | .0022930701105 | fixed 1 | .7197901881419 | .1803787663525 |

The repository tests evaluate the actual binding and sampler against this
independent quadrature, verify support/tails/inverses and rejection paths,
and retain the existing fixed-seed comparison criteria. The source PR
passed [Ubuntu quality](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46155352088)
and [Windows 3.11/3.14 qualification](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46156412162).
The grouped PR records validation against its actual main base.

Remaining #8: free GP location/shape, additional admitted prior and
observation combinations, and family-specific quantity precision. A separate complete POT event/exposure model is not
admitted by this GP binding.


## Installed explicit settings

The additional schema is `ffa-gumbel-gp-bayesian/1`; estimators are
`gumbel_bayesian` and `gp_annual_maxima_bayesian`. All fields are mandatory.
Use the existing source, unit, year, source-classification, sampling,
outputs and supplied Gaussian prior format. `reference_discharge` must
be null. `fixed_location` and `fixed_shape` must both be null for Gumbel
and numeric for GP. The proposal must be
`{"law":"supplied_prior","gamma":1}`; precision must be
`{"mode":"not_assessed"}`. Preserve ordinary GP and Gumbel fitting and
all defined statistical outputs. The unreleased GP-specific reference
certificate routes and ledgers /7, /8 and /9 are not supported settings;
their historical design/qualification is preserved under #104. Use
existing independent quadrature and sampler checks, not compulsory
certification of every result. See the [library-first numerical policy](work/library-first-numerics.md).
GP's fixed coordinates are recorded
in settings, not in the posterior free-coordinate estimates.
Predictions at or below the fixed GP lower endpoint have structurally
zero non-exceedance and AEP one, not underflow or missed posterior mass.

The generated example data and two settings files are bundled in wheel
and sdist. Use the same existing CLI, typed reports and source snapshots:

```sh
ffa fit --ams docs/examples/bayesian-additional-ams.csv --settings docs/examples/bayesian-gumbel-settings.json --output gumbel-report
ffa fit --ams docs/examples/bayesian-additional-ams.csv --settings docs/examples/bayesian-gp-settings.json --output gp-report
```

The installed smoke uses the predeclared six-reference-SE AEP comparisons
at 1600 draws, rounded outwards to 0.012244 for Gumbel and 0.006926 for
GP xi=0.2. Other interior output levels use the existing typed quantile
and direct upper-tail mixture inversion; the code rejects unrepresentable
components and reports undefined Gumbel log-quantile summaries explicitly.
This schema supplies typed numerical reports. Frequency plot admission for
these fits is a separate reporting increment.


## Positive free-location, fixed-shape GP (Refs #62)

The explicit estimator `gp_free_location_annual_maxima_bayesian` uses
the existing `ffa-gumbel-gp-bayesian/1` schema. Set `fixed_location`
to null, supply finite EVT `fixed_shape > -1` and a full supplied
Gaussian on the ordered coordinates `gp.log_location`,
`gp.log_scale`. Reference discharge must be null. Other fields and
refusal modes are unchanged, including gamma=1 and precision
not_assessed. The source prior in these two log coordinates induces
the raw location/scale density with the reciprocal location-scale
Jacobian. Expected-parameter quantiles use exponentiated posterior
log-coordinate means. Neither prior nor output claims native parity.

The packaged exact-only example reuses the synthetic consecutive
tied record from the fixed-shape examples:

```sh
ffa fit --ams docs/examples/bayesian-fixed-shape-ams.csv --settings docs/examples/bayesian-gp-free-location-settings.json --output gp-free-location-report --frequency-report
```

The independent mathematical specification and acceptance receipts are
recorded in [issue-62-gp-free-parameters.md](work/issue-62-gp-free-parameters.md).
Classified systematic censor likelihood is supported for numerical
reports, not the exact-only frequency plot. The distinct bounded
estimated-shape bindings use [their own settings schema](wp08-bayesian-cli.md#bounded-estimated-shape-gp-annual-maxima-issue-62)
and allow frequency reports for complete, consecutive positive exact `Year,AMS`
records with requested quantiles. Classified estimated-shape fits remain
numerical only. Quantity-specific precision and native comparison remain separate.

## Classified exposure for Gumbel and fixed GP

Issues #9 and #62 extend the above fixed-shape bindings under
`ffa-classified-exposure-gumbel-gp/1`. See the [worked CLI examples](methods/censored-historical-likelihood.md#gumbel-and-fixed-location-gp-with-historical-exposure).
The existing [classified exposure contract](work/installed-classified-exposure.md)
determines membership and count multiplicities. The source supplies only
positive exact measurements and bounds. Gumbel still has support on the
real line and left censoring uses its full CDF.

A complete monitored period with k dated exceedances at q_i above T
and b additional undated exceedances among the remaining r years contributes
the product of k unconditional densities, multiplied by
`choose(r,b) S(T)^b F(T)^(r-b)`. A counted group alone has k = 0.
The dated peak already identifies an exceedance and carries no extra
factor of S(T). Missing and excluded years supply no likelihood.
The factors use the same parameter vector at every year.

Both laws give positive likelihood on an open set of parameters. For GP
the fixed location must lie strictly below all exact peaks, all censored
upper bounds and each threshold with a positive non-exceedance count. One can then
choose a sufficiently large finite scale for every required event to be
interior, even when xi is negative. Thresholds at or below the location
are admissible only for all-exceedance counts. The density bound above
applies to all m exact peaks including the dated ones. All event and
binomial probabilities are at most one. The likelihood is therefore
bounded by a constant times exp(-m eta). The same Gaussian integration
argument gives a proper posterior and finite polynomial moments of
location, eta and exp(eta). The same design and raw predictive moment
results apply. The supplied prior is defined directly on free coordinates.

### Independent synthetic check

At base `4306848e`, the shared ten-year source yields a likelihood
`F(10)^5 f(13) f(8) f(6) f(3) f(15)`. The regression integrates over
independent standard Normals u and v. For Gumbel take location = 5 + u
and eta = ln(3) + 0.04u + sqrt(0.04 - 0.04^2)v. For GP take location 1,
xi = 0.2 and eta = ln(7) + 0.2u. These are separate illustrative models
of a synthetic sample. The results do not rank the models.

| Quantity | Gumbel quadrature | Gumbel fitted | GP quadrature | GP fitted |
| --- | ---: | ---: | ---: | ---: |
| Posterior mean location | 5.179539 | 5.174050 | fixed 1 | fixed 1 |
| Posterior mean eta | 1.126850 | 1.129164 | 1.880404 | 1.884966 |
| Expected AEP at 10 m3/s | 0.194658 | 0.194804 | 0.298807 | 0.300180 |
| Posterior mean 1% AEP design flow (m3/s) | 19.572690 | 19.613354 | 51.367363 | 51.561287 |
| Expected AEP at fitted 1% predictive flow | 0.009807 | 0.010000 | 0.009919 | 0.010000 |

The fitted predictive flows are 20.28247 and 52.81262 m3/s. The final row
evaluates survival at these flows to check the mixture inversion.
The [tests](../tests/test_additional_exposure.py) compare 48 and 80
Gauss-Hermite nodes per independent coordinate. Each reported estimate
must agree within six nominal sampling standard errors using
`sqrt(E_prior[(L (g - M) / E_prior[L])^2] / 1600)` for likelihood L,
quantity g and reference posterior mean M. This is a regression check
for the prior proposal at seed 87, without a precision qualification.
Separate mixed-record tests verify left, right and interval censoring,
omissions and both count multiplicities under Gumbel and signed and
zero GP shapes. Native settings and equivalence remain unqualified.
