# Distinct quantile estimands and probability-limit meanings

**Method ID:** `quantile-estimands`. **Legacy target:** Flike 5.0.306.0, file 3.10. **Qualification:** the WP06 weighted-output mathematical component and WP08 internal formatter do not constitute an installed legacy fitting engine or an admitted native comparison.

## Practical purpose: what does a flood estimate mean?

Let Q be an annual-maximum discharge, `F(q|theta)=P(Q<=q|theta)`, and `AEP(q|theta)=1-F(q|theta)`. The p-AEP quantile is `q_p(theta)=F^-1(1-p|theta)`. AEP is **not** F; annual return period for nonzero p is `1/p`, not `1/F`. Some candidate legacy plot headings say “AEP plot position” while their numbers are consistent with F. Preserve both **raw heading** and **interpreted probability kind**, and do not claim this mapping applies to every source file without validation.

## Four estimands that must not be silently substituted

Let posterior parameter distribution be `pi(theta|D)`. The expected-parameter operation uses the **reported source parameter coordinates** (for LP3, natural-log mean, log of natural-log standard deviation, and skew), not a convenient transformed vector.

| Quantity | Mathematical definition | Meaning |
| --- | --- | --- |
| Quantile at expected parameters | `F^-1(1-p | E[theta|D])` | Quantile of the law at mean source parameters; **not** mean quantile |
| Mean/median posterior quantile | `E[q_p(theta)|D]` / posterior median | Summary of the random quantile across parameter uncertainty |
| Expected F at fixed q | `E[F(q|theta)|D]` | Average non-exceedance probability; expected AEP is its complement |
| Predictive inverse | `inf{q: E[F(q|theta)|D] >= 1-p}` | Quantile from the averaged CDF, generally different from every row above |

A central or one-sided probability limit for `q_p(theta)` must identify its **level, lower/upper side, construction and target random quantity**. A Bayesian pointwise posterior limit is not automatically a bootstrap interval, frequentist confidence interval or simultaneous band. Monte Carlo integration error is separate from flood uncertainty.

Moments of `log10(q_p)` are **not** the natural-log LP3 parameter coordinates. A report must identify whether the output is the **mean, variance or standard deviation** of the base-10 logarithm and declare the discharge reference unit.

## Required inputs, status and diagnostics

The empirical posterior quantile selects the first ordered value whose cumulative positive
weight reaches the requested fraction of the total. NumPy sorts the values and accumulates the
weights once for the requested levels. If the cumulative comparison is close enough to a step
that floating-point rounding could select a different observation, the comparison is resolved
using the original binary64 masses. At probabilities zero and one, the extreme value with
positive mass is selected; ties and infinite return periods retain their meaning. This is the
same empirical generalized inverse, not interpolated quantiles or an asserted native rule.

Posterior raw-quantile, source-parameter and log10 means are NumPy weighted reductions of the
supplied normalized weights, without a second normalization. Population covariance is the Gram
matrix of the square-root weighted centered draw matrix, not an unbiased sample estimate.
SciPy's Euclidean norm evaluates the centered SD without squaring tiny residuals first;
correlation uses normalized centered columns and is undefined for zero SD. Zero-weight draws
are excluded from covariance. Raw and log-quantile moment-existence decisions are unchanged.

Direct expected F and AEP use the component CDF and SF separately. The common weighted
expectation uses a fixed binary scaling for integrands bounded in magnitude by one,
reducing premature product underflow; general finite values use NumPy dot products.
Retained fixed-budget audit replay uses the same weighted reduction and the same reported
log10 integrands and centered SD for representable discharge outputs; independent analytic
references and refusal gates remain. A standalone log-only audit retains its affine log
integrand when raw discharge is unrepresentable; that cannot certify an absent raw report. These are ordinary float64 reductions, not exact-product or correctly
rounded reference calculations. A positive quantity below float64 resolution may still round
to zero; cancellation and highly mixed extreme scales have no universal accuracy guarantee.
An infinite reciprocal of a rounded zero AEP does not establish structural support zero.

The predictive inverse uses SciPy's Brent root solver on the selected mixture tail. Component
quantiles provide the bracket, with bounded widening for PPF roundoff, including an absolute
step floor of 1e-12 discharge units to escape near-zero rounding plateaus. The reached side is
retained at jumps and plateaus, including the zero atom; widely separated positive brackets are
solved in log-discharge. The engineering tolerance is relative discharge resolution (1e-12
in ordinary discharge space; 1e-12 absolute in log-discharge with the library relative floor),
not a guarantee of the first adjacent binary64. Tight positive brackets are normalized to a unit
interval before the same Brent solve. The bounded-shape GEV and LP3 direct-SF regressions now
check independently summed survival accuracy and crossing on both sides at 2e-11 relative
resolution, including 0.1% AEP and the original nextafter(1, 0) non-exceedance case. Unresolved
finite brackets or failed solver
convergence are explicit errors. Direct expected probabilities and the predictive predicate use
the same reduction; failed components are not dropped.

The historical exact subnormal experiments and qualification are retained in
[issue #120](https://github.com/Chain-Frost/ffa-toolkit/issues/120) and actual source PRs #122/#127.
This simplification follows the library-first numerical policy in #5. Independent references,
ordinary accepted tolerances, support, atom and moment-existence tests remain required.
The historical exact sampler MCSE fallback has been withdrawn; the existing scaled Euclidean
norm and its meaningful small-scale diagnostic regression are retained. No new certificate or
native reporting claim is made.

The input probability must carry an explicit F/AEP kind. Expected F requires the **input discharge and its unit**, not an input AEP. Quantile outputs require a probability, output discharge unit and explicit estimand. For a probability limit, record side, level and method; for a log10 moment, record moment kind. Where available, inference should report source settings, parameter weights/ESS, convergence and precision separately from posterior flood variability.

The current CLI cannot fit source files; formatter output is always explicitly **not legacy-qualified** even when supplied provenance calls a case “qualified”. The RMC ModeCurve comparison-side interpretation does not establish historical Flike target estimands. Historical/censored plots require actual exposure and ARR §2.6.2, not re-ranking only uncensored years.

**Mathematical basis:** ARR 2019 Book 3 Chapter 2 §2.5 equations 3.2.25–3.2.34 and §§2.6.3.6–2.6.3.7 equations 3.2.52–3.2.56; Kuczera (1999), DOI 10.1029/1999WR900012 (`ARR3`, `KUCZERA1999`).

**Observed candidate tables:** expected-parameter rows, 90% Monte Carlo limits and expected-probability/return-period columns (`LEGACY_SAMPLES`), without verified settings/interval interpolation. **Project decision:** preserve estimand, source-coordinate and base-10/probability distinctions. **Remaining:** fitted engine, interval interpolation, native output matching and independent acceptance. Citations are included in the installed `ffa references` command.

## Explicit lognormal Bayesian CLI examples

The versioned `ffa-lognormal-bayesian/1` workflow composes the existing
classified lognormal binding, local curvature, full covariance scaling,
actual independent importance sampler and typed WP06 output bridge. It
does not choose native Flike defaults. From a checkout, run:

```console
ffa fit --ams docs/examples/bayesian-fixed-ams.csv --settings docs/examples/bayesian-fixed-settings.json --output fixed-bayes
ffa fit --ams docs/examples/bayesian-censored-ams.csv --settings docs/examples/bayesian-censored-settings.json --output censored-bayes
```

The four example files are also packaged in `ffa_methods/resources/examples/`.
The full versioned settings contract, derivation and synthetic reference
checks are in [Bayesian CLI workflow](../wp08-bayesian-cli.md).
The fixed example audits its expected AEP only, with explicit example
tolerances; all other results remain unassessed. The estimated-scale
censored example uses `not_assessed`. For the full Gaussian
estimated-log-SD prior the mean design quantile at F > 0.5 is divergent,
so that particular estimand is explicitly omitted rather than replaced by
a finite simulated average. Other estimands are distinct, not substitutes.
Neither example establishes native equivalence, engineering suitability
or general tail precision.

### Optional lognormal numerical precision

Use `"precision": {"mode": "approximate_mcse"}` in the systematic
supplied-prior lognormal settings to estimate the numerical standard error
of expected AEP and posterior predictive discharge from the same draws.
The `approximate_mcse` field uses the result unit. A poor proposal can miss
tail contributions, so these estimates provide no accuracy guarantee.
Hydrological probability limits describe a different uncertainty.
The packaged `bayesian-censored-mcse-settings.json` uses
`bayesian-censored-ams.csv` and includes 0.1% AEP. See the
[worked example and assumptions](../wp08-bayesian-cli.md#single-run-monte-carlo-standard-errors).

## Explicit Gumbel and GP annual-maximum examples

Use the separately named `ffa-gumbel-gp-bayesian/1` schema with a supplied
Gaussian prior in the free coordinates. Gumbel estimates location/log-scale;
GP estimates log-scale at a stated fixed location and EVT shape. GP is a
model of systematic annual maxima here, not a threshold-event rate model.

```console
ffa fit --ams docs/examples/bayesian-additional-ams.csv --settings docs/examples/bayesian-gumbel-settings.json --output gumbel-bayes
ffa fit --ams docs/examples/bayesian-additional-ams.csv --settings docs/examples/bayesian-gp-settings.json --output gp-bayes
```

These generated settings and source CSV are included in the wheel. They
explicitly select the supplied-prior Gaussian proposal and `not_assessed`
output precision. See the [model and reference cases](../wp06-additional-family-posterior.md).
Gumbel raw design moments exist but real log-design moments are undefined
under the unbounded location prior. GP predictions are annual probabilities
only for the stated annual-maximum model. Do not interpret them as POT
probabilities. The worked examples exercise the packaged annual-maximum settings.
