# Supported calculations and initial delivery acceptance

## Initial acceptance boundary

The 28 installed settings schemas listed below, their specified estimators and the
[remaining decisions by issue](#remaining-acceptance-by-issue) define the initial
independent CLI scope. A new combination needs a specified likelihood, prior,
estimand, observation frame and independent check. Tracker [#1] records changes
to this baseline. No outstanding combination is waived by its absence from the CLI.

| Acceptance decision | Evidence required |
| --- | --- |
| Supported calculation | Reproduce an independent reference, reject unsupported settings before writing reports and replay the original inputs. Preserve units, annual exposure and parameter conventions. |
| Engineering report | Match plotted quantities to numerical rows. Distinguish model uncertainty, observation classification, tail extrapolation and simulation precision. Show why an interval is unavailable. |
| Independent release | Account for the outstanding rows below, document material discrepancies and establish matched external references. Require independent review, full two-seed checks, Windows 3.11 CI and clean wheel acceptance. |
| Native equivalence | Separate controlled comparison against identified Flike settings in the private programme. No alpha or independent acceptance implies equivalence. |

## Engineering inputs and beta assessment

Use [DWER extraction](work/dwer.md) to build discharge candidates and
[AMS review](work/ams-qa.md) to assess supporting evidence and record decisions.
These steps do not certify complete detection. [Depth input](work/depth.md)
uses the existing estimators with explicit quantity, length and datum rules.
See the [remaining decisions and qualification gates](work/engineering-beta.md).

## Scope of this revision

Run `ffa capabilities --format json` for the installed schema list and plotting restrictions.
Use `ffa validate --ams SOURCE --settings SETTINGS` for record-specific input checks.
The optional `ffa-fit/2` format resolves to the same workflows and acceptance limits.

Select the family, estimator, record type and output together from the installed workflows below.
The bundled `ordinary-settings.json` and `bayesian-fixed-settings.json` exercise separate fits.
A distribution kernel alone does not admit arbitrary priors, censoring, historical exposure or
rating models. Check reported diagnostics before interpreting results. Sampling precision describes
numerical variability separately from flood uncertainty. Expected-parameter curves, posterior
quantiles and predictive outputs answer different questions. This alpha leaves the remaining
acceptance items open and makes no native Flike equivalence claim.

**Numerical strategy:** Follow the [library-first numerical policy](work/library-first-numerics.md)
and [#5]. The #104 repair retires the directed reference engine and `fixed_budget_reference/1`;
ordinary workflows and the known-scale exact-record conjugate `fixed_budget` diagnostic remain.
Historical certificate investigations are evidence, not current implementation requirements.

The FFA2 cleanup in [#147](https://github.com/Chain-Frost/ffa-toolkit/pull/147) preserves these
admitted workflows and estimands. Ordinary family coordinates and bounded-shape prior geometry
use practical float64 evaluation with explicit conditioning refusals; demonstrated endpoint
corrections are retained. Fixed classified likelihood evidence is prepared once for repeated
evaluation, with identical contributions available for reporting. Canonical report assembly
preserves the numerical rows and source identities. See the scoped
[numerical](work/ffa2-a-family-coordinates.md),
[prior](work/ffa2-a-bounded-shape-prior.md),
[likelihood](work/issue5-prepared-likelihood.md) and
[reporting](work/issue7-structured-report-flow.md) evidence. The withdrawn reference settings
are test-only refusal fixtures, not distributed examples. The
[CI policy record](work/ci-runtime-budget.md) documents restored scientific collection,
routine/full seed policy and installed-wheel smoke checks. No new family, exposure, prior,
rating or plotting combination is admitted by this cleanup.
The [#151 advisory and numerical error change](https://github.com/Chain-Frost/ffa-toolkit/pull/151)
flags practically small positive discharges in declared units without adopting a censor threshold,
and reports unresolved GEV numerical failures explicitly; it does not change the estimator.

Use [#1] for live integration and acceptance status, including the historical #70/#83 receipts and
#104 qualification. This matrix describes the workflow scope of the tree containing it; a held
candidate is not an accepted main-branch release. Separate native qualification remains pending.
The [FFA6 closeout](https://github.com/Chain-Frost/ffa-toolkit/issues/1#issuecomment-7455637269)
records the protected merge of #163 at `e825a660`. The [post-merge Windows run](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/47626119593)
passed 1,688 routine tests and verified the 54 example files in that tree. The source contributions
have separate scientific receipts. Routine CI runs one comparator seed.
Planning: [#14] (complete); delivery, current owners and accepted-head/CI record: [#1] (open).
This crosswalk describes the integrated source tree and remaining requirements; it is not a new
method registry, result schema, automated gate or implementation prerequisite. Use the live linked
issues to determine activation and ownership. Independent mathematical verification and native
qualification are different: **no calculation below is qualified as Flike 5.0.306.0 / file3.10
equivalent**. See the [compatibility contract](compatibility-contract.md) and
[optional external evidence](external-evidence.md).

## Currently installed deterministic calculations

The CLI supports fixed-H GEV (H=0–4) and ordinary L-moment Gumbel, LN2, LP3 and GP
(explicit fixed/free location) fits. Inputs are complete, exact, strictly positive annual maxima
with explicit family-specific settings. Export the installed synthetic examples from any writable
directory outside the checkout (templates require analyst input):

```console
ffa examples
ffa examples --output examples
cd examples
ffa fit --ams fixed-gev-ams.csv --settings fixed-gev-settings.json --output example-gev-result
ffa fit --ams selected-h-ams.csv --settings selected-h-settings.json --output example-selection --frequency-report
ffa explain lh-moments-gev --format markdown
ffa fit --ams ordinary-ams.csv --settings ordinary-settings.json --output example-ordinary-result
ffa explain l-moments --format markdown
```

The GEV settings schema is `ffa-gev-fixed-h/1`; units, year definition, caller source classification,
H and requested non-exceedance probabilities are explicit. The three reports are JSON, CSV and text.
They preserve source/settings byte hashes, parameter/quantile definitions and F/AEP. The fourth-moment
ratio residual is not a standardized goodness-of-fit statistic. No bootstrap or Bayesian inference
is invoked by this command. The output directory must not exist. See
[reporting and settings](wp08-cli-reporting.md) and
[fixed-H evidence](wp04-fixed-h-gev-evidence.md). Ordinary settings use `ffa-ordinary-lmoments/1`,
with explicit positive references for LN/LP3 and explicit GP location choice. Ordinary reports
include original source/settings byte snapshots checked against their SHA-256 provenance. GEV reports
preserve exact endpoint/outside diagnostics and warnings. Signed mathematical quantiles remain signed.
The selected-H example includes a short illustrative bootstrap. The other examples request point fits. The installed manual (`ffa manual`) provides
complete ordinary and explicit Bayesian lognormal getting-started walkthroughs, including source
and settings decisions, probability meaning, static frequency reports and replay. The export
preserves the original packaged example bytes and requires a new directory. The selected-H schema and optional bootstrap are described in [the GEV method guide](methods/lh-moments-gev.md).

## Workflow matrix

Exact AMS below means caller-classified complete positive systematic annual maxima, not censored or
historical observations. Deterministic rows use no prior or rating correction. Bayesian rows require
explicit source classification, a named same-coordinate prior/density and numerical settings;
unknown controls never become defaults. Each installed calculation must preserve original source
labels, units, observation/exposure decisions, actual file/settings identity, method version,
outputs and limitations.

The components retain their [baseline validation](validation.md) and scoped independent numerical
references, with refreshed integrated acceptance recorded in [#1]. “Component” denotes bounded
mathematical evidence, not a complete installed workflow or native qualification. “Pending” denotes
required work rather than a selectable command. Use the public method pages and
[reference register](references.md) for the mathematical basis.

| Family / estimator | Record / exposure | Prior / rating | Output / uncertainty meaning | Internal status and independent evidence | Installed fit | Remaining owner / work |
| --- | --- | --- | --- | --- | --- | --- |
| GEV ordinary L and fixed LH, H=0–4 | Exact AMS | None | Fitted point parameters, F/AEP quantiles, raw fourth-ratio residual and exact fitted-support diagnostics; no interval | Implemented; [fixed-H tests](../tests/test_gev_lh.py), [support tests](../tests/test_gev_support.py), CLI/report tests and installed smoke | Yes | [#12] bounded support reporting complete; [#7] broader reports; [#2] standardized diagnostics/uncertainty |
| Gumbel ordinary L, raw Q | Exact AMS | None | Fitted location/scale and signed quantiles | Implemented; [ordinary tests](../tests/test_ordinary_lmoments.py), [CLI tests](../tests/test_wp08_ordinary_cli.py), independent installed reference | Yes | [#11] bounded point-fit CLI complete; [#7] broader scientific reports |
| LN2 ordinary L, raw Q | Exact positive AMS | None; positive physical reference discharge | Fitted natural-log parameters and quantiles | Implemented; independent moment/unit and installed CLI checks | Yes | [#11] bounded point-fit CLI complete; [#7] broader reports |
| LP3 ordinary L, ln(Q/reference) | Exact positive AMS | None; positive reference discharge | Fitted log-coordinate parameters, skew and quantiles; support admission | Implemented; independent inversion, limit/support/unit and installed CLI checks | Yes | [#11] bounded point-fit CLI complete; [#7] broader reports |
| GP ordinary L, raw Q; explicit fixed/free location | Exact AMS (not POT exposure) | None | Point parameters/quantiles with explicit location and shape convention | Both variants implemented; independent inversion/support and installed CLI references | Yes | [#11] bounded point-fit CLI complete; [#7] broader reports; no POT claim |
| GEV standardized diagnostics and optimized H | Exact AMS; eligible candidates H=0–4 | None | Conditional variance, standardized z, explicit selection/failure/tie policy; not raw residual | Provisional direct calibration; [optimized-H specification](wp04-optimized-h-specification.md); [bounded operational study](wp04-operational-evidence.md) (#66) | Yes, explicit cutoff and seed | [#2] functional delivery complete within the provisional domain; retain fitted-domain/cutoff refusals and sampled-cell limits |
| Fixed/selected-H GEV and ordinary L families, declared uncertainty | Exact AMS and admitted model | None | Sampling-based bootstrap intervals, declared refit/reselection and attempted/failed replicates; not Bayesian credible limits | Optional percentile bootstrap with explicit failure and endpoint precision limits; #66 retained point/attempt ledgers and limited publication/conditional coverage | Yes | [#2] [refusal policy reviewed](wp04-optimized-h-specification.md#refusal-policy-review), no general coverage claim; [#7] interval plot acceptance |
| LN Bayesian, fixed or estimated log-SD | Classified disjoint systematic exact positive and positive left/right/interval censor records; missing/excluded retained | Supplied named Gaussian prior; positive physical reference; no rating | Distinct posterior estimands; divergent estimated-scale upper means omitted; output-specific precision separate | Explicit binding, actual inference, gamma scaling, retained conjugate fixed-budget diagnostic and [CLI workflow](wp08-bayesian-cli.md); [analytic/2D-quadrature tests](../tests/test_wp06_lognormal_posterior.py), replay, unit/censor/prior checks | Installed for the bounded lognormal workflow ([PR #39](https://github.com/Chain-Frost/ffa-toolkit/pull/39)) | [#3]/[#4]/[#6] bounded components complete; [#5] practical accuracy, runtime and independent verification; [#8]/[#9]/[#10] broader bindings |
| GEV and LP3 Bayesian, fixed scale and fixed shape | Classified positive systematic exact/censored records; missing/excluded retained | Supplied one-coordinate Gaussian prior, explicit LP3 reference; no rating | Location/log-mean and weighted probability; Numerical precision not assessed | Internal binding with independent regression cases; [scope and validation status](wp06-fixed-family-posterior.md) | Yes, explicit fixed-shape schema (integrated through #70) | [#8] other family/prior combinations; [#5] precision; [#7] broader exposure plots |
| GEV and LP3 Bayesian, estimated log-scale and fixed shape | Classified systematic exact, left/right/interval-censored records, including ties | Explicit bivariate Gaussian in named source coordinates, LP3 reference | Posterior coordinate means/covariance and expected AEP. Raw LP3 design moments depend on the standardized quantile sign | Internal binding, [independent 2D references and moment conditions](wp06-estimated-scale.md) | Yes, explicit fixed-shape schema (integrated through #70) | [#8] other family/prior combinations; [#5] precision; [#7] broader exposure plots |
| GEV and LP3 Bayesian, estimated log-scale and fixed shape | Classified systematic exact/censored years, complete groups and historical periods with known-year peaks | Supplied named joint Gaussian prior and explicit Normal proposal; LP3 positive reference, no rating | Family design/predictive summaries, divergence classification, exposure ledger, source/settings replay and opt-in Monte Carlo standard errors for expected AEP and predictive discharge | Reuses prepared exposure likelihood and fixed-shape family kernels; [independent reference and settings](work/installed-classified-exposure.md#fixed-shape-gev-and-lp3-estimated-log-scale-refs-8963) | `ffa-classified-exposure-fixed-shape-family/1` with optional systematic censor ranks or single or multiple known-year historical threshold plots | [#8]/[#9]/[#63] #163 routine/full science and independent coordinator review passed; composed acceptance in [#1]; other combinations remain open |
| GEV and LP3 Bayesian, estimated location, log-scale and bounded shape | Systematic exact and classified censored years, including ties | Supplied correlated Gaussian in the named logit-shape coordinates and explicit bounds | Physical parameter means and covariance, expected AEP and defined design summaries; divergent moments labelled | [Three-dimensional quadrature, mathematical limits and settings](wp06-estimated-shape.md) | Yes, explicit bounded-shape schema | [#8] other bindings; [#5] quantity-specific precision |
| Fixed GEV location or LP3 mean log flow | Systematic exact and supported censored years | Bivariate Gaussian on log-scale and logit shape fraction | Posterior designs, predictive and probability outputs with moment restrictions | [Fixed-location reference](wp06-estimated-shape.md#fixed-location-with-estimated-log-scale-and-bounded-shape) | `ffa-fixed-location-bounded-shape-bayesian/1`, numerical reports | [#63] Exact systematic plots supported. Rating and history remain separate |
| Fixed scale GEV or fixed log-SD LP3 with bounded shape | Exact and supported censored systematic years | Supplied Gaussian on shape logit alone or jointly with location | Fixed scale and optional fixed location, posterior designs and predictive quantities | [Shape laws](wp06-estimated-shape.md) | `ffa-fixed-scale-bounded-shape-bayesian/1`, numerical reports | [#63] Exact systematic plots supported. No rating or history |
| Gumbel or fixed-location, fixed-shape annual-maximum GP with combined exposure and rating | Measured annual and dated historical observations with whole periods or explicitly pooled count-only groups | Joint scenarios and supplied Gaussian | True discharge under the joint record likelihood | [Rating contract](methods/correlated-rating-error.md) | `ffa-classified-exposure-shared-rating-gumbel-gp/1` | [#10] No rating plots or true-frame detection |
| Gumbel or fixed-location, fixed-shape annual-maximum GP with classified exposure | Disjoint annual, counted and dated historical periods | Supplied Gaussian on free coordinates | Exposure ledger, design and predictive results | [Exposure contract](methods/censored-historical-likelihood.md#gumbel-and-fixed-location-gp-with-historical-exposure) | `ffa-classified-exposure-gumbel-gp/1` | [#9] No rating in this schema or marked peaks |
| Gumbel or fixed-location, fixed-shape annual-maximum GP with rating | Systematic years assigned to measured epochs | Joint scenarios and supplied Gaussian | True discharge and full-record likelihood | [Rating contract](methods/correlated-rating-error.md#systematic-gumbel-and-gp-with-shared-rating) | `ffa-shared-rating-gumbel-gp/1` | [#10] No rating plots |
| Gumbel Bayesian; GP Bayesian with explicitly fixed location and shape | Classified systematic exact and censored annual maxima, ties and missing/excluded retained; no POT | Supplied named Gaussian in free coordinates, explicit prior proposal | Free parameter means and expected AEP; moment existence separate from numerical precision | [Independent posterior references and installed-wheel regression](wp06-additional-family-posterior.md) | Yes, explicit additional-family schema | [#8], [#5] |
| GP Bayesian, positive estimated location and estimated log-scale, fixed EVT shape | Classified systematic exact and admitted positive censor records, including ties and missing/excluded | Explicit joint Gaussian on log-location/log-scale, fixed shape above -1 | Distinct posterior and predictive estimands; plug-in quantiles use exponentiated posterior log-coordinate means | [Independent GP support, posterior and inverse references](work/issue-62-gp-free-parameters.md); installed example and exact-only report | Yes, explicit additional-family schema; exact positive consecutive AMS plots only | [#62] systematic parameters complete; [#5] precision; native qualification separate |
| GEV and LP3 Bayesian, fixed location and shape; estimated log-scale | Classified systematic exact and admitted positive censor records, ties and missing/excluded retained | Supplied one-coordinate Gaussian in log-scale; explicit LP3 reference | Fixed location/shape assumptions; inferred log-scale and distinct posterior/predictive estimands; divergent LP3 moments omitted | [Eight independent exact/mixed references and settings](work/issue-63-scale-only.md) (#101) | Installed explicit `ffa-scale-only-family-bayesian/1` with optional exact-record plots. No precision audit. | [#63]/[#8] further combinations; [#5] precision |
| GP Bayesian, fixed or positive free location; estimated log-scale and bounded EVT shape | Systematic exact and classified left/right/interval censor records with ties, missing/excluded retained | Explicit full correlated latent Gaussian and open shape bounds above -1; fixed location or null | Physical xi and log-coordinate means, distinct finite design estimands, raw predictive moment classification | [Existing independent GP models and references](work/issue-62-gp-free-parameters.md); direct binding and clean-wheel comparison tests | Yes, explicit `ffa-gp-bounded-shape-bayesian/1`; exact positive consecutive AMS plots only | [#62] systematic parameters complete; no classified/censored plots, POT, broader exposure/rating, default priors or precision qualification |
| Other GEV, LP3 and GP Bayesian parameter/prior combinations | Classified exact/censored systematic exposure where the law admits it | Named supplied prior; density-preserving transformations, no rating | Same distinct posterior and precision quantities | [Kernel](../tests/test_distributions.py), [likelihood](../tests/test_likelihood.py), prior/sampler components only; additional family binding and posterior reference checks pending | Pending | [#9]/[#10] further GP exposure and rating combinations, [#63] other family/prior pairings, [#5] precision; POT separate |
| Lognormal fixed-budget diagnostics | Known-scale exact included records, supplied Gaussian prior | Explicit Gaussian prior/proposal and ratio ceiling | Known-scale exact-record conjugate audit of supported requests; genuine divergent upper means undefined | [Reference criteria and historical admissions](wp06-output-precision.md); independent conjugate and mixed-censor checks retained | Yes, explicit `fixed_budget` for the conjugate route; directed reference settings rejected; reflected audit indeterminate without audit draws | [#5] practical independent verification and library-first diagnostics; no automatic model admission |
| Historical threshold positions | One or more declared threshold periods with disjoint fully gauged years where admitted, measured exceedances and accounted non-exceedances | One perception threshold; #89 adds named complete historical periods at multiple thresholds | Empirical AEP for each measured peak; no markers for unmeasured years | [Independent ten-year example](methods/frequency-plots.md#historical-exposure-and-censored-observations); #64 installed source and graphics checks | Yes, LN, fixed-shape estimated-scale GEV/LP3, Gumbel and fixed-location fixed-shape GP with an explicit plotting declaration. [Family checks](../tests/test_family_history_plots.py) | [#7]/[#9] Multiple thresholds with unmeasured exceedances and plots for undated measured peaks remain open |
| Historical count rank bounds | Complete historical exposure at one threshold with measured and count-only exceedances, positive exact gauged maxima and no boundary ties | Explicit `historical_count_rank_bounds` declaration in a matching classified source | AEP ranges on measured exceedances, exact positions for gauged peaks below threshold and no imputed measurements | [Worked example](methods/frequency-plots.md#historical-counts-with-unknown-magnitudes) and [independent coordinate checks](../tests/test_historical_count_bounds.py) | Yes, opt-in with the admitted source and fit | [#7]/[#9] Multiple thresholds with unmeasured exceedances remain open |
| Systematic censor rank-envelope reports | Consecutive systematic years with positive exact peaks and left, right or interval censoring. Explicit informative-year ranking also allows missing/excluded rows, including when all retained peaks are exact. | Classified lognormal with fixed or estimated log-SD, GEV/LP3 with estimated scale and fixed shape, Gumbel or GP with fixed location and shape. Supplied Gaussian prior and source plotting declaration | Rank and discharge bounds without imputation. GEV left censoring has an open lower end. LP3 uses the zero boundary | [Independent closed-envelope rank reference and installed example](methods/frequency-plots.md#systematic-censor-rank-bounds) | Yes, opt-in (#162, #169). Omitted years retain their source rows and have no rank. | [#7]/[#9] Combining these systematic envelopes with histories, counted groups or rating requires separate admission |
| Static frequency reports | Consecutive exact positive AMS, fixed/selected-H GEV, ordinary L-moments and exact-record lognormal (including supplied regional and explicit flat priors), fixed-, scale-only and bounded-shape GEV/LP3 with fixed or free scale, Gumbel or fixed- and bounded estimated-shape GP Bayesian fits (fixed or positive free location); see the preceding rows for historical and censored records. Excludes shared rating. #89 estimated-scale and multiple-threshold reports integrated in #152 | None for deterministic fits. Explicit prior for Bayesian fits | Cunnane positions, actual reported quantiles, completed pointwise bootstrap or posterior quantile limits, SVG, coordinate CSV, static HTML and source snapshots | [Plot conventions and worked examples](methods/frequency-plots.md) | Yes, opt-in; [exact-record Bayesian CLI regressions](../tests/test_frequency_bayesian.py) | [#7] broader workflows and general censored graphics; bounded #70/#152 acceptance and subsequent installed report checks; see #1 for current integration evidence |
| Fixed or estimated log-SD systematic lognormal with supplied regional prior | Classified systematic exact positive and admitted censor records; complete disjoint training-gauge provenance | Supplied location-only Gaussian at fixed scale or bivariate Gaussian with full covariance at estimated scale. Translate the reference without fitting regional data. | Posterior conditional on caller-supplied regional information; true prior custody, no regional estimation or guessed default | [Regional source/settings and independent posterior references](work/issue-63-regional-prior.md) (#90) | Installed explicit `ffa-regional-lognormal-bayesian/1` with optional exact-record plots. No precision audit. | [#63]/[#8] other regional families and overlap rules pending |
| Regional lognormal with classified exposure | Classified systematic, counted and dated historical observations | Disjoint training gauges. Location-only or joint Gaussian translated to the local reference | Conditional posterior, source ledger and applicable divergence warnings | [Prior and independent checks](work/issue-63-regional-prior.md) | `ffa-classified-exposure-regional-lognormal/1`, numerical reports and replay | [#63]/[#9] Declared historical positions or censor ranks permit plots. No marked history or overlapping training data |
| Lognormal Bayesian with historical/grouped exposure | Complete disjoint counted groups, positive-threshold historical periods, known-year exact exceedances and unmeasured counts | Supplied Gaussian prior, fixed log-SD; #89 estimated log-SD with explicit joint prior/proposal; rating separate | Posterior with exposure/counts conserved; numerical precision not assessed | [Classified likelihood](work/historical-exposure-posterior.md) and [installed source/settings](work/installed-classified-exposure.md); #56 independent science disposition and #64 installed/endpoint evidence | Yes, explicit fixed-scale classified-exposure JSON/settings integrated; #89 estimated-scale integrated in #152 | See the separate fixed-shape GEV/LP3 row for #163. [#9] wider combinations, [#5] precision and [#10] wider rating laws remain open |
| Lognormal Bayesian with shared rating | Classified systematic annual observations with exhaustive explicit rating epochs | Fixed or estimated log-SD, supplied Gaussian prior and explicit weighted joint scenario vectors | True-discharge posterior and predictive estimands; numerical precision not assessed; divergent upper means omitted; plots refused | [Explicit shared-rating method](methods/correlated-rating-error.md); #58/#67 independent Gaussian mixture references; #85 estimated-scale installed | Fixed-scale and #85 estimated-scale integrated in #152 | [#10] broader rating/family/exposure combinations, coordinate [#9]/[#5]/[#7] |
| Systematic GEV and LP3 with shared rating | Classified annual observations and explicit epoch membership | Fixed shape, estimated location and log-scale, joint Gaussian prior and weighted scenarios | True-flow predictions, moment warnings and source snapshots | [Independent quadrature and censor checks](../tests/test_shared_rating_family.py) | [Installed settings](methods/correlated-rating-error.md#systematic-gev-and-lp3-with-shared-rating) (#171) | [#10] estimated shape and mixed-frame plots remain unsupported |
| Lognormal Bayesian fixed- or estimated-log-SD historical/grouped exposure with shared rating | Measured groups and dated historical peaks with explicit epochs. An explicitly pooled count can span two or more epochs at either scale setting. | Supplied or independently trained regional Gaussian prior and explicit joint rating scenarios | Integrate whole scenario likelihood and count multiplicities; true-flow outputs; omit divergent estimated-scale means; precision not assessed | [Bounded measured-frame binding and installed examples](methods/correlated-rating-error.md) (#88/#155); independent one- and two-dimensional mixed references | Explicit `ffa-classified-exposure-shared-rating-lognormal/1`; JSON snapshot and replay; whole periods or pooled counts; plots refused | [#10]/[#9] overlapping regional training, true-frame detection and pooling of dated historical periods remain unsupported |
| Low-flow screening and approved paired-censor treatment | Explicit systematic exact/excluded/missing annual maxima; ties, original decimals, real-year exposure and source snapshots retained | No prior for screening; supplied Gaussian prior for fixed-log-SD lognormal fit | Advisory report and separately approved positive censor threshold; no automatic removal or physical-warning-driven selection | Independent USGS MGBT 1.0.7 [statistics](../tests/test_wp07_mgbt_statistic.py), [conditional probabilities](../tests/test_wp07_mgbt_pvalues.py), [screen/adopt/fit evidence](work/installed-low-flow.md) | #94 integrated in #152: explicit screen and adoption commands plus existing fixed-log-SD exposure fit | [#84] bounded workflow complete; historical/grouped adoption, rating, general plots, exclusion-only and partial adoption unsupported; zero law and broader fits separate |
| LN/LP3 zero-threshold inference | Explicit ARR q0=0 threshold category and positive exact systematic cohort | Supplied proper Gaussian in named free coordinates; fixed scale/skew, fixed interior or fitted p0 | Threshold probability summaries and distinct posterior design estimands | Bounded independent ARR implementation; #164 routine/full science and coordinator review passed; native law unresolved | Explicit `ffa-arr-zero-threshold-bayesian/1`; no native defaults, positive threshold, plots or other observation combinations | [#63] (J), [#8], [#1]; [#84] (P) retains source distinctions; native law separate |
| LN/LP3 positive-threshold inference | Explicitly coarsened systematic observations, q0 > 0 and exact exceedances | Fixed log-SD and applicable skew, supplied proper Gaussian conditioned on support, fixed or fitted threshold mass | The category is represented at q0. The continuous law is conditional on exceeding q0. | [Quadrature and jump checks](../tests/test_positive_threshold_posterior.py) | `ffa-arr-positive-threshold-bayesian/1` | [#63] wider data combinations and native laws remain open |
| GEV/LP3 combined exposure and shared rating | Complete measured counts within or across rating epochs. Each dated historical period stays in a single epoch | Fixed shape, estimated location and scale, explicit joint scenarios | True-discharge posterior, exposure and replay | [Independent mixture references](../tests/test_shared_rating_family_exposure.py) | `ffa-classified-exposure-shared-rating-fixed-shape-family/1` | [#10] pooling of dated historical periods, true-frame detection and plots remain unsupported |
| Systematic LN numerical standard errors | Admitted classified annual observations, fixed or estimated log-SD | Explicit supplied prior and eligible Gaussian proposal | Approximate Monte Carlo SE for expected AEP and posterior predictive discharge | [Independent checks](../tests/test_lognormal_mcse.py) | Opt-in `approximate_mcse` in `ffa-lognormal-bayesian/1` | [#5] wider families, quantities and empirical coverage remain open |
| Exact LN with explicit flat measure | Complete positive systematic peaks | Flat in location (P1) or location and log-SD (P2) | Analytic predictive and design quantiles, component return-period limits. P2 omits divergent raw means | [Analytic laws](methods/quantile-estimands.md#analytic-lognormal-fits-with-an-explicit-flat-prior) and [independent integration](../tests/test_flat_lognormal.py) | `ffa-lognormal-explicit-flat-prior/1` with optional analytic pointwise plots for consecutive years | [#63]/[#8] Other laws and non-exact data remain separate |
| Legacy no-prior/default mode | Classified exposure as admitted by specified law | Unidentified native density/bounds/defaults | Posterior only with identified law | Unsupported, no inference of prior from absent settings | Unsupported; reject | [#63] (J) leads scientific specification/disposition; [#1] owner decision; native law separate |
| Undated historical peaks | Separate monitored periods and systematic years. Complete detection above one threshold with declared independent reporting marks | LN with fixed or estimated log-SD, Gumbel or fixed-shape GEV/LP3. Explicit proposal and supplied prior. LN also admits independent regional training | Period likelihood with dated, undated, count-only and non-exceeding years conserved | [Marked-period checks](../tests/test_marked_history_workflow.py) | `ffa-marked-history-lognormal/1`, `ffa-marked-history-fixed-shape-family/1`, `ffa-marked-history-gumbel/1` | [#9] Complete detection and independent reporting marks required. Arbitrary missingness, plots and shared rating remain unsupported |
| POT, new production MCMC, regional model fitting, nonstationarity, WMAwater extensions | Separate future scope | Not specified | No initial delivery claim | Outside current workflow | No | See [compatibility contract](compatibility-contract.md); GP distribution fit is not POT |

See [ordinary L-moment evidence](wp04-ordinary-lmoments-evidence.md) for raw-vs-log inputs and GP
shape/location conventions; [likelihood integration](wp05-integration.md) for source admission;
[weighted outputs](wp06-weighted-output-evidence.md) and [reporting](wp08-cli-reporting.md) for estimands.

## Installed settings and acceptance gaps

The [fit schema declarations](../src/ffa_methods/report_schema.py) distinguish three deterministic
and 23 Bayesian settings formats. A format can select several fits.
The table groups formats by the source and model decisions that change admission.
Names below omit the common `ffa-` prefix and `/1` suffix. See the workflow rows above for
the precise output restrictions. Screening and adoption are separate commands.

| Settings names | Installed combinations | Remaining acceptance |
| --- | --- | --- |
| `gev-fixed-h`, `gev-selected-h`, `ordinary-lmoments` | GEV H=0–4 or explicit selection, Gumbel, LN2, LP3 and fixed/free-location GP. Optional bootstrap. | [#2] explicit controls and refusal reporting delivered. [#1] holds deferred coverage research. |
| `lognormal-bayesian`, `regional-lognormal-bayesian` | Systematic LN, fixed or estimated log-SD. Regional priors require disjoint training data and exactly the fitted coordinates. | [#63] other regional bindings require documented joint prior and overlap rules. |
| `lognormal-explicit-flat-prior` | Exact positive records. P1 needs at least one year. P2 requires at least four nonconstant observations for the reported moments. | [#63] Censoring, thresholds and missing prior declarations are outside these laws. |
| `marked-history-lognormal`, `marked-history-fixed-shape-family`, `marked-history-gumbel` | LN at either scale, fixed-shape GEV/LP3 or Gumbel. Require complete detection and an explicit reporting mechanism. | [#9] Different thresholds and non-independent marks require separate evidence. |
| `fixed-shape-bayesian`, `scale-only-family-bayesian`, `bounded-shape-bayesian`, `fixed-location-bounded-shape-bayesian`, `fixed-scale-bounded-shape-bayesian` | Systematic GEV/LP3 with location only, scale only, location and scale, or bounded shape with independently fixed or free scale and location. | [#8]/[#63] explicitly specify further free-coordinate and prior combinations before selecting them. |
| `classified-exposure-gumbel-gp`, `shared-rating-gumbel-gp`, `classified-exposure-shared-rating-gumbel-gp` | Gumbel or GP with fixed GP location and shape. Historical and grouped data, systematic shared rating or combined measured exposure and rating with explicit count pooling. | [#9]/[#10] Freeing GP location or shape requires separate checks. |
| `gumbel-gp-bayesian`, `gp-bounded-shape-bayesian` | Systematic Gumbel and annual-maxima GP. GP estimated scale with fixed or positive free location crossed with fixed or bounded estimated shape. | [#62] all four GP parameter cases have installed fits. Free GP location or shape with exposure or rating and quantity-specific precision require separate checks. |
| `classified-exposure-lognormal`, `classified-exposure-regional-lognormal`, `classified-exposure-fixed-shape-family` | Disjoint systematic, grouped and known-year historical periods for LN with fixed or estimated scale and GEV/LP3 with estimated scale and fixed shape. | [#9] Other families, shape laws and nonstandard detection need separate verification. [#7] verify plotting ranks and denominators for each additional source type. |
| `shared-rating-lognormal-bayesian`, `classified-exposure-shared-rating-lognormal` | LN with fixed or estimated log-SD and joint scenarios. Measured-frame periods stay within one epoch except for explicitly pooled multi-epoch groups at either scale setting. | [#10] verify each additional family against a whole-record mixture. True-frame detection remains unsupported. |
| `shared-rating-fixed-shape-family`, `classified-exposure-shared-rating-fixed-shape-family` | Fixed-shape GEV/LP3 with joint scenarios, systematic alone or combined with measured-frame periods including [pooled counts](methods/correlated-rating-error.md#pooled-counts-for-fixed-shape-gev-and-lp3). | [#10] True-frame detection requires new evidence. |
| `arr-zero-threshold-bayesian`, `arr-positive-threshold-bayesian` | LN/LP3, fixed scale and applicable skew, proper supplied prior, fixed interior or fitted threshold probability at zero or an explicit positive threshold. | [#63] flat-prior proposals remain separate. A missing prior cannot select a native default. |

The [example inventory](example-inventory.txt) includes settings for each of these formats.
For a new combination, identify its estimator, free coordinates, source and prior, then verify
the specific result quantities against independent references. Check installed replay and a
neighbouring unsupported case. Plot acceptance also requires unchanged numerical and source
files. Track numerical precision under [#5] and published comparisons under [#13].
A remaining combination needs an implementation or a linked owner decision under [#1].
This inventory grants no implicit permission to combine separately supported options.

The [threshold and prior analysis](work/issue-63-positive-threshold-propriety.md) (#167)
specifies when a positive-threshold model is proper and when flat-prior sampling fails.
The [external comparison](external-evidence.md) (#168) checks fixed LP3 parameters against
Bulletin 17B. Nine discharges match. Four printed log discharges disagree using rounded
parameters. Neither analysis establishes a native default or a matched posterior fit.

## Remaining acceptance by issue

Read each row together with its installed combinations above. A supported family alone does
not establish that an exposure, parameter constraint, prior or output can be added to it.
This assessment starts from [main after #209](https://github.com/Chain-Frost/ffa-toolkit/commit/7cdad6157671d7efcc47c077cabd452acff48dbf)
and includes the additions in this tree. [#1] records the separate review and merge status.

| Issue | What still needs verification or a decision |
| --- | --- |
| [#2] | Use the [25-year study](work/wp04-short-record-study.md) to distinguish eligibility failures, sensitivity to the calibration seed, interval availability and coverage given a successful refit. The [record-length study](work/wp04-length-risk.md) measures domain risk. The [paired study](work/wp04-candidate-sets.md) found that a narrower search can lose a valid point estimate. The [1% AEP pilot](work/wp04-tail-coverage.md) found poor interval availability and substantial undercoverage in some cases. The [paired budget and scale study](work/wp04-budget-scale.md) found that extra refits issued more intervals while substantial conditional undercoverage persisted. The [paired sensitivity check](work/ffa-f4.md) compares passing shifts. The [paired 40-year audit](work/wp04-paired-selection.md) separates withholding from coverage. Functional acceptance covers the explicit workflow. Wider coverage research is paused under [#1]. |
| [#5] | [GEV and LP3 tail replay](work/issue5-tail-replay.md) covers exact, fixed-scale synthetic examples. The [fixed-skew](work/issue5-lp3-batch.md) and [bounded-shape](work/issue5-bounded-shape-batch.md) comparisons check agreement with scalar evaluation. [Mixed exposure](wp08-bayesian-cli.md#fixed-shape-gev-and-lp3-exposure) supports opt-in expected AEP and predictive errors with estimated scale. [Mixed-exposure replay](work/issue5-exposure-replay.md) tests both shape signs. The [shared rating extension](methods/correlated-rating-error.md#fixed-shape-gev-and-lp3-with-combined-exposure-and-rating) covers these two quantities for whole and pooled fixed-shape GEV/LP3 exposure. Systematic fixed-shape GEV/LP3 (including scale-only fits) and supplied-prior classified LN also offer these two diagnostics subject to proposal checks. Additional priors, families and other estimands remain open. A predictive-flow error cannot stand in for an AEP error. |
| [#7] | [Historical count rank bounds](methods/frequency-plots.md#historical-counts-with-unknown-magnitudes) cover mixed historical counts at one threshold. Multiple thresholds allow unknown magnitudes confined to the highest band with a measured top-band peak. Lower-threshold counts still need a joint allocation and denominator rule. Further graphics require an explicit observation frame for rating, moving endpoint rules for free-location GP and treatment of the threshold probability mass. |
| [#8] / [#63] | The fixed-shape GEV/LP3 paths allow free location, scale or both. With bounded estimated shape, location and scale can each be fixed or free. Marked LN admits a supplied regional Gaussian independent of the local record and reporting process. Specify joint prior and overlap rules for further regional extensions, and admissible moments before extending the exact-record LN flat laws. |
| [#9] | Marked LN at either scale, fixed-shape GEV and LP3, and Gumbel require complete detection above a constant threshold and independent reporting marks. Extending to other families or detection laws requires checks of likelihood factorisation and period counts. A missing event date alone does not identify a reporting process. |
| [#10] | [Multi-epoch pooling](work/ffa-f67.md) requires explicit year membership and measured thresholds. It covers LN with fixed or estimated log-SD and [fixed-shape GEV and LP3](methods/correlated-rating-error.md#pooled-counts-for-fixed-shape-gev-and-lp3). [Gumbel and fixed GP](methods/correlated-rating-error.md#pooled-counts-for-gumbel-and-annual-maximum-gp) use the same measured count convolution with family-specific support. True-frame detection remains open. |
| [#62] | [Four systematic annual-maximum GP cases](work/issue-62-gp-free-parameters.md) complete the free-parameter scope. Wider combinations remain with [#5], [#7], [#9], [#10] and [#63]. |
| [#13] | The [published GEV comparisons](external-evidence.md#published-gev-fits-from-annual-peaks) include the Styx, Albert and NRFA 55002 series. The [ARR approximation](work/ffa-f3.md) explains Styx. The [Bromfleet cross-check](work/ffa-f3.md#bromfleet-archive-and-independent-posterior-check) excludes literal v5 record identity and tests an independent LN posterior. Authenticate the original Albert record and obtain a [matched posterior case](work/issue13-published-posterior-admission.md). The UK quadratic shape diagnostic is separate from the fitted solver. |

The private qualification programme owns native settings, defaults and controlled comparisons.
The future methods in [#29](https://github.com/Chain-Frost/ffa-toolkit/issues/29) remain separate.
This assessment closes no requirement by omission.

## Shared components, evidence and ownership

| Requirement | Accepted foundation | Remaining requirement |
| --- | --- | --- |
| Python, quality and installation | Distribution `ffa-toolkit`, import `ffa_methods`, CLI `ffa`; CPython 3.11 on any supported operating system is the validation target; retain the required hosted Windows gate and historical qualification receipts | Use [current development commands](development.md); [automatic alpha publishing](publishing.md) follows protected main merges. Stable releases require separate authorisation |
| Source readers and chronology | Legacy/Year,AMS parsing, observation adapters and admitted neutral case-a/case-b fixture/manifest; synthetic custody and tamper coverage | Workflow-specific classification, unit/exposure conservation and settings validation [#9]/[#6]/[#11]; do not alter fixture identity or infer a matching run |
| Five distribution kernels | Probability/quantile/support/log-tail and coordinate tests; [kernel documentation](distribution-kernels.md); admitted report-internal replay | Family binding [#8]; native matching separately |
| Likelihood, prior and shared rating | Exact/left/right/interval, defined historical/counted terms, named densities/joint rating composition; explicit LN binding and executed references | Remaining family/exposure/rating posterior bindings [#8]/[#9]/[#10]; bounded regional and scale-only #90/#101 integrated in #152; further combinations [#63]; no assumed native model |
| Real importance sampling | Full-covariance draws/self-normalized weights, local inverse-curvature builder and explicit gamma-squared covariance scaling; bounded mean MCSE/ESS and actual LN binding | [#4] scaling complete; [#5] practical output-specific accuracy, tail/moment correctness and diagnostics; [#6] installed orchestration. Global ESS is not a tail certificate |
| Scientific basis | ARR/primary references and independently checked equations/tests for admitted components; proposal scaling and precision specification reviewed | [#5]/[#8]/[#9]/[#10] sufficient published mathematics and runtime verification for remaining scope; no restricted material redistribution |
| Independent external validation | Read-only comparators and [archived result identity audit](pyflood2022-archive-identities.md), aggregate-only receipts, synthetic tests and temporary external inputs | [#13] five independent synthetic comparator increments (#61/#71/#74/#75/#79), 17 cases/34 streams/514 numerical comparisons on each Python endpoint across separate source receipts; combined #70 acceptance complete (17 cases, 34 streams, 514 comparisons); #83 preserved all comparison receipts. [Publication-data lineage](pyflood2022-publication-lineage.md) (#77) established; actual fitting settings, priors, censor/tie/jackknife rules, export/chain provenance, reuse admission and genuinely matched published posterior comparisons unresolved. [Reviewed published-posterior admission evidence](work/issue13-published-posterior-admission.md) (#86) defines the currently empty eligible comparison set within the documented publication-linked cohort; no new comparison or native equivalence |
| Reports, plots and guidance | Typed deterministic and Bayesian reports, offline manual, synthetic examples, fitted support and exact source snapshots where specified, deterministic point-fit plots, selected-H and bootstrap graphics, and admitted exact-record lognormal (including regional and explicit flat priors), fixed-, scale-only and bounded-shape GEV/LP3, Gumbel and fixed- or bounded estimated-shape GP Bayesian graphics. Classified lognormal reports cover admitted threshold periods and systematic left/right/interval censor envelopes | [#7] broader reports, general censored positions and additional installed workflows; [#5] practical numerical diagnostics and honest precision reporting |
| Native qualification | Gate machinery and synthetic rejection/admission tests, pending public ledger | Native evidence externally managed; no compatibility or release claim |

For Bayesian output, distinguish quantile at expected source-coordinate parameters, posterior mean
and median of quantiles, inverse expected CDF (predictive quantile), expected F/direct AEP at a
flow, reciprocal expected AEP (not posterior mean return period), pointwise posterior quantile and
return-period limits, and log10-discharge moments when defined. These are not interchangeable.
Statistical flood uncertainty, bootstrap sampling uncertainty and numerical Monte Carlo error must
remain separate. Preserve signed mathematical outputs with appropriate warnings and report undefined
or infinite quantities explicitly; no fabricated finite sentinels.

## Owner decisions

Do not silently reduce delivery to the easiest installed combinations. Continue sufficiently
specified work independently; record the decision and evidence in [#1] before excluding a required
mathematical workflow:

- [#1] retains the [limits of bootstrap qualification](wp04-optimized-h-specification.md#refusal-policy-review)
  after [#2]. Additional coverage studies are deferred.
- [#3]/[#6]/[#8]/[#9]/[#10]: precise family × exposure × supplied/regional prior × shared-rating
  combinations, particularly GP annual maxima versus POT and rating/exposure overlap.
- [#63] (J) owns no-prior/default and LN/LP3 zero-threshold evidence/specification; [#84] (P) owns
  screening/source zero distinctions but not a zero-threshold law. [#9] (K) owns unknown-year historical
  evidence/specification. [#1] retains explicit owner approval of any initial-delivery scope disposition. Unknown native laws and controls stay
  unsupported until established; no guessed law or fabricated dates.
- [#7]/[#9]: source-defined historical/censored plotting positions with full exposure preserved;
  any unresolved mathematical plot needs explicit disposition rather than deleting data.

## Final installed acceptance for the delivery tracker

Use the existing [method register](method-registry.json), [shared contracts](shared-contracts.md),
[development quality contract](development.md), distribution verifier, installed smoke and
qualification machinery. This is the checklist for [#1]; [#14] completes the planning crosswalk,
not the calculation work.

- [ ] Every required row has an approved explicit configuration, linked owner and accepted
  implementation/verification, or an owner-approved mathematical scope/evidence disposition with
  a linked outstanding requirement. Keep unsupported settings fail-closed.
- [ ] Independently verify family/estimator coordinates, support and endpoints, exposure/count
  conservation, units, prior density/Jacobians, rating law, source decisions, explicit bootstrap
  construction and actual posterior inference. Use analytic, synthetic, high-precision or
  appropriately admitted comparisons; quantity-specific tolerances, no universal MC error bound.
- [ ] Measure actual installed representative fit/report wall time and numerical agreement. Ordinary
  workflows should take seconds and genuinely demanding analyses minutes at most; no universal
  accuracy shortcut or blanket certificate requirement. Record data, settings, hardware and timing.
- [ ] Build wheel/sdist on a coherent head and verify resource identity, notices and dataset
  exclusions. Install the wheel in a clean environment outside checkout and execute each admitted
  workflow from files/settings to correctly labelled JSON/CSV/text and supported static plots.
  Verify source/settings hashes, version and method identity; no supplied-particle mock fit.
- [ ] Exercise unsupported/invalid data and settings (missing/excluded/zero, censor, overlaps, units,
  priors, fitted support, numerical failure and existing output directories). Preserve exposure,
  numerical and statistical uncertainty distinctions, F/AEP and each actual estimand; do not
  hide failure or publish misleading partial results.
- [ ] Supply installed help, explanations/references and original rerunnable offline examples for
  every selectable path, with declared assumptions, sources, verification and limitations.
- [ ] Record actual Ruff lint/format, strict Pyright, pytest, build, distribution, clean installed
  CLI smoke and patch whitespace under the current CI policy. Confirm applicable Python 3.11
  qualification and obtain independent final-head review with substantive findings
  resolved. Distinguish local, hosted, skipped and unexecuted checks.
- [ ] Report native qualification separately; externally admitted evidence and the existing native
  gate are required for any equivalence claim, not for independent mathematical delivery.
  Neither planning nor initial delivery authorizes a package release.

[#1]: https://github.com/Chain-Frost/ffa-toolkit/issues/1
[#2]: https://github.com/Chain-Frost/ffa-toolkit/issues/2
[#3]: https://github.com/Chain-Frost/ffa-toolkit/issues/3
[#4]: https://github.com/Chain-Frost/ffa-toolkit/issues/4
[#5]: https://github.com/Chain-Frost/ffa-toolkit/issues/5
[#6]: https://github.com/Chain-Frost/ffa-toolkit/issues/6
[#7]: https://github.com/Chain-Frost/ffa-toolkit/issues/7
[#8]: https://github.com/Chain-Frost/ffa-toolkit/issues/8
[#9]: https://github.com/Chain-Frost/ffa-toolkit/issues/9
[#10]: https://github.com/Chain-Frost/ffa-toolkit/issues/10
[#11]: https://github.com/Chain-Frost/ffa-toolkit/issues/11
[#12]: https://github.com/Chain-Frost/ffa-toolkit/issues/12
[#13]: https://github.com/Chain-Frost/ffa-toolkit/issues/13
[#14]: https://github.com/Chain-Frost/ffa-toolkit/issues/14

[#62]: https://github.com/Chain-Frost/ffa-toolkit/issues/62
[#63]: https://github.com/Chain-Frost/ffa-toolkit/issues/63
[#84]: https://github.com/Chain-Frost/ffa-toolkit/issues/84
