# Issue #13 — published posterior comparison admission and evidence request

Refs #13, #1, #5, #62, #63, #9, #10. Assignment O, 1 December 2026.
Base 163ca0604cb1473a5cda13c41b93cb4e52712ab4 (includes #70 and #83).
This is a read-only evidence disposition, not a fit, new production prior,
redistribution admission, or native Flike qualification. Preserve the completed
[publication lineage](../pyflood2022-publication-lineage.md),
[archive identity audit](../pyflood2022-archive-identities.md),
[deterministic matrix](../pyflood2022-fit-matrix.md) and the five original
synthetic comparator increments (17 cases, 34 streams, 514 comparisons
per Python endpoint). Do not rerun them to resolve a missing external setting.

## Fresh source-content inspection

The version of record [Lerat and Vaze (2025)](https://doi.org/10.1038/s43247-025-02307-z),
Methods eqs. (1)–(4), and its Data/Code availability sections were retrieved.
The latter refer to the same associated repository (reference 60). The
[Zenodo exact version 15208255](https://zenodo.org/records/15208255) was
also retrieved; its v3.2 filename and MD5 agree with the accepted #77
receipt. This is a metadata cross-check, not a repeat archive download.
The earlier December 2024 record is not a substitute.

GitHub's commit lookup resolved the linked upstream v3.2 tag to
[8245b71380daca4043a262eef46b23a3a0dedd9f](https://github.com/jlerat/pyflood2022/tree/8245b71380daca4043a262eef46b23a3a0dedd9f).
This is not the existing later data-object pin
[d603936ae642feef94228b39c33b7307dc236b8e](https://github.com/jlerat/pyflood2022/tree/d603936ae642feef94228b39c33b7307dc236b8e).
Read the contents of the README and all six named scripts at both exact
revisions using GitHub file retrieval; the table records returned Git
blob identities, not an inference from filenames or a claim that the
Zenodo script bytes were freshly verified. None was imported or executed.

| Path under upstream root | v3.2 Git blob SHA-1 | Later pinned Git blob SHA-1 |
| --- | --- | --- |
| README.md | 45f0a406fde36f47f76081c60243f845caba4e98 | 45f0a406fde36f47f76081c60243f845caba4e98 |
| scripts/map_plot.py | 5fd41c1bf743ded1e2141930af2aafed05fadcf0 | 6a6f086bef6df79a1bf6cd8a46a1803eec6dcf4e |
| scripts/propag_plot.py | d70f290a7546fe5c9993f339dc451f4605364ad7 | 04c39206d048d2b93c875bfd15cff421ebcebb49 |
| scripts/regional_floods_maps.py | 9fb4bb765b232e25fa2d8c5afcaad0acfb8ca08d | 09620e34eecf1c4f0c652155030b0a890116c98f |
| scripts/regional_floods_stats.py | e21ffc165a1842780f135b77e3ff104f4b83eb92 | 1179b0b966b37a2d1ca9c863a425cf2a447ccc90 |
| scripts/scatter_plot.py | 2debf2e3ca8141134444b1ec8b1ecd9866b8930e | 75bb0c5634e699fb6addbeedadc82eea0047f7b9 |
| scripts/surprise_plot.py | 2fc473f2fcc6a49afb313ec4119afaf294f347fa | e55e7deb78a1661507a93b7276342241a6009c3c |

The README identifies the scripts as figure-generation utilities. At both
pins the inspected imports and data-loading paths concern plotting,
spatial/summary/regression work and previously calculated outputs; no
Stan likelihood, prior specification, fit launcher or chain identity was
found in those files. At the tag, the environment YAML (blob
872308f92ad00b2d77a589e5bf6b73c08860728d) and project configuration (blob
dc7cb7edcb2cce31b403304c379e59c5d9197a34) do not declare Stan tooling.
These findings extend the previous filename inventory, but cannot rule
out unpublished code or fitting material in other repositories.

In particular, the tagged surprise plot (lines 84–146, 361–364) reads
existing archived results for both families and censor choices and
summarizes the precomputed surprise field by regional event. The tagged
regional statistics script (lines 36–92) selects uncensored GEV results
and reads those values. These are downstream figure selections, not
evidence of which annual observations entered each posterior. The map
script reads archived ALL results, not new posterior samples. Plot
quantiles across events must not be treated as posterior credible limits.
Neither the figure filters nor the presence of a finite archived value
proves the input selection, fit convergence or exact export identity.

Public searches for a paper-linked Stan fitting implementation did not
identify an authenticated alternative. The original historical #55 work
was transferred to Toolkit #13; no new settings receipt was found in its
retained discussion. This is a bounded search, not proof that no source
exists. The paper's code availability declaration makes the corresponding
author the primary evidence acquisition route.

## Eligibility ledger: no admitted cases

The raw peak records in the two v5 archives are byte-identified as in
#77; the censored archive is not a second independently observed sample.
Prior audits cover all eight archive/variable/family blocks, including
unresolved runoff surprise identities. They are retained, not rerun.

The published Methods report Stan No-U-Turn sampling (NUTS), 10,000
parameter samples, fitting all available annual maxima and separately
omitting the selected year. These are reported methodological settings,
not verified chain counts, warmup, effective sample sizes, exact retained
draws, preprocessing, constraints or bindings to archived cells. The
Fig. 1 caption attributes Woodlawn's 1% AEP estimate to a local flood
study (reference 70), so that estimate is excluded from this cohort.
Other plotted 1% AEP estimates and regional summaries use the same
study data; they are not additional authenticated posterior runs.

| Candidate block (both full and leave-year-out fits) | Established | Blocking evidence or model mismatch |
| --- | --- | --- |
| Exact GEV, peak flow | Likelihood form, ARR shape sign, nominal prior family, F=.99 posterior design mean | Actual model source and prior support, selected exact vector and scaling, chain/export binding; current Toolkit prior differs |
| Left-censored GEV, peak flow | Same, with nominal lowest-20% censor treatment | All exact GEV gaps plus thresholds, ties, censor representation and per-omission recomputation |
| LP3, peak flow, both censor variants | Sensitivity family, associated archive fields | Actual log base/reference, location/scale/skew coordinates and priors, likelihood support, fitted records, censor and chain/export binding |
| Ten-day runoff, both families and censor variants | Separate variable and archived fields | Same respective model/selection gaps, variable-specific units and membership, plus unresolved archived surprise identity inconsistencies |

The frozen eligible case set at this disposition is empty. No station,
year, archived scalar, fitting tolerance or posterior target is chosen
by looking at agreement with Toolkit. No comparison attempted, no
numerical pass/failure recorded. This does not remove any future case
from the owning issue. Data rights and read-only execution approval
remain independent from model eligibility. Eligibility is per fit and
output: a verified full-fit mean or credible limit can qualify without
an omitted-year fit, provided its own provenance, mathematical and
numerical gates are met. An omitted-year quantity can likewise qualify
on its own; surprise requires both corresponding fits. None presently
qualifies within the publication-linked cohort.

## Why the prior mismatch is substantive

Use the article's ARR kappa with EVT xi=-kappa; scale alpha>0,
location tau and eta=ln(alpha). The stated raw-coordinate prior is
proportional to a Normal density in kappa (mean zero, SD .2) times
constant location and raw-scale factors on their actual support A.
In (tau, eta, xi) coordinates the corresponding density is proportional
to exp(eta) * Normal(-xi; 0, .2) * I[(tau,exp(eta),-xi) in A].
The sign reversal has unit absolute Jacobian. If xi=a+(b-a) logistic(z),
the further Jacobian is (b-a) logistic(z)(1-logistic(z)), and any
truncation must be exactly the source support, not a chosen convenience.
Neither this transformed law nor unspecified flat-prior support equals
a proper Gaussian in (tau,eta,z). A constant density on unbounded
location and positive raw scale may define an improper prior measure,
not a probability distribution. Confirm the source's actual constraints;
do not infer finite bounds merely to normalize the prior. For an
improper prior, specify its measure up to a fixed positive multiplier
and preserve its support and Jacobians. For either a proper or improper
prior require a proof for the actual record that the posterior
normalizer Z = integral L(theta) pi(theta) dtheta satisfies 0 < Z < infinity,
including moving endpoints, tied observations and scale/shape tails.
The normalized posterior is L*pi/Z; its expectations do not depend on
the arbitrary prior multiplier. This does not make an improper prior
an admitted Toolkit configuration or its normalizer a model evidence.
For each mean of g(theta), prove integral |g| L*pi / Z is finite;
variance-based MCSE additionally requires the relevant finite second
moment and a justified dependence/CLT condition for the estimator.
A finite sample mean cannot establish these properties.

The existing bounded-shape comparator and estimated-scale law explicitly
use proper supplied Gaussian coordinates. Do not substitute a large
Gaussian variance, arbitrary finite shape limits, or a fixed shape for
the unknown published prior. The same objection applies to an LP3
posterior inferred only from the family name. A newly specified prior
binding, if needed once evidence is received, belongs to its model
owner and requires independent mathematical and installed validation.

For p=.99 the published target is the posterior mean of Q(p|theta),
not Q(p|E[theta]), a posterior median, the predictive inverse or a
mean of observed peaks. For full and omitted-year means A and J,
the reported surprise target is ln(A)-ln(J), requiring positive finite
means. Even a ratio from exactly the same posterior samples is not a
substitute for these two separate fits.

## Minimum acquisition package (author or archive custodian)

Request a small reference package for at least one uncensored GEV
peak-flow station's full fit and, if available, a verified leave-year-out
fit, preferably including the censored and LP3 counterparts. Do not
reject an otherwise eligible full-fit output solely because the omitted
fit is unavailable. Request the following for each available fit/output:

1. Actual Stan model and preprocessing/export source with immutable
   revision or file hashes, Stan/interface versions and run configuration
   (parameter constraints, priors including transformations/truncations,
   initializations, chain count, warmup, retained draws, thinning,
   adaptation controls and seeds where retained).
2. Exact input vector for each fit, ordered station/year keys, variable,
   units, normalization/reference, data version, included/excluded flags,
   missing/zero handling and the omitted row key; hash canonical inputs
   and record threshold derivation, interpolation, tie and recompute
   rules for censored runs. No reconstructed missing years.
3. Explicit linkage from each fit input/configuration to its chain(s)
   and the corresponding archived ALL/JACKKNIFE/CI5/CI95/SURPRISE
   cells; full posterior draws or reproducible sufficient reference
   quantities with chain diagnostics, divergence/treedepth information,
   R-hat, quantity-specific ESS/MCSE, export precision, interval
   definition and any output filtering/failed-fit handling.
4. Clarify the 43,946 versus 42,946 publication count and year-label
   discrepancy, and the existing runoff surprise exceptions, without
   changing the source records. Confirm rights for this controlled
   use and any sanitized reference redistribution separately.

The corresponding author is identified on the version of record.
Request original inputs/settings or an author-generated sanitized
replay/receipt tied to the original run. No author contact has been
made; the coordinator or authorized data custodian should send it.
Keep third-party data and code outside the public tree. If the author
cannot identify a historical run, a new explicit reproducible reference
may be useful as a new independent study, but not as validation of
the historical published numerical values.

## Prospective execution gate (not yet an admitted protocol)

Before examining reference numerical agreement or executing Toolkit,
independently review and commit a frozen manifest: exact eligible keys,
run and input hashes, the actual prior measure (normalized if proper,
otherwise specified up to a fixed positive constant) and exact support,
observation law, coordinates/units, posterior propriety, output-specific
integrability, reference method, diagnostics/refusal criteria, fixed
streams and sample budgets, quantity-specific precision targets and
multiplicity allocation. Separately record source-law identification,
mathematical reference admissibility, and actual Toolkit implementation
support. If Toolkit supports proper priors only, classify a verified
improper source law as unsupported implementation, not missing source
settings or mathematical invalidity. No arbitrary bounds or prior
replacement. Admit each fit/output independently; for surprise both
corresponding fits must qualify. No substitution or silent omission.
Refuse missing provenance or unsupported settings before execution,
separately from numerical failure.

Distinguish three comparison targets and report each disposition separately:

- Functional comparison: Toolkit versus a fresh independently calculated
  posterior functional under the same authenticated law. Independently
  derived quadrature or sampling needs its own justified numerical bounds.
  Agreement does not establish accuracy of any historical estimate.
- Historical numerical comparison: Toolkit or the fresh reference versus
  the historical archived estimator as an approximation to that functional.
  Require original run/input/output binding and justified historical
  sampling/integration uncertainty as well as exporter rounding or a
  justified deterministic reconstruction bound on the historical error.
  A fresh chain's MCSE cannot stand in for the historical chain's MCSE;
  missing historical numerical uncertainty leaves this comparison
  indeterminate even if the fresh functional comparison passes.
- Estimator/export replay: authenticated historical draws and estimator,
  filtering and serialization rules permit an independent replay of the
  historical estimate with justified arithmetic/rounding bounds. A replay
  can establish export identity without establishing historical chain
  convergence or accuracy relative to the population functional.

Do not execute archive-supplied scripts or use production functions as
oracle. Independently evaluate likelihood and prior transformations;
execute actual Toolkit workflows only where the matched law is supported.
For raw mean design Q(.99), establish absolute first moment and an
appropriate numerical uncertainty procedure (e.g. valid chain-specific
mean MCSE with finite second moment and justified dependence/CLT).
For credible limits compare the correct inverse probability and bound
the inverse value itself, using justified tail probability or rank
uncertainty transformed into a discharge interval. Generic ESS or
rank uncertainty alone does not establish inverse-value accuracy.
If raw mean exists but ordinary variance does not, an ordinary Gaussian
MCSE is not justified. For surprise propagate separately qualified
strictly positive finite A and J intervals:
[ln(A_lo)-ln(J_hi), ln(A_hi)-ln(J_lo)], with joint coverage across both.
Refuse nonpositive lower or nonfinite endpoints rather than clipping.
Keep exporter rounding separate from historical sampling uncertainty,
fresh reference integration/sampling uncertainty and Toolkit error.

For a predeclared tolerance delta in the chosen quantity/units, justify
simultaneous bounds [T_lo,T_hi] and [R_lo,R_hi] for the chosen comparison
endpoints, incorporating all relevant uncertainty components above.
Their difference is bounded by [T_lo-R_hi,T_hi-R_lo], without assuming
independence. A pass requires the entire difference bound to lie in
[-delta,+delta]; a disjoint bound is a numerical mismatch; partial
overlap is indeterminate, not a pass. Unavailable or invalid bounds
remain indeterminate for that target. Do not select delta from observed
disagreement or substitute hydrological credible intervals for numerical
error bars. Actual numeric tolerances and budgets require eligible
quantities, conditioning and justified reference uncertainty; none are
frozen for a nonexistent case.

Record separately: missing provenance, rights not admitted, model/prior
mismatch, unsupported Toolkit settings, invalid reference diagnostics,
mathematical support or moment refusal, numerical admission refusal,
execution error, unresolved precision, and numerical disagreement/pass.
Aggregate sanitized receipts only; no original station rows, chain
draws, archive members, upstream code or private correspondence committed.

## Status and review

Fresh source inspection and blocker specification only. No new
posterior computation, external data download, production code, tests,
dependencies or packaging edits. Existing comparator/quality receipts
retain their original scope. The independent evidence review of the
initial head 8d44dfb9f777f0ff1e5b3fc93fc4e1a0a1f8afd6
([review](https://github.com/Chain-Frost/ffa-toolkit/pull/86#pullrequestreview-6121139408))
accepted the zero-eligible-case blocker within this cohort but required
M1–M3/L1 corrections. It was a COMMENT, not a formal approval. The
corrected document requires renewed exact-head review; #13 remains open.

Scientific model-owner review queue, checked 1 December 2026, distinct
from this evidence document and earlier accepted #76/#78/#70:

| Candidate | Head at check | Requested scope / disposition |
| --- | --- | --- |
| [#85](https://github.com/Chain-Frost/ffa-toolkit/pull/85) | e3373f61059374fa66ac07212cb35a8c7e41d400 | Estimated-scale shared rating; request #13 comment 7292701280 predates #86. Pending science review. |
| [#88](https://github.com/Chain-Frost/ffa-toolkit/pull/88) | e2c6e1ab8448b82ef314b9392f6a34dac79fd3bd | Stacked measured-frame exposure/rating; requests 7292782171, 7292881322. Review with #85 without repeating common tests. Pending. |
| [#92](https://github.com/Chain-Frost/ffa-toolkit/pull/92) | 92e7a2779e50cd38d70a7a5bf1c09dd9ee13807f | GP free location/fixed shape, moving support and inverses; request 7292836357. Pending. |
| [#89](https://github.com/Chain-Frost/ffa-toolkit/pull/89) | b74f8afb5b9b33e7676ac51518b79f054288b4f4 | Historical/grouped estimated scale, propriety, likelihood multiplicities and reference; request 7292896164. Pending. |
| [#93](https://github.com/Chain-Frost/ffa-toolkit/pull/93) | 8e492634a101e06466b1382b4ff29ba8d1f89c5f | Fixed-parameter GP probability precision, enclosure/rare tails/actual replay; requests 7292853213, 7293023158, 7293044156. Pending. |
| [#102](https://github.com/Chain-Frost/ffa-toolkit/pull/102) | ec9b69e78509ea3bf0551c2b1b798d66e975cbf4 | Stacked bounded estimated-shape GP; request 7293166679. Review with #92, preserving separate shape admission. Pending. |

These are dated coordination identities, not permanent approved refs.
Recheck live heads, candidate evidence, independent review and applicable
quality gates before each scientific disposition. Do not pre-approve
candidate models or repeat accepted synthetic comparators. Keep the
external blocker and new model reviews distinct; coordinator/authorized
custodian owns external evidence acquisition. No native claim or merge.

## Further source screening after #209

[ARR Book 3 v4.2](https://www.arr-software.org/pdfs/ARR_190514_Book3_V4.2.pdf),
§2.8.7.1, identifies the Albert input as an installed Flike data file.
A search by the exact filename and gauge name located the printed example
but did not authenticate the installed bytes. Retain the [transcription
sensitivity analysis](ffa-f3.md) and keep the original record unchanged.

The [nsRFA Saint-Martin example](https://cran.opencpu.org/web/packages/nsRFA/vignettes/BayesianMCMC_reg.pdf),
pp. 2–3, is a useful counterexample to automatic admission. Its historical
vectors use four perception thresholds. The printed rows include a peak equal
to its threshold and a smaller peak below its associated threshold. Treating
every listed magnitude as a strict exceedance would change the record.
The fit also estimates GEV parameters with its own MCMC configuration.
The call alone does not establish the same joint prior and constraints as an
installed fixed-shape exposure fit. Require an explicit classification rule,
matched parameter law and identified posterior statistic before comparison.
No records or third-party scripts were imported. Neither search supplies a
matched posterior reference or closes #13.
