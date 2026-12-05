# Assignment E — ordinary L-moment library assessment

Refs [#5](https://github.com/Chain-Frost/ffa-toolkit/issues/5#issuecomment-7330365042),
[#104](https://github.com/Chain-Frost/ffa-toolkit/pull/104). Separate from optimizer PR #135.
Inspection 2 December 2026; held parent 0a4150f21dfae79f34d06e5b97f330c95f96ca65. This is a dependency and method assessment,
not a change to the ordinary estimator, shifted LH, bootstrap, low-flow statistics or installed package.

## Initial decision (superseded in part by the follow-up below): retain the existing published estimator implementations

Do not add a dependency at this time. `lmo` is a plausible permissively licensed sample L-moment
library, but its released package cannot coexist with our current normal development requirements
without resolving a dependency conflict, and it does not eliminate the hydrologic convention,
support and stable inversion work. Do not use SciPy's default distribution `fit` (MLE), or substitute
a generalized moment fit for the specified exact L-moment conditions. The existing H=0 calculation
is already shared with H=1–4 GEV; it is a short unbiased order-statistic/gap calculation, not a
general arbitrary-precision engine. Retain the independently established nonzero-skew/support,
reference-invariance and GP near-boundary regressions. If removing any of those special cases is
proposed later, assess material supported engineering inputs separately, with explicit refusal
rather than changing the estimator. No new dependency approval is requested on this evidence.

## Library evidence

- [lmo 0.14.2 PyPI release](https://pypi.org/project/lmo/0.14.2/): released 27 August 2024;
  beta, Python >=3.10.1,<4, wheel is platform-independent. This is the latest released version
  observed at assessment, over two years old; the upstream repository is not archived but recent
  default-branch commits visible in November 2025 were CI/dependency maintenance. Compatibility
  with current Windows Python 3.11, NumPy 2.4 and SciPy 1.16 is not established by metadata alone.
- [Tagged BSD-3-Clause LICENSE](https://github.com/jorenham/Lmo/blob/v0.14.2/LICENSE) and
  [tagged packaging metadata](https://github.com/jorenham/Lmo/blob/v0.14.2/pyproject.toml)
  agree on permissive licence. Version 0.14.2 requires NumPy >1.24, SciPy ^1.10.1 and
  optype[numpy] ^0.6.1, plus typing_extensions <5 on Python <3.13. The NumPy/SciPy lower
  bounds do not conflict with toolkit bounds, but optype >=0.6.1,<0.7 conflicts with
  optype >=0.14.0,<0.16 required by the current scipy-stubs 1.16.3.3 (actual #130 Windows
  install log, run 46777273968, job 143105945030). No single resolver solution with those
  selected versions. Do not downgrade the supported SciPy/stubs or remove strict typing to
  accommodate an optional sample statistic. Test candidate in a separate evaluation environment
  without dev extras only if useful. A future supported release must undergo fresh review.
- [Tagged sample implementation](https://github.com/jorenham/Lmo/blob/v0.14.2/lmo/_lm.py):
  `l_moment(a, [1,2,3], trim=0)` uses a sorted-sample weight matrix with a NumPy inner product.
  It estimates untrimmed Hosking L-moments, not product moments. It does not inherently provide
  our explicit gap-based cancellation protections, source validation or fitted-support policy.
- [Tagged SciPy extension](https://github.com/jorenham/Lmo/blob/v0.14.2/lmo/contrib/scipy_stats.py):
  `l_fit` is a numerical L-MM/GMM fitter which can initialize from distribution.fit, computes
  conditions using the length of the full parameter vector, and can include extra moments.
  MLE initialization itself is not MLE estimation, but fixed-location LN2/GP specifically require
  two conditions, not a generic three-condition optimizer. The extension's loc/scale helper can
  substitute loc=0 or scale=1 for invalid results, unlike our explicit failure policy. The package
  [installs contrib extensions at import](https://github.com/jorenham/Lmo/blob/v0.14.2/lmo/__init__.py),
  extending shared SciPy classes; avoid unnecessary global modifications.
- [lmoments3](https://pypi.org/project/lmoments3/) is GPL-3.0-or-later, excluded by AGENTS.md.
  Do not copy or translate its implementation; the separately licensed underlying Hosking Fortran
  does not change this project policy for lmoments3.

## Convention and independent comparison plan

For complete, finite, equally weighted exact observations, the common ordinary moment calculation
is the unbiased Hosking order-statistic estimator. `lmo.l_moment` with trim=0 is the candidate
for this calculation only. A general-purpose `l_fit` is not an equivalent substitute by name.
Existing FFA functions use these conventions:

| Family | Sample and exact conditions | Independent check |
| --- | --- | --- |
| Gumbel | Raw Q; L1 and L2; scale=L2/ln(2), loc=L1−EulerGamma*scale | Q=[1,2,3,4,5] gives L1=3,L2=1 |
| LN2 | Raw positive Q, L1 and L2; zero discharge location; sd_ln=2 erfinv(L2/L1); mu_ln=ln(L1/reference)−sd_ln²/2 | Q=[1,2,3] gives L1=2,L2=2/3; match Normal-law quantiles, not log-space L-moments |
| LP3 | L1–L3 of ln(Q/reference); signed Pearson III; exact regularized beta inversion, not arbitrary approximate fit; preserve Normal limit and support | Q=[1,2,4] gives L1=ln(2),L2=2ln(2)/3,L3=0; compare positive/negative skew population-grid cases to independent gamma quantiles |
| GP free loc | Raw Q; L1–L3; xi = −Hosking kappa; fitted support must contain observations | Q=[1,2,3] gives L1=2,L2=2/3,L3=0, Uniform(0,4): xi=−1, scale=4, loc=0 |
| GP fixed loc | Raw Q; two conditions L1,L2, loc explicitly fixed; positive scale and finite first moment | Same Q with loc=0 gives same Uniform(0,4); include positive and negative shape cases |
| GEV shifted LH | Wang's H=0–4 sample and population definitions, shape sign and selection rule | Do not replace with generic trim solely on the basis of similarly named LH moments |
| MGB/low-flow | Hydrologic statistic and refit orchestration | Keep method-specific statistic, existing NumPy/SciPy p-values and acceptance |

Existing independent population-grid and adversarial tests are in
`tests/test_ordinary_lmoments.py`, `tests/test_gev_lh.py`
and the WP04 evidence files. The LP3 and GP special boundary formulas solve real representability
and support problems; do not change their acceptance just to match a candidate library.

## Executed Windows 3.11 evaluation — 2 December 2026

[Focused validation run 46780239009](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46780239009),
job 143116189615, validation tree `11c1fc2e0d6af8e8ff6c38f041efb2387d34afb2`.
Reproduction scripts are retained on `validation/issue-5-assignment-e`, not production.
Windows 10.0.26100, AMD64 Family 25 Model 17 Stepping 1, 4 logical CPUs, CPython 3.11.9,
NumPy 2.4.6, SciPy 1.16.3. In a clean installed runtime-only wheel environment,
`lmo==0.14.2` installed and imported with optype 0.6.1. The separate project dev environment
resolved optype 0.15.0 and SciPy stubs 1.16.3.3, confirming the differing requirements.
No production requirement was changed. Focused independent optimizer and ordinary L-moment
tests passed (123 tests, 7.84 seconds), strict Pyright passed.

The evaluation replaced only the shared H=0 sample-moment call with `lmo.l_moment` (trim=0),
leaving the exact existing distribution inversion, transformations and support rules in place.
For each family, the deterministic 200-point midpoint population quantile grid uses maintained
SciPy Gumbel/lognormal/gamma/GP quantiles; compare fitted parameter values and estimated
quantiles at F=0.5, 0.9, 0.99. This is not an assessment of generic `l_fit` equivalence.

| Family / configuration | Maximum absolute fitted quantile difference (m3/s) |
| --- | ---: |
| Gumbel | 0 |
| Lognormal | 1.78e-14 |
| LP3 positive skew | 2.66e-14 |
| LP3 negative skew | 0 |
| GP free location, positive shape | 0 |
| GP fixed location, negative shape | 0 |

The ordinary small/tied samples agree within floating-point roundoff. Exact constant samples
and large-offset affine samples reveal cancellation in the candidate's direct inner product.
For [1e12, 1e12+1, 1e12+2], exact L2=2/3 and L3=0; current implementation returns those values,
while lmo returns L2=0.6666685080016729 and L3=9.80425904042459e-5. For four identical
1e12 values, exact L2–L4=0; lmo gives -3.0517578125e-5, 3.0517578125e-5, 0.0001220703125.
These are deliberately stressed numerical cases, not claimed representative flood records.
The existing gap-based formula also preserves ordinary zero L-moments exactly for arithmetic
series, unlike lmo's small residuals. This supports retaining explicit application validation
and stable published sample formulas; it does not establish that every library workaround
would be inappropriate.

Warm sample-moment timings (L1–L4, lognormal quantile grids, best of three repeats of 100 calls;
seconds per individual call, excludes distribution inversion, startup and reporting):

| Sample size | Current | lmo | Sample calculation speed-up |
| ---: | ---: | ---: | ---: |
| 30 | 0.000153564 | 0.000026652 | 5.76x |
| 100 | 0.000494578 | 0.000029545 | 16.74x |
| 1000 | 0.005217876 | 0.000072120 | 72.35x |

The measured vectorized speed-up is real for this isolated statistic, but absolute savings
are under half a millisecond at n=100. Full ordinary-fit and bootstrap runtime improvements
have not been measured; do not extrapolate sample-moment timings to full engineering fits.
The package's incompatible development dependency, import-time extension and estimator
semantics are more consequential than this saving for a single ordinary fit. Retain the
existing implementation and no new runtime dependency. A future dependency-admission
proposal (e.g. for a proven high-volume bootstrap bottleneck) must address the resolver,
support/estimator correctness and actual end-to-end benefits before adoption.


## Follow-up: SciPy-first and independent inversion review (2 December 2026)

Owner follow-up reopens the assessment. The earlier evaluation compared sample L-moment
calculations only, not independent parameter inversion. It omitted the already available
[`scipy.stats.lmoment`](https://docs.scipy.org/doc/scipy-1.16.3/reference/generated/scipy.stats.lmoment.html).
The exact SciPy 1.16.3 tagged source implements unbiased probability-weighted sample
L-moments; order 3 and above return ratios by default. Use `standardize=False` for the
existing raw L-moment contract. It is a first-choice candidate requiring no new dependency.
The 1.16.3 implementation uses weighted sums of order statistics, so ordinary centering
and scaling must be assessed for offset/overflow cancellation; do not add a bespoke
numerical rescue algorithm. Existing independent U-statistic, tied, small-dispersion,
large-record, support and fitted-quantile checks remain the qualification basis.
H>0 Wang shifted LH is distinct and is not replaced by this API.

SciPy distribution `fit`/method MM do not implement L-moment fitting: the supported
estimators are maximum likelihood, conventional product moments and (in stats.fit)
maximum product spacing. Keep the specified L-moment equations; use the library's
special functions and root solvers where exact family inversion is necessary.

Established alternatives:
- [Original IBM/Hosking LMOMENTS 3.04, StatLib distribution](https://lib.stat.cmu.edu/general/lmoments)
  is directly accessible. The original bundle includes DISCLAIM.TXT with explicit
  permission for use, copying, modification and distribution for any purpose subject to
  preserving copyright and permission notice. It provides PELGUM, PELGEV, PELPE3 and
  PELGPA. A separately pinned original-source wrapper (not a copy of the GPL Python
  translation) is possible; assess approximation error and Windows build/packaging
  cost before proposing adoption. No executable or data file imported.
- [Hosking's R lmom 3.3](https://cran.r-project.org/web/packages/lmom/index.html)
  is maintained by Hosking (2026-03-24 release), includes the family inversions and
  has Common Public License 1.0 terms plus an R/compiled dependency. Not approved for
  production use. The [manual](https://search.r-project.org/CRAN/refmans/lmom/help/lmom-package.html)
  traces those routines to the original Fortran.
- [pyextremes](https://georgebv.github.io/pyextremes/user-guide/11-moments/) wraps
  lmoments3 for L-moment fits; its permissive wrapper licence does not remove that
  GPL dependency, and its L-moment fitting does not fix parameters.
- [lmoments3 distribution API](https://lmoments3.readthedocs.io/latest/distributions.html)
  independently estimates Gumbel, GEV, Pearson III and free-location GP. Its generalized
  Normal is a three-parameter family, not the specified zero-location raw-discharge LN2;
  its GP fit is not the fixed-location two-condition estimator. Use independent
  SciPy quadrature of the defining population L-moment integrals and numerical root
  inversion for the constrained variants. Distinguish approximations in Hosking-style
  fits from exact matching of the published L-moment conditions.

A private evidence workflow in Chain-Frost/FFA-methods
(`validation/toolkit-lmoment-libraries`, commit `c0e14c483b7b64e25be63c30acf160497f801a1d`)
was prepared against public Toolkit `5e9d68523558871fc58b09b606bf9f7829dce849`.
It uses separate Windows CPython 3.11 environments for the Toolkit and external
lmoments3 1.0.8 comparison, transfers only synthetic case/result JSON, checks independently
integrated population moments with SciPy, and tries a simple centered/scaled SciPy
H=0 estimator against the unmodified Toolkit regression tests. No GPL code, requirement
or test dependency enters the public production repo. The evaluation completed; the results and disposition follow.


### Executed independent parameter-inversion assessment

Private evidence run [46782197398](https://github.com/Chain-Frost/FFA-methods/actions/runs/46782197398),
job 143122980822, Windows CPython 3.11.9, NumPy 2.4.6, SciPy 1.16.3 and
external-only lmoments3 1.0.8. Tested exact public baseline
`5e9d68523558871fc58b09b606bf9f7829dce849`. Both the independent fitting
and defining-law quadrature steps completed successfully. The separate
SciPy sample-moment replacement regression step failed three tests (see below);
the overall workflow is therefore red, not a qualification pass.

Thirty-three synthetic cases: deterministic midpoint population-quantile grids
with n=30, 100, 1000; Gumbel, zero-location LN2, GEV shape ±0.2,
Pearson III log-flow skew -1, 0.3, +1, and GP free/fixed location shape ±0.2.
All 33 toolkit fits and independently computed comparison fits succeeded.
For Gumbel/GEV/Pearson III/free-location GP, compare full lmoments3 fits
from sample data. For LN2 and fixed-location GP, solve the defining population
L-moment integral conditions using SciPy quad and root without calling the
toolkit parameter formulas. For each case, independently integrate the
population L-moments of both fitted distributions. Compare quantiles at
F=0.5, 0.9, 0.99, 0.999, mapping LP3 back to discharge.

| Estimator | Cases | Maximum relative quantile difference | Comparison |
| --- | ---: | ---: | --- |
| Gumbel | 3 | 7.16e-16 | lmoments3 |
| LN2 (zero location) | 3 | 5.81e-10 | Independent SciPy integral/root |
| GEV H=0 | 6 | 1.63e-7 | lmoments3 |
| LP3 | 9 | 1.02e-5 | lmoments3 |
| GP free location | 6 | 1.88e-15 | lmoments3 |
| GP fixed location | 6 | 5.98e-14 | Independent SciPy integral/root |

The largest relative discharge difference is about 0.00102% (LP3).
Across all 33 cases the toolkit's independently integrated population moments
matched the sample L-moments to a maximum absolute residual divided by
max(1, abs(L1), abs(L2)) of 4.31e-12. The comparison library's Pearson III
residual reached 1.22e-7 in the same normalization. This is consistent
with the original StatLib PELPE3 documentation's rational approximation to
shape (stated relative accuracy 3e-5) and the PELGEV rational approximation.
The toolkit's exact L-moment equations solved with maintained SciPy special
functions/root finding are independently supported for these cases. Do not
replace them with an approximate fit just because it is from a different library.
This is not a proof for every parameter range, nor native Flike qualification.
The original Fortran source is permission-compatible in principle, but adding
a compiled backend to replace already simple closed-form equations or a
SciPy root solve has no demonstrated advantage. No new dependency recommended.

### Executed SciPy sample-statistic replacement assessment

Using the existing installed SciPy, the temporary H=0 candidate subtracts
the sorted median observation, divides by maximum absolute centered
deviation, invokes `scipy.stats.lmoment(..., standardize=False, sorted=True)`,
rescales and adds the anchor back to L1. Constant records preserve exactly
zero dispersion; invalid samples remain refused. H>0 code unchanged.
Centering eliminates the demonstrated cancellation of the uncentered
SciPy result on [1e12, 1e12+1, 1e12+2] (raw L2 about 0.666626 instead of
2/3); the centered result gives L2=2/3 and L3=0. No new arithmetic algorithm.

Measured warm L1–L4 sample-statistic timings (best of 3 x 100 calls,
same hardware, excluding fit and reporting):

| n | Existing (ms) | SciPy centered (ms) |
| ---: | ---: | ---: |
| 30 | 0.157 | 0.403 |
| 100 | 0.527 | 0.413 |
| 1000 | 5.785 | 0.484 |

Existing ordinary/GEV/LH diagnostics regression selection on the temporary
candidate: **194 passed, 3 failed in 11.24 s**. All three failures are
`test_external_exact_rational_large_l_moments` on near-zero raw fourth
L-moments. The frozen independent references remain unchanged.

| n | L2 (approximately) | L4 absolute discrepancy | L-kurtosis discrepancy (approximately) |
| ---: | ---: | ---: | ---: |
| 1292 | 261085 | 1.70e-9 | 6.52e-15 |
| 1293 | 261047 | 1.51e-9 | 5.77e-15 |
| 1460 | 261223 | 4.01e-10 | 1.54e-15 |

The existing raw-L4 gates require near-zero values to agree to absolute
5.76e-12, 9.91e-13 and 3.66e-11, respectively, despite the much larger
source scale. The corresponding observed L-kurtosis differences are
all below the existing 1e-13 absolute ratio tolerance. First three
moments passed their existing gates; L4 is a diagnostic rather than
one of the three GEV fitted moment conditions. These data do not justify
constructing a new numerical workaround for raw near-zero L4. Retain
the exact references and require owner/reviewer agreement to a coherent,
L2-scaled L4 criterion derived from the existing dimensionless L-kurtosis
criterion before adopting the SciPy candidate. No test tolerance is changed
or excluded in this assessment. No claim of a full passing source refactor
or universal precision is made.

**Recommendation:** use the existing SciPy sample L-moment API for H=0,
subject to explicit disposition of these three legacy acceptance cases.
Keep independently verified closed-form family mappings, use maintained
SciPy special functions and solvers for the two nontrivial inversion
problems (including replacing the remaining GEV bisection loop with
brentq), and keep Wang's published H>0 definition. No GPL dependency,
no Fortran packaging obligation, no replacement of L-moments by MLE.


### Owner-authorized disposition and implementation

The owner authorized proceeding with the scale-aware tolerance and library-first
replacement on 2 December 2026. The three exact rational reference records,
their hashes, target L1–L4 and L-skew/L-kurtosis values are unchanged. Only the
raw fourth-moment test changes its absolute tolerance floor to
`L2_reference * 1e-13`, derived from the unchanged dimensionless
L-kurtosis tolerance. The existing relative raw-L4 term (1e-12) is retained.
L1–L3 and both ratio assertions are unchanged. This is not a general
loosening of estimator acceptance or an excuse to discard independent evidence.

The production H=0 path delegates to the tested SciPy centered/scaled statistic;
H>0 keeps the published shifted LH calculation. The GEV shape bracket and
residual check remain unchanged, but SciPy brentq replaces 80 hand-written
bisections (xtol=1e-14, rtol=1e-14, maxiter=80). The source/CLI estimator
definitions, parameter signs, bootstrap controls and schemas do not change.
Record updated method provenance /2 and the actual SciPy version.
Add a large-offset independent three-point regression to protect the
demonstrated ordinary centering requirement. Final exact-head validation completed as recorded below; the earlier temporary
candidate remains historical evidence.


### Final Windows 3.11 validation and installed performance

[Private evidence run 46784148133](https://github.com/Chain-Frost/FFA-methods/actions/runs/46784148133),
job 143129654539, exact public source `512e1dd3b98fdcf5be8cf15e03b4ef6d74c714a2`,
tree `e1f97e94e4a82d896f7b7b2eb356a767d97c52ef`. Baseline is held #104
`783dbffc0b9b1f9ad0ab30480a662977b606b763` after certificate retirement.
Evidence branch commit `0f0fe991dba644bbdbc13fded72faf02c3ba0181`.
Windows 10.0.26100, AMD64 Family 25 Model 1 Stepping 1, two logical CPUs,
CPython 3.11.9, NumPy 2.4.6, SciPy 1.16.3.
Repository Ruff lint, format, and strict Pyright passed (0 errors, warnings or
informations). All 278 focused ordinary, GEV/LH, support, selected-H, bootstrap,
operational reference and installed-adapter regression tests passed in 20.54 s.
The first candidate's run 46783734973 had 277 passes and one selected-H
frequency report refusal caused by the hardcoded /1 method-version gate.
The corrected report admission explicitly allows /1 and /2, retaining the
successful-selection and all other output checks. No tests were skipped or
excluded in the focused selection.

Rerun of all 33 independent family cases against isolated lmoments3 1.0.8
or SciPy defining-law numerical inversion succeeded. Maximum normalized
defining-law residual 4.32e-12 and maximum relative design-quantile difference
1.02e-5 (LP3), consistent with the prior assessment. No parameter formulas
were substituted or copied from GPL code.

Paired installed CLI benchmark: separate wheels built from the exact baseline
and candidate, separate clean Windows environments with identical dependency
versions; three runs per case per version, alternating order. Identical synthetic
100-observation input and explicit settings bytes (hashes retained in log).
Time includes CLI startup, fitting, output evaluation and reporting; excludes
wheel build, environment setup and installation. All 24 executions succeeded.

| Workload | Before (s) | After (s) | Max relative numeric result difference |
| --- | ---: | ---: | ---: |
| GEV H=0 point fit | 0.9433 | 0.9510 | 6.73e-16 |
| GEV H=2 point fit | 0.9492 | 0.9253 | 3.10e-15 |
| LP3 point fit | 0.9522 | 0.9544 | 8.80e-16 |
| GEV H=0, 1000-replication bootstrap | 1.9648 | 1.6381 | 1.55e-15 |

Each bootstrap version had 1000 successful refits, zero failures. Point-fit
wall times are essentially unchanged (startup dominates); the measured
bootstrap median elapsed time is 16.6% lower. The maximum relative difference
over the 23 paired numerical report rows is 3.10e-15. Row meanings, input
probabilities and units agree. The expected method-version/backend metadata
change is present. These measured differences are empirical, not guarantees
of correct rounding. No native Flike equivalence or complete integrated
qualification is asserted.

**Disposition:** accept the independently verified SciPy H=0 sample statistic
and GEV Brent root solver for review in the held stack; H>0 definitions remain
unchanged. Do not add lmo, lmoments3, Fortran or R as a production dependency.
No new exclusions or workflow changes in production. Routine CI and independent
code review of the current PR head, coordinator integration into held #104,
and applicable integrated acceptance remain separate.
