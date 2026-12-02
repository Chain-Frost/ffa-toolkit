# Assignment E — ordinary L-moment library assessment

Refs [#5](https://github.com/Chain-Frost/ffa-toolkit/issues/5#issuecomment-7330365042),
[#104](https://github.com/Chain-Frost/ffa-toolkit/pull/104). Separate from optimizer PR #135.
Inspection 2 December 2026; held parent 0a4150f21dfae79f34d06e5b97f330c95f96ca65. This is a dependency and method assessment,
not a change to the ordinary estimator, shifted LH, bootstrap, low-flow statistics or installed package.

## Decision: retain the existing published estimator implementations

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
`tests/test_ordinary_lmoments.py`, `tests/test_gev_lh.py` (verify actual paths in tree)
and the WP04 evidence files. The LP3 and GP special boundary formulas solve real representability
and support problems; do not change their acceptance just to match a candidate library.

## Validation and performance status

Source/licence/requirements and estimator conventions reviewed; analytic check values above
follow directly from the defining order-statistic formulas. No executed lmo numerical
comparison, installation test or measured runtime yet; no speedup claimed. To complete a
candidate comparison, use isolated Windows CPython 3.11 runtime environments with the same
resolved NumPy/SciPy versions, one with lmo==0.14.2. Record pip resolution/install and import
results (including any SciPy extension side effects); compare H=0 L1–L4 on the public examples,
smallest admitted sample sizes, ties, affine transformations and independent population grids.
Pass candidate sample moments into the specified parameter laws (not MLE/GMM); compare
parameters and independently computed design quantiles with existing analytic tolerances.
Include actual GP support, nonzero skew, geometric Normal limit, and fixed-location cases.
Measure repeated paired warm sample-moment and full ordinary fit times, exact sample size,
versions and processor. Keep all existing test tolerances and restrictions. Do not add candidate
to runtime, dev extras, shipped notices or CI solely for this assessment. Existing shifted LH
and hydrology-specific code remains unchanged.

A favorable future runtime measurement is necessary but not sufficient: the optype conflict,
global extension behavior and failure/estimator contracts must also be resolved, and dependency
admission separately approved. The present recommendation is to retain the compact existing
published formulas and shared sample estimator.
