# Development and remaining requirements

This repository contains the accepted independent mathematical software baseline. Assignments are
activated individually through their owning issues; preserve existing owners and do not infer that
an issue is active merely because it is listed. The package/import names remain `ffa-toolkit` / `ffa_methods`; the command is `ffa`.

Installed deterministic paths include fixed-H GEV L/LH with fitted-support reporting, ordinary
L-moment Gumbel, lognormal, LP3 and explicit fixed/free-location GP, provisional selected-H GEV
and explicit parametric bootstrap. Bounded Bayesian workflows include fixed/estimated-scale lognormal,
fixed- and bounded estimated-shape GEV/LP3, Gumbel and fixed-location/fixed-shape GP annual maxima.
Bounded fixed-scale classified historical/grouped exposure and joint shared-rating lognormal are
installed; the latter refuses plots. Optional frequency reports cover admitted consecutive exact
positive annual maxima, completed bootstrap intervals and classified single-threshold exposure.
Ordinary lognormal fits and the legacy fixed_budget diagnostics remain installed. In the held numerical repair, versioned deterministic certificate settings are withdrawn explicitly; see #5.

Accepted integration #70: `b3309893ac728feeaf2f757205607957ab528f4b`, tree `1439fb75bb3c85cd87aa51d8e4489dbcb6da2b1f`; [post-merge CI](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46423929967) passed all three lanes. Performance #83 subsequently integrated #82 at `163ca0604cb1473a5cda13c41b93cb4e52712ab4`, tree `8e959fed77ad67ea5905cf8e5b2de7f6ac169759`; [combined review and endpoint qualification](https://github.com/Chain-Frost/ffa-toolkit/pull/83#issuecomment-7292511158) passed 1,346 tests on Ubuntu 3.11 and Windows 3.14. [Post-merge main CI](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46517820887) was in progress at this checkpoint; see #1 for subsequent disposition.
This is not final delivery or native qualification.

## Remaining software requirements

- Extend the accepted bounded operational evidence (#66) prospectively for reliability/coverage (#2).
- Simplify numerical components using maintained statistical libraries, verify practical output-specific
  accuracy and representative end-to-end engineering runtime (#5); see [library-first numerical policy](work/library-first-numerics.md).
- Admit free GP location/shape (#62), remaining family/parameter combinations and supplied
  regional priors (#63/#8); extend historical/grouped exposure (#9) and joint rating (#10).
- Extend historical/censored and other supported reports (#7); install explicit low-flow screening
  and separate analyst-approved censor treatment (#84).
- Preserve the five accepted independent synthetic comparators and publication-data lineage;
  obtain genuinely matched published fitting provenance and permitted evidence (#13).
- Resolve or explicitly disposition no-prior/default, zero-threshold and unknown-year historical
  requirements under #1, #63 and #9; unsupported settings remain fail-closed.
- Complete the outstanding workflows and final installed acceptance in the
  [supported-calculation matrix](initial-delivery-matrix.md). The matrix records accepted components,
  installed coverage, linked owners and explicit unresolved scope decisions.

Native executable/settings custody, unknown vendor defaults, controlled reference runs, repeatability
and final compatibility admission remain separately managed restricted qualification work. Native gaps
must not be misrepresented as missing mathematical implementation or as passing native acceptance.
New production methods and WMAwater additions remain future scope.

## Setup and validation

```powershell
py -3.11 -m venv .venv
.venv/Scripts/python -m pip install -e ".[dev]"
python -m ruff check .
python -m ruff format --check .
python -m pyright
python -m pytest
python -m build
python scripts/verify_distribution.py dist
python scripts/smoke_installed.py dist
git diff --check
```

Activate the Windows Python 3.11 environment or invoke its Python explicitly. As directed by the owner
on 1 December 2026, all new software tests and qualification use Windows CPython 3.11 only.
Do not schedule Linux, macOS, other Python versions or cross-runtime comparison runs. Existing
historical evidence remains valid within its recorded scope and need not be repeated solely for compatibility.
Pinned development tool versions and strict typing configuration are in `pyproject.toml`; Ruff uses
120 columns. Run focused tests during development and the complete applicable contract before review.
Routine ready PR and main validation use one Windows Python 3.11 job with a 15-minute total job
limit. The temporary scientific qualification deferrals in [#116](https://github.com/Chain-Frost/ffa-toolkit/issues/116)
have been restored, and the temporary selector and its five selector-only tests are retired.
Run `python -m pytest --routine-comparators --durations=25` for the identical routine scope:
every collected test runs, with seed 87 for the 17 existing issue #13 synthetic comparator cases
(all other test controls unchanged).
A normal `python -m pytest` invocation runs both original seeds, 51 and 87, for those cases.
The existing manual Python quality and release-preparation workflows use that full suite.
Re-run applicable full comparators for substantive inference or mathematical-contract changes;
reconstruct the independent frozen references only when the oracle, case or relevant numerical
library changes or a discrepancy requires investigation. Any future exclusions or changes to
scientific criteria require explicit owner approval. Record results on the owning PR, not a separate
validation PR. Draft PRs skip automatic jobs; reviewed
documentation-only PRs retain the existing preflight-only path. Lint, formatting, strict typing,
packaging, distribution and clean installed-wheel checks remain required. Routine green status does
not establish fresh full multi-seed scientific qualification. Record the actual comparator mode and
completed evidence; run applicable full checks before claiming their qualification or releasing. See
the [CI runtime and regression policy record](work/ci-runtime-budget.md). The required protected-main check is
`Quality (windows-latest, Python 3.11)` after the owner completes the status-check migration from
`Quality (ubuntu-latest, Python 3.11)`. Preserve the remaining protection settings.
A build or green workflow does not authorize a release or publication.

[External evidence](external-evidence.md) is optional and separate from ordinary public tests.

## Work-package issues

Use the linked issues and [active work register](https://github.com/Chain-Frost/ffa-toolkit/issues/1) for current activation and acceptance.
#3/#4/#6/#11/#12, planning #14 and performance #81 are closed; #29 is deferred. Remaining delivery issues are
#2/#5/#7/#8/#9/#10/#13/#62/#63/#84 and parent #1. See [agent work scopes](agent-work-scopes.md).

- [Complete independent mathematical CLI delivery](https://github.com/Chain-Frost/ffa-toolkit/issues/1)
- [Standardized LH diagnostics, optimized H and declared uncertainty](https://github.com/Chain-Frost/ffa-toolkit/issues/2)
- [Bind an explicit lognormal source model to executed posterior inference](https://github.com/Chain-Frost/ffa-toolkit/issues/3)
- [Expose explicit proposal covariance scaling](https://github.com/Chain-Frost/ffa-toolkit/issues/4)
- [Verify output-specific Monte Carlo precision and acceptance](https://github.com/Chain-Frost/ffa-toolkit/issues/5)
- [Install an explicitly configured lognormal Bayesian CLI workflow](https://github.com/Chain-Frost/ffa-toolkit/issues/6)
- [Deliver scientific static reports, plots and offline examples](https://github.com/Chain-Frost/ffa-toolkit/issues/7)
- [Add explicit posterior family bindings and installed paths](https://github.com/Chain-Frost/ffa-toolkit/issues/8)
- [Integrate historical and grouped exposure into posterior inference](https://github.com/Chain-Frost/ffa-toolkit/issues/9)
- [Integrate explicitly configured shared-rating posterior inference](https://github.com/Chain-Frost/ffa-toolkit/issues/10)
- [Expose ordinary L-moment families through the installed CLI](https://github.com/Chain-Frost/ffa-toolkit/issues/11)
- [Report fitted GEV support and endpoint observations](https://github.com/Chain-Frost/ffa-toolkit/issues/12)
- [Complete read-only independent external validation](https://github.com/Chain-Frost/ffa-toolkit/issues/13)
- [Reconcile supported calculations and final installed acceptance](https://github.com/Chain-Frost/ffa-toolkit/issues/14)
- [Hosted CI and branch-rule enforcement](https://github.com/Chain-Frost/ffa-toolkit/issues/15) (complete)
- [GP free location and shape](https://github.com/Chain-Frost/ffa-toolkit/issues/62)
- [Remaining family/prior/exposure combinations](https://github.com/Chain-Frost/ffa-toolkit/issues/63)
- [Bayesian performance](https://github.com/Chain-Frost/ffa-toolkit/issues/81) (integrated)
- [Installed low-flow screening and analyst-approved treatment](https://github.com/Chain-Frost/ffa-toolkit/issues/84)
