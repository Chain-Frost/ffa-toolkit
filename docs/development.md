# Development and remaining requirements

This repository contains the accepted independent mathematical software baseline. Assignments are
activated individually through their owning issues; preserve existing owners and do not infer that
an issue is active merely because it is listed. The package/import names remain `ffa-toolkit` / `ffa_methods`; the command is `ffa`.

Installed deterministic paths include fixed-H GEV L/LH with fitted-support reporting, ordinary
L-moment Gumbel, lognormal, LP3 and explicit fixed/free-location GP, provisional selected-H GEV
and explicit parametric bootstrap. Bounded Bayesian workflows include fixed/estimated-scale lognormal,
bounded estimated-shape GEV/LP3, Gumbel and fixed-location/fixed-shape GP annual maxima.
Optional frequency reports for consecutive exact positive annual maxima cover these installed fits
and completed bootstrap intervals.

Accepted baseline: `b17c0ef1e17305e72c5b355fad7c1c4984ee8367`. [Main CI](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46242014911) passed 1,014 tests
(one warning per lane) on Ubuntu Python 3.11/3.14 and Windows Python 3.14, including applicable
quality, build, distribution and installed-wheel checks. See [delivery tracker #1](https://github.com/Chain-Frost/ffa-toolkit/issues/1) for dated receipts and
ownership. This is not final delivery or native qualification.

## Remaining software requirements

- Complete operational qualification of the provisional direct Wang calibration, selected H and declared bootstrap.
- The bounded lognormal Bayesian installed workflow (#6) is accepted. Install admitted internal
  precision controls and qualify inverse endpoints (#5); broader precision and adaptive stopping remain open.
- Install fixed-shape GEV/LP3 adapters and extend admitted family/prior combinations (#8).
  Complete historical/grouped exposure (#9) and joint shared-rating inference (#10).
- Extend report and plot coverage to the remaining workflows and uncertainty/exposure conventions.
- Complete independent whole-cohort external comparisons, archive identity review and a settings-matched
  posterior comparator without committing external raw archives or records.
- Complete the outstanding workflows and final installed acceptance in the
  [supported-calculation matrix](initial-delivery-matrix.md). The matrix records accepted components,
  installed coverage, linked owners and explicit unresolved scope decisions.

Native executable/settings custody, unknown vendor defaults, controlled reference runs, repeatability
and final compatibility admission remain separately managed restricted qualification work. Native gaps
must not be misrepresented as missing mathematical implementation or as passing native acceptance.
New production methods and WMAwater additions remain future scope.

## Setup and validation

```powershell
python -m venv .venv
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

Activate the environment or invoke its Python explicitly. Run both Python 3.11 and 3.14 qualification.
Pinned development tool versions and strict typing configuration are in `pyproject.toml`; Ruff uses
120 columns. Run focused tests during development and the complete applicable contract before review.
Routine ready PR validation uses one Ubuntu Python 3.11 runner; main uses Ubuntu 3.11/3.14 and Windows
3.14. Manual pre-release qualification covers both OS/Python endpoints. Draft PRs skip automatic jobs.
A build or green workflow does not authorize a release or publication.

[External evidence](external-evidence.md) is optional and separate from ordinary public tests.

## Work-package issues

Use the linked issues and [active work register](https://github.com/Chain-Frost/ffa-toolkit/issues/1) for current activation and acceptance.
#3/#4/#6/#11/#12 and planning #14 are closed; #29 is deferred. Remaining delivery issues are
#2/#5/#7/#8/#9/#10/#13 and parent #1. See [agent work scopes](agent-work-scopes.md).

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
