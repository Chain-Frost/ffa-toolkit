# Development and remaining requirements

This repository contains the accepted independent mathematical software baseline. Assignments are
activated individually through their owning issues; preserve existing owners and do not infer that
an issue is active merely because it is listed. The package/import names remain `ffa-toolkit` / `ffa_toolkit`; the command is `ffa`.

The [supported-calculation matrix](initial-delivery-matrix.md) is the authoritative workflow and
remaining-delivery crosswalk. [Tracker #1](https://github.com/Chain-Frost/ffa-toolkit/issues/1)
records current integration, ownership and acceptance receipts. Earlier integrated-tree and CI
checkpoints are preserved there and in their source PRs, not repeated as current requirements here.
The library-first repair #104 withdraws directed reference certificates; ordinary fits and the
known-scale exact-record conjugate `fixed_budget` diagnostic remain. See [current numerical policy](work/library-first-numerics.md).
No independent software acceptance establishes native qualification.

See [shared engineering libraries](work/ryan-integration.md) for dependency, publication and exchange requirements.

## Maintaining user guidance

Start at the [documentation index](README.md). Keep runnable entry points in the
[root README](../README.md) and [engineering guide](engineering-guide.md).
Run their commands outside the checkout with an installed wheel and fresh output
directories. Compare the ordinary example's `gumbel/frequency.svg` with
[the published example](ordinary-frequency.svg) after plotting changes.
Update the [offline manual](methods/manual.html) for user-visible changes and
check the [resource inventory](resource-inventory.txt) before adding packaged files.
Keep dated experiments with their settings and revision. Link current capabilities
to the matrix and record user-visible changes in the [changelog](../CHANGELOG.md).

## Scientific docstring pilot

Document internal calculations in NumPy style. Define physical units, parameter coordinates,
probability direction, input restrictions, estimator assumptions and uncertainty where relevant.
Preserve scientific references and link a synthetic example. Internal imports have no public API guarantee.

The scoped Ruff rules cover `distributions`, `frequency_quantiles`, `likelihood`, `importance_sampling`,
`lognormal_posterior`, `bayesian_outputs` and the `ordinary_lmoments`, `gev_lh` and
`parametric_bootstrap` estimator modules. Use the existing developer installation and run
`python -m pytest -q tests/test_scientific_documentation.py`. It runs doctests on
the nine modules above and checks ten explicitly listed callables. The list includes
`prepare_likelihood` and `PosteriorEvaluator.probability`, `probabilities` and
`quantiles` from [PR #206](https://github.com/Chain-Frost/ffa-toolkit/pull/206).

The numpydoc checks cover docstring presence, recognised sections and order
(GL06–GL08), parameters
(PR01–PR10), returns (RT01–RT05), yields for generators (YD01) and descriptions in
existing See Also sections (SA02–SA04). RT01 detects value-producing returns by
inspecting callable source. Test fixtures exercise these errors and confirm that
functions returning only None can omit Returns. Review units, estimands and
coverage claims manually.

When changing a [work record](validation/README.md), update its index row. Use a stable
second-level heading with simple words for a consolidated topic and link the original
file at its full commit SHA in that section. CI checks the path, anchor and pinned link.
Verify the actual pinned object separately when retiring a source.

## Bayesian workflow changes

Use the existing workflow catalogue to select a preparation function in
`bayesian_workflow.py`. The systematic, exposure, rating and threshold modules
each bind the input data, model and controls once. Validation reads the prepared
year counts. Fitting executes the same preparation with the original settings
digest and advisory threshold. Keep sampling, optimisation and publication out
of validation. Check both settings formats and plot eligibility when changing
a preparation function.

## Remaining software requirements

- Keep wider selected-H reliability research paused under #1. The configured workflow was accepted in #2.
- Simplify numerical components using maintained statistical libraries, verify practical output-specific
  accuracy and representative end-to-end engineering runtime (#5); see [library-first numerical policy](work/library-first-numerics.md).
- Extend the remaining family, prior, exposure and rating combinations under #63, #8, #9
  and #10. See the [delivery matrix](initial-delivery-matrix.md) for completed workflows
  including GP (#62), and tracker #1 for historical checks and integration receipts.
- Extend general historical/censored and other supported reports (#7); preserve the explicit
  analyst approval and source/likelihood conservation requirements (#84).
- Preserve the five accepted independent synthetic comparators and publication-data lineage;
  obtain genuinely matched published fitting provenance and permitted evidence (#13).
- Keep unverified native defaults separate from the named exact-record lognormal flat priors,
  explicit threshold fits and complete-detection undated history. See the
  [outstanding requirements](initial-delivery-matrix.md#remaining-acceptance-by-issue) under #1.
- Complete the outstanding workflows and final installed acceptance in the
  [supported-calculation matrix](initial-delivery-matrix.md). The matrix records accepted components,
  installed coverage, linked owners and explicit unresolved scope decisions.

Native executable/settings custody, unknown vendor defaults, controlled reference runs, repeatability
and final compatibility admission remain separately managed restricted qualification work. Native gaps
must not be misrepresented as missing mathematical implementation or as passing native acceptance.
New production methods and WMAwater additions remain future scope.

## Changing a fit workflow

Register its schema, route, estimator-to-family mapping, method ID, source type, output encoding and any
unconditional plot refusal in `src/ffa_toolkit/report_schema.py`. The catalogue
also supplies `ffa capabilities`. Keep record-dependent checks in the workflow.
The shared preflight must return counts before optimisation, sampling or fitting.
Keep the original settings bytes for provenance and normalize only parsed values.

Add a paired example to the existing inventory and test the numerical contract
independently. Fit examples explicitly name their source and verify its digest.
Use `tests/test_workflow_catalogue.py` to check both settings formats, filtered
exports and report snapshots. The installed smoke log prints elapsed time for
each invocation so expensive cases can be investigated individually.

## Setup and validation

Create and activate a CPython 3.11 virtual environment. On Windows, use `py -3.11 -m venv .venv`
and activate it with `.venv\Scripts\Activate.ps1` in PowerShell. On Linux or macOS, use
`python3.11 -m venv .venv` and `source .venv/bin/activate` in a compatible shell.

```console
python --version
python -m pip install -e ".[dev]"
python -m ruff check .
python -m ruff format --check .
python -m pyright
python -m pytest
python -m build
python scripts/verify_distribution.py dist
python scripts/smoke_installed.py dist
git diff --check
```

To admit a new synthetic installed example, add its reviewed payload under
`docs/examples/` and enter its filename once in [the example inventory](example-inventory.txt),
sorted by filename. On a fit settings row, add the source filename as a second
field. Include the source SHA-256 in the settings, or record it as a third field
in the inventory for a legacy fixture whose original settings lack a digest.
List standalone sources and low-flow screen or analyst templates by filename.
Keep the byte-pinned payloads intact.

[The resource inventory](resource-inventory.txt) lists the reviewed offline guidance
files. Hatch selects the same guidance and examples for both archives. The CLI uses
the inventories for offline lookup and example discovery. The distribution verifier
checks archive membership, original bytes, the wheel file ledger, matching package
metadata and all fit source bindings. Keep restricted material and retired fixtures outside
the distributions and run distribution and installed-export checks after changing either inventory.

As directed by the owner on 3 December 2026, CPython 3.11 is the validation version, not an
operating-system restriction. Use any supported available operating system for local development and
qualification, recording the actual OS, Python/dependency versions, commands and results. Existing
historical evidence remains valid within its recorded scope. Do not add redundant platform or version
campaigns solely for compatibility. Paired performance comparisons use the same identified hardware
and environment; do not extrapolate measured timings across systems.
Pinned development tool versions and strict typing configuration are in `pyproject.toml`; Ruff uses
120 columns. Run focused tests during development and the complete applicable contract before review.
Routine ready PR and main validation use one Windows Python 3.11 job with a 15-minute total job
limit. The temporary scientific qualification deferrals in [#116](https://github.com/Chain-Frost/ffa-toolkit/issues/116)
have been restored, and the temporary selector and its five selector-only tests are retired.
Run `python -m pytest --routine-comparators --durations=25` for the serial routine suite.
Windows routine jobs use two pytest-xdist workers with one BLAS/OpenMP thread each.
The scheduler keeps a module on one worker so its fixtures are shared. Each worker
collects the same test IDs. A collection mismatch or worker crash fails the run.
On PRs, including reruns, pytest stops after the first failure. The two workers may
finish tests already in progress. The PR command uses `--validation-first` and
`--no-loadscope-reorder` so contract, settings schema and preflight validation modules
start before costly fits. The full collection is retained. PR doctests also stop
on failure. Pushes, manual runs and default local commands keep normal ordering
and collect all failures. For a local reproduction of the PR suite, run

```sh
python -m pytest -n 2 --dist loadfile --no-loadscope-reorder --max-worker-restart=0 --validation-first --maxfail=1 --routine-comparators --durations=25
```

Every collected test runs on a successful full routine path. The shared comparator fixture selects seed 87 for 22 current
cases, including 17 issue #13 comparisons and five issue #62 GP cases. A normal
`python -m pytest` invocation uses both original seeds, 51 and 87, for the same fixture.
Pytest reports the actual collected fixture consumer count and selected seeds in the
GitHub Actions step summary. The controller prints the comparator receipts in the job log. Other test controls stay unchanged.
The existing manual Python quality and release-preparation workflows use that full suite.
Re-run applicable full comparators for substantive inference or mathematical-contract changes;
reconstruct the independent frozen references only when the oracle, case or relevant numerical
library changes or a discrepancy requires investigation. Any future exclusions or changes to
scientific criteria require explicit owner approval. Record results on the owning PR, not a separate
validation PR. Draft PRs skip automatic jobs. Every active quality run checks the entire
patch and relative Markdown links. The preflight-only PR path applies to explicitly reviewed
documentation and evidence receipts with no package or first-party consumer.

A separate PR path runs the scientific documentation tests in place of routine pytest
when the entire patch only adds or edits single-literal docstrings in the nine modules above.
The [classifier](../scripts/ci_changes.py) compares Python syntax trees, file modes and
the source outside the docstrings against the PR base. Removing a docstring, changing
executable code or comments, touching another file or an uncertain comparison runs
the full suite. Pushes to main always retain routine tests with coverage. Lint, formatting, strict typing,
packaging, distribution and clean installed-wheel checks remain required. Routine green status does
not establish fresh full multi-seed scientific qualification. Record the actual comparator mode and
completed evidence; run applicable full checks before claiming their qualification or releasing. See
the [CI runtime and regression policy record](work/ci-runtime-budget.md). The required protected-main check
remains `Quality (windows-latest, Python 3.11)`. Its runner does not constrain local development or
qualification. Preserve branch protection and the single required hosted job.
A build or green workflow does not authorize a release or publication.

[External evidence](external-evidence.md) is optional and separate from ordinary public tests.

## Choosing the right test

| What changed | Evidence to add or rerun |
| --- | --- |
| Estimator or posterior law | Independent published or numerical reference, edge cases and applicable two-seed comparators |
| Input or review decision | A valid case and a nearby invalid case, including preservation of years, units and exposure |
| Report or comparison | Fresh output in a temporary directory, checked against the recorded settings and numerical results |
| Installed command or packaged resource | Clean wheel in a new environment, using the exported example outside the source tree |

Share immutable example inputs and unchanged fits where the test concerns report handling.
Always render a fresh document before mutating it. The selected-H comparison test supplies a synthetic
bootstrap result. The point fit and settings path run normally. Keep the real
success and refusal exercises in the installed checks. Preserve independent references when
consolidating helpers.

Run `python scripts/smoke_installed.py dist` after building and verifying the distributions.
The [installed checks](../scripts/installed_smoke/runner.py) use two independent working directories.
Keep dependent commands in order within each group. Repeating a command against an existing
output tests overwrite protection. For the fixed lognormal and exact estimated-shape GP examples, the plotted fit
supplies saved inputs for the plain replay. Compare every plain file byte for byte,
excluding only the three known plot files from the original. Keep the independent
model probes and refusal checks.

### Flike file compatibility

The internal [legacy package](../src/ffa_toolkit/legacy/__init__.py) reads Flike 3.10 projects
and 5.0.306.0 reports. It also contains observation types and parsers used by current CSV,
DWER and plotting workflows. Use synthetic inputs for malformed files and provenance checks.
The two [sanitised candidate cases](../reference/legacy-candidates/README.md) are excluded
from distributions. Passing parser tests does not establish that a report came from a given
project or that the corresponding fit reproduces native Flike.

### Coverage and runtime

On pushes to `main`, [Python quality](../.github/workflows/python-quality.yml) collects branch coverage
within the existing Windows Python 3.11 routine pytest run. PR tests run without tracing.
For an on-demand Linux Python 3.11 comparison, dispatch [Routine coverage](../.github/workflows/coverage.yml).
Manual Python quality still runs full scientific qualification. Both coverage paths measure
`src/ffa_toolkit` and exclude development scripts and separate clean-wheel processes. To reproduce from a development install, run

```sh
python -m pip install coverage==7.18.1 pytest-cov==7.1.0
python -m pytest -n 2 --dist loadfile --max-worker-restart=0 --routine-comparators --durations=25 --cov=src/ffa_toolkit --cov-branch --cov-report=
python -m coverage report -m
python -m coverage html
```

Set `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` and `OMP_NUM_THREADS` to `1` before running
the parallel commands. pytest-cov combines worker data for the existing coverage reports.
To measure tracing cost, run the same command with and without the three `--cov`
options on the same machine and commit. Compare serial execution by removing
`-n 2 --dist loadfile --max-worker-restart=0`. Keep the test selection, seed schedule
and numerical thread limits fixed. Record elapsed time, counts, machine load and
tool versions. Separate runner timings alone cannot isolate a coverage penalty.

The summary compares coverage with the [measured baseline at 9088503](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/52599339336/job/162760870683).
That Linux Python 3.11 run covered 13,491 of 15,096 statements and 4,208 of 5,000 branches.
Platform differences can affect the comparison. Both workflows retain HTML, JSON and XML for 30 days. Inspect missed branches and changed denominators before attributing a shift to
a regression. Coverage is advisory and cannot establish scientific correctness.

The quality job summary reports pytest and clean-wheel elapsed time. On ordinary runs,
investigate repeated pytest times above 480 seconds or installed checks above 180 seconds.
The job summary ranks all test modules by summed setup, call and teardown seconds.
The log shows the ten highest totals alongside the slowest individual tests. Worker
times overlap, so use the session elapsed time for the job budget. Inspect individual
smoke workflow timings separately.
Compare like runners and settings. These advisory levels leave about four minutes for setup,
typing and packaging within the existing 15-minute job budget.

## Work-package issues

Use the live [active work register](https://github.com/Chain-Frost/ffa-toolkit/issues/1) for issue
state, activation and acceptance, and [agent work scopes](agent-work-scopes.md) for coordination.
The following links identify the original responsibilities, not a second live status register.

- [Complete independent mathematical CLI delivery](https://github.com/Chain-Frost/ffa-toolkit/issues/1)
- [Standardized LH diagnostics, optimized H and declared uncertainty](https://github.com/Chain-Frost/ffa-toolkit/issues/2)
- [Bind an explicit lognormal source model to executed posterior inference](https://github.com/Chain-Frost/ffa-toolkit/issues/3)
- [Expose explicit proposal covariance scaling](https://github.com/Chain-Frost/ffa-toolkit/issues/4)
- [Practical library-based numerical accuracy and performance](https://github.com/Chain-Frost/ffa-toolkit/issues/5)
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
