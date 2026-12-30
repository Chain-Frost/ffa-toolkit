# Agent instructions for FFA Toolkit

Develop an independent Python CLI for flood frequency analysis. Read the compatibility contract,
method register, development requirements, owning issue and current branch before editing. Record the
actual base commit, inspect existing work and preserve unrelated changes. Keep focused branches and PRs;
coordinate shared files and do not duplicate active assignments during cutover.

Start with the [engineering guide](docs/engineering-guide.md) for user workflows and
the [evidence index](docs/validation/README.md) for validation records. Add new work records
to the index. Keep retired evidence linked to the full source commit and preserve cited fixture paths.

Preserve admitted parameter coordinates, priors including Jacobians, estimator modes, censor/zero and
rating-error rules, and output estimands. Do not substitute preferred mathematics for unresolved native
behaviour and call it replication. Verify mathematics independently using ARR and primary literature;
qualify compatibility only using independently admitted settings-matched native evidence.

CLI only. Static plots/reports and offline documentation are permitted; GUI, TUI, plugins, browser apps,
services and a separately supported public Python API are outside scope. Internal callable functions
are appropriate. New production algorithms and WMAwater additions are future scope.

## Library-first numerical policy

Use maintained NumPy, SciPy and other licence-compatible established libraries for standard
statistical and numerical operations. Do not write a competing numerical or statistical algorithm
when a suitable maintained implementation exists. A custom workaround requires a demonstrated
material defect in a supported engineering case, narrow scope, documented evidence and review.
Preserve the specified model, estimator and estimands; library convergence estimates are not
rigorous bounds. Do not extend custom interval certification or compulsory multi-stream audits
as ordinary fit requirements. Verify with independent practical references and honest diagnostics.
Ordinary installed fits/reports should take seconds, demanding analyses minutes at most;
measure end-to-end representative Python 3.11 workloads, including outputs and reporting. Do not
confuse CI duration with calculation runtime. See [numerical strategy](docs/work/library-first-numerics.md).
The directed reference-certificate engine and `fixed_budget_reference/1` are retired in #104;
retain historical derivations and receipts without treating them as active development requirements.
Use the [supported-calculation matrix](docs/initial-delivery-matrix.md) for workflow admission and
[tracker #1](https://github.com/Chain-Frost/ffa-toolkit/issues/1) for current ownership and acceptance.

CPython 3.11 is the development and qualification version on any supported operating system.
Use an available Windows, Linux or macOS environment; record the actual environment and results.
Use modern built-in annotations compatible with Python 3.11. Do not add redundant platform/version
campaigns. Retain the single required hosted Windows 3.11 gate; local validation is not Windows-only.
Use pinned tools in pyproject.toml, Ruff lint/format with 120 columns and strict Pyright across first-party
source, tests and development scripts. Run the complete commands in docs/development.md, including
build, distribution verification and a clean installed-wheel/CLI smoke outside checkout for packaging.
Do not invent tests that mirror prose, weaken numerical tolerances or overwrite reference outputs.
The owner-authorized exception recorded in `docs/work/lmoment-library-assessment.md` applies only to
raw L4 in `test_external_exact_rational_large_l_moments`: retain its 1e-12 relative term and use the
existing L-kurtosis absolute tolerance of 1e-13 multiplied by reference L2 as the raw absolute floor.
All L1–L3, ratio and other reference checks remain unchanged. This is not permission to relax other tests.
Routine CI has a 15-minute total job budget. All cases remain enabled in routine pytest.
Only the reviewed documentation and docstring PR paths in docs/development.md use narrower checks. The owner-authorized routine
regression policy uses seed 87 in the shared fixture for issue #13 comparisons and issue #62 GP
cases. Retain their draw counts, independent references and numerical acceptance criteria. Use `python -m pytest --routine-comparators --durations=25`
for serial routine validation (CI uses two file-grouped workers) and `python -m pytest` for full two-seed qualification (51 and 87). Re-run applicable
full comparators when inference algorithms or their mathematical contracts change and before release.
Do not claim full multi-seed qualification from routine acceptance or silently add test exclusions.
Record performance and qualification results on the owning implementation PR; do not create
validation-only PRs. See [development requirements](docs/development.md).
Report checks actually run and distinguish local from hosted results.

## Licence and third-party material

Retain Sustainable Use License 1.0 and package declaration. Preserve applicable notices; independently
establish data and fixture reuse rights. Do not introduce GPL/AGPL implementation code or dependencies.
Public availability alone does not establish redistribution rights. Keep unadmitted data, publications,
archives, native binaries and research artifacts outside this repository and all distributions.
Never execute archive-supplied binaries/scripts/macros. Treat fixtures as immutable static inputs.
Record transformations and provenance; never infer run correspondence from filenames.

Keep missing/excluded/censored/zero observations and exposure distinct. Preserve natural-log, log-SD,
skew, logit and shape conventions, and distinguish expected-parameter, posterior-quantile and predictive
outputs. Sampling precision is separate from flood uncertainty; use quantity-specific justified criteria.

Update substantive numerical method documentation, registry and validation records. PRs must state the
problem, behaviour, validation, limitations and source evidence. Use Closes only for completed issues;
partial work uses Refs. Independent review and qualification are separate states. No merge, release,
package publication or public visibility without the corresponding explicit owner authorization.
