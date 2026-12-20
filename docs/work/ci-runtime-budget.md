# Routine CI budget and scientific qualification history

Owner direction, 1 December 2026: routine CI exceeding 15 minutes total is excessive.
[Restoration issue #116](https://github.com/Chain-Frost/ffa-toolkit/issues/116) tracks historical
deferrals, their completed reinstatement in #104 and successor infrastructure cleanup.
The historical sections below describe past candidates; the final section records current commands
and acceptance requirements.

## Measured basis

Historical main `42a2959e18f7581f7f251ad140ee94f32c011844` included the Windows CPython 3.11-only policy #113.
The owner superseded the OS restriction on 3 December 2026: use CPython 3.11 on any supported OS.
The existing required hosted Windows runner, routine budget and scientific scope are unchanged.
The [completed Windows 3.11 PR check 46625539616](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46625539616),
job 142566163953, took about 23m22s overall: 1,347 tests in 1,106.64s, installed-wheel smoke 215.02s,
and the remaining setup/static/build/distribution/cleanup overhead. This is actual elapsed time,
not a comparable speed ratio across runners. Module-level timings are approximate log intervals.

| Expensive group | Measured elapsed (s) | Temporary disposition |
| --- | ---: | --- |
| Five #13 comparator modules | 458.9 | Defer the 17 case tests; retain the non-pass evidence test. |
| Estimated-scale precision audit module | 117.1 | Defer four expensive successful full-reference integrations. |
| Estimated-scale independent reference module | 80.4 | Defer three expensive quadrature/endpoint comparisons. |
| Fixed-scale censored reference/audit module | 70.7 | Defer three expensive full-reference audits. |

The exact selected cases in the last three modules are supported by historical individual test
timings in [Windows qualification 46434930865](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46434930865/job/141904266799).
Do not interpret those older Python 3.14 timings as a measured speedup or new qualification.
The 17 comparator cases jointly represent 34 streams and 514 comparisons; none of their code,
reference reconstruction, independent oracles, criteria, seeds, budgets or receipt checks is edited.

## Execution contract and retained coverage

- Routine PR/main check retains its required name, Windows CPython 3.11, static quality, patch
  checks, distribution build/verification and clean installed-wheel smoke. Its total runner job
  timeout is 15 minutes; queue delays are external and not controlled by the job timeout.
- `python -m scripts.ci_tests` collects the normal suite, deselects only the 27
  exact node IDs listed in `scripts/ci_tests.py` (historical, now retired), prints them and
  reports durations. Missing/stale IDs cause a failed check, not a silent pass. A future
  parametrization or unlisted regression is not excluded. No test files are removed or changed.
- `python -m pytest --durations=25` runs all tests without the selector. The existing manual
  Python quality workflow continues to execute the complete scientific suite with full
  static and installed checks, and release preparation remains full. These deliberate
  qualification jobs are separate from the routine 15-minute budget; do not dispatch
  them merely to recreate completed historical evidence.
- The normal suite retains distribution, support/refusal, seed/weight/ledger, numerical
  edge, precision budget, installed fit/report and representative reference tests. In
  particular, the independent non-pass evidence control is still executed.
- An ordinary green CI result now means *routine* quality only. For any affected
  scientific claim, record whether the deferred tests were run on the actual candidate;
  run applicable targeted/full qualification before scientific acceptance of that claim.
  No change to production mathematical admission, tolerances or native status follows
  from the deferral. Full release acceptance requires the complete suite.

## Reinstatement

Coordinate #13/#5/#114 and affected numerical owners. Use recorded durations to reduce
the cost of the expensive calculations or safely schedule their complete execution.
Preserve exact case coverage, independent references and refusal behavior. Restore
the original tests to routine CI once the complete Windows 3.11 check can finish
within the total budget with reasonable margin. Demonstrate the full suite, build,
distribution and installed checks on the actual candidate; remove the corresponding
selector entries and confirm no lost test IDs. If the full job still exceeds the
budget, obtain explicit owner approval of any enduring separate qualification schedule.
Do not close #116 merely because the shortened routine run passes.

## GP certificate retirement (2 December 2026)

The intermediate #104 source preserved the #107 two-node extension (29 exclusions) and its
15-case targeted Windows evidence in #126. The first library-first simplification removes the
unreleased GP certificate implementation and its dedicated certificate tests; the two associated
selector entries are removed together. This restores the original 27 exact deferrals rather than
silently accepting stale IDs. The retired tests remain in commit `0ed5aa05f4f6e9f5d040c3c07a098d8dbdb8f60d` and source PRs
#93/#107/#112; retain the independent ordinary GP comparator, endpoint and refusal regressions.
No other test deferral, required check or workflow timeout is changed. Qualification of the
remaining ordinary numerical methods and restoration under #116 remain required.

## Lognormal reference engine retirement (2 December 2026)

Assignment A removes the ten certificate-only exclusions below together with their
retired implementation tests. Historical test identities, inputs and reviewed
evidence remain at #129 source head `468a2d7dcc0287cf8a6f6afa67e371631575d722`.
This is removal of withdrawn functionality, not a new deferral or a claim that
ordinary #13 comparator qualification has passed. All 17 independent comparator
case exclusions remain unchanged; the routine selector still fails on stale IDs.
The independent conjugate audit, mixed-censor quadrature, ordinary reflection and single-censor Beta-law output
checks remain in the routine suite.

- `tests/test_estimated_scale_reference.py::test_centered_log_moments_against_independent_correlated_quadrature`
- `tests/test_estimated_scale_reference.py::test_estimated_design_endpoints_against_correlated_reference`
- `tests/test_estimated_scale_reference.py::test_estimated_predictive_endpoints_against_correlated_reference`
- `tests/test_wp06_bound_censor_reference.py::test_fixed_budget_censored_audit_uses_complete_reference_enclosures`
- `tests/test_wp06_bound_censor_reference.py::test_fixed_scale_full_route_scalar_moments_against_analytic_reference`
- `tests/test_wp06_bound_censor_reference.py::test_fixed_scale_inverse_independent_endpoint_checks`
- `tests/test_wp06_estimated_scale_audit.py::test_estimated_design_inverse_strict_reference_and_replicate_brackets`
- `tests/test_wp06_estimated_scale_audit.py::test_estimated_predictive_inverse_strict_reference_and_replicate_brackets`
- `tests/test_wp06_estimated_scale_audit.py::test_estimated_return_period_limits_full_endpoint_and_replicate_acceptance`
- `tests/test_wp06_estimated_scale_audit.py::test_estimated_scale_finite_lower_design_mean_fixed_budget`

## Restore all surviving independent comparator tests (2 December 2026)

The numerical repair parent #104 at `c4dd2041623ca881466716abb6e3b69780496e74`, tree
`4f8fe0b96ba15555ec9d0e36cfd3ab0cea8f8350`, is qualified on its exact source.
[Routine 46791038102](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46791038102)
passed 1,347 tests in 116.95 s and all static, packaging and installed checks.
[Separate scientific qualification 46791354613](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46791354613)
passed all 17 surviving comparator tests in 281.61 s. Their original case, seed,
reference and acceptance criteria are unchanged. These separate runner timings
suggest that the full retained suite can fit the existing 15-minute job budget;
they are not a measured duration of a single all-test routine job.

This focused CI-only candidate empties the temporary exact-node deferral manifest.
The expected collection is 1,364 tests with no deselections. The normal protected
check name, Windows CPython 3.11, 15-minute timeout, static checks, complete
packaging/distribution and clean-wheel smoke are unchanged. The selector's
stale-ID and nonempty-suite checks remain in place; no production numerical code,
test inputs, test acceptance criteria, workflow or branch protection is changed.
Require a measured passing routine all-test job before acceptance. Keep #116
open until the restoration is verified and integrated. The ten retired lognormal
certificate cases and unreleased GP certificate cases remain historical scope
retirements, not omitted surviving tests.

## Reduce repeated fits and presentation-only work (2 December 2026)

The restored full Windows suite passed 1,364 tests, zero exclusions in
332.54 s (total job approximately 8m57s, run 46799819786). Frozen target
reuse reduced the bounded-shape positive/negative LP3 test durations from
75.70/51.81 s to 24.08/21.44 s (run 46866864653; different hosted runners).
The successor full run [46868923716](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46868923716)
passed all 1,364 tests in 340.51 s with all other quality steps successful.
Live reference setup was below one second for every bounded-shape case;
most remaining time was actual sampling, outputs and inverse comparisons.
Do not infer a total CI speedup from these non-paired runner timings.

WP06 and #13 use identical synthetic bounded-shape and additional-family
models, 1,600 draws, seed 87, and identical sampling gates. Reuse the actual
immutable sampled result within the pytest process using the two existing
model helpers and the complete sampling controls as cache keys. Both
independent sets of mathematical checks still run, as does the separate
seed-51 stream; the deliberate GP zero-shape reproducibility replay still
executes a fresh sampler. This is reuse of the same deterministic input and
result, not a replacement of a scientific target with production output.

Presentation-only Bayesian frequency tests use 72 draws, ESS>=2 and
maximum weight 0.7, following the existing additional-family report test
controls. Preserve every original report, row-identity, divergence, signed
discharge, refusal and replay assertion. The fixed-scale conjugate audit
presentation case retains its full original controls. Packaged examples,
actual independent reference tests and their fixed draws, both seeds,
acceptance thresholds and CI selection remain unchanged. The example
smoke workflow remains unchanged. Record measured acceptance against #104
itself; do not open another validation PR. A broader reduction of the
original two-seed scientific comparator requirement should be explicit,
not hidden inside changes to tolerances or test selection.

## Routine single-seed regression; retain full scientific qualification

Owner direction following the completed runtime reassessment: routine CI should
not repeat every original multi-seed qualification campaign. The shared actual
posterior and presentation-only reductions passed the complete two-seed Windows
suite [46874153311](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46874153311)
at `24de9fdf39ce40aa3883e204f724974bda857d0e`: 1,364 passed, zero exclusions, pytest 307.95 s, all static,
package and installed checks passed, exact-head review clear. This is retained
full-scope evidence, not a timing claim for the next candidate.

All 17 original #13 comparator cases remain collected. The routine runner now
passes `--routine-comparators` to pytest; a small shared fixture selects seed 87,
the existing WP06 regression seed, so matching cases can reuse the same actual
posterior. The default `python -m pytest`, including existing manual and release
qualification, retains both original seeds (51 and 87). All original draw
counts, cases, support/ESS/weight gates, independent reference values, influence
coefficients, inverse probability checks and numerical tolerances are unchanged.
The explicit nonpass evidence control still runs seed 51; intentional repeatability
checks remain unchanged. Each comparator receipt records the actual seeds and
routine/full mode. No new exclusions, production algorithm changes, fixtures
rewritten, dependencies, workflow or branch-protection changes. Do not infer
fresh two-seed qualification from a single-seed routine result. Execute applicable
full comparators for substantive inference or mathematical-contract changes and
before release, and retain earlier full-scope evidence with its exact source.
This is the owner-authorized successor policy to the historical temporary
exclusion and later restoration records above, not permanent test deselection.

## FFA2-C: retire the empty selector and streamline installed-wheel smoke

Accepted #104 squash base `0dc2019cb76afe60fa0383a36201f08e00df08dc` has tree
`19acb7caf70ea4039fea44481ed11621dbdf674b`, identical to `60b5deac`.
[Full two-seed Windows gate 46874153311](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46874153311)
at `24de9fdf39ce40aa3883e204f724974bda857d0e` passed 1,364 tests with one warning,
pytest 307.95 s, smoke 3m19s and complete job 9m44s. The subsequent
[owner-authorized single-seed routine gate 46878120596](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46878120596/job/143449620122)
passed 1,364 tests with one warning, pytest 191.45 s, smoke approximately 189 s
(from step log start to success), and complete job approximately 7m37s (first to last log line).
These are observed hosted times, not controlled paired timings.

Routine quality now invokes `python -m pytest --routine-comparators --durations=25`
directly. Delete the empty selector and its five selector-only tests; expected
collection 1,359, with every surviving scientific case enabled. Default pytest
and unchanged manual/release qualification retain both original seeds.
The routine check name, timeout, documentation preflight, draft behavior, static,
build, distribution, platform and protection settings are unchanged.

### Retained installed coverage

The clean environment, actual console, module entry point, version/help, import origin,
mandatory resource reads and offline guidance checks remain. Every formerly successful
installed schema still executes: fixed and selected-H GEV, ordinary L-moments,
lognormal fixed/estimated-scale, bounded-shape LP3, Gumbel/GP, fixed-shape GEV/LP3,
classified exposure and shared-rating lognormal. Keep the original public examples,
reference values, draws, seeds and independent numerical criteria. No production
source, estimator or scientific test is modified. Distribution verification
continues to check packaged resource bytes against tracked source.

| Repeated installed work removed | Retained in installed smoke | Existing detailed pytest coverage |
| --- | --- | --- |
| Five ordinary plain fits before identical plotted fits | All five plotted fits, original independent parameter/quantile values, source bytes/hashes, result semantics and files; fixed-H retains plain/plot comparison | `test_frequency_reporting.py::test_ordinary_frequency_plot_coordinates`, `test_fixed_gev_frequency_report_custody` |
| Censored and bounded-shape repeated seeded fits and two collisions | Fixed lognormal fresh seeded replay and collision, fixed-H collision, all three original reference fits and classified plot refusals | `test_wp08_bayesian_cli.py::test_known_scale_bayesian_file_to_reports_and_precision_replay`, `test_estimated_scale_censored_reference_and_undefined_mean`, `test_explicit_audit_budget_duplicate_keys_and_output_collision`; bounded-shape independent comparator and WP06 regressions |
| Two Gumbel/GP collisions and two plain presentation fits | Both original 1,600-draw reference fits; both 72-draw temporary plot settings, plot files and actual source snapshots | `test_frequency_bayesian.py::test_additional_family_frequency_rows`, `test_wp08_bayesian_cli.py::test_output_rejects_parent_traversal_and_existing_empty_directory`, `test_frequency_reporting.py::test_frequency_output_collision_preserves_existing_directory` |
| Classified exposure plain fit before same plotted fit | Original independent expected-AEP comparison, source/settings bytes and hashes, precision state, numerical and plot files on plotted output | `test_wp08_classified_exposure.py::test_installed_numeric_and_frequency_bundle` |

Fourteen installed command executions are removed, not distinct scientific cases
(ten successful fits, four repeated collision refusals). Keep the selected-H successful
bootstrap and endpoint-count refusal with retained point fit, GEV support violation,
invalid input, shared-rating plot refusal, and explicit withdrawn
`fixed_budget_reference/1` refusal with no report. Keep all four fixed-shape plot runs
and their existing 256-draw controls and exact plot-row correspondence. Existing pytest
coverage retains plain/plot equality for all four. No new sampling budgets or thresholds.

### Timing and remaining work

Each installed subprocess emits elapsed wall seconds and exit code, with separate
venv creation, pip installation, resource/probe and executable commands. Version/help
measure a lightweight CLI invocation, not isolated interpreter startup. Fit timings
include process startup, input parsing, calculation, outputs and reporting; do not subtract
a startup proxy to claim isolated sampling time. Total script timing includes temporary
environment setup, checks and cleanup. Failures retain the complete command and captured
stdout/stderr. Normal quality retains pytest's 25 longest durations.

On the latest successful routine baseline, bounded-shape LP3 positive/negative took
10.80/9.56 s, GP-negative one-coordinate comparator 8.59 s, estimated LP3 zero-shape
6.97 s, bounded-shape GEV 6.82 s, and estimated LP3 negative 6.53 s. The prior bounded-shape
profile (46866864653) recorded independent-grid setup below one second per case;
the remainder includes production sampling, outputs and live comparisons. Do not infer
isolated production cost from whole-test duration. With the latest routine gate well
within budget, retain these scientific checks; coordinate measured production
bottlenecks with FFA2-A/B rather than cutting scientific work again. Compare subsequent
command-level timings on the implementation PR; no measured candidate speedup yet.

FFA2-D owns historical fixture relocation, package manifests and distribution checks.
Proposed external fixture directory: `tests/fixtures/withdrawn-reference/`,
retaining the original two `bayesian-precision-*` input files byte-for-byte. C retains
the refusal assertion; D must stack on settled C smoke changes, remove the retired inputs
from the installed example copy list and copy the external regression fixtures into the
outside-checkout working directory. Require combined C/D Windows CPython 3.11 build,
distribution verification and installed smoke before integration. No unauthorized main merge.

### Combined C/D acceptance receipt (3 December 2026)

The earlier standalone C run 47002952332 passed 1,359 tests, static checks and distribution
verification, but failed installed smoke because it incorrectly expected source snapshots in
a plain fixed-H GEV report. The smoke correction keeps numerical JSON/CSV/text equality and
checks plotted snapshots directly against the original source and settings bytes. No
production report contract or scientific criterion changed.

The composed C/D child `94d1bbec029e1b2f3b3750052e78d9b119128fcb`, tree
`1ed33c2886dbf804a3e59d4db202c4d1a2259ab7`, passed
[Windows quality 47007089316](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/47007089316/job/143915015331):
1,362 tests, zero deferrals, one existing SciPy warning, 147.42 s pytest, 134.82 s installed
smoke including environment setup/cleanup, and approximately 5m50s overall. Lint, format,
strict typing, wheel/sdist build, distribution checks, and exact-head review passed.
The three additional collected tests exercise retired-fixture distribution exclusions; the
five deleted tests exercised the retired empty selector, not scientific cases.
The baseline accepted main 46913207205 recorded 1,364 tests, 225.82 s pytest,
188.64 s installed smoke and approximately 8m12s overall. These are observed separate
hosted runs, not a controlled paired runtime comparison.

Actual squash merges #143 into #149 at `e1aa9af2dd698761f3e5d95af3dedcebf180e7a4`
and #149 into #145 at `65ee2246e773d7b3c9d3cc019a4d01eef7f70470` preserve the
qualified C/D tree exactly. #145 was then actually merged into held #147 at
`679e8560049f82e1283d549db1a5e4843f1d5365`. Final integrated quality and acceptance are recorded in tracker #1.
Original #116 restoration is closed completed; broader #5/#7/#13/#1 scope remains open.

## Post-#172 Windows timing and FFA9 changes

[First job](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/50596334288/job/156121107213)
and [rerun](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/50596334288/job/156125341841)
used the same source at `40ae349a`. Both passed all 1,771 routine tests. The first job
hit the 15-minute total while exercising the installed package. The rerun completed.

| Work | First job (s) | Rerun (s) |
| --- | ---: | ---: |
| Routine pytest | 551.42 | 374.31 |
| Free-location bounded-shape GP test within pytest | 129.21 | 64.99 |
| Clean installed smoke including environment setup | Timed out | 246.40 |
| Two refused GEV and LP3 plot requests within smoke | 19.81 | 14.88 |
| Refusal of the retired precision setting within smoke | 1.05 | 0.75 |

The smoke rerun timed 120 subprocess invocations, including fresh interpreter starts,
source replay, error paths and environment setup. Elapsed times also vary across runners.
The withdrawn reference setting must still be rejected. Its test executes no certificate engine.

Profiling the GP case on Linux CPython 3.11.18 attributed 44.36 of 46.31 test-body seconds
to independent integration. The reference now reuses quadrature nodes and scales and skips
locations strictly above the observed exact peak of 3.2, where the likelihood vanishes.
Zero padding retains the original reduction layout. A paired Linux comparison with NumPy
2.4.6 and SciPy 1.16.3 reproduced all 168 float64 results byte for byte across both
location cases, seeds 51 and 87 and both integration resolutions. The reference calls
took 216.89 s before and 50.25 s after on a shared machine. This comparison measures
the reference calculations alone. The product fit and tolerances are unchanged.

Unsupported threshold and rating plots are rejected before calculation. Family exposure
plots require a compatible source declaration and requested quantiles before sampling.
The installed smoke runs two independent groups of CLI calls concurrently in separate
copies of the verified exported examples. Each group retains its original command order
and replay and collision checks. Both must succeed. The job limit, test selection, draws
and seed policy stay unchanged. The [tail comparison](issue5-tail-replay.md) and
[short-record experiment](wp04-short-record-study.md) run separately on demand.
