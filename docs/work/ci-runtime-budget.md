# Temporary 15-minute routine CI budget

Owner direction, 1 December 2026: routine CI exceeding 15 minutes total is excessive.
[Restoration issue #116](https://github.com/Chain-Frost/ffa-toolkit/issues/116) remains open until
the deferred tests can be reinstated or the owner explicitly approves a separate long-running policy.

## Measured basis

Accepted main `42a2959e18f7581f7f251ad140ee94f32c011844` includes the Windows CPython 3.11-only policy #113.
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

## GP predictive inverse extension

The [Windows CPython 3.11 run 46676906707](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46676906707/job/142747188042)
passed all 1,354 retained tests in 652.79s, including both full GP predictive inverse
acceptance cases (83.19s and 65.14s), but exceeded the 15-minute job budget during
installed-wheel smoke. The owner authorized two additional exact-node deferrals in
#116 for these already executed acceptance cases. Their original tests, seeds,
precision budgets, independent references and thresholds remain unchanged.
The GP refusal, budget and partition regressions remain in routine CI. Retain the
successful test receipt and explicitly execute applicable deferred acceptance cases
on the final combined GP stack, separately from routine CI. Do not infer successful
installed smoke from the cancelled job, or treat the measured 148.33s as a
paired speedup on a different runner.

## Execution contract and retained coverage

- Routine PR/main check retains its required name, Windows CPython 3.11, static quality, patch
  checks, distribution build/verification and clean installed-wheel smoke. Its total runner job
  timeout is 15 minutes; queue delays are external and not controlled by the job timeout.
- `python -m scripts.ci_tests` collects the normal suite, deselects only the 29
  exact node IDs listed in [scripts/ci_tests.py](../../scripts/ci_tests.py), prints them and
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
