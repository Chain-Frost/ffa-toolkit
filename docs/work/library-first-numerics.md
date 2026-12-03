# Library-first numerical strategy

Owner direction, 2 December 2026; active [#5](https://github.com/Chain-Frost/ffa-toolkit/issues/5) and [#1](https://github.com/Chain-Frost/ffa-toolkit/issues/1).

## Scope and acceptance

Implement the specified flood frequency analysis methods, not new statistical algorithms.
Prefer maintained NumPy and SciPy functions for distributions and direct/log tails, reductions,
random variates, linear algebra, optimization, integration and root finding. Reuse other
maintained licence-compatible statistical libraries where their law and API match the requirement;
review version, dependency, licence and suitability before adding one. Keep FFA-specific source
classification, parameter conventions, likelihood composition, priors/Jacobians, estimand and
report logic as thin as practicable. Do not substitute a different estimator or claim an unknown
Flike default. The reference importance-sampling profile remains until an alternative is explicitly
specified and accepted; deterministic SciPy quadrature is already useful for independent low-dimensional
checks and may replace a numerical subproblem when the same estimand is verified.

For every ordinary calculation, require useful, reproducible engineering accuracy, independent
analytic or maintained-library checks and practical convergence/diagnostics. Distinguish posterior
uncertainty from numerical error. Keep meaningful direct-tail, support, proper covariance, moment
existence, structural infinity, nonfinite and failure tests. Do not promise correct rounding,
rigorous interval coverage or universal finite-sample convergence from standard library estimates.
Only use a narrow custom workaround for a demonstrated material numerical failure in an admitted
engineering case; cite the reproducer, upstream limitation, practical impact, alternative and test.
Do not build a new multiprecision/interval engine or require certification of every output.

Ordinary fits and reports should run in seconds; demanding analyses should take minutes at most.
Measure actual installed CPython 3.11 CLI workloads on the same identified hardware and OS with fixed
source/settings/draw count, warm/cold distinction where useful, repeated paired runs and output
comparison. Include all requested outputs and reporting; distinguish installation, qualification
and test overhead from engineering calculation time. Record known native timings only for matched
settings/hardware. The routine CI limit is independently 15 minutes (#116). A slow mathematical
workflow is not made acceptable by moving it outside CI.

## Current admission after the #104 repair

The internal directed reference engine and all versioned `fixed_budget_reference/1` settings are
withdrawn. Use explicit `not_assessed` for ordinary nonconjugate fits. The existing conjugate
known-scale exact-record `fixed_budget` diagnostic remains; reflected-record audits are explicitly
indeterminate without audit attempts. Genuine divergent quantities remain undefined. Retain
independent analytic, quadrature and ordinary synthetic comparator evidence, and do not substitute
new certificate algorithms. For workflow admission see the [delivery matrix](../initial-delivery-matrix.md);
for development/qualification commands see [development requirements](../development.md).

## Historical repair sequence (retained evidence)

The sections below record staged decisions and receipts leading to the repair, not a list of
remaining implementation assignments. Check #1 and #104 for actual integration state.

The held #104 parent `0ed5aa05f4f6e9f5d040c3c07a098d8dbdb8f60d` retains actual merges #93, #107 and #112, the endpoint
correction, their scientific/code reviews and the 15-case Windows targeted validation 46688369352.
This is an intermediate preservation point, not a production acceptance claim. All simplification
work is separate actual source PRs into #104. No protected main merge until the revised accuracy,
runtime, installed and review gates pass. #126 was squash-merged into the #95 evidence branch;
never merge validation archives or their workflows to production.

1. Withdraw the unreleased GP certificate routes /7–/9 and associated dedicated certificate tests.
   Keep the established `ffa-gumbel-gp-bayesian/1` ordinary fitting/output behavior and explicit
   `not_assessed` precision state; reject withdrawn settings. Preserve genuine #98 endpoint
   correction and original endpoint tests. Restore shared LN audit code to its accepted baseline,
   not a change to its mathematical outputs or schemas. Existing independent ordinary GP comparisons
   and synthetic tests remain, including negative shape, direct AEP and all defined design/predictive
   summaries. Historical reference work remains in the merge history. No new calculation engine.
2. Inventory and simplify existing shared precision, distribution, covariance, sampler and output
   implementations. Prefer library routines, vectorized ordinary paths and bounded practical
   diagnostics; avoid reinvention. Coordinate #96/#97/#120/#121/#114 owners, preserve demonstrated
   genuine correctness fixes and review actual supported reachability/materiality before retaining
   custom exact arithmetic. Existing released/accepted settings must not silently change meaning.
3. Verify independent ordinary/posterior results, classified censor/prior/rating semantics and
   representative actual fit/report performance on the repair tree. Resolve remaining issues through
   focused real PR merges; do not expand a research-only certificate engine into new family modes.
   Keep #116 restoration and independent scientific review; native qualification and publication separate.

## Installed reference withdrawal (first lognormal increment)

After #128, withdraw the eight legacy `fixed_budget_reference/1` routes at the installed settings boundary. Retain ordinary `not_assessed` fits, existing `fixed_budget` diagnostics, all distribution/likelihood/estimand calculations, undefined upper-mean refusals, and the old reference components and independent tests in this increment. The old example becomes a refusal regression, not a usable settings template. Do not reinterpret a certificate request as an unassessed result. The original route-specific installed tests and receipts are preserved at the parent commit `0a4150f21dfae79f34d06e5b97f330c95f96ca65`.

Next remove unreachable reference-specific orchestration, ledgers and directed Decimal modules once their actual remaining callers are identified; preserve independent mathematical checks and replace conventional numerical subproblems with maintained library calls. This boundary change is an intentional staged withdrawal, not a claim that arbitrary-precision code has already been removed from the package. No new deferrals.

## Internal reference retirement (Assignment A)

Retire the directed Decimal fixed/estimated-scale reference modules, inverse and
moment enclosures, normalized-ratio enclosure and versioned reporting ledger.
The existing conjugate known-scale exact-record fixed_budget diagnostics are
retained without changing their calculations. The previously admitted reflection-only
audit depended on the retired engine and is explicitly indeterminate, without
audit attempts; genuine divergent upper means remain undefined. Choose
`{"mode":"not_assessed"}` explicitly for ordinary nonconjugate fits. Historical
settings, ledgers and reviewed source/evidence remain in Git; requests for
fixed_budget_reference/1 still fail explicitly. No replacement certificate
algorithm, dependency or new deferral. The independent conjugate and mixed-censor
quadrature checks, reflection identity, and ordinary #13 comparators remain.
The actual estimated-scale family kernel is separate production likelihood code
and is not removed in this assignment. Coordinate the narrower reflection
admission withdrawal and historical #111/#122 merge conflicts with #104.

The historical single-left-censor Beta-law scalar and return-period limits are
also checked directly using the unchanged primary sampler (1,800 draws, seed 51)
and ordinary output functions, with the original analytic values and tolerances.

## Combined predictive inverse acceptance (2 December 2026)

The first combined numerical run [46788739983](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46788739983)
passed lint, format, strict typing and 1,343 routine tests. Only the two bounded-shape GEV/LP3
rare predictive inverse regressions failed: at F=nextafter(1,0), the independently summed
survival at the immediately preceding binary64 discharge was still at/below the target
1.1102230246251565e-16. The observed relative differences from the target were about
3.3e-12 and 5.3e-15, respectively. This was a last-representable-discharge requirement,
not evidence of a materially inaccurate predictive quantile. Under the owner-directed
library-first policy, replace that exact adjacent-float assertion by the same 2e-11 relative
root/tail criterion already used for the independent continuous predictive regression in
`tests/test_bayesian_outputs.py`. Keep the original extreme input, independent fsum of
component SFs, require a tight relative probability residual and a strict crossing on both
sides of the returned discharge, and additionally exercise F=0.999 (0.1% AEP) for both families.
Retain exact discrete atom and material close-coordinate tests. No numerical implementation,
independent reference values, other acceptance tolerances or exclusions are changed. This
explicit change to the previous bit-level acceptance criterion is subject to review and
combined Windows qualification; it is not a claim of universal rounding or native equivalence.
