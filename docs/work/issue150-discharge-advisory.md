# Issue #150 — practical discharge and numerical failure diagnostics

Base: `9c3f7c824f3c844f48d6616502df8958a1352e9d` (actual #147 main
squash; tree `039ed5a1317a3ddd8e3cd5be9254a21181f2de4d` identical to
the qualified #147 head `500a3ca34f33d59c11b76c11dec91c533db8099c`).
Separate follow-up; no change to the held parent.

A non-mutating post-fit advisory uses the already admitted exact
observation rows and typed discharge result meanings, once per fit.
The default is 0.001 m3/s converted only for documented units. The
optional common `low_discharge_warning_threshold` key is consumed
before the existing strict mathematical schema validation. It is
positive and finite and uses the declared discharge unit, including
user-defined units. Effective threshold/source and aggregate warnings
are in existing report settings/warnings; CLI repeats only these
advisories on stderr. Unknown units without override receive an explicit
unassessed warning. No input mutation, automatic exclusion/censoring,
particle warning, or new statistical estimator. Coordinate #84/#94
separately for statistical screening and analyst-approved censoring.

The inherited GEV log-density warning in
`test_wp06_estimated_scale.py::test_estimated_parameter_failures`
is the intermediate `exp` overflow in SciPy genextreme. Only that
checked GEV log-density evaluation suppresses NumPy overflow locally;
nonfinite interior values still raise a clear application error. The
adverse test promotes all RuntimeWarnings to errors and retains the
expected refusal. No change to GP endpoint correction or criteria.

Validation pending: Windows CPython 3.11 normal implementation gate
and independent review. Existing installed Gumbel smoke now checks
advisory propagation while retaining the numerical and source checks.
No additional performance or native qualification campaign requested.

Initial normal gate 47098928782 stopped at Ruff (complexity, exception
type, assertion style); corrected without changing numerical logic.
Retain the original exception detail through the proposal and sampler
density-evaluation wrappers, so the user sees the family-specific
diagnostic rather than a generic failed-density message. Add one fast
installed CLI refusal using the packaged estimated-scale GEV example
with location start 1000, log scale 0 and shape 0; require exit 2, no
output directory and no raw RuntimeWarning. Existing bounded-shape
report tests now exercise the override and exact-versus-censored
classification.
