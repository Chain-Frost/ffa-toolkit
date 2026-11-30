# Certified LP3 coordinate precision screening (Refs #81)

## Why more than binary64?

The original estimated-scale kernels use adjacent 80-digit Decimal
enclosures for each exp/log and exact rational propagation (see
[estimated-scale contract](../wp06-estimated-scale.md)). Ordinary
binary64 transcendental results are not guaranteed correctly rounded
on all supported platforms; replacing these intervals with unqualified
float64 or platform-dependent long double could silently change support
and refusal decisions. No hydrological accuracy claim requires 80 digits.

The LP3 cancellation test retains ln(2) minus its exact binary64
rounded value before dividing by a scale of 3e-17. That is a meaningful
standardized coordinate, not zero. The 32-spacing moving-support
distance guard and all tail/refusal rules must remain.

## Measured investigation and bounded scope

Local transform-only feasibility: 4,000 exp and 4,000 ln values, three
repetitions, 80 to 24 digits: exp .3608 to .0672 s, ln .5581 to .1235 s.
Every coarse interval contained the original fine interval. These are
not end-to-end timings.

[Ubuntu 3.11 paired experiment 46431079439](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46431079439),
job 141890714855, baseline #82 `db63fa8c22d65aabf59fb0cfe2f04020712ccaa0`,
experimental tree `464bb8f3b3285a08616b6672ff4a8c60f6986c75` (screened
GEV/LP3/GP). Three alternating repeats, 128 particles, same dependencies
and one numerical thread. All ten workloads succeeded with exact
output hashes. All 188 focused tests passed; the experiment job failed
only new-test lint/typing and formatting, now corrected.

| Workload | Baseline median s | Experiment median s | Ratio |
| --- | ---: | ---: | ---: |
| gev-estimated-positive / inverse | 0.5700 | 0.5653 | 1.01 |
| gev-shape-negative / inverse | 0.5668 | 0.5579 | 1.02 |
| gp-estimated-negative / inverse | 0.0828 | 0.0773 | 1.07 |
| gp-estimated-positive / inverse | 0.0557 | 0.0489 | 1.14 |
| gp-estimated-zero / inverse | 0.0531 | 0.0466 | 1.14 |
| gumbel-estimated-zero / quantile | 0.5240 | 0.5074 | 1.03 |
| lp3-estimated-negative / inverse | 0.7981 | 0.4854 | 1.64 |
| lp3-estimated-negative / probability | 0.1073 | 0.0627 | 1.71 |
| lp3-estimated-zero / quantile | 0.7362 | 0.4150 | 1.77 |
| lp3-shape-positive / inverse | 0.8538 | 0.5178 | 1.65 |

LP3 gains are material. GEV already retains its invariant 80-digit
scale enclosure, and GP has no repeated logarithmic transform. Retain
the original GP implementation byte-for-byte and the original 80-digit
GEV decision path. Limit the production candidate to checked LP3.
Revalidate the narrowed candidate; do not apply these experimental
timings to other paths or full-suite runtime.

## Mathematical preservation

Construct adjacent 24-digit decimal bounds (about 80 bits of
significand precision), then use the same exact rational propagation.
A coarse enclosure contains the original 80-digit enclosure: the
decimal grids are nested, the midpoint between any adjacent coarse
decimals is representable on the fine grid, and both operations round
correctly. Relevant ln/exp values are finite, in the normal Decimal
exponent range; exact ln(1)/exp(0) are retained.

If the coarse interval certifies exterior support, the original fine
interval must agree. If it proves strict interior support and both ends
round to the same nonzero finite binary64 value, the fine interval must
round to that value too. Apply the original 32-spacing interior guard.
If support or binary64 rounding is ambiguous, zero sign could differ,
or conversion overflows, recompute the original 80-digit interval and
follow the unchanged reference branch (including original refusal).
No new tolerance, admission, endpoint approximation or precision-audit
changes. No cache or dependency. This is distinct from the directed
reference integrals and their fixed resource/sampling schedules.

## Acceptance

New tests verify nested intervals across extreme scales, support and
signed-zero decisions, exact bit/refusal identity with forced 80-digit
fallback, and genuine fallback for near cancellation. Existing
independent comparators and platform acceptance must pass. The
standalone experiment and validation-only branches must not merge.
Stack on #82 to preserve its independent review and acceptance.
