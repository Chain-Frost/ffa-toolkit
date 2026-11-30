# Certified coordinate precision screening (experimental, Refs #81)

The original estimated-scale kernels use adjacent 80-digit Decimal
enclosures for each exp/log and exact rational propagation. Ordinary
binary64 transcendental results are not guaranteed correctly rounded
on all supported platforms; replacing these intervals with unqualified
float64 or platform-dependent long double could silently change support
and refusal decisions. No hydrological accuracy claim requires 80 digits.

Candidate: construct adjacent 24-digit decimal bounds (about 80 bits of
significand precision), then use the same exact rational propagation. A
coarse enclosure contains the original 80-digit enclosure because the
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

A local feasibility probe of 4,000 exp and 4,000 ln inputs found complete
nested intervals; median three repeats, 80-digit exp .3608 -> 24-digit
.0672 s, ln .5581 -> .1235 s. These are transform-only timings, not
production estimates. Exact-tree paired performance and numerical
acceptance are required before promotion. Preserve #82 reviewed scope.
