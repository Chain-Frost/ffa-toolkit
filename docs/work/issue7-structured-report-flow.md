# FFA2-E — structured report flow

Owning issue: [#7](https://github.com/Chain-Frost/ffa-toolkit/issues/7).
Related: #1, #5. [Pre-edit scope and coordination note](https://github.com/Chain-Frost/ffa-toolkit/issues/7#issuecomment-7350155226).

## Base and ownership

#104 was merged as `0dc2019cb76afe60fa0383a36201f08e00df08dc`. The first increment is isolated to
`reporting.py` and its formatter tests. At the start of this increment,
none of the twelve open feature/research PRs changed these paths. No
shared workflow or plot-renderer edits are made until the coordinator
and feature owners settle the composed base. In particular, #89 and
#92 change frequency rendering; #85/#88, #90/#101, #89 and #92 have
workflow dependencies; #94 owns low-flow CLI wiring, and #109 changes
the deterministic workflow.

## First increment

- Build the existing canonical numerical report document once per
  bundle and reuse its rows by identity in frequency rendering.
- Retain the existing formatter entry point and JSON/CSV/text
  serialization, including precision labels, support and warnings.
- Add one synthetic, non-inference regression checking direct row
  handoff and byte identity of the numerical files.
- Do not change source custody, publication staging, estimands,
  precision logic, scientific tolerances or report schemas.

The first increment is not the complete assignment. Structured
output settings, shared schema constants and common diagnostics/
provenance/parsing assembly remain pending the shared-file agreement.
No formatting changes or measured speed improvement are claimed.

## Acceptance

Run the existing presentation controls and normal Windows CPython
3.11 quality gate on the final implementation PR, including installed
report smoke. Compare baseline and candidate report content with the
small deterministic, lognormal, GEV/LP3 and classified-exposure
fixtures, including precision states, interval identity, omitted
means, signed values and warnings, refusals, snapshots/hashes and
atomic publication. Record actual outcomes on the PR. No separate
validation PR, no new numerical algorithms or dependencies, and no
native qualification or merge authority.
