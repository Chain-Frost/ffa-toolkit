# WP06 fixed-scale reference partition reuse

**Historical certificate investigation — superseded by #104 (2 December 2026).**
The directed reference engine, its versioned settings and certificate ledgers are retired.
The derivations, original acceptance criteria, sources and test receipts below are retained as
scientific evidence, not current installed controls or outstanding certificate development.
Ordinary calculations, genuine moment/support restrictions and independent mathematical
verification remain required. See the [current library-first policy](library-first-numerics.md)
and [delivery matrix](../initial-delivery-matrix.md).

Refs #5; separate performance increment stacked on #65 (7e07b08).
Preserve reviewed #59 and #65 heads; this increment is not a dependency
for their integration.

## Measured baseline

[Run 46288917813](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46288917813)
checked out exact #65 production SHA and executed the existing regression
inputs, proposals, tolerances and seed schedule on Ubuntu Python 3.11.
Each case ran in a separate process; peak RSS includes Python and imports.
The receipt artifact retains the full output identities and decisions.

| Fixed-scale level | Elapsed (s) | Reference (s) | Peak RSS (KiB) | Conditional passes |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 19.78 | 6.09 | 125316 | 0/5 |
| 6 | 37.12 | 23.44 | 127108 | 5/5 |
| 8 | 106.59 | 93.03 | 140816 | 5/5 |

The direct 0.1% AEP lower endpoint probability enclosure widths are
7.40277e-4, 1.83991e-4 and 4.59809e-5, respectively. These production
values supersede the independent approximate rectangle widths for this
benchmark. All five primary estimates were unchanged. The level-4
states remain indeterminate, not accepted by midpoint proximity.

Estimated-scale installed case: levels 1 and 2 took 1.21 and 3.08 s,
with peak RSS 115792 and 116092 KiB and conditional passes 2/5 and
5/5. The divergent upper design mean remained undefined in both.
The nine installed precision regression tests took 17.68 s, with
7.77 s for installed inverse, 6.09 s for installed estimated reference
plus replay, and 3.07 s for installed fixed-scale reference. Separate
full-suite runtime receipts cannot isolate a code-induced regression.

## Implementation and acceptance

The fixed-scale base Gaussian, partition cells with likelihood bounds,
omitted mass, normalizer and ratio enclosure depend only on the inputs
and controls, not on the output request or sampling draws. Prepare them
once under the existing predeclared resource gate. Retain immutable
working cells within this audit only. For each primary endpoint request,
evaluate the same integrands over those cells with the original directed
Decimal arithmetic and independent fresh context. Match complete inputs
and controls before reuse, and discard working storage before returning
the audit. Do not persist a global cache or cache unbounded output sets.

Keep the original conservative per-reference and aggregate schedule
reservations, seed schedules, error allocations, stochastic intervals,
normalizer, endpoint probabilities, decisions and report schemas.
Reuse reduces actual partition construction work, not the declared
upper resource limit or the required number of independent audit checks.
Test exact equality of reference records with separately evaluated
references, changed-identity and duplicate-request refusals, and one
partition construction for the complete five-output inverse audit.
Production paired benchmark and Python 3.11 qualification are required.
No new precision admission, default, numerical tolerance, native or
adaptive stopping claim.
