# Implementation plan

Accepted baseline: `b17c0ef1e17305e72c5b355fad7c1c4984ee8367`. [Main CI](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46242014911) passed 1,014 tests
(one warning per lane) on Ubuntu Python 3.11/3.14 and Windows Python 3.14, including applicable
quality, build, distribution and installed-wheel checks. See [delivery tracker #1](https://github.com/Chain-Frost/ffa-toolkit/issues/1) for dated receipts and
ownership. This is not final delivery or native qualification.

The initial independent mathematical/software milestone is unchanged. The
[supported-calculation matrix](initial-delivery-matrix.md) records installed deterministic and
bounded Bayesian paths, reports and precision limits. Internal components do not imply installed support.

| Stream | Current bounded scope |
| --- | --- |
| A | [#9](https://github.com/Chain-Frost/ffa-toolkit/issues/9)/[#7](https://github.com/Chain-Frost/ffa-toolkit/issues/7): continue [#56](https://github.com/Chain-Frost/ffa-toolkit/pull/56), verified exposure admission and historical reporting |
| B | [#10](https://github.com/Chain-Frost/ffa-toolkit/issues/10): explicit joint shared-rating posterior, coordinated with A |
| C | [#5](https://github.com/Chain-Frost/ffa-toolkit/issues/5): installed precision controls/records and inverse-output qualification |
| D | [#8](https://github.com/Chain-Frost/ffa-toolkit/issues/8)/#7: fixed-shape GEV/LP3 installed adapters and reports |
| E | [#2](https://github.com/Chain-Frost/ffa-toolkit/issues/2): selected-H/bootstrap operational qualification |
| F | [#13](https://github.com/Chain-Frost/ffa-toolkit/issues/13): independent posterior comparator and whole-cohort verification |
| G | External restricted native evidence, comparisons and conformance admission |

A stabilizes exposure admission before combined historical/rating routes. B, C, D, E and F
can progress bounded independent work in parallel. Coordinate shared edits through
[work scopes](agent-work-scopes.md). Use focused or grouped integration where overlap warrants;
preserve source PRs/reviews and validated tree identity, and require actual combined installed
examples, independent review and applicable exact-tree qualification.

Planning [#14](https://github.com/Chain-Frost/ffa-toolkit/issues/14) is complete. Remaining family/prior/exposure/rating combinations,
low-flow screening-to-fit, historical plotting, unresolved no-prior/zero/unknown-year laws and
general precision require implementation or explicit owner disposition under #1.
Do not infer native defaults or reduce acceptance by omission. Future extensions
[#29](https://github.com/Chain-Frost/ffa-toolkit/issues/29) remain deferred. Native qualification, release and publishing are separate decisions.

See [development requirements](development.md), [development stages](development-stages.md)
and [agent instructions](../AGENTS.md).
