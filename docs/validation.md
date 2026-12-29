# Validation and accepted integration receipts

Use the [scientific evidence index](validation/README.md) for numerical studies and the
[delivery matrix](initial-delivery-matrix.md) for current scope. The dated receipts below
record results on specific revisions. For a proposed external comparison, check
[reference admission](external-reference-audit.md) before following the
[execution and comparison procedures](external-evidence.md).

## Estimated-scale combined exposure/rating candidate — 6 December 2026

Independent two-dimensional quadrature for the mixed measured-frame example and its numerical
regression criteria are documented in [the rating method](methods/correlated-rating-error.md).
The candidate preserves the #85/#88/#89/#155 likelihood and inference contracts. Production
validation and independent scientific review are separate receipts on #10 and tracker #1;
no acceptance or native qualification follows from the independent reference alone.

## Historical integrated baseline — 29 November 2026

Accepted baseline: `b17c0ef1e17305e72c5b355fad7c1c4984ee8367`. [Main CI](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46242014911) passed 1,014 tests
(one warning per lane) on Ubuntu Python 3.11/3.14 and Windows Python 3.14, including applicable
quality, build, distribution and installed-wheel checks. See [delivery tracker #1](https://github.com/Chain-Frost/ffa-toolkit/issues/1) for dated receipts and
ownership. This is not final delivery or native qualification.

| Contribution | Accepted commit | Scope |
| --- | --- | --- |
| #38/#43/#47 via [#48](https://github.com/Chain-Frost/ffa-toolkit/pull/48) | `ba9b889ab5c7e320933a1694a9dfcdc8aa6a5596` | GEV/LP3 internal bindings and bounded-shape installed reports |
| #44 via [#52](https://github.com/Chain-Frost/ffa-toolkit/pull/52) | `85314c1c1f818952a4a63db4631692c9411512e2` | Gumbel/fixed-location/fixed-shape GP installed Bayesian fits |
| #41/#45 via [#53](https://github.com/Chain-Frost/ffa-toolkit/pull/53) | `703f0c7e9ca96db54bbbc0efbc2f6cb038bb5746` | Internal estimated-scale scalar/transformed audits |
| [#46](https://github.com/Chain-Frost/ffa-toolkit/pull/46) | `1f2780ccddf8e4231aa085b1af8882c7befa673b` | Single-threshold plotting positions |
| [#51](https://github.com/Chain-Frost/ffa-toolkit/pull/51) | `dd46ccb07edad61a7923b195aa3cb86d41c4a56a` | Exact-record Gumbel/GP reports and visual/coordinate acceptance |
| #49/#54 via [#55](https://github.com/Chain-Frost/ffa-toolkit/pull/55) | `b17c0ef1e17305e72c5b355fad7c1c4984ee8367` | Internal centered log10 SD audit |

Retain all original source refs and review receipts; superseded source PRs were not separately merged.
[#55 acceptance](https://github.com/Chain-Frost/ffa-toolkit/issues/5#issuecomment-7253035776) records the exact reviewed tree
`ed6e9ae49bbd95e6a8578a78b58a943a692a850e`. Post-merge main CI passed.

[#56](https://github.com/Chain-Frost/ffa-toolkit/pull/56) remains a separate candidate at `19f490106bb000c3630b22ae1509af33e8d2b141`:
[Ubuntu 3.11](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46242565876) passed 1,021 tests (one warning), and
[exact-head Codex review](https://github.com/Chain-Frost/ffa-toolkit/pull/56#issuecomment-7253101127) reports no findings.
This does not accept a revised tree or installed historical input/report paths.

## Historical sanitized baseline — 25 November 2026

25 November 2026. Local Windows validation, separate isolated CPython environments:

| Check | Python 3.11.16 | Python 3.14.6 |
| --- | --- | --- |
| Ruff 0.16.6 lint and format | Passed | Passed |
| Strict Pyright 1.1.414 | 0 errors/warnings | 0 errors/warnings |
| Full applicable pytest | 680 passed | 680 passed |
| Wheel and sdist, distribution content, clean installed CLI | Passed | Passed |

The independent Codex reviewer checked the complete sanitized working tree, ran Ruff/format,
strict Pyright and the full 3.14 suite (676 tests before four additional custody cases), then independently
verified all eight synthetic adapter/custody tests. Substantive findings on identities, unadmitted
third-party data, stale CLI guidance and lost reader coverage were corrected and reviewed.
Scenario numeric observations/controls and report tables were independently checked unchanged after
neutralizing identities. Fixed-width fixture whitespace is preserved through narrow Git attributes.

Gitleaks 8.30.1 repository-wide scan found no leaks. Additional bounded patterns checked identifying
project names, station identifiers, local paths, email addresses, source-private URLs and restricted
sample-derived outputs; synthetic test addresses are deliberately non-routable. Pattern scanning and
independent review do not establish rights for excluded artifacts; unresolved third-party corpora,
textbook samples/derived fits and restricted publications are excluded entirely.

These are historical local pre-cutover results, not the current integrated gate above.
Native qualification remains pending; mathematical checks and report-internal replay are not native
Flike equivalence. No package release is authorized by these results.
