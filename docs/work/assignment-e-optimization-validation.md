# Assignment E — SciPy proposal optimization acceptance receipt

Refs #5, #130 and #135; held parent #104. Source candidate
`19f47f0bc6f66830441d63de2bac9506114f2cc4`, synchronized to #130
`a8354d114b812f01ec3743e5c538cb04e8a71aba` at
`159a2273f7acb804b13336d390eb44823612dd62` without changing tested production tree
`1b0cdfd29de94c7ad37e6336c2716c54d548a064`. Before tree
`f58ab48dd6a243afad8e331e7db64b5494757d46`, commit
`3de9b9e07fc3d4631a08b3f7038f98d5dd56cf4e`.
The dependency correction is formatting-only. This receipt adds documentation only.

## Actual focused validation

[Run 46780239009](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46780239009),
job 143116189615, validation-only tree `11c1fc2e0d6af8e8ff6c38f041efb2387d34afb2`.
Windows 10.0.26100, AMD64 Family 25 Model 17 Stepping 1, four logical CPUs,
CPython 3.11.9, NumPy 2.4.6, SciPy 1.16.3.
Focused Ruff check/format passed; strict repository Pyright 0 errors/warnings/informations;
123 independent optimizer and ordinary L-moment tests passed in 7.84 seconds.
Three repetitions per version, alternating order, of each actual installed CLI fit/report
with unchanged checked-in input and settings bytes. Separate built wheels installed in
clean environments outside checkout using identical resolved runtime dependencies.
All 18 executions exited zero. Median fresh-process wall times include startup, fit,
outputs and report writing, exclude setup/build/install.

| Example | Draws | Before s | After s | Change | Numeric output count | Max relative difference |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Fixed-scale lognormal (fixed budget audit) | 1800 primary | 2.3673 | 2.4177 | +2.13% | 13 | 1.793e-10 |
| Censored estimated-scale lognormal | 4000 | 2.0945 | 2.2093 | +5.48% | 12 | 8.688e-7 |
| Fixed-shape LP3 estimated scale | 256 | 4.2465 | 4.4282 | +4.28% | 20 | 9.103e-8 |

Matched first-run numerical report rows by position; all non-value metadata matched
exactly (meaning, input, units, precision labels and interval definitions).
Maximum absolute parameter mean/SD differences, respectively: 2.81e-12,
2.50e-8, 3.23e-9 across each example. ESS before/after respectively:
1174.11598249/1174.11598259; 3976.27264572/3976.27275026;
189.26251463/189.26251749. These are empirical paired checks, not universal
numerical guarantees; the independent analytic/regression checks are retained.
Exact input/settings SHA-256 and individual results are recorded in the linked log.
Public synthetic examples have small records; demanding longer engineering records and
integrated cross-family acceptance remain separate. No native qualification claim.

## Disposition

Use the maintained BFGS/Jacobian/Hessian backend in place of custom iteration and
differencing. The explicit curvature-based proposal, scaled coordinates, convergence,
conditioning and failure checks are retained; start and final Hessians are admitted
rather than requiring every intermediate point to satisfy a positive-Hessian check.
SciPy's adaptive estimates are diagnostic, not rigorous certificates. The nested
Hessian routine does not expose the inner derivative's detailed convergence history.
The implementation deletes bespoke algorithms, not every safeguard; adapter and
provenance code add some net source lines. The measured examples are slightly slower
(2–5%, about 0.05–0.18 seconds absolute) but remain seconds-scale. No speed-up claimed.
This is a maintainability/standard-library tradeoff, not a performance-only optimization.
Full routine CI and independent review of current PR head, coordinated integration
with #129/#130/#104 and combined-tree installed qualification remain required.
No additional exclusions, production workflow changes or new dependencies.
