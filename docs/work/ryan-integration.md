# Shared engineering libraries

## Runtime boundary

This draft requires the local `ryan-core==26.12.29.1` candidate wheel from
[Core #8](https://github.com/Chain-Frost/ryan-core/pull/8). The published
26.12.29.21 wheel lacks `convert_exact`. Replace the temporary pin with the
first verified published version floor before merging this change.

Use Core for exclusive output publication and exact multiplicative factors.
Resolve the
physical scale with `convert_exact(Fraction(1), source, target)`. A scale must
be an exact power of ten to shift the original decimal token.
Keep the full Ryan Tools installation, GIS, dashboards, pandas and
regional calculation packages outside the FFA dependency list. Import the
specialist package directly. Never import a generated Ryan Tools forwarder.
An offline wheelhouse must include Core and its declared dependencies.

Core stages a new directory on the destination filesystem and publishes it
exclusively. FFA checks Windows components, parent links and reparse points
before staging and again before publication. If exclusive rename is unavailable
the operation fails. A second writer cannot replace the first writer's output.
Reports, screening and adoption bundles request private directory permissions
on POSIX. Examples, templates and DWER exports retain the caller's normal
directory creation policy. This provides visibility of the complete bundle,
without promising crash durability or protection against hostile parent swaps.

## Scientific boundary

FFA owns accepted unit aliases, decimal input custody, vertical reference and
datum, censoring, likelihoods, uncertainty and report meanings. Physical unit
factors can come from Core only if the admitted inputs keep their precision.
Do not convert an absolute elevation to binary64 before subtracting the reference.
Keep advisory thresholds and fitted quantities distinct.

Regional comparisons consume exported results outside the FFA process.
A non-exceedance probability of 0.99 corresponds to a fractional annual
exceedance probability of 0.01 and a percent value of 1. Preserve the reported
tail probability when available. Align units, annual basis and result meaning
before comparing values. Never join on a rounded label or silently interpret a
partial-duration ARI as an annual return period. FFA owns the distinction between
posterior quantiles, expected probabilities and predictive values.

## Dependency changes

Validate the minimum published dependency in an isolated environment and the
normal resolver in a clean installed-wheel smoke. Use the development commands
in [development.md](../development.md), including routine comparators, wheel
and sdist verification and the existing Windows Python 3.11 job. Compare
representative numerical files and source snapshots against the base revision.
Check no-clobber publication, cleanup after failure and the installed DWER
workflow. A candidate producer wheel can establish compatibility in development.
Confirm its actual published version and rerun the consumer before merging a
change that needs a new API. Keep publishing and qualification decisions separate.
