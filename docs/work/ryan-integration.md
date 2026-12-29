# Shared engineering libraries

## Runtime boundary

Install FFA normally. The base package requires `ryan-core>=26.12.29.27`
for exclusive publication and exact conversion factors. Earlier releases
such as 26.12.29.21 lack `convert_exact`. Resolve the physical scale with
`convert_exact(Fraction(1), source, target)`. The result must be an exact
power of ten to shift the original decimal token.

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

## Input and evidence ownership

Use Core's `safe_cell` for free-text identifiers and unit labels in analyst QA
tables. Keep the FFA CSV writer, numeric tokens, UTF-8 encoding and LF line
endings. DWER exports can repeat the same Quality header after different
variables. Matching those columns positionally and retaining logical record
numbers rules out a general CSV reader that requires unique headers.

Compute evidence hashes over the bytes actually parsed or copied. Reopening a
path to call a generic file hash helper could identify a different version.
Likewise, a generic finite-float validator cannot check decimal underflow,
preserve censored bounds or distinguish a signed elevation from a depth.

## DWER extraction

Keep the offline reader in FFA while [original workbook acceptance](https://github.com/Chain-Frost/ffa-toolkit/issues/189)
is open. The installed synthetic workbook exercises extraction, source and
evidence hashes, July–June ending-year labels, review, validation and fitting.
It cannot qualify the original evidence. Keep restricted inputs private.

If a second consumer needs the data, move workbook recognition, station and
daily observation extraction, raw quality codes and explicit water-year
aggregation together into an optional Ryan Hydrology input module. Require
parity for duplicate conflicts, ties, genuine zeros, missing and partial years,
station identifiers and logical source positions. Leave the CLI, evidence
binding, review, approval and fit admission in FFA. Compare annual tokens,
manifests and QA outcomes on the same fixtures before retiring the original
reader. No second parser is needed today.
