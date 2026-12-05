# FFA2-E — structured report flow

Owning issue: [#7](https://github.com/Chain-Frost/ffa-toolkit/issues/7).
Related: #1, #5. [Pre-edit scope](https://github.com/Chain-Frost/ffa-toolkit/issues/7#issuecomment-7350155226).
[Coordinator ownership agreement](https://github.com/Chain-Frost/ffa-toolkit/issues/7#issuecomment-7350202879).

## Base and ownership

#104 was merged as `0dc2019cb76afe60fa0383a36201f08e00df08dc`.
The first increment isolated reporting and its formatter tests.
After the owner instructed continuation, the A1/B/A2 exact Windows
gates were successful, prepared-likelihood interfaces were established,
and none of the new dependency PRs touched E's assembly paths.
C/D packaging acceptance remains separate. The deterministic
workflow change is limited to settings assembly and a shared text
validator; exposure input change is limited to re-export of its
settings schema identifier. See the
[coordination note](https://github.com/Chain-Frost/ffa-toolkit/issues/7#issuecomment-7363158371).
Existing feature deltas #85/#88/#89/#90/#92/#94/#101/#109 remain with
their owners for independent rebind. No numerical, likelihood, CI,
example or distribution changes are made by E.

## Implementation

- Build the canonical numerical report document once per bundle
  and reuse its rows by identity in frequency rendering. Preserve
  primary-estimate mismatch precision labels and existing
  formatting, snapshot hashing and atomic publication.
- Keep output levels and interval mass structured through internal
  report assembly. Deterministic output levels remain validated
  tuples; Bayesian routes use an output mapping. The two flat
  lognormal report schemas retain normalized float arrays encoded
  as compact JSON strings; the other Bayesian schemas retain the
  original requested JSON numeric types in their compact outputs
  string. Deterministic reports retain the comma-delimited scalar.
  Other run settings remain scalar. No external schema or field
  ordering change is intended.
- Define settings schema identifiers once in report_schema.py,
  keeping plot admission explicit and separate from the complete
  Bayesian schema list. Retain the canonical compact JSON options,
  including their use for the rating scenario hash.
- Reuse small sampling-weight, covariance and replay-setting
  assembly helpers. Retain exact route-specific diagnostic order,
  precision/warnings, source filenames, estimator and provenance.
  Share the identical nonempty/control-character settings text
  validator. Exposure-source parsing and numeric input validation
  differ in their contracts and remain separate.

## Acceptance

Synthetic formatter tests check direct row identity and byte
identity with prior scalar settings. Existing real deterministic,
lognormal, bounded GEV/LP3, classified-exposure and other
presentation tests retain coordinate, interval, omitted-mean,
signed-discharge, refusal, source custody and atomic publication
checks. Strengthen the existing real report tests for output
settings representation and diagnostic order without adding
another inference campaign.

Run focused and normal Windows CPython 3.11 quality/build/
distribution/isolated-wheel checks on this implementation PR
and the coherent C/D/E candidate as agreed with F. Compare
representative before/after actual installed report contents,
including deterministic byte identity, exact source snapshots,
precision states and plot coordinates; record measured results
on the PR. No new validation-only PR, numerical algorithms,
dependencies, deliberate formatting changes, runtime claim,
native qualification or merge authority.
