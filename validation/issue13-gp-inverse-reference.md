# Validation only — independent GP inverse reference review

**Never merge this branch or its PR.** This is a bounded independent reviewer
calculation, not a source change, new production method, required quality check,
or duplicate run of the accepted 514 comparator comparisons. The ordinary draft
quality check remains skipped by existing policy.

Reviewed frozen sources: #107 ae070e7f6941151b0054f8f295aa9b74262c9055,
#112 364696299b281db67ba60985e315642018357282. Main baseline b28f5b5b5e526e1cddce5ad7c7f885a36146259d.
The script does not import Toolkit and uses only the already published synthetic
record from the owning source PRs: exact 3.2 twice, left 3.8, right 2.8,
interval 2.7–4.1; missing and excluded rows contribute one. Use exact binary64
encoded location, shape, log-scale prior mean and variance, levels and interval
mass. No licensed archive or private evidence.

Prospective check before execution: direct defining-law integration in
standardized Normal log-scale coordinates, splitting every negative-shape
support crossing and adding fixed panels. Independent tanh-sinh quadrature
at 45 decimal digits over [-12,12], then 60 digits over [-16,16].
W is dimensionless and bounded by one; omitted mass <= erfc(extent/sqrt(2)).
Check the normalizers, 3 predictive roots, 6 design quantiles, 3 finite
return-period limits, both infinity masses, and negative-shape structural
infinity. Check probability at the published reference decimal target to
absolute 1e-22, strict orientation at +/- 1e-10 max(1,|target|), and
agreement of both refinements to absolute 1e-22 (excluding the different
omitted prior masses). Numerical reference cross-check, not a rigorous
quadrature enclosure or replacement for the existing directed certificate.
The tail mass bound is analytical; the quadrature agreement is an
independent numerical refinement check. No production criteria changed.
If a check fails, retain the finding; do not relax criteria to pass.

Windows CPython 3.11 only, verification-only mpmath 1.3.0. Separate
draft-only workflow, no protected check context, package build, publisher,
native software, or source PR merge. Owner/coordinator retain actual-PR
merge-only sequencing and the 15-minute routine CI limit.
