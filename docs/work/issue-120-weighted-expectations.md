# Issue #120 — bounded raw-quantile mean product recovery

Refs #120, #96, #111, #5, #7. Base `b28f5b5b5e526e1cddce5ad7c7f885a36146259d`.
This is the first focused shared-output correction, not completion of #120.

The independent Windows review [46637463768](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46637463768/job/142607633884)
reproduced an actual raw-quantile mean of zero for two equal weights and
two least positive binary64 conditional medians in Q's corrected source
`d095482ba42721715fd8bc6b7f7b379afac2c8c9`.
The exact dot product of the stored weights and stored discharges is one
least-subnormal unit. Individual multiplication rounds both half-unit
products to zero (ties-to-even). Summing those zeros cannot recover the
representable total.

The first increment preserves the existing estimand and ordinary rounded
product sum. Inspect each rounded product; if both inputs are nonzero
and the product magnitude is at most 2**-1022, evaluate the entire dot
product from exact dyadic input rationals, then round once. Including
the least normal boundary detects real subnormal products rounded up.
The exact branch includes all terms, including signed cancellation and
zero weights, without changing normalization. Binary64 finite inputs
are dyadic rationals, so this fallback introduces no approximation before
the final conversion. It does not certify the legacy ordinary route.
Keep validation of all component quantiles, prior undefined-mean reasons
and the exact empirical mass and mixture-inversion rules unchanged.
No new dependency.

Regression cases isolate the output component using synthetic point-mass
kernels, without pending Q's coordinate implementation: half-minimum ties,
two equal minimum or triple-minimum values, asymmetric tiny values,
zero weights, signed cancellation, smallest-normal predecessor and exact
ordinary-path identity; undefined mean remains omitted. Targets are
derived from integer multiples of 2**-1074 with exact half weights,
not copied production results. No new scientific tolerance.

Remaining S assignment: trace probability and inverse predicates, signed
parameter/log moment and covariance reductions, and precision-audit
underflow/refusal semantics; do not blindly replace all fsum operations.
Demonstrate actual installed tight-prior case once #111 accepted, quantify
ordinary overhead and any wider affected-route dependencies. Preserve
existing scientific gates, including the currently explicit precision
refusal on lost weighted products; coordinate any proposed admission
change with M and independent reviewers. This increment does not certify
universal correctly rounded dot products or hydrological moment existence.
Run applicable Windows CPython 3.11 tests under current #117/#116 policy;
retain deferred cases and separate affected qualification. No merge,
publication or native claim. At commit creation repository tests not run.
