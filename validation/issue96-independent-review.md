# Independent lognormal review — validation only, never merge

Refs #96/#111/#13/#97. Freeze this focused reviewer protocol before running.
Accepted main b28f5b5b5e526e1cddce5ad7c7f885a36146259d; exact read-only candidate #111 d095482ba42721715fd8bc6b7f7b379afac2c8c9, tree
623f2b4539fb93499bc05e6504323a5af3650429. Check out that immutable
source separately and verify its SHA before import. This is a source-level
review, not a new installed qualification, production change or required
merge check. No new production dependency, no private data or native software.

Use Windows CPython 3.11 and verification-only NumPy 2.4.6, SciPy 1.16.3,
mpmath 1.3.0. Evaluate the lognormal defining law from exact stored binary64
inputs independently. Six previously reported vectors use the existing
frozen eight-/one-/two-ULP probability/log-tail/density criteria, recomputed
at 480 and 800 digits. A new 72-vector deterministic selection spans
large and small discharge/reference ratios, adjacent values, cancellation
against rounded log ratios, equal flows, and extreme log scales. Require
agreement of 160/440-digit independently rounded coordinates and actual
binary64 value (zero sign not an engineering distinction). Twelve Normal
scores cover both sides of .5 and subnormal probabilities; compare 720/840
digit references at relative 1e-365, actual score at relative 1e-340, and
actual discharge keys at the high-precision defining law. Four median
references include subnormal discharge and large scale/reference extremes.
Compare two actual conjugate admission results against independently
completed square, eight ULP survival and exact rounded mean/variance.
Compare actual centered residuals and two-particle log-SD against independent
480-digit defining expressions (exact residual keys and four ULP SD).
Reviewer criteria only; no production tolerance or admitted-domain change.
Do not adjust cases or limits after seeing numerical failures.

Separately record the already identified same-reference non-e-base round-trip,
weighted mean of least-subnormal quantiles, and independent prior constructor's
3D singular/indefinite admission. A successful run of the scalar reference
checks does not clear those explicitly recorded findings. Do not fix them
by changing this validation checkout. Q owns #111 and R #106 requires separate
independent scientific review. Prior issue applies to priors.py, not a
self-approval of #106. Report all failures and exact observations.

Only the dedicated draft-only Windows validation job runs; existing routine
draft gate is skipped. Maximum 12 minutes. Never merge these three paths.
Preserve existing owner branches and evidence; actual source merges only.
