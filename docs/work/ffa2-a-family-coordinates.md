# FFA2-A1 — ordinary family coordinates (Refs #5, #8, #62, #98)

Base: `0dc2019cb76afe60fa0383a36201f08e00df08dc`, identical tree to merged #104 head
`60b5deac3a57ccf467b34fca88495f86bc17590d`.

Ordinary GEV and LP3 coordinates now use binary64 centring and scale;
LP3 reuses the stable log-ratio helper and screens amplified rounding
in standardized units, including tail cancellation.
The standardized law, physical log-density Jacobian, inverse functions
and direct probability/log-tail checks are unchanged. The original
80-digit exact-input support check is used only close to a moving
endpoint; the 24-digit screening and per-observation certification are
retired. This is not a rigorous float64 error enclosure.

Fixed-location GP uses binary64 on its ordinary path. It retains the
original rational/Decimal #98 fallback for negative shape with
xi*z <= -0.5 (including exterior and endpoint decisions), and for
subnormal standardization/scale. The original frozen endpoint and
censor-likelihood regressions are unchanged. The cached exact scale is
only constructed if the exceptional path needs it. The existing
coordinate-enclosure hook remains available for the pending #92/#102
free-location rebind; those owners must retain original location bounds.

Intentional extreme-domain change: the LP3 log(2) cancellation example
(mean binary64 log(2), SD 3e-17, reference 1, discharge 2) formerly
required 80-digit arithmetic to reproduce log density 35.8467913373.
It now raises an explicit ill-conditioned-coordinate error. The
neighbor-of-reference small-SD test remains unchanged (log1p is stable).
Subnormal GEV/LP3 scales and overflowing standardized interior coordinates
are explicitly refused after exceptional exterior-support resolution where
applicable; no numerical rescue or new tolerance is added
to the independent posterior criteria. The previous certification
implementation-specific tests are retired; ordinary-path and existing
independent mathematical/endpoint tests remain. Historical screening
evidence is preserved in Git and docs/work/certified-coordinate-screen.md.

Validation pending: focused Windows CPython 3.11 tests, normal PR gate,
applicable two-seed scientific comparator checks and paired installed
GEV/LP3 timing/output comparisons. No performance or compatibility claim.

Review findings at `3eddad504e4f52067db69bee7600472271d180b1` (Windows run 46913667323 stopped at
Ruff C901; no pytest ran):

- FFA2-F ordinary finite LP3 witness Q=10000, R=1, mean
  9.190135930414225, eta=-4.595, skew=-1: independent z approximately
  1.999999999999969; rounded z approximately 2.0000000000000546.
  The new endpoint dispatch includes the amplified log-coordinate
  spacing rather than relying only on 64 product spacings. Retain
  the interior and exterior decision with the narrow existing fallback.
- Codex tail-cancellation witness Q=2, R=1, mean nextafter(log(2),inf),
  SD 5e-18, skew .1: independent z approximately -17.56637 versus
  rounded -22.20446; the lower endpoint is -20. Explicitly refuse
  this extreme log-coordinate resolution instead of assigning zero
  likelihood. The screen applies also outside eight SDs.
- Codex negative GP overflow witnesses eta=-710, Q=1 and eta=-700,
  Q=1e10, location 0, shape -.25: route through exact support before
  refusing unresolved interior overflow. Both are exterior observations.

The three new regressions retain these independently supplied
witnesses. Separate float-coordinate and support methods resolve
the reported complexity warning without disabling lint.

Windows 10 CPython 3.11.16 reproduced the existing GP subnormal CDF
failure on both the baseline and the first A1 head. For the smallest
positive binary64 value, this runtime returned zero from
`exp(log(p))`. The CDF now evaluates `-expm1(logsf(q))` directly,
preserving the representable result and the existing endpoint decisions.
The original subnormal regression and its expectations are unchanged.
