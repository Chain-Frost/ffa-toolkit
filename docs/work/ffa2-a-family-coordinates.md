# FFA2-A1 — ordinary family coordinates (Refs #5, #8, #62, #98)

Base: `0dc2019cb76afe60fa0383a36201f08e00df08dc`, identical tree to merged #104 head
`60b5deac3a57ccf467b34fca88495f86bc17590d`.

Ordinary GEV and LP3 coordinates now use binary64 centring and scale;
LP3 reuses the maintained stable log-ratio and central cancellation check.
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
Subnormal GEV/LP3 scales and overflowing standardized coordinates
are explicitly refused; no numerical rescue or new tolerance is added
to the independent posterior criteria. The previous certification
implementation-specific tests are retired; ordinary-path and existing
independent mathematical/endpoint tests remain. Historical screening
evidence is preserved in Git and docs/work/certified-coordinate-screen.md.

Validation pending: focused Windows CPython 3.11 tests, normal PR gate,
applicable two-seed scientific comparator checks and paired installed
GEV/LP3 timing/output comparisons. No performance or compatibility claim.
