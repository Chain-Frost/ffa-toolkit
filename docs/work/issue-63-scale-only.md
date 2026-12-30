# Issue #63: fixed-location and fixed-shape GEV and LP3, estimated log-scale

This supplied Gaussian prior workflow fixes location and shape and estimates
log-scale. Native compatibility remains unqualified. GP combinations remain
with #62.

## Coordinates and posterior

Fix GEV location in the physical source unit and EVT shape xi > -1 (ARR shape
is -xi). Fix LP3 log-flow mean in ln(Q/reference) and log-flow skew in the
previously admitted domain. Estimate only eta = ln(scale) or ln(log-flow SD).
Use a proper univariate Gaussian prior on eta, declared in the exact named
coordinate. Its normalized density is used directly; a raw-scale density
would require the additional 1/scale Jacobian. LP3 exact-flow density includes
1/Q. Do not treat a fixed location as an estimated zero-variance coordinate.
The existing moving-support and censor likelihood machinery is unchanged.

For fixed admissible shape the standardized density is bounded; n exact
observations imply a likelihood upper bound C exp(-n eta), including the
constant exact-flow LP3 Jacobians. Censor probabilities are at most one.
The proper Gaussian prior has finite exponential moments, so evidence is
finite; it is positive because sufficiently large finite scale puts every
finite observation and nonempty interval in the interior of support.
The posterior has all finite moments of eta and all finite positive moments
of scale. Support evaluation and numerical refusals are inherited unchanged.

For GEV a design quantile is fixed location plus a fixed standardized score
times exp(eta); all its absolute moments of positive order exist. Predictive
absolute moments of order h > 0 require h*xi < 1 (all positive orders if
xi <= 0). LP3 log design moments are finite, whereas raw positive design
moments diverge for a strictly positive standardized score. For zero or
negative score they are finite. Predictive positive raw moments diverge under
the unbounded Gaussian log-scale prior: a positive-probability subset of the
standardized distribution has score bounded below by a positive constant.
At sufficiently large scale the likelihood of the fixed finite observations
and finite intervals decays at most exponentially in eta; the double
exponential raw-moment growth dominates that decay and the Gaussian prior.
The existing fixed-shape estimated-scale output classifier is reused.
GEV log10 design moments are not admitted by this candidate.

## Installed settings and references

The distinct schema is ffa-scale-only-family-bayesian/1. Supply fixed_location,
fixed_shape and explicit null fixed_log_scale; prior, proposal and sampling
vectors have exactly one ordered free coordinate. Use the existing exact or
classified systematic annual-maximum source formats. Expected AEP and
predictive discharge support [optional numerical standard errors](../wp08-bayesian-cli.md#systematic-fixed-shape-gev-and-lp3-and-classified-lognormal-exposure).
Exact consecutive positive
Year,AMS records admit the optional
[scale-only frequency report](../methods/frequency-plots.md#regional-prior-lognormal-and-scale-only-gevlp3-examples).
Classified/censored plots and regional, historical/grouped or shared-rating
admissions remain outside this route.

Run from repository root:

    ffa fit --ams docs/examples/bayesian-fixed-shape-ams.csv --settings docs/examples/bayesian-scale-only-gev.json --output gev-scale
    ffa fit --ams docs/examples/bayesian-fixed-shape-ams.csv --settings docs/examples/bayesian-scale-only-lp3.json --output lp3-scale

The independent one-dimensional references use a Normal(0, 0.16^2) prior on
eta, GEV location 3 or LP3 log-flow mean 0.5 and reference 2, two tied exact
3.2 observations and one exact 3.5 observation. The mixed variant adds left
3.4, right 2.9 and interval [2.8,3.6]. Direct GEV CDF/pdf and integer-shape-4
Gamma CDF/pdf are integrated in eta over 9 and 12 prior SDs, with predictive
quantile found by root solving the integrated CDF. These are independent
quadrature checks, not certified bounds. Eight references are retained in
tests/test_issue63_scale_only.py. The predeclared 1,024-draw seed-87 regression
tolerances are 0.025 for eta mean, 0.012 for expected AEP at Q=4, and 0.25
(GEV) or 0.65 (LP3) for the predictive F=0.9 quantile. They are not general
integration error guarantees. Unit/reference transformations are checked
with the likelihood data-coordinate Jacobian and translated prior.

The separate [bounded-shape SH route](../wp06-estimated-shape.md#fixed-location-with-estimated-log-scale-and-bounded-shape) fixes only location.
The [H and LH routes](../wp06-estimated-shape.md#bounded-shape-at-fixed-scale)
use a different schema for fixed log-scale with bounded estimated shape.

## FFA3-E reconciliation

Domain changes prepared against `1d09ee1c74463064c0333fd5f21ebaa5035ee290` after #104, #147 and #151.
The reviewed fixed-location subclass retains its one named free log-scale,
using the current family validation, prepared likelihood, moving-support
kernel and shared Gaussian geometry. The eight frozen reference cases,
example bytes and predeclared numerical tolerances are unchanged. Additional
cheap support checks cover both signs of GEV shape and LP3 skew, structural
exterior zero density, the one-coordinate contract and divergent-moment
classification. Shared workflow/report/packaging and CPython 3.11
qualification remain to be completed on the coordinated tree. The historical
scientific acceptance remains bounded; the full historical Windows smoke
was stopped, not passed. No native equivalence or new family admission.
The existing eight regression fits now additionally exercise the default
physical advisory threshold on exact records and an explicit override on mixed
records, counting only the three measured exact years. Their independent
numerical targets and tolerances are unchanged. Wrong prior coordinates,
nonpositive variance, inadmissible GEV shape and legacy schema substitution
are explicitly refused. The owner policy of 3 December 2026 permits any
supported CPython 3.11 qualification environment; the required combined hosted
gate remains Windows.

### Supplemental development verification (3 December 2026)

The owner authorized available-runtime development checks; FFA3-A owns
formal CPython 3.11 acceptance. See the regional work record for source
reconstruction and probe limits. Local Linux CPython 3.13.5, NumPy 2.3.5,
SciPy 1.17.0 and pytest 9.0.2 executed 39 isolated component tests (22 prior
checks in 0.88 s; 17 kernel/likelihood/reference checks in 1.68 s). These
are not pinned-environment or full repository tests. The recovered
estimated_scale_kernel.py, distributions.py, likelihood.py, priors.py
and their numerical dependencies matched the exact Git blob hashes of
proposals 83128bf0 and 4e1e009d. The error class was recovered verbatim;
the complete binding and sampler were not imported in this probe.

Used the eight retained cases with production EstimatedScaleKernel,
PreparedLikelihood and the named univariate JointGaussianPrior. A 128-node
Gauss-Legendre quadrature on eta in [-1.44,1.44] (nine prior SDs either side
of zero), normalized weights and predictive mixture CDF root solving
reproduced every frozen reference. Maximum absolute differences in eta
mean, expected AEP and predictive F=.9 discharge were 8.33e-17, 3.34e-16 and
2.39e-10 m3/s respectively (only the last quantity is a discharge). The four
support checks and four mixed-record ledger/unit-invariance checks passed,
including ties, missing/excluded records and exact-only data Jacobians.
Both one-coordinate Gaussian laws and nonpositive variance refusals passed.
No original test tolerance, reference, fit settings or sampler changed.

Full binding, production sampler, source/settings snapshots, advisory
checks, static tools, installed fit/report and formal 3.11 acceptance
remain with the composed tree. These component timings are not installed
fit/report timings.
