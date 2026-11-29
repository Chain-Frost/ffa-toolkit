# Installed classified exposure — proposed version 1

Refs #9, #7. Stacked on #56. This is caller-declared independent mathematics, not a native
project reader, verified Flike configuration, or an admission of rating-error or zero-threshold laws.

The separate UTF-8 source JSON schema `ffa-classified-exposure/1` declares the physical discharge
unit, year definition, source name and exact classification
`caller_asserted_disjoint_classified_annual_maximum_exposure`. The settings schema
`ffa-classified-exposure-lognormal/1` pins SHA-256 of the **actual source bytes**, including their
line endings. Every source value, bound and threshold is a decimal string; JSON binary numeric
tokens are not accepted for source discharges. Raw bytes preserve even the original spelling.
Conversions to binary64 for likelihood evaluation and graph coordinates are distinct from exact
decimal comparison and rank ordering. Unknown fields and duplicate JSON keys are refused.

All source observations, counted groups, historical periods and known historical peaks have
globally unique nonempty record IDs. Annual rows are explicitly systematic and retain kind,
value, lower/upper bounds and reason (null where not applicable; reason required for exclusion).
Missing and excluded rows reserve their year but add no likelihood and cannot be reallocated.
A group declares classification, inclusive start/end years, a positive threshold and integer
counts at-or-below and above, which must exhaust the interval. A historical period declares its
inclusive span, threshold, year-labelled measured exceedances, the exact remaining-year membership
and both remaining counts. These counts must exhaust that membership; unmeasured exceedances
remain exchangeable and are never assigned to particular years. No period can overlap another
period or a separately listed annual row. Unlisted years are not inferred.

The optional explicit plotting object declares monitored kind, common positive threshold, exact
monitored and gauged year memberships. Set it to null if no supported plot is requested.
It must describe the entire admitted source: fully gauged additional years have exact positive
measurements; monitored years have measured exceedances and fully accounted below-threshold
observations/groups. Group and historical thresholds must equal the declared decimal threshold;
unmeasured exceedance counts, multiple thresholds, gaps, omitted rows, right/interval ranks and
retained censored values outside the accepted plotting contract do not acquire positions.
This uses #46's existing Stedinger et al. (1993) single-threshold implementation; the
likelihood may admit cases for which that plotting law is not available.

The settings supply fixed **log SD** (natural logarithm of the SD of ln(Q/reference)), explicit
positive reference discharge, supplied Gaussian prior and an explicit Gaussian proposal in
`lognormal.mean_loge_flow`, plus sampler RNG, seed, draw and weight controls and requested
outputs. Precision must be null (not assessed); no rating/estimated-scale/further-family switches.
The posterior uses the existing likelihood, sampler and output bridge without inventing defaults.

## Synthetic reference and replay

`classified-exposure.json` combines four fully gauged years (13, 8, 6, 3) and six historical
years at threshold 10: one measured peak (15), five known non-exceedances, split between a
historical period and a count-only interval. The independent likelihood in log-location mu is
Phi(-mu)^5 times the product of five unit-SD Normal densities at ln(Q/10)-mu divided by Q.
A standard Normal prior and proposal are used. Independent midpoint integration with 4,001 and
8,001 cells on [-8, 8] gives E[mu] = -0.6057014075048656 and E[AEP(10)] = 0.2835482191623322.
The direct SNIS variance coefficients are 0.16587273200710628 and 0.017342495239835436.
The exact AEP positions for Q=15,13,8,6,3 are 3/55, 8/55, 7/20, 3/5, 17/20.
These independent reference calculations are not production test execution or general precision guarantees.

The installed candidate command is:
```console
ffa fit --ams classified-exposure.json --settings classified-exposure-settings.json --output exposure-report --frequency-report
```

Broader posterior families, estimated scale, rating integration, precision admission and native
interpretation remain separate work. No publication or native qualification is implied.

The normalized report records the declared and informative year counts and the original source IDs
of every likelihood term. The ledger is evaluated at the posterior mean log-location, not an
expected log likelihood. Source observations and exchangeable memberships remain in the
byte-identical `source-exposure.json` snapshot. The settings bytes are independently hashed and
retained in `source-settings.json`. The plots add `exposure-positions.csv`, containing exact-rational
AEP and decimal discharge with source ID and stratum rank, plus the ordinary SVG, coordinate CSV
and HTML. Both numeric and graphical reports retain distinct output estimands and unassessed
numerical precision. Qualification of the changed combined tree and independent review remain pending.
