# FFA Toolkit documentation

[Install and run a Gumbel fit](../README.md#install-and-run) or start with the
[engineering guide](engineering-guide.md). Its four worked examples cover a point
estimate, a model comparison, Bayesian outputs and an elevation series converted to depth.

## From gauge record to design estimate

| Task | Guidance |
| --- | --- |
| Prepare the record | [DWER extraction](work/dwer.md) · [Annual maxima QA and analyst decisions](work/ams-qa.md) |
| Declare the quantity | [Discharge units](work/installed-classified-exposure.md#discharge-units) · [Water depth and elevation](work/depth.md) |
| Choose a calculation | [Supported combinations and outstanding decisions](initial-delivery-matrix.md) · [Settings and examples](fit-examples.md) |
| Evaluate unusual observations | [Screen low flows](work/installed-low-flow.md) · [Historical and censored exposure](work/installed-classified-exposure.md) · [Threshold models](methods/legacy-zero-threshold.md) |
| Include external information | [Regional prior](work/issue-63-regional-prior.md) · [Shared rating uncertainty](methods/correlated-rating-error.md) |
| Interpret and compare | [Frequency conventions](frequency-conventions.md) · [Quantile definitions](methods/quantile-estimands.md) · [Plot eligibility and intervals](methods/frequency-plots.md) |
| Automate an analysis | [CLI examples, schemas, error handling and replay](../AGENT_USAGE.md) |

## Check the installed version

Online pages track the repository. Record `ffa --version` with the results.
Use `ffa --help` and `ffa fit --help` for command syntax, `ffa capabilities` for
available workflows and `ffa examples` for matching templates. Use `ffa validate`
with the actual record, settings and requested plot option before running a fit.
Export the self-contained manual with `ffa manual > method-manual.html` and open
it locally. Use `ffa agent-usage` for offline automation instructions.

## Scientific reference and evidence

Start with [ordinary L-moments](methods/l-moments.md), [GEV LH-moments](methods/lh-moments-gev.md)
or [Bayesian fits](wp08-bayesian-cli.md). The [method register](method-registry.json)
and [reference list](references.md) connect calculations to their scientific sources.

Use the [scientific evidence index](validation/README.md) to trace a record by topic or original filename.
The WP06 reports distinguish historical accuracy checks from current requirements.

- [Censored lognormal normalisation and cost](validation/lognormal-reference-enclosures.md)
- [Lognormal design moments and divergence](validation/lognormal-design-moments.md)
- [Design, predictive and return-period inverses](validation/lognormal-inverse-estimands.md)
- [GP endpoint and tail calculations](validation/gp-tail-and-inverses.md)

[Independent validation](validation.md), [external comparisons](external-evidence.md)
and [native compatibility](compatibility-contract.md) answer different questions.
Check the [engineering beta assessment](work/engineering-beta.md) for outstanding evidence.
A historical benchmark applies to its documented data, settings and revision.

## Maintaining the toolkit

Use the [development guide](development.md), [architecture](architecture-and-validation.md),
[documentation contract](user-documentation-contract.md) and [release procedure](publishing.md).
[Tracker #1](https://github.com/Chain-Frost/ffa-toolkit/issues/1) records current decisions.
The [original plan](implementation-plan.md), work-package specifications and dated
acceptance records preserve the reasoning behind the current implementation.
