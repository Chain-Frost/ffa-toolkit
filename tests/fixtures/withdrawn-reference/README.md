# Withdrawn reference-mode regression inputs

These are synthetic historical inputs, **not runnable public examples**. The `fixed_budget_reference/1`
mode was explicitly withdrawn by PR #104; current CLI settings must reject it without publishing a report.
The source precision regression and clean installed-wheel smoke retain these inputs for that purpose.
Do not include this directory or the two retired filenames in either distribution archive.

Moved without changing bytes from `docs/examples/` on accepted main
[`0dc2019c`](https://github.com/Chain-Frost/ffa-toolkit/tree/0dc2019cb76afe60fa0383a36201f08e00df08dc).
Original Git blob identities:

- `bayesian-precision-ams.csv`: `7ce873c04afb8596e9b2b51f6e227ab22237c5dc`
- `bayesian-precision-settings.json`: `3e776036f20dc8caedd067a0b6a0b25aa6d2bf80`

Original synthetic prior, censor record, sample controls and scientific provenance are described in
[historical WP06 evidence](../../../docs/work/wp06-estimated-scale-sd-audit.md). Use the existing
[supported censored example](../../../docs/examples/bayesian-censored-settings.json) with its original
sampling settings for an ordinary fit. See [current numerical policy](../../../docs/work/library-first-numerics.md).
