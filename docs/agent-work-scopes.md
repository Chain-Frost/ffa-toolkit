# Agent work scopes

The live [delivery tracker #1](https://github.com/Chain-Frost/ffa-toolkit/issues/1) is the active work register. Owners retain their
assignments and report actual branch/head/base, scope, dependencies, validation and review in
their owning issues. No open PR does not mean no work is underway.

## Phase 1 closeout

Accepted integration #70: `b3309893ac728feeaf2f757205607957ab528f4b`, tree `1439fb75bb3c85cd87aa51d8e4489dbcb6da2b1f`; [post-merge CI](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46423929967) passed all three lanes. Performance #83 subsequently integrated #82 at `163ca0604cb1473a5cda13c41b93cb4e52712ab4`, tree `8e959fed77ad67ea5905cf8e5b2de7f6ac169759`; [combined review and endpoint qualification](https://github.com/Chain-Frost/ffa-toolkit/pull/83#issuecomment-7292511158) passed 1,346 tests on Ubuntu 3.11 and Windows 3.14. [Post-merge main CI](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46517820887) was in progress at this checkpoint; see #1 for subsequent disposition.

A–F bounded increments are integrated through #70/#80; G native evidence remains externally
managed and deferred. Prior source PRs and acceptance receipts remain intact. H–P extend
the residual requirements, not the already accepted increments.

## Phase 2 dependency and acceptance register

| Stream / issue | Accepted foundation and next bounded scope | Dependencies and acceptance |
| --- | --- | --- |
| H — [#81](https://github.com/Chain-Frost/ffa-toolkit/issues/81) | #82/#83 optimisation integrated; #81 closed completed. | Post-merge main CI disposition; retain serial full suite, original scientific references and gates. No new optimisation assignment unless separately scoped. |
| I — [#62](https://github.com/Chain-Frost/ffa-toolkit/issues/62) | GP annual-maxima fixed location/shape accepted; free location, free shape and joint estimation are separate admissions. | Independent support, propriety, moments, prior/Jacobian and actual posterior/inverse checks; installed examples; coordinate J, M, O, K and L. No POT. |
| J — [#63](https://github.com/Chain-Frost/ffa-toolkit/issues/63) / [#8](https://github.com/Chain-Frost/ffa-toolkit/issues/8) | Remaining family/prior combinations; first supplied regional lognormal prior with explicit provenance and disjoint-gauge admission. | Own named coordinates/covariance, units, Jacobians and overlap policy; coordinate I, K, L, M, O. Reject unknown/overlapping local information pending specified joint law. |
| K — [#9](https://github.com/Chain-Frost/ffa-toolkit/issues/9) / [#7](https://github.com/Chain-Frost/ffa-toolkit/issues/7) | Fixed-scale classified exposure and single-threshold reports accepted; extend estimated scale, then separately admit further families/exposures and general historical/censored graphics. | Preserve byte-pinned complete disjoint source exposure, counts, plot membership and thresholds; coordinate J/I family law, L rating frame, M precision, P censor decisions. Independent likelihood and posterior/report references. |
| L — [#10](https://github.com/Chain-Frost/ffa-toolkit/issues/10) | Fixed-scale systematic joint rating accepted; estimated scale and separately specified exposure/rating pairings next. | Whole-vector marginal, epoch membership, measured-frame thresholds, Jacobian, true-flow outputs and independent checks; depend on K for shared exposure contract. Plots refused until verified with K/#7; precision separate. |
| M — [#5](https://github.com/Chain-Frost/ffa-toolkit/issues/5) | Simplify existing numerical code with maintained libraries; retain practical output-specific error diagnostics and verify engineering runtime. Do not expand the bespoke certificate routes. | Preserve specified estimands, moments, tails and honest failure; independent references with O; coordinate I/J/K/L. Held #104 repair parent; actual child PR merges only. See [library-first numerical policy](work/library-first-numerics.md). |
| N — [#2](https://github.com/Chain-Frost/ffa-toolkit/issues/2) | #66 integrated bounded operational evidence; prospective reliability and coverage work beyond sampled cells. | Freeze independent prospective cohort, attempt ledgers, refusal/precision policy, publication vs conditional coverage and runtime; do not repeat #66 study unchanged or broaden claims without evidence. |
| O — [#13](https://github.com/Chain-Frost/ffa-toolkit/issues/13) | Five synthetic comparator increments and publication-data lineage accepted. | Obtain permitted genuinely matched published fitting inputs, estimator/prior/censor/tie/jackknife/run/chain/export provenance and exact estimands before fitting/comparing. Explicit pending if missing; no restricted data redistribution. Coordinate scientific review of new admissions. |
| P — [#84](https://github.com/Chain-Frost/ffa-toolkit/issues/84) | Accepted WP07 MGBT and paired-censor internals; install screening/report and separate analyst-approved treatment, first systematic fixed-scale LN route. | Preserve original rows/bytes/years/ties/zeros, separate screen from decision and conserve exposure. Coordinate K/J/M and #7; independently verify actual likelihood and installed replay. No automatic censoring or inferred zero law. |
| G — deferred | Private native research and compatibility admission. | No native evidence required for independent mathematics; no public redistribution or native claim. |

## Unresolved required laws

J (#63/#8) owns no-prior/default and LN/LP3 zero-threshold specification and evidence review;
P (#84) retains screening/zero distinctions without inventing a threshold model. K (#9) owns
unknown-year historical specification/evidence, including unmapped controls. Each owner records
evidence, independent candidate law if sufficiently specified, admission requirements, or a pending
disposition in its issue. The coordinator retains these rows in #1; the owner must approve any
initial-delivery scope exclusion. Pending evidence/owner disposition is **not** an accepted exclusion.
Unknown laws fail closed; no guessed vendor defaults, prior, atom, offset or dates.

## Shared-file ownership and integration

| Shared path | Coordination rule |
| --- | --- |
| `cli.py`, `bayesian_workflow.py` | I GP and J family/prior sections, K exposure, L rating, M precision and P screening/decision dispatch; agree additive schemas/hunks before edits. N owns deterministic selection/bootstrap. |
| `frequency_reporting.py`, `reporting.py` | K historical/censored membership and plotting; I/J family adapters; L true-flow semantics; M precision labels; P screening/decision audits; preserve exact-record identities and refusal paths. |
| `contracts.py` and source classifiers | K exposure/chronology, L epochs, J prior provenance, M precision, P source/decision; no competing classification, inferred years or common schema replacement without agreement. |
| `distributions.py`, checked coordinate kernels | H accepted optimisation; new admissions preserve scalar semantics, exact generalized inverse, support and direct tails. Coordinate new changes with I/J/M/O. |
| `scripts/smoke_installed.py`, `scripts/verify_distribution.py`, `pyproject.toml`, examples | Each owner supplies unique synthetic example/settings and installed assertions; coordinator composes resource entries and verifies complete candidate. |
| `docs/method-registry.json`, delivery matrix and user guidance | Each owner supplies bounded row/guide changes; coordinator reconciles accepted status and sibling edits. |

Start from verified current main or an agreed exact stacked base; avoid duplicate branches or
changes to other owners' hunks. Freeze per-source heads/review receipts, compose related deltas,
verify Git ancestry/tree and shared resolutions, execute affected tests first and then the normal
combined quality/build/installed/endpoint gate plus independent review. Reuse unchanged source
qualification only with explicit identity and scope evidence; retain the full protected gates.
Use grouped/stacked integration where overlap warrants; no redundant source merges, validation-only
branches, release or package publication. Only the owner authorizes a protected merge. Verify
squash tree identity and automatic main CI before administrative supersession.

See [development requirements](development.md) and [supported-calculation matrix](initial-delivery-matrix.md).
