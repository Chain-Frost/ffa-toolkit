# Publication-linked pyflood2022 release identity

Refs [#13](https://github.com/Chain-Frost/ffa-toolkit/issues/13), #1.
Read-only provenance, not a new fit, statistical validation, native qualification
or permission to redistribute underlying observations. Preserve the earlier
[source audit](pyflood2022-validation.md), [deterministic matrix](pyflood2022-fit-matrix.md)
and [archived-result audit](pyflood2022-archive-identities.md).

## Exact publication and record identities

The version of record, Lerat and Vaze (2025), [How February 2022 redefines
extreme floods in Australia](https://doi.org/10.1038/s43247-025-02307-z),
published 15 May 2025, reference 60, cites concept DOI
[10.5281/zenodo.15208254](https://doi.org/10.5281/zenodo.15208254).
Do not substitute a README badge or an older manuscript's reference.

The actual metadata-only hosted audit
[46345370933](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46345370933/job/141606302029)
(temporary validation workflow commit aed678d3554a26fd0c81cec83b79bf0005954007)
queried the Zenodo and DataCite APIs for all three candidate DOI identifiers on
30 November 2026. Both APIs returned HTTP 200 for each. The concept DOI resolves
to the exact version DOI [10.5281/zenodo.15208255](https://doi.org/10.5281/zenodo.15208255),
v3.2, published 14 April 2025, before the paper's acceptance on 17 April.
DataCite links the concept to
[GitHub tag v3.2](https://github.com/jlerat/pyflood2022/tree/v3.2) and the version DOI.
The record is open and declares MIT; its sole file is
`jlerat/pyflood2022-v3.2.zip`.

| Identifier | Verified record | Date | Declared record licence |
| --- | --- | --- | --- |
| 15208254 / 15208255 | pyflood2022 v3.2, cited concept / resolved version | 2025-04-14 | MIT |
| 14271026 | Separate submitted-manuscript dataset v1.0 (README badge) | 2024-12-04 | CC BY 4.0 |
| 13928254 | Unrelated pyquasoare v1.1 (pinned CITATION.cff identifier) | 2024-10-14 | CC BY 4.0 |

The earlier 14271026 file is `pyflood2022-1.0.zip`, 8,804,921 bytes,
published MD5 f081f3291cbd649c8e940e862a2550dd; it was not downloaded or
assumed equivalent. The unrelated record is not flood validation evidence.
The public web retrieval and local DNS attempts could not retrieve the final
record; the successful hosted API receipt resolves that retrieval limitation.

## Actual final-version archive check

[Hosted run 46345514923](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46345514923/job/141606762107)
passed at temporary validation workflow commit
c7946fb67b9a07b945b9e1e2bf174e8c2dc69dab. The workflow fetched the immutable
version record 15208255, checked its version, access and file metadata, then
downloaded the sole public file into memory. Its length was 17,012,703 bytes;
MD5 1d55b3cd34e1df664d95945e21a18c70 matched the record; archive SHA-256
5cd4f3937da47dfb7a906e8f123a934a79d8491f096170636b772754d25e8c91.
There were 62 non-directory members. Duplicate and unsafe paths, oversized
archive and unexpected member sizes were refused. No member was extracted
to disk; only the three selected data objects were read to calculate hashes.
No source script was executed, no nested flood CSV was parsed in this check,
and no archive, raw observations or third-party code was retained/uploaded.

| File (relative to release root) | Bytes | Git blob SHA-1 | SHA-256 |
| --- | ---: | --- | --- |
| data/floods/flood_data_v5.zip | 1388679 | d739e149d92c9569b68250881098b83b226d1b47 | d40746161efd4c96e4ece741b702ab2f908946e9bde9e73bebcfab28d1d97497 |
| data/floods/flood_data_censored_v5.zip | 1384695 | d7bc53bb04975e2a7524fb588e9b2071cbba52de | a4b0fd54f9a6c783deb27b12042d2b18ea79acaef8bc54af4cd626895e26f9cb |
| data/sites_info.csv | 73895 | 75cdd56a08c6d075ac8974b746b28d478c3a6ec3 | 3a8484e1efd94d118d8e331747f3f0cc96b587270f7d8a546b5c890a446f9d59 |

**All three members match the previously pinned source objects and their
recorded SHA-256 values.** The earlier v5 source, deterministic and archived
result audits therefore concern the actual data objects in the publication-linked
release, not merely a later similarly named repository archive. This is file
identity, not confirmation of successful original fitting runs or every
published numerical claim.

Complete public Git tree inspections (not truncated) independently verified
these same three blob identities at commits
[41f43f0](https://github.com/jlerat/pyflood2022/tree/41f43f0b3c41146f76c8a02c79962fb491de8181)
(13 April 2025),
[a149a0d](https://github.com/jlerat/pyflood2022/tree/a149a0d75032694767c7898e6d2eb8fb0b329f7a)
(14 April 2025), and
[d603936](https://github.com/jlerat/pyflood2022/tree/d603936ae642feef94228b39c33b7307dc236b8e)
(10 March 2026, existing pinned revision). The inspected 6 March 2025
89dd1924bfeb6781878bb9362025ea4e7b9901f2 and 19 December 2024
59902e484ece2e0abe8209e59efe8ac92412a442 trees have different archive
names/hashes and metadata blobs.

## Limits on matched Bayesian validation and reuse

The release archive has six code members under its scripts directory:
map_plot.py, propag_plot.py, regional_floods_maps.py, regional_floods_stats.py,
scatter_plot.py and surprise_plot.py. File-name inventory found no apparent
Stan model, fitting script or run manifest; the pinned README describes
figure generation. File-name inventory cannot prove that all fitting
settings are absent from every possible source. No external code was
executed or copied.

The paper's equations (1)-(4) specify flat raw location/scale priors,
Normal ARR shape prior (mean 0, SD .2), posterior mean of the individual
.99 quantiles and the full-fit vs leave-year-out log ratio. A flat
raw-scale prior has a Jacobian exp(eta) in eta=ln(scale), with its original
support. The Toolkit's bounded logit-shape and proper Gaussian source
coordinate priors are not equivalent. The presence of identical archived
data does not license changing the prior or inventing bounds to force a
matched comparison. Actual fitting code/settings, location/scale/shape
prior support, exact fitted subsets, censor interpolation/tie/recompute
rules, chain and convergence metadata and posterior interval/export
definitions remain unresolved. The previously documented archive count,
date and runoff identity findings are retained unchanged.

The release declares MIT, and the older separate record declares CC BY 4.0.
These metadata are not independent confirmation that the original
streamflow providers authorize redistribution of derived station records.
Keep the existing read-only policy; any reusable fixture/data admission
requires explicit rights and provenance review. The temporary validation
branch `validation/issue-13-publication-metadata` is not an integration
dependency and must not merge. Routine public CI remains synthetic and
offline with respect to external flood archives.
