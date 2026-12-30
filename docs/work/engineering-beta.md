# Engineering beta assessment

[Tracker #1](https://github.com/Chain-Frost/ffa-toolkit/issues/1) owns scope decisions.
This assessment starts at `06794645d9dc917c4e2130378590eb04be61382b`.
The [delivery matrix](../initial-delivery-matrix.md) defines the combinations and
release criteria. A closed implementation task cannot qualify an unverified scientific law.

## Decisions by workflow

| Issue | What can be tested now | What still needs a decision or evidence |
| --- | --- | --- |
| [#5](https://github.com/Chain-Frost/ffa-toolkit/issues/5) | Expected AEP and predictive true-flow sampling errors on classified fixed-shape GEV and LP3, with and without joint rating. Verify the weights, density units and proposal guard separately. | Preserve unassessed outputs. Require quantity-specific finite-variance and tail evidence for other priors, moments, limits and families. A design-quantile error cannot be inferred from a predictive error. |
| [#7](https://github.com/Chain-Frost/ffa-toolkit/issues/7) | Retain the single-threshold count ranges, multiple-threshold plots with unknown magnitudes confined to the highest band and canonical coordinate comparisons. Check depth coordinates against equivalent elevation inputs. | Counts spanning several bands need a joint feasible ordering and denominator. Threshold atoms need a rule for the jump. Free-location GP censored points need endpoint rules. Rating plots need a defined measured or true observation frame. Retain refusals pending the applicable rule and an independent example. |
| [#8](https://github.com/Chain-Frost/ffa-toolkit/issues/8) and [#63](https://github.com/Chain-Frost/ffa-toolkit/issues/63) | Use the registered systematic free/fixed parameter combinations and supplied priors. Preserve disjoint regional LN in systematic, classified, marked and measured rating cases. | For regional overlap, require a dependence model and training provenance. For each extra flat law require coordinates, support, posterior propriety and moment checks. Free GP location or shape with censoring or rating needs an endpoint-aware likelihood and a posterior reference. Vendor defaults require private evidence. |
| [#9](https://github.com/Chain-Frost/ffa-toolkit/issues/9) | Complete measured counts conserve the year partition. Marked LN, fixed-shape GEV/LP3 and Gumbel require the explicit reporting law. | Incomplete detection needs detection probabilities and conditioning on the observation process. Non-independent marking needs its own likelihood. A missing event date or a gauge QA finding supplies neither. |
| [#10](https://github.com/Chain-Frost/ffa-toolkit/issues/10) | The [pooled count extension](../methods/correlated-rating-error.md#pooled-counts-for-gumbel-and-annual-maximum-gp) covers Gumbel and fixed GP in addition to LN and fixed-shape GEV/LP3. | True-frame detection requires an explicit measurement and selection law for each censored event. Keep dated periods whole and the observation frame explicit. |
| [#13](https://github.com/Chain-Frost/ffa-toolkit/issues/13) | Keep the published discrepancies and independent regression references. Use the new water-year benchmark below. | Obtain the authenticated Albert input and a posterior comparison with identified source, settings, support, prior, precision and statistic. Follow the [admission conditions](issue13-published-posterior-admission.md). |

The unsupported rows remain tracked until the owner accepts a disposition. The stopped
selected-H campaigns stay paused. New methods in #29 and controlled native conformance
are separate from this independent CLI assessment.

## Cloud acceptance review after #209

The dependency hold for #197 ended when the exact conversion changes entered
#196 and reached main at `de77222`. Assess #189 separately against the original
workbook. Public synthetic regression cannot authenticate that workbook.
Close #1 only when each remaining [matrix decision](../initial-delivery-matrix.md#remaining-acceptance-by-issue)
has acceptance evidence or an explicit owner disposition. Keep future methods
in #29 separate from the private native comparison programme.

The two [research records](ffa-f4.md#research-disposition-and-limits) remain
at the recorded heads. Relative to their merge bases, #99 adds five research
scripts, protocol and execution records, two result tables and documentation.
#105 adds a probe and two research records. Neither changes production source.
The reusable production component already entered via #109. Preserve the
partial runs and the experimental surface on their branches.

## Water-year benchmark

Run `python -m pytest tests/test_engineering_pipeline.py tests/test_shared_rating_family_exposure.py`
in the development environment. The first test creates reverse-ordered daily
observations for 30 July–June years, including leap days. Each December peak
belongs to the following ending year. It checks the exact annual series, matches
the annual source and evidence digests in the review, then fits a known-complete
synthetic record. The independent scale uses half the mean absolute difference
over distinct pairs divided by ln(2). The location follows from the sample mean
and Euler's constant. Compare the fitted quantiles at 50%, 10% and 1% AEP.
The benchmark tests transformation and fitting. Its 1% result extrapolates
beyond a 30-year record and supplies no evidence of real-gauge reliability.

Keep the original DWER workbook and reference CSV out of source control. Replay
the [Mt Samson case](dwer.md) before accepting the 34-row comparison. Preserve
the original Albert observations and printed targets as described in the
[discrepancy investigation](ffa-f3.md). Neither benchmark resolves the other.

## Candidate acceptance

1. Account for every row in the delivery matrix, including explicit evidence
   dispositions for unresolved mathematical or data requirements. Verify the
   analyst review audit and a real export against its independently supplied AMS.
2. Run the pinned development checks, full two-seed comparators, distribution
   verification and clean installed smoke on the candidate. Record the commit,
   interpreter, timings, output identities and failures. Require the Windows
   Python 3.11 quality job and independent review of the final tree.
3. Keep unqualified claims out of reports and release notes. The beta designation,
   merge and package publication require separate owner decisions. Check the
   automatic alpha publishing workflow before merging to main.

## Branch audit at the starting commit

Compared 109 branch tips with main ancestry, 158 pull-request heads and GitHub
PR state. The counts below exclude main. No branch removal is part of this audit.

| Tips | Classification | Disposition |
| ---: | --- | --- |
| 1 | `integration/gp-source-pr-merges` at `b28f5b5b5e52` is reachable from main | Eligible for cleanup after checking current dependants and owner approval |
| 2 | Open research PRs #99 and #105 | Retain at the recorded stop points |
| 13 | Named archives | Preserve evidence |
| 42 | Exact heads of closed, unmerged PRs | Check grouped or squash acceptance and any unincorporated changes before removal |
| 41 | Other validation branches | Verify which receipts or independent checks depend on each tip |
| 9 | Other integration branches | Compare against the relevant integration commit, including conflict resolutions |

Squash merges can change commit ancestry. A missing ancestor alone cannot establish
that work was omitted or is safe to discard.
