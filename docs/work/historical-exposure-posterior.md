# Classified historical and grouped exposure — first posterior increment

Scope: issue #9. This internal, fixed-log-SD lognormal binding consumes an explicitly
classified annual series, disjoint complete count groups and separately declared historical
perception periods. It is not an installed input schema, a native project reader or a
qualification of Flike controls. The caller supplies the source identity and digest; a future
parser must verify the source bytes, classification, exact discharge records and period membership.

## Model and evidence

Use the existing continuous likelihood and its exposure ledger, documented in
[WP05](../wp05-likelihood-priors-rating.md) and [method guidance](../methods/censored-historical-likelihood.md).
The source coordinate is the mean of ln(Q/reference). The fixed log-SD is explicit;
the free mean has a supplied Gaussian prior. Proposal coordinates and sampling controls are
explicit. The model uses the existing independent Gaussian importance sampler; no new optimizer,
sampling distribution or output-specific precision admission is introduced.

For a count-only interval of n years and k exceedances above a positive threshold T,
the likelihood factor is C(n,k) F(T)^(n-k) S(T)^k. In a historical span with r measured
year-labelled exceedances and k unmeasured exceedances, multiply the r unconditional
densities by C(n-r,k) F(T)^(n-r-k) S(T)^k. Each known year is removed once from
the exchangeable count. The exact density includes the discharge Jacobian; censor probabilities
have no density Jacobian. These are the stated independent annual-maximum likelihood equations
(ARR Book 3 v4.2 sections 2.6.3.1–2.6.3.4; Kuczera 1999, DOI 10.1029/1999WR900012).

All included annual rows have the original systematic classification and positive exact or
censor coordinates. Missing/excluded records retain their identity and no likelihood factor.
Group counts must account for every year in their declared interval. Historical periods require
explicit positive perception thresholds, known year labels and unmeasured counts. The source
record identifiers are retained and distinct; overlap with annual rows or other periods is refused.
Unlisted years outside declared periods are not inferred. No zero-threshold law, unknown native
flag, unspecified historic event year, rating law or implied plotting position is admitted.

## Independent reference case

Reference discharge 2 m³/s, fixed SD 1 in natural-log coordinates, prior mean 0 and SD 0.8.
The synthetic systematic rows have exact log-flow 0.2, a left bound -0.1, a right bound 0.4
and interval (-0.6, 0.6]; two additional rows are missing and excluded. A three-year count
group at log-flow 0.1 has one exceedance. A four-year historical period at log-flow 0.2
has one labelled exact peak at log-flow 0.9, one unmeasured exceedance, and two non-exceedances.
Both multiplicities are 3. The periods are disjoint.

Independent standard-library Normal density/CDF midpoint integration on [-8, 8] using
4,001 and 8,001 cells gives identical displayed values. The normalizer is 4.2875862202127076e-5.

| Functional | Reference | SNIS variance coefficient (prior proposal) |
| --- | ---: | ---: |
| E[mu] | 0.02597781982472154 | 0.10401010947851708 |
| E[mu²] | 0.10555798102873892 | 0.016362896620311405 |
| Expected AEP at Q=2 exp(0.5) | 0.3260325528612922 | 0.012768316777415916 |

The coefficients integrate p²/g times the squared centered functional. A separate CPython
Random Gaussian simulation using seed 87 and 1,600 draws had ESS 894.36, maximum weight
0.001536 and standardized errors -0.433, 1.027 and -0.316 against those references.
The committed actual-sampler regression uses predeclared six-reference-standard-error comparisons.
These are case-specific checks, not general stochastic or tail precision bounds.

## Remaining scope

The typed source classification does not parse or independently verify source bytes.
Installed exposure settings, exact-decimal plotting records and period/group membership for
single-threshold plotting (#7), broader families/estimated scale (#8), rating epochs (#10),
output precision admission (#5), and native evidence remain separate. This contribution requires
actual repository qualification and independent review; the independently calculated reference
does not establish production-code test execution. Issue #9 remains open.
