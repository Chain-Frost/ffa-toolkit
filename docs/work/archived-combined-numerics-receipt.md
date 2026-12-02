# Combined numerical qualification archive

Archive only. Never merge this branch into production.

- Exact qualified source: `59488f974bf52c0da88793e46643ccaf52701a40`, tree `4f8fe0b96ba15555ec9d0e36cfd3ab0cea8f8350`.
- Original validation source: `6b0a943087f5205655e4627b5618c1e91bdc63c3`, tree `0d2030390328193ad0e090230610227e7f35d342`.
- Routine [46791038102](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46791038102): Windows 3.11.9, 1,347 passed, 17 deselected, one warning; pytest 116.95 s; static/build/distribution/clean installed smoke passed.
- Separate [46791354613](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46791354613): all 17 comparator tests passed in 281.61 s; all 48 paired installed CLI fits passed with repeatable reports, source/settings identity and unchanged result/parameter metadata. [Complete paired receipt](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46791354613/artifacts/15562645013).
- Same four-logical-CPU Windows AMD64 runner (Family 26 Model 2), NumPy 2.4.6, SciPy 1.16.3; three alternating pairs per case, initialization through report output.
- Baseline main b28f5b5b5e526e1cddce5ad7c7f885a36146259d; baseline wheel SHA256 b675f3e9f123780c00f1891a2f861aaed927786a994c2fbaf452febc3ac1430a, candidate 2f4e0afc0c4873fa2748e3056c0df5009ab03068af15d84e96bf2705daa15026.

| Case | Before median s | After median s | Maximum relative numeric delta |
|---|---:|---:|---:|
| Fixed LN audit 1,800 | 1.347685 | 0.692016 | 1.793e-10 |
| Estimated LN 4,000 | 1.871922 | 0.857799 | 3.019e-8 |
| Censored LN 4,000 | 1.194420 | 0.756095 | 7.115e-6 |
| Fixed LN 20,000 | 7.663871 | 2.219316 | 2.782e-10 |
| GP 1,600 | 0.816756 | 0.820257 | 2.014e-16 |
| Bounded LP3 1,600 | 2.374784 | 2.457903 | 3.688e-16 |
| GEV L-moments | 0.541800 | 0.516886 | 2.543e-15 |
| Gumbel L-moments | 0.555920 | 0.521598 | 2.959e-16 |

Largest relative delta is a near-zero censored LN location mean, absolute difference 3.79e-9; largest relative result-row delta is 8.689e-7. Neither changes the independent scientific acceptance. These are representative synthetic workloads, not native Flike timings. Original validation YAML retained as non-executable archive material; all GitHub workflows removed from the archive. No production acceptance inferred from this archive itself.
