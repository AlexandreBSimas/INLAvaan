# S1 R transition — return to central orchestrator

## Exact source and scope
Starting R track-r-r24 2087e4ee016d9addd9e77d2cb5901ed32439b1ea; upstream a3fd8ffa1c8d72ef53dafc58f5c711f840db072f; repaired integrated Rcpp foundation 0cb709fd1e7afb8fa07e9977718beadd6d87a3ed. Central R24 dispatch unchanged when inspected. No prior accepted campaign repeated.

- b160f6036dc8af2e7cb5bf46d875cc73b42325de: exact historical fit_kernels.cpp blob df1397cbd1e0bcb1d727d92e3794a60fc074b5b9 restored as legacy_fit_kernels.cpp; registered Rcpp bridge, current LISREL descriptor adapter and opt-in ordinary fitting callbacks. Current priors, parameter transformation, R optimizer and posterior remain. Four same-point reference checks, fail closed, no silent fallback. Development Rcpp/RcppEigen dependencies; not standalone CORE or CRAN promotion.
- 92ef4823b978222541b1cc932c9294cfb5104b76: sequential isolated matched public benchmark; GitHub Actions run 47634425956, job 146034136411. At last check dependency installation successful, benchmark in progress. No elapsed times or fit results received; do not cite speedups. This run tests exactly 92ef, not subsequent sources.
- 48649cf24b5ae267751f02e8dc4628a2bd89cd62: complete-data no-meanstructure support via current saturated-mean marginalization, additional independent testthat cases, not R-executed. Standalone NumPy identity check in this handoff covers 100 deterministic SPD cases: max scaled likelihood gap 3.5275296720598663e-16 and covariance-score gap 1.077849768312907e-15. This verifies the algebra, not the R/C++ integration.

## Capability/readiness
Ordinary acfa/asem: opt-in inlavaan.legacy_lisrel=TRUE, cores=1; candidate explicit means continuous single-level LISREL, including multigroup, latent structural models, FIML. Complete data without meanstructure additionally implemented after benchmark pin. Not validated end to end. Equality constraints, fixed observed X, weights, ordinal, composites, random slopes, two-level and conflicting native options rejected in transition. Default R behavior maintained. Historical GCP remains separate: modern public chart differs. No claim of complete functional equivalence or all-native optimization, VB, sampling, marginals, diagnostics.

Benchmark cases HS three-factor, school multigroup, FIML and Political Democracy, historical GCP separately. Same-host old native, old forced R, upstream, current R, current transition. 1000 fitting draws + 1000 posterior extraction draws, Gaussian carrier without VB, cold/warm repetitions, named probes and posterior summaries, stage/end-to-end timing. Dashboard ratios conditional on successful probes and runs, not full scientific validation. Existing historical benchmarks not re-run as sealed campaigns; public bounded new reference only. No private data in public repo.

## Central coordination
Latest inspected CORE track-core-r24 c61c8b1272f05e052020f6cf721c060ce7ed09fa; tested 907c8b98505b14f4fdcfce0c20cb4e8e42bc50af. Refined scientific API 5/6 strict Brent, 42/42 nonmode; residual y3~~y7 REVIEW. No CORE snapshot adopted in this R return; source closure and receiving remain prerequisites. Keep prior 35 accepted Stage B gates, Hessian REVIEW 3.32754e-8, mediation sampling HOLD, nonlinear reviews and CRAN open items. No change to production, upstream PR or binary campaign. Python should not present this Rcpp-only transition as a shared standalone implementation.

## Execution blockers
This chat environment has no R/Rscript/gh; hosted execution launched and observed, not completed at return. New no-mean tests still need actual R execution. Initial candidate requires Rcpp/RcppEigen; final CRAN dependency/closure policy remains open. No new user-local action requested while hosted run is active. Review Actions artifact and route diagnostics before admission; exact bounded benchmark command documented in research_ledger/tracks/R/S1/README.md if hosted execution is genuinely blocked.

## Completed hosted evidence — supersedes pending status above
Run 47634425956 completed with partial failure, artifact 15981128431 downloaded and inspected; ZIP SHA256 d015fe86ef423a84b70690b4c698f13484c25e67cc76836bd91e961edbcb1124. All three package installs PASS. Ubuntu 26.04.1, R 4.6.2, OpenBLAS 0.3.32, one thread, two repetitions (one cold and one warm). Public data only. Candidate is 92ef4823b978222541b1cc932c9294cfb5104b76, not the subsequent no-mean commit.

Warm fit seconds, and fit plus separate 1000-draw extraction:
| case | old Rcpp fit/total | current R fit/total | transition fit/total | status |
|---|---:|---:|---:|---|
| HS | .182/.301 | .224/.236 | .176/.188 | PASS |
| multigroup | .293/.479 | .617/.632 | .310/.325 | PASS |
| Political Democracy | .322/.566 | .336/.356 | .221/.241 | PASS |
| FIML | .235/.351 | .462/.475 | NA | FAIL: invalid FIML pattern |
| historical GCP | .306/.497 | NA | NA | incompatible modern chart |

Historical forced R warm fit .594,1.414,.953,1.174,.914 s respectively for HS, multigroup, Political Democracy, FIML, GCP. Upstream FIML .445/.458 s; remaining upstream HS, multigroup, Political Democracy workers failed their post-fit common-probe validity check (all(V[,1]>-1e39)), both repeats. The failures are not evidence that upstream public fitting itself is broken: modes/carriers were written before that check. GCP upstream incompatible. No speedup ratios against those failed upstream arms. FIML transition refuses before completing fit; no fallback. No unsupported gate relaxation.

Warm successful transition native calls HS 198, multigroup 625, Political Democracy 263; reference checks four each, zero fallback; invalid-domain calls 0,0,1. Maximum scaled likelihood gap respectively 2.369e-16,2.470e-16,1.872e-15; scaled score gap 1.813e-13,9.884e-14,1.263e-13. All three pass three common probes relative to repaired Rcpp (the external probes reconstruct the current R reference, while route counters/checks establish native execution). Warm named mode/SD max absolute gaps against current R: HS 1.303e-10/4.966e-11; multigroup 1.443e-7/1.629e-7; Political Democracy 8.401e-8/1.688e-8. Against repaired Rcpp: 5.853e-5/2.107e-5, 1.538e-4/1.703e-4, 4.313e-5/3.901e-5. Current and old optimizer stationarity differ: warm scaled stationarity transition 2.522e-4,2.740e-4,1.345e-4 versus old Rcpp 1.313e-6,1.291e-6,3.821e-6. Do not claim precision-equivalent optimizer or full scientific parity. Gaussian carrier and no VB, one warm observation only; provisional timings. Modern post-fit sampler contributes to combined speed, not a pure native-kernel speedup.

Evidence source: https://github.com/AlexandreBSimas/INLAvaan/actions/runs/47634425956/artifacts/15981128431 . No raw private data transferred. No user-local run required. Next repair: isolate missing-pattern descriptor validation; diagnose upstream probe/coordinate or options mismatch; preserve independently measured fit and post-fit probe status; targeted no-mean R test. Do not rerun sealed Stage A/B or unrelated accepted campaigns.
