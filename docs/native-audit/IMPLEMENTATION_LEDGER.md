# Native port and binary full-likelihood implementation ledger

Living technical record. This branch is a continuation of the original PR, not a rebase onto revised main. Original fork cpp_port remains at cb84fa6a3e3bf3791e24f671e2b208c9b5bc8e1b; upstream cpp_port baseline b1874b96dd32ee42d30f00ffe88fd65f89c81fd9; pinned upstream main 8daf2daccf38ffcae3fa03ac4e5e6374e0320569. Preserve Haziq's GCP semantics. No final PR or public binary dispatch without explicit review.

## Retrospective commit register

Commit prefixes below refer to actual branch history. Each entry describes the change, not blanket certification; see git show and local verification reports for precise file/test coverage.

| Commit | Implementation / correction | Evidence or limitation |
|---|---|---|
| 49364abe | Initial C++ port inherited from original PR: LISREL likelihood, derivatives, optimization, posterior computations | Original branch retained |
| 9c13ee26, ab1ba66d, cb84fa6a | Rcpp registration, Makevars, namespace, docs, tests | Original PR baseline |
| 012cd0fd | Multilevel covariance pullback sign, symmetry and cross terms; prior-disable handling, prior Hessian double counting; restore independent transform/FD diagnostics; lightweight-init guard | Independent numerical audits and later model tests |
| 61ae6bd2 | Fixed positive GH full binary factor likelihood and analytical score, diagonal residuals | src/binary_factor_likelihood.cpp; test-binary-full-likelihood.R |
| 86c5f7c8 | Differentiable full Gaussian rectangle likelihood and covariance pullback for correlated binary residuals | src/binary_rectangle_likelihood.cpp; finite differences; experimental |
| a5a28594 | Inner factor Laplace with implicit mode and log determinant score, stable Mills tails | src/binary_factor_laplace.cpp; not default because integration bias |
| 1dafe4fe | Positive marginal correction prototype; reject invalid native curvature | R/binary-posterior-correction.R; experimental |
| f089edaf | Correct GCP prior Jacobian, exact-coordinate caching and value-only J, LU log absolute determinant, full-coordinate prior gradient; reconcile skew moments | GCP and reconciled moment tests |
| f3402a95 | Structural GCP fill-in mask; experimental covariance-graph correlation map; adaptive positive marginal rule; missing sn_moments | GCP structural tests; not a silent replacement for legacy GCP |
| 8ccb68bb | Normalize variance priors on variance/SD/precision scales, consistent native/R density and sampling | test-reconciled-variance-priors.R |
| 943eecb5 | Branch inventory and independent audit evidence, selective reconciliation | docs/native-audit/numerical-audits.tar.xz; inventory not proof of complete reconciliation |
| 1b884c53 | lavaan 0.7 compatibility adapters and full initialization option | test-lavaan-compatibility.R |
| bb642e48 | Fixed-x conditional likelihood normalization, initialization/cache diagnostics, native-required multilevel policy, gradient/curvature/equality handling | test-fixed-x-audit.R; local verification |
| a93a6347 | Combined fixed-x likelihood correction and analytic sparse GCP Jacobian | GCP/fixed-x audit; v3-v4 |
| db90d093 | Record v4 compiled verification | 845 passing assertions; nine model and four init comparisons |
| afa7ba70 | Identified internal binary CFA target, normalized prior, positive markers, free thresholds, row-normalized factor Cholesky, observed Hessian and mode refinement | R/binary-cfa-fit.R; simple structure only |
| 38e35303 | Shared positive conditional GH and shifted Halton mixture carrier | R/binary-conditional-grid.R; v6 clean regressions; reference precision insufficient |
| cf6dde49 | Warped joint positive importance integration, frozen adaptive Student mixture, pilot/final separation | R/binary-joint-importance.R; v7.3 one-factor reference gates PASS |
| 8e7a9a22 | v7.3 record; isolate optional blavaan test | test-priors.R; v8 compiled |
| 0b57aa61 | Contract simple one/two-factor GH likelihood by local pattern reuse; value-only native path with log-domain fallback | src/binary_cfa_value.cpp; v9 fixed-rule agreement and 24–98x vs fused value+score at sampled states |
| 7aad898e | Positive stratified digitally shifted Sobol, independent shifts, ratio-estimator uncertainty | R/binary-joint-rqmc.R; v10 regression PASS; multifactor reference REVIEW |
| b03bbb82 | Weighted fixed-df t-mixture EM with fixed defensive component and ascent checks; v10 report | R/binary-refine-proposal.R; v11 seven assertions pass, mixed accuracy gains |

## Current numerical state

v10 archive SHA256 4ea9450f31abae9746ec09b73240e388d8e3cd3f178d1bc30246033963dcda14; 40 manifest entries verified. 952 full and 390 focused assertions passed, no failures/errors/test warnings; four log skips (two legacy file skips, two optional blavaan tests). All nine model and four initialization checks PASS. Both multifactor reference gates REVIEW; see local-verification-10.md. Raw historical archives and failed runs retained. Earlier runner/checkout failures are not scientific failures.

## Unresolved / release blockers

- Complete packed/unpacked transform and fixed/nonunit variance metadata, arbitrary label/equality ordering, prior support and normalization audit. Precision-GCP structural projection can produce non-PD residual covariance; do not silently switch to covariance-graph prototype.
- Complete selective upstream reconciliation and independent regression/derivative audit across all supported model types, including missingness, fixed-x FIML and conditional.x unsupported native cases.
- Full binary public syntax and parameter-table integration, missing patterns, general SEM, cross-loadings, residual correlations, higher-dimensional scalable integration and identification. Current internal simple CFA uses unit factor/residual variances, complete binary responses, normal raw Cholesky priors; not Haziq's GCP.
- Strengthen two-factor reference precision and tail diagnostics; develop fast adaptive posterior corrections with independent accuracy/cost checks. Current RQMC is not a universally accurate default.
- Controlled timing runs (single-core fairness, no sleep/concurrent load), documentation, independent final review and explicit user approval before PR.

Update this ledger and NEWS.md with every substantive checkpoint. Preserve original upstream NEWS history and distinguish internal experimental functionality from released API.

## Mandatory pre-release showcase (2026-12-01)

User requested one QMD/Rmd covering model examples, posterior density agreement in the style of Haziq's pkgdown homepage, and speedups against upstream for existing models and against independent MCMC for genuinely new models. Registered `docs/native-audit/INLAvaan-native-showcase.qmd` as the living report scaffold. Preserve scientific target equivalence, full binary vs PML distinction, all marginal estimands, joint/predictive diagnostics, reference gates, controlled end-to-end timings and exact provenance. Complete the runner/model adapters, populate audited results, render HTML, and independently reproduce before final PR approval. No numerical claims from the scaffold alone.


## v11 / next checkpoint

- v11: 959 full, 397 focused passing assertions, nine model and four initialization cases PASS. Rare two-factor fresh reference PASS; balanced REVIEW (SD gap .03010802 > .03). See `local-verification-11.md` for exact diagnostics and archive hash.
- New experimental `R/binary-moment-proposal.R`: fresh mode/positive pilot, moment-oriented Student components and defensive mass, no reference-training dependence. Test `test-binary-moment-proposal.R`, local run pending.
- New experimental `R/binary-missing-likelihood.R`: prepared observed response masks, full observed-data likelihood and embedded scientific scores, ignorable missingness; `test-binary-missing-likelihood.R`, local run pending. General public SEM integration remains pending.
- Showcase: add v11 binary results only with clearly marked reference/approximation status, no speedup claim from reused proposal; future end-to-end benchmark and independent audit still required.

## v12 / next checkpoint

- v12: both two-factor reference gates now PASS (rare retained from v11, balanced extended). 976 full/414 focused passing expectations. Missing-data and moment-proposal tests pass. Fresh moment-oriented production approximation does **not** pass accuracy requirements; preserve negative results. See `local-verification-12.md`.
- New `R/binary-warped-mode.R`: direct transformed-target mode and curvature, exact score including Jacobian, fresh positive proposal. Experimental; no local verification yet.
- New `R/binary-recursive-sem.R`: restricted recursive latent SEM with pure anchors, cross-loadings, missing responses and disjoint correlated residuals; normalized declared priors and analytic score. Internal carrier only; end-to-end posterior checks pending. Tests in `test-binary-warped-sem.R`.
- Freeze four CFA references for subsequent experiments; showcase must mark approximation errors and avoid speed claims until matched accuracy. Final independent target audit remains required.

## v13 / next checkpoint

- v13: 997 full/435 focused passing assertions, all stages zero. Recursive SEM pilot passes likelihood and score checks, no posterior certification. All 12 CFA approximation screens REVIEW; warped Gaussian improves but insufficient; large balanced EM SD error 32.3%. See `local-verification-13.md`. GH121 tail-state check reaches .01523 rare; high-order refinement remains important.
- New `src/binary_masked_factor_value.cpp`: positive value-only full factor rule sharing prefix products across observed and missing response patterns; integrated into restricted recursive SEM with log-domain fallback and explicit opt-out. New `R/binary-profile-proposal.R`: conditional-mode tail exploration, frozen defensive mass, independently evaluated positive mixture. Tests in `test-binary-masked-profile.R`, unexecuted locally. Separate independent latent-variable Gibbs reference for recursive SEM required before posterior comparison.

## v14 / next checkpoint

- v14: 1019 full and 457 focused assertions passed; 47 archive manifest entries verified. Masked value path validated (10.46–21.65x vs fused score at sampled states); conditional tail profiles mixed accuracy. All CFA approximation screens REVIEW. Independent structural Gibbs and positive reference REVIEW; native candidate slower than Gibbs. See `local-verification-14.md`.
- New `R/binary-profile-laplace.R`: positive conditional-Laplace joint carrier with continuous interpolated marginal, nuisance conditional Gaussian law and high-order value correction. Mode-only selection diagnostic; no external posterior samples. Tests in `test-binary-profile-laplace.R`, local execution pending. Not exact conditional integration or a certified default. Final showcase must retain unfavorable comparisons.

## v15 / next checkpoint

- v15: 1030 full/468 focused assertions pass, profile stage partial failure, all completed profiles REVIEW. Extended Gibbs remains REVIEW despite 160000 draws; see `local-verification-15.md`. Conditional Laplace is retained as research carrier, not production default.
- New `src/binary_masked_factor_score.cpp`: reverse differentiation through shared pattern products with no division by item probabilities; same quadrature, threshold/loading derivatives, explicit fallback and opt-out. `R/binary-recursive-sem.R` integration; tests in `test-binary-masked-score.R`. Profile CDF normalization made monotone with explicit interval checks. Await local execution.

## v16 / next checkpoint

- v16: 1072 full / 510 focused passing assertions; all 11 stages zero. Masked analytical score validated with 3.85–7.70x median same-rule speedups, 3.89–5.23x mode+curvature speedups. Interwoven Gibbs mixing substantially improved but reference remains REVIEW; coordinate 6 SD gap .23728618. See `local-verification-16.md`.
- New `R/binary-profile-importance.R`: normalized interpolated conditional-Laplace proposal density and positive full-target RQMC correction with full-support Student defense. `test-binary-profile-importance.R` prepared, local execution pending. No claim of production accuracy. Investigate second-moment uncertainty using existing Gibbs draws before extending reference simulation. Continue continuous-model transform/GCP audit and QMD benchmark work; no public dispatch or original PR changes.

## v17 / next checkpoint

- v17: archive verified; 1079 full/517 focused pass, one names-only assertion failure, one postprocessing scoping failure. All profile corrections REVIEW; no matched-accuracy speedup. Old loading 6 SD discrepancy is compatible with very large old-chain MCSE, not proof of reference convergence. See `local-verification-17.md`.
- Fix names-only test; correct free covariance initialization to correlation scale, leave fixed covariance entries on scientific scale, correct inverse tanh second derivative and preserve sparse Jacobian matrix shape. New `test-covariance-start-audit.R`. Local validation pending. Native one-fixed-variance scaling and equality-index issues remain open; do not claim complete covariance support.
- Resume interrupted independent structural tail audit and expanded continuous transform checks; no repeat of completed profile or MCMC experiments. Retain all negative results and original PR.

## v18 / next checkpoint

- v18: 1092 full/530 focused passing assertions, one warning, zero failed assertions; 11/12 stages zero. Critical native objective and gradient failure with fixed associated variances confirmed; two free/fixed covariance fixtures PASS. Independent structural tail likelihood sampled-state PASS. See `local-verification-18.md`.
- Centralize fixed-variance product and free-index metadata for native model-based transforms and score pullbacks. Guard standalone batch sampling for mixed fixed/free scales, export analytical diagnostic closures. New metadata regression tests; full native compile and numerical verification pending. Equality-label scale semantics and R stationarity still open.

- Preflight source review: scope all C++ switch-local variables, guard the fixed-variance class against mapped-target objective and gradient mismatch at the native mode, and avoid evaluating sampler metadata in pure R fits. The v18 start-roundtrip test used a potentially underidentified three-indicator fixture; enlarge to five indicators. Local compilation and regression validation still required.

## v19 / next checkpoint

- v19: 1103 full/541 focused passing assertions, no warnings/errors/failures. All ten native covariance configurations pass, including GCP; four R stationarity REVIEW. See `local-verification-19.md`. Mode-level skewnorm/VB screens are not independent posterior-correction certifications.
- Add `R/mode-polish.R` and R nlminb safeguarded Newton polishing; explicitly record stationarity outcome. Extend native skewnormal sampler with optional fixed variance-product scale, validate metadata, and check exact draw mapping. Tests in `test-native-fixed-covariance-sampling.R`; local execution pending. Audit direct VB and marginal batch targets. Equality covariance/GCP support still needs mathematical and numerical review. No changes to original PR.

## v20 / next checkpoint

- v20: all ten stages pass; 1113 full/551 focused assertions, four R covariance cases and eight direct correction-path cases PASS. Native sample mapping exact at reported precision for four non-GCP cases. See `local-verification-20.md`.
- New `R/packed-parameter-map.R`: canonical packed likelihood gradient; differentiate representative output row and accumulate shared input derivatives. Request packed lavaan gradient explicitly and guard tied GCP coordinates. Preserve representative-row prior and scientific equality target; unresolved joint support/prior semantics noted. New `test-packed-covariance-map.R`; local validation pending. Do not claim general constrained GCP support.

## v21 / next checkpoint

- v21: 1121 full/559 focused assertions pass; 12/12 constrained fits and 2/2 tied-GCP guard tests PASS; all nine stages zero. See `local-verification-21.md`. Correctness at selected states, not global support or constrained prior normalization.
- New `R/scientific-covariance-support.R`: diagnostic actual covariance support (including structural zero rows), exact conditional feasible interval for one shared scientific covariance, experimental normalized conditional beta chart. Tests in `test-scientific-covariance-support.R`. No production prior/map replacement; local execution pending. Test legacy sparse GCP projection and group-order prior sensitivity separately from regression pass/fail. Preserve original GCP and PR.

## v22 / next checkpoint

- v22: 1143 full / 581 focused pass; all nine stages zero. Sparse GCP projected scientific matrices invalid in 32/49 grid cases. Both likelihoods accept installed indefinite residual covariance with positive implied covariance. Conditional interval and illustrative prior checks pass. See local-verification-22.md.
- Add scientific PSD support predicates to native/R likelihood paths, preserve implied diagnostic, reject invalid VB nodes and flag incomplete marginal derivative stencils. Permit deterministic zero rows and PSD to numerical roundoff; no repair, no map/prior change. Local compilation and regressions pending. Posterior draw support and normalized joint constrained prior remain open.

## v23 / next checkpoint

- v23: support counterexample, 25-state grid and batch checks pass; full regression 1139 pass/4 fail/2 errors/4 warnings, focused 587 pass. Two unconstrained missing-data reference comparisons rejected; multigroup/equality modes nonstationary near support. Reporting script scoping failure after CSVs. See `local-verification-23.md`. No release acceptance.
- New `R/dense-interior-optimization.R`: dense GCP as auxiliary optimization chart only, exact original tanh-coordinate objective and pullback; no prior/map change. Bounded retry and explicit refusal of high-score native modes. Separate internal observation-likelihood diagnostic, retain original missing-data numerical comparison and independent support check. New chart tests, local execution pending. Genuine boundary-mode posterior inference, sample support and evidence normalization remain unresolved.

## v24 / next checkpoint

- v24: 1161 full/597 focused pass, zero failures/errors/warnings. Missing-data reference estimates had negative latent variances; valid-state comparisons agree. Both ordinary multigroup fits recover interior stationarity, original GCP alternatives remain REVIEW. See `local-verification-24.md`.
- Correct off-diagonal parameter classification using actual group-specific variance rows rather than std.lv/std.ov flags alone. Preserve GCP and correlation-coordinate priors; fixed off-diagonals remain scientific values. New tests in `test-actual-covariance-types.R`; numerical verification pending. Prior v24 mode values on affected maps are not corrected-target references. No new MCMC runs.

## v25 / next checkpoint

- v25: all nine stages pass, 1168 full/604 focused passing assertions, all six mapping and twelve fit cases PASS, including previously failing GCP multigroup configurations. See `local-verification-25.md`.
- New `R/scientific-posterior-sampling.R`: scientific covariance support checks from packed lavaan matrix metadata, exact-count conditional carrier sampling and PSD Gaussian generation; no covariance projection. Wire native/R/grid sampling and retained-draw base summaries when rejection observed; internal rejection diagnostics. This is a conditional approximation, not exact posterior or normalized evidence; prior support/normalization and other predictive paths remain open. Tests pending local execution.

## v26 / next checkpoint

- v26: 1180 full/616 focused assertions pass, all nine stages zero, 20/20 support checks pass, 15360 retained valid draws, no classification mismatch. Stress-test conditioned native sampling 2.11–2.50x faster than R. See `local-verification-26.md`.
- `R/prior-support-mass.R`: diagnostic prior mass in edge/scientific coordinates using complete proper priors, beta correlations and simple equalities, actual ordinary safe-tanh scale, positive RQMC/IID estimates with replicate diagnostics. Mathematical argument and scope in `scientific-prior-normalization.md`. Tests and local verification pending. No change to prior/evidence, no general normalization certification. Prior representative-row semantics, general constraints, full generative support and constrained GCP remain open. Native support performance optimization deferred.

## v27 / next checkpoint

- v27: 1194 full/630 focused assertions pass, nine stages zero, eight prior mass fixtures PASS; max RQMC exact gap 3.18903e-4. Selected GCP inverse and Jacobian checks pass. See `local-verification-27.md`. Not a general normalization certificate.
- Add `R/scientific-prior-draws.R`: exact rejection in supported scientific prior coordinates, checked legacy GCP maxdet completion inverse, packed output and roundtrip diagnostics. Wire supported public prior sampler; unsupported ordinary retains explicitly warned legacy route, unsupported GCP stops. New tests pending local execution. No automatic evidence normalization. No PR changes.

## v28 / next checkpoint

- v28: 1212 full/648 focused pass, all nine stages zero, ten prior sampling fixtures PASS, 18560 valid retained draws. Nonchordal max completion residual 9.90e-11. Shared asymmetric priors remain representative-dependent even normalized. See `local-verification-28.md`.
- Native batched scientific support checker reuses likelihood PSD predicate; R checker selectable for independent comparison. New opt-in `scientific_evidence()` with provenance, randomized refinement, independent IID binomial interval, explicit normalizer gate and unchanged raw evidence. No posterior-integral certification or automatic fit measure correction. Local compilation/tests pending. Original PR preserved.

## v29 / selective reconciliation checkpoint 1

- v29: 1220 full/656 focused assertions pass, all nine stages zero, four checker and four evidence fits plus missing-provenance guard PASS. Native checker 59.84–93.64x on non-diagonal batches; no valid diagonal speed ratio. See local-verification-29.md.
- Create pinned upstream reconciliation inventory and dependency plan; adapt logLik/deviance/AIC/BIC from current upstream with raw joint-integral label; fix multigroup simulate group sizes and packed equality assignment; compare raw logBF label. Local tests pending. Full upstream parity not established. No rebase, no original PR modification.

## v30 / selective reconciliation checkpoint 1 follow-up

- v30: 1220 full/656 focused assertions pass, two new test errors in each suite; 6/9 stages pass. All three multigroup simulation/comparison-label experiments PASS (including 34000 observations per prior/posterior fixture); three evidence API cases ERROR due to S3/S4 dispatch, including plain lavaan stats::logLik. See `local-verification-30.md`. No release acceptance for evidence methods.
- Register both stats S3 and package S4 methods for INLAvaan, share implementation, obtain nobs from fitted sample statistics, verify plain lavaan using its own generic. New targeted rerun excludes completed large simulation experiments. No GCP/target change, no original PR change. R validation pending.

## v31 / predictive scoring foundation

- v31: 1247 full/683 focused assertions pass, all nine stages zero, all three evidence method experiments PASS; maximum independent plug-in likelihood gap 4.55e-13. First upstream reconciliation checkpoint accepted within tested scope. See `local-verification-31.md`.
- New `R/predictive-row-audit.R`: internal pointwise ML likelihood factorization with explicit fitted-total check, missing-pattern grouping, complete fixed-x subtraction and scope guards; quadratic Gaussian LOO/WAIC integrals with independent existence flags. No public predictive API, no claim of deletion validity for centred likelihoods, local validation pending. Preserve GCP, original PR and all previous evidence.


## v32 / v33 — scoped acceptance and documentation synchronization

- `6541c929`: v32 archive `inlavaan-local-results-20261202T200454Z-23186.zip`, SHA256 `ee4488849addbb1f344f4758b59c71846805444bee5ac203efe6f11c9c190877`, 34 manifest hashes verified. Full 1254 / focused 690 assertions passed; one shared test error, no failed assertions or warnings; two optional full skips. Seven of nine stages zero. All nine model, four initialization and eight predictive cases PASS. Seven row fixtures at three states each; maximum total gap 3.18323145620525e-12, individual row gap 7.105427357601e-15, quadratic reference gap 4.44089209850063e-16. Original quadrature oracle failed from separately exponentiating factors (Inf * 0); preserve that failure.
- `fb69492b`: test-only stable log-integrand repair; no change to GCP, C++ implementation, prior, likelihood or tolerance. v33 archive `INLAvaan-v33-20261202T201102Z.zip`, SHA256 `174cfff99c574f467f32ab85b370b14acdd5dfd9ff767343948ba20fb7a4686e`, eight hashes and test blob verified. All 14 assertions passed (8 quadratic and 6 row), zero failures, errors, warnings or skips. Preserve wrapper exit 1 due solely to incorrect expected count of 13. Do not repeat accepted experiments or claim a fresh successful full suite.
- `c443c30e`: scoped acceptance and exact pointwise score/observed Hessian specification in `upstream-reconciliation.md`; derivative code and validation still pending. `2ae68218`: synchronize NEWS. No public LOO/WAIC, no new binary release claim, no original PR modification.

## Mandatory deliverables and release checklist — restored 2026-12-02

This checklist complements, rather than replaces, the complete historical ledger. All items remain active until explicitly accepted. At each substantive checkpoint synchronize NEWS.md and this ledger (commit/source pins, files, tests, results, failures, decisions, limitations); additionally update affected specialist reports and the showcase registry as appropriate.

| Deliverable | Current status / required completion |
|---|---|
| NEWS.md | Living unreleased changelog; v33 synchronized. |
| IMPLEMENTATION_LEDGER.md and specialist verification records | Living technical and numerical history; v33 scoped acceptance. Preserve negative evidence and exact provenance. |
| Comprehensive final explanatory document | Pending final synthesis: explain inherited architecture and all substantive changes, mathematical derivations, algorithms, computational complexity, code pathways, statistical targets, GCP preservation, covariance support, priors, posterior approximations, full binary likelihood and predictive work, numerical stability, limitations, speed/accuracy evidence, and selective upstream reconciliation. Include implementation/commit/test traceability. Proposed location `docs/native-audit/NATIVE_PORT_TECHNICAL_REPORT.md`; final format not yet fixed. |
| Single reproducible showcase | Existing `docs/native-audit/INLAvaan-native-showcase.qmd`; finish executable runner/model adapters, frozen results bundle and rendered HTML. Include continuous and binary examples, model syntax, data/seed, independent references, posterior and predictive agreement, and controlled end-to-end timing. |
| Faceted posterior agreement plots | Scaffold present, verified populated figures pending. Match Haziq's pkgdown style: gray reference, colored method curves, normalized Jensen–Shannon similarity percentages, free scales and all relevant scientific estimands; prefer analytic marginal densities when valid and available, otherwise identify weighted KDE and smoothing. |
| Quantitative agreement | Scaffold contains normalized Jensen–Shannon similarity, TV, CDF, standardized means/quantiles and relative SD errors. Final report should retain raw JS divergence, entropy-based interpretation, uncertainty/variance ratios, joint dependence and predictive checks, reference uncertainty and worst-case results. Do not equate marginal similarity with joint agreement. |
| Performance comparisons | Pending controlled final benchmark: pinned upstream INLAvaan representation, original C++ port where compatible, revised native implementation, independent MCMC as appropriate. Compare only identical scientific likelihoods, priors, identification, estimands and requested outputs; distinguish PML from full binary likelihood. Single-core fair end-to-end repetitions, separate parallel/phase timings, median/IQR, peak memory and accuracy-qualified speedups. No extrapolation from microbenchmarks. |
| Continuous and binary model coverage | Reuse existing 18-case showcase registry; extend for supported/adverse cases as required. Continuous CFA, Political Democracy SEM, composites, growth, equalities, multigroup, multilevel, mediation/fixed-x, FIML and sparse GCP; binary balanced/rare one-/two-factor, cross-loadings, correlated residuals, structural SEM and missing patterns. New full-likelihood binary models compare against independent full-likelihood MCMC, with PML separately labeled. Current binary inference/reference limitations remain open. |
| Independent hostile audit | Pending complete frozen evidence and reproduction, including negative results, target equivalence, accuracy and timing gates, regression coverage, support and binary inference limitations. |
| Final PR | Pending independent audit and explicit approval. Prepare comprehensive PR description and final single contribution commit without rebasing onto revised main, force-pushing, or modifying original PR in the audit stage. Preserve GCP and original history. |

The showcase is a mandatory pre-release deliverable, not an optional appendix. Its current scaffold already implements faceting and normalized JS labels; it does not certify numerical results without a populated and validated bundle. The explanatory document is distinct from the executable showcase and from the chronological implementation ledger. Earlier binary-specific vignette requests (technical explanation and PML/GH/Laplace/cubature/MCMC comparisons) should be reconciled with the current branch's actual methods and existing vignette inventory before any final packaging; no unsupported method or result should be advertised.


## Multi-pass continuity audit — 2026-12-02 (after v33)

Six targeted retrieval passes over the former Audit C++ Implementation conversation and related branch/provenance context were cross-checked against this ledger, NEWS, the reconciliation inventory/plan and the showcase. The following obligations supplement the previous checklist; no numerical experiment or implementation is accepted merely by this documentation update.

1. **Four-source reconciliation and ownership.** Compare pinned Haziq upstream `main`, `corr`, `cpp_port` and original fork `cpp_port`, then the audited branch. Upstream is `haziqj/INLAvaan`, original PR [#21](https://github.com/haziqj/INLAvaan/pull/21), fork `AlexandreBSimas/INLAvaan`. Earlier retrieval reported corr unavailable; a fresh branch search on 2026-12-02 found no corr matches. Current inventory covers cpp_port, pinned/revised main and candidate, not an independently retrieved corr source. Mark corr comparison BLOCKED/UNVERIFIED, not PASS; obtain a trustworthy ref/archive if available. Compare mathematical targets, transforms, numerical algorithms, architecture, interface and test coverage; preserve GCP, no rebase or original PR modification. Preserve one authoritative implementation track; independent audit separate from implementation.
2. **Full binary likelihood and computational architecture.** Complete normalized binary-probit rectangle target (not PML), diagonal-residual factor-integral fast path, genuinely correlated residual rectangle path and observed masks, recursive SEM/cross-loadings, general identification and threshold/variance/correlation priors. Check whether positive GH, adaptive positive cubature, inner Laplace, RQMC and Student/profile/conditional corrections offer competitive accuracy/cost; do not select a failed prototype as default. Explore higher-dimensional and sparse/block/low-rank structure only with an equivalent target or explicit approximation label. PML may initialize or be a separately labeled comparator, never silently substitute for the fitted full likelihood. Preserve all prior REVIEW/FAIL results, including insufficient multifactor/structural references and profile tail errors.
3. **Binary posterior inference and skewness as separate acceptance gates.** Establish analytical likelihood/transform scores and observed Hessians, stable mode and curvature, full-target Laplace, VB mean correction, skew-normal/asymmetric marginal correction and calibrated positive alternatives if skew-normal inadequate, joint/copula sampling, prediction and diagnostics; compare each stage with independent posterior references (means, SD/variance, quantiles, skewness, tails, dependence and predictive pattern probabilities). No curvature clipping or PML inside correction evaluations. Reuse validated native sampling/transform machinery only after target/support checks. Verify threshold-prior parsing, packed/free transforms, native implied-moment paths, VB diagnostic behavior and posterior-sampler fallback explicitly. Some of these concrete API checks also appeared in earlier related binary-CFA conversations; treat them as verification candidates, not established December failures. Public acfa/asem binary dispatch, help, syntax, unsupported-case refusal and end-to-end tests remain gated on correctness and accuracy. Do not claim that current simple-CFA research carriers cover general SEM.
4. **Continuous inference audit closure.** Explicitly retain likelihood/score/Hessian/Jacobian and prior-coordinate audit; stationarity and boundary diagnostics; equality packing (including tied GCP guard), representative-row prior dependence, complete scientific support versus implied support, posterior conditioned draws, mass-normalizer uncertainty and evidence provenance. Keep distinction between support-conditioned approximate sampling and exact posterior; no automatic normalization. Reconcile multilevel/random slopes, composites, mediation/fixed/random-x, missingness including fixed-x FIML, conditional.x, ordinal and other upstream scientific/API changes case by case. A passing continuous fixture is not blanket certification. Verify posterior marginal/VB corrections and native sample maps independently, not only at mode. Keep unsupported scope guards.
5. **Predictive inference.** Exact pointwise theta derivatives and native batched contractions, grouped pattern/cluster units, correct no-meanstructure deletion convention, full prior and support semantics, independent refits and posterior reference gates before exposing LOO/WAIC. Review unsupported fixed-x FIML, weights, conditional.x, multilevel and composite/PML factorization without claiming coverage.
6. **Showcase integration and completeness.** Review existing `compare_mcmc()` (`R/utils-compare_mcmc.R`) against upstream and the QMD scaffold; preserve compatible interfaces, support analytic skew-normal densities when available, positive weighted representations without unnecessary resampling, explicitly labeled KDE bandwidth/smoothing and normalized Jensen-Shannon labels. Include posterior variance and skewness comparisons, not just means/plots; include reference uncertainty, tail and joint/predictive diagnostics. Validate all plot/metric helpers and strict render: every applicable comparator must be explicitly PASS or documented unsupported/different-target; absent comparators must not silently satisfy completeness; reference status, target, timing and provenance checked. Existing QMD is a scaffold, not a completed vignette. Maintain the one combined executable QMD/Rmd with all examples and separate explanatory technical report; review earlier binary-specific vignette requirements rather than duplicate deliverables unnecessarily.
7. **Reproducibility and final handoff.** Preserve historical source pins, independent audit scripts and verification runner (earlier archives referred to as INLAvaan-local-verification.zip and inlavaan-independent-audits.zip; exact retained paths/contents to reconcile, not assumed), raw results/checksums, reference and timing settings, failed runs, and commands. Final package includes branch/full SHA, source and complete audit trail, reproducible experiment runners/results, report on mathematical/statistical/numerical/architectural/API differences, all corrections/new functionality, performance/accuracy evidence, explicit unresolved issues and supported scope, rendered showcase, NEWS, ledger and reviewable PR description. Freeze candidate and perform separate hostile audit before user approval; only then prepare one final contribution commit against agreed original base (no force push or rebase onto revised main). Preserve intermediate history and evidence separately; do not overwrite original PR during preparation.

### Explicit priorities after continuity audit

Continue from v33 scoped acceptance: implement/check exact pointwise derivatives and predictive batch path; in parallel in the same authoritative track preserve the binary posterior/skewness agenda and continuous/reconciliation blockers. Populate technical report and showcase incrementally from accepted evidence, then run the frozen fair comparison suite and independent final audit. Do not repeat completed experiments; new experiments must target a new or failed gate. No user-local execution required for this documentation-only checkpoint. NEWS already synchronized through v33; no new user-facing implementation or release claim in this continuity audit.


## v34 candidate — exact Gaussian row derivative reference kernel

- `9479b80c`: add `R/predictive-row-derivatives.R` and `tests/testthat/test-predictive-row-derivatives.R`. Exact score and signed Hessian given complete first/second moment jets, including nonlinear mean/covariance maps, mixed derivatives, grouped observed patterns, all-missing rows and optional row Hessian allocation; aggregate mode avoids the n*q*q array. Guard pattern partition, finite derivatives and symmetry. No change to existing fitted model, GCP, prior, likelihood, binary methods or public API.
- Independent Python reimplementation of equations and determinant/solve oracle at the three deterministic R fixture states and h=1e-3,2e-4: max score gap 2.0961170754674185e-7 (gate 2e-6), max Hessian gap 1.1327170147401588e-6 (gate 3e-6). Separate random complete-data fixture max gaps 1.0912254433392832e-10 / 4.739825557181776e-7. These validate mathematical formulas, NOT execution of R source. R unavailable in current runtime. Targeted local R tests pending; do not repeat v32/v33 or rebuild unchanged compiled code for this pure reference-kernel gate.
- Next after acceptance: exact scientific moment jets and theta pullbacks (ordinary transforms, GCP and packed equalities), fitted-state row/total derivative comparisons, then native batched contractions and actual LOO/refit/posterior accuracy validation. Do not claim a fitted-theta or public predictive implementation yet. All binary, upstream, technical report, showcase and final audit obligations from the continuity checklist remain active.


## v34 acceptance / v35 scientific-coordinate LISREL jet candidate

- v34 archive `INLAvaan-v34-20261202T215150Z.zip` (32027 bytes), SHA256 `c837ff43b0ac56c4c2ba244956584e606f81bd44506b118957c1d421553fe974`: ZIP CRC, all eight manifest hashes, source/test Git blob hashes and exact pin `ba5561165824b059b975dc40cba35790a5b76ce9` independently verified. No unlisted substantive entries. 41/41 assertions (36 nonlinear and 5 scalar/guards), no failures/errors/warnings/skips, exit 0; 0.119 + 0.057 s test runtimes. R 4.6.1, testthat 3.3.2, arm64 macOS. R tests passed both specified finite-difference gates; exact individual discrepancies were not exported. Accept Gaussian contraction within tested scope. No repeat.
- v35 candidate: add `R/predictive-lisrel-jet.R` and tests for exact scientific-coordinate LISREL moment derivatives via affine matrix index maps, inverse and second-order product rules. Include repeated free indices, structural B, intercepts, missing-pattern row bridge, dense oracle memory guard, comparison with lavaan implied moments and total fitted likelihood. Scope: supported single-level LISREL without fixed-x, no theta pullback or public API; dense reference only. Tests cover nonlinear structural fixture, scalar absent mean, guards and fitted CFA directional derivatives. Actual R tests pending. No changes to original likelihood, GCP or compiled code. Subsequent gates: multigroup/FIML/fixed-x and ordinary/GCP theta chain rule, native directional/batched contractions, predictive refits and posterior accuracy. All release/showcase obligations remain active.


## v35 acceptance / v36 ordinary-coordinate pullback candidate

- v35 archive `INLAvaan-v35-20261202T220531Z.zip` (35656 bytes), SHA256 `8b8a5721e2c865600effd4394d2420977ab18a8470511dc8ffb47a41bd63bbe6`. ZIP CRC, all nine manifest entries and three Git blobs independently verified, no unlisted substantive entries (AppleDouble metadata excluded). Exact candidate `e562ee0f6f7de30f72a1a6620d09a66fb4ef7efc`, installed v32 pin `6541c929707e27528328b206571d57f6a89a0e18`. Three actual R test groups: 126 structural, 7 scalar/guards, 9 fitted CFA assertions, 142/142 pass, no failure/error/warning/skip, exit 0, 0.306 s total test runtime. R 4.6.1, lavaan 0.7-3, testthat 3.3.2, arm64 macOS. Finite-difference gates satisfied; actual maximum R gaps not exported. Accept scientific-coordinate moment jet and fitted bridge within tested scope. No repetition.
- v36 adds bounded dense ordinary packed map jet reproducing pars_to_x with exact first/second scalar inverse transforms, covariance scaling (including fixed variance factors), representative-row equality semantics, and complete likelihood Hessian chain rule. New tests for repeated/tied indices, fixed non-unit variance, fitted ordinary CFA mode/off-mode directions, aggregate curvature and explicit GCP refusal. Source review only; R verification pending. No GCP transformation change, no fixed-x/multilevel support extension, no native acceleration or public LOO/WAIC. Subsequent GCP block second derivatives and fitted multigroup/FIML/fixed-x tests remain separate gates. Preserve binary, showcase and all final-delivery obligations.


## v36 acceptance / v37 legacy GCP coordinate jet candidate

- v36 archive `INLAvaan-v36-20261202T220929Z.zip` (34623 bytes), SHA256 `54ec44b060754553deebe2f93b4ec0709e722120d0fec945e3b67042905391b6`. ZIP CRC, all 10 manifest hashes and four source/test Git blob hashes match; no unlisted substantive files. Candidate `023a89a5cd37137ca2df4966800892d625a88021`, installed v32 `6541c929707e27528328b206571d57f6a89a0e18`. R 4.6.1, lavaan 0.7-3, testthat 3.3.2. All 75 assertions pass (53 ordinary map, 4 shared variance, 18 fitted CFA), exit 0, zero failures/errors/warnings/skips, 0.648 s aggregate test runtime. Actual individual numerical gaps not exported. Accept ordinary reference pullback within tested scope.
- v37: add exact legacy precision-graph GCP block jet through fixed-diagonal sparse Cholesky fill, inverse precision and correlation normalization. Reuse shared packed map jet for covariance scale and equality semantics; ordinary wrapper still refuses GCP, tied GCP guard retained. Independent legacy value/Jacobian comparisons, dense/sparse/zero edges, mixed variance map, fitted GCP CFA directional tests. Replay ordinary tests specifically because common map code refactored. Local R execution pending. No changes to existing production GCP, likelihood, priors or native code. Dense reference only; further fitted coverage (multigroup/FIML/fixed-x), native acceleration, refits and posterior accuracy gates remain open. All binary, technical report, showcase and final release obligations unchanged.


## v37 acceptance / v38 fitted-model coverage candidate

- v37 archive `INLAvaan-v37-20261202T221317Z.zip` (62082 bytes), SHA256 `4fcfddb6cf39c4fe223d736f5e5f0c550e77f935b312a7fd791f3dab9a1a3b65`. ZIP CRC, 12/12 SHA256 manifest entries, all six source/test Git blobs match recorded hashes; no unlisted substantive files (AppleDouble metadata excluded). Candidate `ba85aea06bcf52c4f47a90c1b8d7e3a34c1d0fa5`, installed v32 `6541c929707e27528328b206571d57f6a89a0e18`. R 4.6.1, lavaan 0.7-3, testthat 3.3.2, Apple ARM64. Actual R test results: 422 block GCP, 34 packed GCP, 18 fitted GCP CFA, 53 ordinary packed, 4 shared variance, 18 fitted ordinary CFA = 549/549 passed, zero errors/failures/warnings/skips, exit 0, 1.215 s summed test runtime. Numerical tolerances passed; individual gaps not exported. Accept GCP and refactored ordinary reference derivatives within tested scope. No repetition.
- v38 candidate: extend reference scientific bridge to complete fixed-x only when implied covariate moments agree with empirical marginal and both derivative orders are zero; subtract parameter-independent covariate density without modifying scores/Hessians. Fixed-x FIML remains refused. Add seven fitted configurations (multigroup loading equalities ordinary/GCP, FIML ordinary/GCP, fixed/random-x mediation, centered CFA) and guard tests. Independently calculate observed/conditional Gaussian row densities using determinant/solve (Schur complement for fixed-x); check both mode and off-mode, two directions, two step sizes, mixed curvature, total factorization, aggregation and case units. Emit measured directional/mixed errors to log; replay only affected integration coverage, not old accepted experiments. Actual R execution pending. Dense reference, no native or public predictive claim. Centered factorization remains distinct from deletion. All binary, upstream reconciliation, technical report, showcase, performance and release requirements remain active.


## v38 acceptance / v39 native Gaussian contraction prototype

- v38 archive `INLAvaan-v38-20261203T045159Z.zip`, 55531 bytes, SHA256 `4e68063263727921a94aee354999f8e267210d74e73df915649c4afe5bdf05c8`: ZIP CRC, 12/12 manifest hashes, five source/test Git blob hashes match; no unlisted substantive entries excluding AppleDouble metadata. Candidate `ba24a41bcca3b29530f8d97ed6d99794d8c67010`, installed v32 pin `6541c929707e27528328b206571d57f6a89a0e18`. R 4.6.1, lavaan 0.7-3, testthat 3.3.2, Apple ARM64. 285/285 assertions (82 multigroup, 80 FIML, 78 fixed/random x, 40 centered, 5 guards), exit 0, no errors/failures/warnings/skips, 5.398 s summed runtime. All seven model configurations, 14 states, 56 directional and 28 mixed comparisons present. Max score 5.8802614333330894e-8, Hessian 1.9954351614392962e-6, mixed 3.060586225012152e-7, against 2e-5 / 2e-4 / 2e-4 gates. Accept within tested scope; no repeat. Centered fitted factorization is not genuine case deletion; fixed-x FIML and clusters still open.
- v39 candidate: standalone RcppEigen prototype under docs/native-audit/prototypes, exact Gaussian moment-jet contraction with one Cholesky per observed pattern and Hessian expressed as c + l'z + z'Mz. Aggregate uses sum(z) and sum(zz') without n*q*q output or per-row Hessian evaluation; optional explicit row Hessian. Validate supplied shapes, symmetry, pattern partition, finite outputs, positive covariance and memory screen. Compare against accepted R reference on deterministic scalar/missing/dense fixtures and larger aggregate timings (five alternating repetitions). No package registration or production dispatch yet; compile via sourceCpp using existing local RcppEigen. No speedup claim until measured. Actual compilation/R tests pending. Future stages: fitted bridge transfer, avoid dense moment/map jets, memory-efficient integration, independent predictive refits/accuracy and public interface. Preserve all binary and final documentation/showcase obligations.
