# R10 compatibility gap register (not accepted)

The common interface has 83 declarations; all are retained in the R10 source checkpoint. Historical-only declarations (7): compare_mcmc, mcmc_from_inlavaan, scientific_evidence, S3 logLik/AIC/BIC for INLAvaan and S4 exportMethods(deviance). The current package has a different method-dispatch architecture; use existing current public methods where scientifically equivalent, not duplicate generics. Behavioral tests must cover likelihood/evidence distinctions, degrees of freedom, dispatch and print classes. The three historical functions are NOT present in the current candidate. Historical source R/utils-compare_mcmc.R and R/scientific-evidence.R must not be transplanted unchanged: compare_mcmc calls historical sample_params/Sigma_theta/R_star and scientific_evidence requires prior-kernel provenance absent from the new carrier. Port as coordinated adapters with current sampling and explicit prior-normalizer provenance; preserve historical semantics, reference matching, normalized JS and proper refusal. New full-likelihood binary opt-in remains separately blocked by BINARY/CORE; current ordinal refusal must remain.

Current-upstream-only relative to historical (23): 9 S3 methods (loo for both object types, print bfit_indices_summary, print/summary inlavaan_loo and inlavaan_waic, waic for both object types); 8 exports (add_loo, inlavaan_control, loo, parameterEstimates, parameterestimates, psnorm, qsnorm, waic); 6 S4 exports (anova, fitted, fitted.values, resid, residuals, update). All are in the candidate but need behavior evidence. Existing fixture matrix maps every upstream test file exactly once. agrowth/acfa/asem/inlavaan, all modes, lavaan interoperability, conditional x and GCP require explicit per-scope evidence. GCP general structural equivalence and candidate-specific binary/full-likelihood functionality remain OPEN even if inherited suites pass. No new response family.

Other outstanding gaps: cross-version fitted-object serialization and refresh, broader output themes (not just progress), platform checks, performance baselines, independent MCMC references, historical corr branch, comprehensive HTML. The source tests for new serialization and route metadata are only prepared, not executed. R9 host packs are pending; do not repeat their accepted components without justification.

# R11 update (source only)

Three historical APIs exported with bounded support; general covariance normalization, standardization, joint dependence, broader MCMC and reference equivalence open. Four method declaration differences reviewed; retain current upstream dispatch, check packed df versus coef and evidence interpretation. R11 path off/on, source tests, compatibility, full native inference, CRAN and performance gates remain open. Source declaration and test inventory not behavior. R9 returns separate.

# R12 update

R11 targeted scope accepted; R12 new source and APIs pending behavioral execution. General standardized/reference target mapping, covariance prior normalization, broader MCMC, general native inference and full U parity, portability/check and complete showcase gates open. R9 original host returns separate. A–D independent of F.

# R13 update

Original architecture retrieval CLOSED. R12 host pending, R13 new source tests not executed. Exact U/H/CORE CFA mathematical contract and reference fixture prepared; public CFA integration open. General GCP restoration, covariance normalizers, standardized/defined joint semantics, full U native parity, portability and lean test-suite release audit, R9 returns and complete benchmarks/HTML remain OPEN. Preserve binary REVIEW independent of A-D.
