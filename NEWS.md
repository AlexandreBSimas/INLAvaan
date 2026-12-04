# INLAvaan (development version)

* **Performance & Stability**: Major optimizations to the gradient calculation for GCP models. The Jacobian computation now uses a sparse matrix approach, leading to significant speedups. The $\gamma_1$ correction calculation was corrected by reverting to the scalar path, ensuring numerical stability and accuracy.
* **Internal**: Added `joint_lp_grad` and `joint_lp_grad_vectorised` to the output list for external inspection.


## Native port audit branch (unreleased)

* Correct multilevel covariance derivatives, fixed-x conditional likelihood normalization, prior-disable and curvature handling, and sparse GCP Jacobians; preserve original GCP semantics while auditing support restrictions.
* Improve compatibility with lavaan 0.7 and initialization diagnostics, and isolate optional blavaan tests. Reconcile normalized variance/SD/precision priors and skew-normal moments.
* Experimental internal full binary probit likelihood (not PML): positive factor quadrature, correlated-residual rectangle integration, analytical scores and inner Laplace research prototype. Identified simple-structure CFA fitting, positive conditional and joint integration, transformed Student mixtures and randomized Sobol evaluation are available internally; no new public binary interface yet.
* Accelerate one/two-factor full-likelihood value evaluations by response-pattern contraction with log-domain fallback. Same-rule numerical agreement verified; reported speedups compare value-only to fused score evaluation, not end-to-end fits.
* Add experimental weighted Student mixture refinement with a fixed defensive component; compiled regression tests passed, with mixed numerical gains. Maintain reproducible numerical audit records and outstanding release blockers in `docs/native-audit/IMPLEMENTATION_LEDGER.md`.

* Prototype fresh moment-oriented proposal training and observed-data full binary likelihood for ignorable missingness, with explicit score support and prepared mask rules. Missing-likelihood and proposal unit tests passed; moment-oriented integration has inadequate tail accuracy in some benchmark cases; no public dispatch.

* Prototype direct warped-coordinate Laplace initialization and restricted recursive binary latent SEM with cross-loadings, observed response masks and disjoint correlated residuals. Local validation pending.

* Initial warped-mode and recursive SEM likelihood/score tests passed; CFA posterior approximation accuracy remains under review. Prototype a value-only masked pattern trie for restricted recursive SEM and conditional-mode tail proposal exploration; validation pending.

* Masked factor value-only kernel passed same-rule tests; conditional tail proposals gave mixed gains. Prototype positive conditional-Laplace joint approximation with continuous marginal interpolation and higher-order mode-value refinement. Local validation pending; structural reference remains under review.

* Conditional-Laplace prototype passed unit tests but showed substantial posterior bias; not selected as a default. Add experimental reverse-mode masked factor score and robust profile CDF normalization; local validation pending.

* Masked reverse-mode score passed same-rule regression checks and accelerated mode/curvature computations. Prototype full-target positive importance correction using conditional-Laplace carriers as frozen proposals with Student defense. Local validation pending; structural posterior reference remains under review.

* Correct covariance initialization on the unrestricted scale, preserve fixed covariance starts, and use the exact second derivative of the inverse correlation transform. Local validation pending. Full-target profile correction remains experimental and did not meet production accuracy gates.

* Correct native covariance scaling when either associated variance is fixed, including model-based derivatives. Use R coordinate mapping for affected standalone posterior sampling paths until native sampler support is verified. Local validation pending.

* Fixed/non-unit variance native transform passed expanded ten-case audit; extend native posterior sample mapping to fixed variance factors and add safeguarded R-mode polishing with explicit stationarity diagnostics. Local validation of new changes pending.

* R-mode polishing and native fixed-scale posterior sampling passed targeted validation, including direct VB/marginal checks. Correct packed equality likelihood gradients to differentiate the actual scientific parameter map; explicitly reject tied GCP coordinates until a constrained block transformation is available. Local validation of equality changes pending.

* Packed scientific covariance equality gradients passed 12 constrained model comparisons; tied GCP guard passed. Add internal covariance support diagnostics and an experimental one-coordinate feasible interval chart for constrained prior research. No default prior change.

* Reproduce sparse GCP scientific covariance counterexample. Enforce scientific covariance support in likelihood evaluation and flag invalid correction nodes; local validation pending. GCP map unchanged, prior normalization and approximate draw support remain open.

* Scientific support checks passed targeted invalid/valid-state and batch audits, but exposed nonstationary multigroup fits and rejected unconstrained reference states. Add an auxiliary dense correlation optimization chart (original target unchanged), explicit nonstationarity refusal, and separate observation-only diagnostics. Local validation pending.

* Support-aware optimization restored the regression suite and resolved two stalled ordinary multigroup fits. Correct group-specific covariance classification under std.lv/std.ov when the associated variances are not both fixed to one. Local validation pending; two GCP alternative fits still under review.

* Actual group-specific covariance classification passed all 12 ordinary/GCP native/R fits. Add bounded support-conditioned posterior carrier sampling, retained-draw summaries and PSD generative noise without covariance projection. Local validation pending; evidence normalization unchanged.

* Posterior support conditioning passed 20 targeted checks. Add experimental scientific-support prior mass diagnostic using legacy GCP edge coordinates and actual ordinary correlation prior scaling, with randomized integration and explicit uncertainty. No automatic evidence correction or default prior change.

* Restricted prior mass diagnostics passed eight exact/integrated fixtures. Repair prior draws for supported scientific covariance priors using checked maximum-determinant completion to invert legacy GCP; unsupported GCP prior draws stop explicitly. Local validation pending. Marginal likelihood normalization unchanged.

* Scientific prior sampling passed ten configurations including nonchordal GCP. Add native batched support checking and opt-in `scientific_evidence()` diagnostic for prior mass normalization of the existing approximate joint integral; default fit measures unchanged. Local validation pending.

* Native batch support checker and opt-in evidence normalization passed v29. Begin selective upstream reconciliation: distinguish raw log joint integral from plug-in ML likelihood, provide deviance, fix multigroup simulation group sizes and packed equalities, and label legacy raw logBF comparisons. Local validation pending.

* Multigroup simulation reconciliation passed v30, but evidence methods exposed stats S3 versus lavaan S4 dispatch errors. Register both INLAvaan-specific entry points and use fitted sample counts directly. Local validation pending.

* Evidence-method dispatch and independent arithmetic passed v31. Begin internal predictive-scoring reconciliation with checked pointwise continuous ML likelihood and Gaussian quadratic LOO/WAIC primitives; public predictive interface not yet enabled.

* Internal pointwise ML likelihood factorization and Gaussian quadratic predictive integrals passed the v32 independent numerical checks and v33 corrected test replay (14/14 assertions). Fix the test oracle's exponential overflow without changing the fitted target. The v33 wrapper's erroneous assertion-count check is documented; no fresh full-suite pass or public LOO/WAIC claim. Analytical pointwise derivatives and predictive validation remain pending.

* Add an internal exact Gaussian pointwise score and observed Hessian reference kernel given supplied moment derivatives, with missing-pattern reuse and aggregate curvature mode. Independent formula checks passed; local R validation, fitted-coordinate derivative transfer and native acceleration pending. No public predictive API.

* The internal Gaussian pointwise derivative kernel passed v34 (41/41 assertions). Add a bounded scientific-coordinate LISREL moment derivative reference and fitted row bridge; local validation pending. No unconstrained-coordinate derivative or public predictive API claim.

* Scientific-coordinate LISREL moment derivatives passed v35 (142/142 assertions). Add exact ordinary packed-coordinate likelihood score/Hessian pullback reference, including covariance scaling and representative equality semantics; local validation pending. GCP second derivatives and public predictive API remain pending.

* Ordinary packed-coordinate predictive derivatives passed v36 (75/75 assertions). Add an internal second-order legacy GCP reference jet and fitted derivative bridge, preserving the existing GCP parameterization; local validation pending. No public predictive API.

* Exact legacy GCP predictive-coordinate reference derivatives and ordinary regression tests passed v37 (549/549 assertions). Extend the internal reference bridge to checked complete fixed-x marginal subtraction and expand fitted-model derivative verification; local validation pending. No fixed-x FIML or public predictive API claim.

* Expanded ordinary/GCP fitted derivative checks passed v38 (285 assertions across seven configurations). Add an experimental standalone native Gaussian row-contraction prototype with aggregate sufficient-statistic Hessians; compilation and validation pending. No public predictive API or performance claim.

* Standalone native Gaussian derivative contraction passed v39 (144/144 assertions; scaled errors below 1e-10). Add an experimental fitted bridge with group-local scientific derivative dimensions and full ordinary/GCP pullback; validation pending. Kernel timings do not establish end-to-end speedup.

* The fitted native derivative bridge passed v40 (408/408 assertions). Add an experimental analytical C++ LISREL moment-jet provider with pairwise mixed derivative construction; compilation and validation pending. No public scoring or end-to-end inference speed claim.

* Native analytical LISREL moment derivatives passed v41 (510/510 assertions). Add an experimental structured packed-coordinate map and exact group pullback without a global cubic coordinate Hessian tensor; local validation pending. No public predictive API claim.

* Structured packed-coordinate derivatives passed v42 (584/584 assertions). Add an experimental bounded quadratic integration path for explicitly supplied Gaussian carriers, consuming row Hessians in chunks; local validation pending. No validated LOO/WAIC claim.

* Bounded Gaussian quadratic integration passed v43 (640/640 assertions). Add an independent low-dimensional actual posterior and case-deletion accuracy pilot, with explicit raw-curvature and target checks; validation pending. No public LOO/WAIC claim.

* v44 independent predictive numerical checks passed (63/63), but small-sample and outlier approximation accuracy remains REVIEW. Add a low-dimensional deletion-aware positive quadrature pilot (v45) and living technical report including the efficient full-likelihood binary fitting strategy. No public scoring/binary release claim.

* v45 deletion-aware evidence-ratio pilot achieved sub-1e-9 reference errors, but one direct predictive consistency check narrowly failed. Preserve REVIEW and refine only that case (v46); update theoretical report. No public scoring claim.

* v46 targeted predictive integration refinement passed the unchanged consistency gate. Add a research pilot for low-rank signed deletion updates and safeguarded mode adaptation, with independent multivariate regression references; validation pending. No public scoring claim.

* v47 signed low-rank regression deletion pilot passed 252 cases; retain single-step failures. Add experimental actual fitted SEM deletion/refit equivalence pilot v48, validation pending. No public predictive API.

* v48 actual fitted SEM deletion targets agree in six cases, with one BFGS stationarity failure retained. Add targeted stationarity-aware Newton polishing (v49), validation pending; no public predictive claim.

* v49 targeted Newton polishing passed all original SEM refit-equivalence gates. Resume binary posterior correction with positive conditional Student integration (v50 research prototype); no public API or posterior accuracy claim.

* v50 positive conditional Student integration numerical contract passed; retain mixed accuracy and difficult slice results. Add experimental adaptive positive panel refinement v51 and frozen-reference recovery inventory. No full binary posterior accuracy claim.

* v51 adaptive quadrature synthetic experiment retained an output naming failure; all three frozen binary reference archives recovered. Add v52 targeted name correction, saved-node verification, unexecuted slice and reference schema audit; no public binary claim.

* v52 recovered synthetic moments and passed the difficult binary adaptive-slice pilot; frozen binary reference extraction and schema inspection passed. Add v53 matched-budget full binary posterior comparison using archived independent proposals and positive composite conditional rules. Validation pending; no public binary claim.

* v53 full binary posterior comparison passed numerical checks but all statistical screens remain REVIEW. Retain unfavorable conditional results and add v54 defensive multi-estimand proposal training on archived joint nodes, with fresh matched-budget evaluation; no public binary claim.

* v54 joint proposal training improved both binary models; both rare pilot screens pass, balanced SD remains REVIEW. Add v55 offline balance-mixture pooling and independent balanced validation; no public binary claim.

* v55 balance-mixture numerical contract passed but balanced posterior accuracy remains REVIEW. Add offline uncertainty, pooling and marginal agreement diagnostics (v56) without new target evaluations; no public binary claim.

* v56 offline binary diagnostics passed; balanced SD remains REVIEW despite high marginal agreement. Add fast mean-only variational cubature and pilot skewness-aware compression comparison (v57) plus verified interim QMD evidence; no production claim.

* v57 fast binary approximation comparisons completed; retain failed mean-only cubature and statistical screens. Add bounded full-covariance warped Gaussian variational pilot (v58), validation pending. No public binary accuracy claim.

* v58 full-covariance warped Gaussian VI numerical contract passed but posterior accuracy and independent stationarity remain REVIEW. Add opt-in accelerated native CFA score path with original full evaluator and log-domain fallback retained (v59); validation pending, no public binary default change.

* v59 Linux opt-in CFA score-path verification passed, including exact tail fallback. Preserve unfavorable small-model timing; add v60 controlled complete-fit comparison protocol (pending). No public binary default change.

* v60 controlled fits: six configurations pass numerical equivalence, Political Democracy light initialization remains REVIEW. Correct ordinary ML scatter normalization in light initializer (v61 candidate); defer nonstandard scaling to lavaan. Verification pending.

# INLAvaan 0.2.4

## New features

* `bfit_indices()` computes per-sample Bayesian fit index vectors (BRMSEA, BCFI, BTLI, BNFI), with `summary()` and `print()` methods. Summary statistics are also available via `fitmeasures()`.
* `compare()` compares two or more fitted models side by side, reporting marginal log-likelihood, Bayes factors, and DIC, with optional fit measures from `fitmeasures()`.
* `diagnostics()` computes global and per-parameter convergence and approximation-quality diagnostics for fitted models.
* `get_inlavaan_internal()` is now exported and documented, providing access to the internal list stored in a fitted `INLAvaan` object.
* `predict()` generates predictions for observed data and missing data imputation, respecting multilevel structure if present.
* `sampling()` draws from the posterior (or prior) SEM generative model, returning parameter vectors, latent variables, or observed variables.
* `simulate()` generates complete replicate datasets from a fitted model, useful for simulation-based calibration and posterior predictive checks.
* `timing()` extracts wall-clock timings for individual computation stages of a fitted model.

## Minor improvements and fixes

* Cholesky factorisation of the precision matrix replaces raw `solve()` for covariance and log-determinant calculations.
* Copula sampling with NORTA (NORmal To Anything) correlation adjustment is now the default (`samp_copula = TRUE`), ensuring posterior samples have correct skew-normal marginals and correct Pearson correlations.
* Pre-computed Owen-scrambled Sobol sequences are used by default, with fallback to `{qrng}` for larger sequences. QMC sample size now scales with model dimension.
* Skew-normal fitting now runs in parallel automatically when the number of marginals exceeds 120, using all available cores.
* Small optimisations to the skew-normal volume correction.
* `acfa()`, `asem()`, and `agrowth()` gain a `vb_correction` argument.
* `{ggplot2}` is now optional; plots fall back to base R graphics when it is not installed.
* `inlavaan()` gains an `sn_fit_ngrid` argument to control the number of grid points per dimension when fitting skew-normal marginals (default 21).
* `inlavaan()` now supports `sn_fit_sample = TRUE` for defined parameters, fitting a skew-normal approximation to their posterior marginals based on drawn samples.
* `plot()` method gains improved visualisation options.
* `priors_for()` now supports the `[prec]` scale qualifier for variance parameters (`theta`, `psi`), placing the prior on the precision scale with automatic Jacobian adjustment.
* `sampling()` and `simulate()` gain a `silent` argument to suppress informational messages.
* `summary()` now includes 25th and 75th percentile columns.
* `vcov()` now returns the covariance matrix of the lavaan-side parameters and supports a `type` argument for choosing between sample and Laplace covariance.

## Bug fixes

* `marginal_correction = "shortcut"` no longer produces incorrect volume corrections.
* `qsnorm_fast()` no longer incorrectly handles sign symmetries.

# INLAvaan 0.2.3

* Improved axis scanning, skewness correction, and VB mean correction routine.
* Bug fixes for CRAN.
* Updated README example.

# INLAvaan 0.2.2

* Under the hood, use lavaan's MVN log-likelihood function to compute single- and multi-level log-likelihoods.
* Added support for multi-level SEM models.
* Added support for binary data using PML estimator from lavaan. NOTE: Ordinal is possible in theory, but the package still lacks proper prior support for the thresholds.
* Added support for `missing = "ML"` to handle FIML for missing data.

# INLAvaan 0.2.1

* Support for lavaan 0.6-21.
* Implemented variational Bayes mean correction for posterior marginals.
* Defined parameters are now available, e.g. mediation analysis.
* Prepare for CRAN release.

# INLAvaan 0.2

* INLAvaan has been rewritten from the ground up specifically for SEM models. The new version does not call R-INLA directly, but instead uses the core approximation ideas to fit SEM models more efficiently. 
* Features are restricted to **normal likelihoods only** and continuous observations for now.
* Support for most models that lavaan/blavaan can fit, including CFA, SEM, and growth curve models.
* Support for multigroup analysis.
* Added PPP and DIC model fit indices.
* Added prior specification for all model parameters.
* Added support for fixed values and parameter constraints.
* Initial CRAN submission.

# INLAvaan 0.1

* Used `rgeneric` functionality of R-INLA to implement a basic SEM framework.


### Development audit: standalone core continuation (not a release)

- Independent INLAvaanCore research-only log-domain score candidate passed bounded high-precision synthetic checks on GCC and Clang; existing R and public fast path unchanged.
- Hardened offline snapshot verification and preserved fixed-ladder SMC synthetic nonpasses; no CRAN or posterior release claim. v61 Political Democracy initialization replay remains pending.

- v61 targeted Political Democracy ML covariance normalization repair: all three corrected fits pass the original numerical gates; direct full-initializer covariance equality and frozen-probe scatter decomposition verified. Historical v60 failure retained; full build/release gates remain open.

- Round 2/3 standalone research: centered binary64 score, score-only inference and a restricted one-factor vertical slice pass scoped numerical pilots; nonlocal active-plane posterior refinement failures retained. No production dispatch or posterior/release acceptance.

- Research-only Round 4 native core progress: bounded adaptive quadrature, numerical uncertainty status, restricted multifactor carrier and skew-normal summary oracles; no R production changes. First actual frozen comparison and offline fixture host trial dispatched; results pending.

- Round 4 actual Linux development fixture and scoped frozen-state comparisons pass; centered research fallback remains off production dispatch; posterior accuracy gates unchanged.

- Round 5 research: actual archived binary native fits pass independent finite-rule checks; actual balanced structured importance proposal remains REVIEW. Experimental dispatch and inference components in standalone core; separate opt-in snapshot branch is source-only. No production behavior change.

- Historical binary GH81 fit equivalence accepted within saved mode/covariance/Laplace scope; rolling current-upstream compatibility is tracked separately. No production behavior changes.

- R6 research: actual balanced loading-ridge proposal materially improves replication but remains REVIEW; bounded standalone corrected pipeline, GCP and cancellation development. Separate historical/current-upstream integration branches awaiting host validation. No production behavior change.

- Actual Linux historical and current-upstream snapshot builds, installation and bounded regressions passed; strict package-check gates remain REVIEW. No production behavior change.

- R7 research: support-preserving balanced ridge proposals fail reliability; bounded Taylor terms pass. 0.4.2 source baseline synchronized, historical check remediation prepared. Host gates pending; no production changes.

- R7 actual Linux checks: matched upstream 0.4.2 and integration both Status: OK; historical integration zero errors/warnings, one remaining code-analysis NOTE; both plotting routes pass. No production merge.

- R8: frozen binary Stein diagnostics remain REVIEW; opt-in saturated-means curvature component and historical sampling/core resolution candidates prepared, host validation pending. No production merge.

- R8 actual Linux opt-in curvature fits and strict changed-candidate package check passed. Historical initializer repair and remaining comparison harness pending; actual nonstrict showcase HTML rendered without missing v56 evidence.

- R8 repair1: remaining bounded inference-stage checks passed; historical original NOTE issues resolved, single new test error repaired pending strict check.

- R8 final historical Linux strict package check Status: OK, 2321 passing assertions, zero failures. Both tested integration branches now have clean Linux development checks; no production merge.

- R9 development: new bounded structural binary target, positive-tail experiment nonpass retained, additive cancellable score, bounded Taylor and new v26.12.04 integration candidate. No production merge or new posterior acceptance.
