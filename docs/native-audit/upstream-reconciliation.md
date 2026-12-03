# Selective upstream reconciliation — checkpoint 1

Base: b1874b96dd32ee42d30f00ffe88fd65f89c81fd9 (Haziq cpp_port); original fork PR head cb84fa6a3e3bf3791e24f671e2b208c9b5bc8e1b; pinned main 8daf2daccf38ffcae3fa03ac4e5e6374e0320569; current main 416ec811bb3891708f667558fd21ca0b5246e907; audited candidate 44181609e29d26f7181605032bcc74c3c702233c. All are pinned by commit. No rebase. The current main is not a drop-in replacement: it delegates inference to the vendored inlavanilla engine and removes legacy GCP source files. The full source inventory (upstream-reconciliation-inventory.tsv) records all 281 changed paths relative to cpp_port, including 118 changes since pinned main. Blob identity alone does not establish semantic equivalence. The inventory is a review queue, NOT proof of feature parity.

## First portable subset (pending local validation)
- Adapt current upstream R/method-loglik.R and R/method-deviance.R to the native branch's stored DIC fields. Expose raw joint integral explicitly; classical ML plug-in logLik has df and nobs; direct AIC/BIC reject. No dependency on the new engine, ordinal-fit or has_test helpers. Keep prior normalizer opt-in.
- R/method-simulate.R: adopt group sample sizes and packed free-index assignment for repeated equalities, pack theta draws for truth attributes. Add explicit scientific covariance support before generation. Existing conditional-x, random-slope and ordinal simulation semantics are not ported by this change.
- R/compare.R: preserve compatibility of output columns, label raw logBF differences as unnormalized. Do not silently normalize or certify evidence.

## Remaining dependency groups
1. Scientific target/matrix maps: centring, constraints, composites, ordinal, fixed-x/FIML, random slopes and two-level kernels. Compare model equations, prior coordinates, derivatives and numerical oracles before transferring code. Candidate native likelihood has fixes not present in upstream, so wholesale copy is unsafe.
2. Engine interface: upstream inlavaan-control, argument normalization, vanilla-* and engine-adapter. Preserve the existing native C++ inference, analytic gradients, GCP, support corrections and binary full-likelihood research. Plan compatibility adapters rather than overwrite.
3. Predictive scoring: LOO/WAIC, casewise log likelihood, cluster units, fixed-x and missing data. Require independent summed likelihood checks and target-consistent support; not just port print methods.
4. Public interface: update, parameterestimates, residuals/fitted, new diagnostics, syntax helpers, docs and examples. Port isolated changes only when prerequisites are satisfied.
5. Upstream test inventory: run portable tests under adapted API, record unsupported tests rather than count as passed. Retain candidate 1220-assertion baseline and all previous negative evidence.
6. Final showcase: same-target posterior agreement and timing, not comparing distinct likelihoods/priors. Full upstream reconciliation and binary posterior inference remain open.

Do not push to original cpp_port or rebase onto main. All substantive changes remain in the audit branch until independent review and explicit approval of the final single PR commit.

## Checkpoint 1 local results and dispatch repair

v30 multigroup simulations and raw comparison label PASS; evidence method experiments ERROR before arithmetic because stats::logLik is S3 and the package only registered S4 methods. Plain lavaan has the same namespace-qualified failure. Preserve the original failures and accepted simulations. Register INLAvaan-specific S3 and S4 methods sharing implementation; plain lavaan remains on its own API. Numeric verification pending; full upstream parity remains open.

## Checkpoint 2: predictive scoring foundation

Checkpoint 1 accepted in v31. Implement internal pointwise factorization and quadratic predictive integral primitives before integrating upstream LOO/WAIC. Grouped missing-pattern likelihood and complete fixed-x subtraction must sum to fitted target at every checked state. No-meanstructure factorization is not a deletion target; upstream centring/deletion convention needs explicit study. Reject unsupported weights, multilevel, conditional.x, PML and fixed-x FIML. Distinguish Gaussian surrogate existence from exact predictive accuracy. Future work: analytical score and Hessian transfer, native batch implementation, small independent refits, cluster likelihood decomposition, public API and tests.

### Checkpoint 2 acceptance — v32 plus targeted v33 (2026-12-02)

- v32 archive `inlavaan-local-results-20261202T200454Z-23186.zip`, SHA256 `ee4488849addbb1f344f4758b59c71846805444bee5ac203efe6f11c9c190877`, candidate `6541c929707e27528328b206571d57f6a89a0e18`: seven of nine stages passed, with a common focused/full quadrature-oracle error; full 1254 and focused 690 assertions passed, no failed assertions or warnings, two optional full skips. Seven row fixtures at three states each and the independent quadratic fixture passed. Max summed likelihood discrepancy 3.18323145620525e-12; max row discrepancy 7.105427357601e-15; independent quadratic integration discrepancy 4.44089209850063e-16. Preserve original failed oracle (separate exponentiation, Inf * 0).
- Test-only repair `fb69492bb3e30d190ce2c2f285521d01442fac83`; only test-predictive-row-audit.R changed, no implementation or statistical target changes. v33 archive `INLAvaan-v33-20261202T201102Z.zip`, SHA256 `174cfff99c574f467f32ab85b370b14acdd5dfd9ff767343948ba20fb7a4686e`. ZIP CRC and all 8 manifest hashes verified, no unlisted substantive entries (macOS AppleDouble metadata excluded). Both pins match; corrected test blob `7a5e96a936c30e697194eed0460df6925db5a9bd` matches both archive and GitHub. R 4.6.1, lavaan 0.7-3, testthat 3.3.2, arm64 macOS.
- Targeted replay passed all 14 assertions (8 quadratic, 6 row factorization), zero failures, errors, warnings or skips, 0.022 + 0.175 s test runtime. Wrapper exit 1 is preserved: final assertion incorrectly required sum(d$passed)==13, rather than 14. The complete corrected test results and log establish the scoped acceptance; no rerun of this wrapper or already accepted v32 experiments is warranted.
- Decision: accept internal row factorization and Gaussian quadratic integral primitives within tested scope, not full upstream parity, native pointwise derivatives, original-posterior predictive accuracy or public LOO/WAIC. Do not claim a fresh clean full-suite run on the repaired commit. No rebase or original PR changes.

### Checkpoint 3 design — exact pointwise derivatives (not implemented or validated)

For each observed pattern use Sigma=L L^T, z=L^{-1}(y-mu), a_i=L^{-1} mu_i, B_i=L^{-1} Sigma_i L^{-T}, with analogous a_ij and B_ij for second derivatives in the fitted theta coordinates. The normalized Gaussian log likelihood has score

    s_i = a_i^T z + (z^T B_i z - tr(B_i))/2

and signed observed Hessian

    H_ij = a_ij^T z - a_i^T a_j
           - a_i^T B_j z - a_j^T B_i z
           + tr(B_i B_j)/2
           - z^T (B_i B_j + B_j B_i) z/2
           + (z^T B_ij z - tr(B_ij))/2.

This is the chain-rule target, not a Gauss-Newton or Fisher approximation. Transfer the existing scientific moment derivatives and exact theta map (including GCP second derivatives and equality packing), rather than changing prior coordinates. For complete fixed-x the empirical covariate marginal used by the checked factorization is parameter-independent; verify that premise and summed derivatives before accepting. Missing patterns require restriction before factorization; centered rows remain a fitted-likelihood factorization, not case deletion. Empty observed pattern contributes zero. Do not add prior/Jacobian terms to individual likelihoods.

Gate: test a nonlinear moment map with independent finite differences and mixed directions; then compare per-case score/Hessian and their sums with independently evaluated fitted likelihood derivatives for ordinary and GCP CFA, multigroup equalities, FIML and fixed/random-x. Check multiple step sizes and off-mode points, signed Hessian (no clipping), symmetry, and exact case ordering. Only after validation, implement batched native contractions with one Cholesky per pattern, reusable whitened moments, and streamed row batches (avoid an N*p*p tensor where possible). Measure runtime/memory. Public LOO/WAIC additionally requires deletion-target semantics, independent refits and posterior predictive reference accuracy, especially near nonintegrable quadratic tails.


### Continuity review: missing fourth source and expanded closure gates

Original scope includes Haziq's `corr` branch in addition to upstream `main`, upstream `cpp_port` and the original fork `cpp_port`. Upstream repository: `haziqj/INLAvaan`; original PR [#21](https://github.com/haziqj/INLAvaan/pull/21). Earlier attempts could not retrieve corr; a fresh upstream branch search on 2026-12-02 returned no corr matches. No independently pinned corr source is presently established. The existing inventory is NOT a completed four-source comparison. Obtain an authenticated source ref/archive if available, review and record its differences without rebasing or changing the original PR. Continue all independent work in the meantime.

The full closure checklist is in IMPLEMENTATION_LEDGER.md, section "Multi-pass continuity audit". In particular, reconcile `compare_mcmc()` and posterior correction/sampling APIs, validate binary full-target skewness/VB and native derivatives before public dispatch, and complete the single reproducible showcase (all applicable comparators, faceted posterior densities, JS and variance/tail/dependence metrics, controlled timings) before independent audit. A documentation review is not new implementation evidence.


### Checkpoint 3A candidate — reference derivative contraction

Commit `9479b80c` implements the exact Gaussian row contraction given supplied moment jets in a common coordinate system. It is not yet a fitted SEM derivative provider. The independent Python implementation of the formulas passed the deterministic nonlinear fixture at all three states and two finite-difference steps (maximum score 2.09612e-7, Hessian 1.13272e-6). Separate random fixture also passed. R execution and fitted-model transfer remain pending; the targeted v34 test will exercise the actual R source. No changes to GCP or likelihood. Subsequent gates: exact moment jet construction and theta chain rule, case and sum comparisons at fitted/off-mode states, native batch acceleration, independent deletion/refit accuracy and public interface.


### Checkpoint 3A acceptance and 3B candidate

v34 accepted: 41/41 actual R assertions, exit 0, no errors/failures/warnings/skips; verified archive and pins recorded in implementation ledger. Proceed to exact LISREL scientific-coordinate moment jets. For T=(I-B)^(-1), T_i=T B_i T and T_ij=T_i B_j T+T_j B_i T (affine B). Set A=lambda T, Sigma=A psi A^T+theta_residual and mu=nu+A alpha; apply exact second-order matrix product rule. v35 introduces dense bounded reference implementation and fitted single-level row bridge with explicit lavaan moment/likelihood equality checks. Fixed-x excluded until derivative target checks; no theta/GCP chain-rule claim. Local validation pending. Native efficient implementation remains a subsequent gate.


### Checkpoint 3B acceptance / 3C ordinary map candidate

v35 accepted: 142/142 R assertions, all three groups, exit 0; verified archive and pins in ledger. v36 implements exact ordinary packed parameter map jet J=dx/dtheta and H_k=d²x_k/dtheta², using actual per-row inverse transform functions, product/sqrt rules and first-representative scientific output. Pull back likelihood score by J^T s and Hessian by J^T H_x J + sum_k s_k H_k; applies also to summed rows. Explicitly reject GCP blocks and multilevel; supported single-level LISREL bridge still excludes fixed-x. Dense reference memory screen, no production performance claim. Tests pending actual R execution; GCP sparse-fill/inverse/normalization derivatives, fitted equality/missingness and native acceleration remain open.


### Checkpoint 3C acceptance / 3D GCP candidate

v36 accepted (75/75 R assertions, exit 0, archive hashes in ledger). v37 differentiates the original GCP map: sparse fixed-diagonal Cholesky fill, Q=L L^T, V=Q^-1 with V_a=-V Q_a V and V_ab=-V Q_ab V - V_a Q_b V - V_b Q_a V; normalize by V_ii^(-1/2)V_jj^(-1/2) with all mixed second terms. Embed block jets in packed map before covariance scaling, retain tied-edge refusal and representative-row semantics. Verify value against legacy gcp_to_corr and compare first derivatives to existing Jacobian and second derivatives to finite differences. New fitted GCP bridge uses complete likelihood pullback. R validation pending, including regression of refactored ordinary map. Scientific support guard remains essential; a PD full GCP correlation does not certify its scientific structural projection. No public scoring, GCP target replacement or native acceleration claim.


### Checkpoint 3D acceptance / 3E fitted coverage candidate

v37 accepted (549/549 actual R assertions including ordinary regressions, exit 0; archive provenance in ledger). Complete fixed-x reference bridge now checks that the implied covariate mean/covariance equal the fixed empirical values and that their scientific first/second derivatives vanish, then subtracts that constant row density only. Tests compare to direct conditional Gaussian density using the Schur complement. v38 extends fitted coverage to multigroup loading equalities, FIML (not fixed-x FIML), fixed/random-x mediation and centered CFA, with actual error logs and mixed directions. No change to production likelihood or GCP. R execution pending. Remaining: efficient native contractions/coordinate derivative representation, deletion/refit and posterior accuracy gates, multilevel cluster units and unsupported cases before public scoring.


### Checkpoint 3E acceptance / 4A native contraction candidate

v38 accepted with all 285 assertions and 84 derivative comparisons; observed maxima and archive provenance in ledger. Native prototype keeps the exact signed Hessian in whitened coordinates. For each pair a,b, H_ab(z)=c_ab+l_ab^T z+z^T M_ab z, where c=-a_a^T a_b+(tr(B_a B_b)-tr(B_ab))/2, l=a_ab-B_b a_a-B_a a_b, M=(B_ab-B_a B_b-B_b B_a)/2. Thus sum H_ab=n*c+l^T sum(z)+tr(M sum(zz^T)), without forming a row Hessian tensor. Optional row outputs use the same coefficients. This is only the native contraction of supplied dense moment jets, not yet native SEM moment/coordinate derivative construction or public scoring. Standalone prototype and same-jet regression/timing gate pending local compile. No changes to existing package dispatch or GCP.


### Checkpoint 4A acceptance / 4B fitted native reference candidate

v39 accepted: 144/144 actual assertions, all 53 scaled gaps below 1e-10 (max 8.28678e-14), isolated aggregate kernel median speedups approximately 43 and 32.4 times; exact timings and provenance in ledger. v40 connects the unchanged native contraction to fitted supported LISREL models. For group g, restrict scientific x to indices I_g occurring in its affine matrices, compute moments and derivatives only in that subspace, then pull scores/Hessians back through J[I_g,] and H_k for k in I_g. Shared free indices are summed through group contributions, not discarded or averaged. This reduces group moment-jet storage from proportional to p_g^2*q^2 to p_g^2*|I_g|^2, but the global R map remains dense and full row outputs are still optional bounded allocations. Verify native fitted results against accepted reference at two states in seven configurations. Actual execution pending, no new speed claim. Fixed-x FIML, clusters, centered deletion, native on-demand moment/map construction, independent refits and public scoring remain open.


### Checkpoint 4B acceptance / 4C native moment jet candidate

v40 accepted: 408 assertions, 130 scaled gaps, maximum 1.1733901088457447e-13; all seven fitted configurations, two states, group compression 34 to 19/21. Median complete derivative bridge speedups 3.25–16.78x (not full inference); provenance and exact medians in ledger. v41 uses A(I-B)=Lambda to compute A_i=(Lambda_i+A B_i)T and A_ij=A_i B_j T+A_j B_i T for affine scientific matrices. With U=A Psi, U_i=A_i Psi+A Psi_i and U_ij=A_ij Psi+A_i Psi_j+A_j Psi_i, exact Sigma_ij=U_ij A^T+U_i A_j^T+U_j A_i^T+U A_ij^T. Mean derivatives follow the analogous product rule. No intermediate second-order tensor, but final moment output still dense. Prototype provider is opt-in within the experimental fitted bridge, not production. Local compile and comparison pending. Next: structured map derivatives and eliminating dense final moment/row output allocations for predictive scoring; independent refits and posterior accuracy before public dispatch.


### Checkpoint 4C acceptance / 4D structured coordinate map candidate

v41 accepted, 510 assertions, 48 moment and 130 fitted gaps, maxima 8.33501e-17 and 2.50652e-14; within-run derivative bridge median speedups 2.67–7.78x over v40, not full inference. Full provenance and medians in ledger. v42 stores each scientific output's derivatives on its exact local support (ordinary scalar, up to three ordinary covariance inputs, or legacy GCP block plus variance inputs). For active group output indices I_g, let U_g be the union of their input supports. Compute J on I_g x U_g, H_theta on U_g x U_g via the full second-order chain rule, adding each local map Hessian only on its own support; scatter into global output. No global coordinate Hessian tensor. Dense block GCP derivatives, final scientific moment tensors and requested global row outputs remain. Validate against accepted dense map and v41 bridge, including large ordinary fixture and timings; R gate pending. Future bounded predictive scoring, on-demand final moment contractions, refits and posterior accuracy remain open.


### Checkpoint 4D acceptance / 5A bounded quadratic integration candidate

v42 accepted (584 assertions, 202 logged comparisons exactly zero; q=400 structured object 362480 bytes, 800 numerical entries vs 64160000 dense). Mixed runtime results retained in ledger. v43 uses the exact marginal Gaussian on the group's unrestricted support U_g, not a conditional covariance: for a quadratic depending only on theta[U_g], its Gaussian integral is unchanged by integrating out all other coordinates. Construct each group moment jet and local map once, consume native scientific row Hessians in bounded chunks, apply full local chain rule and reuse chol(Omega[U_g,U_g]) for scalar quadratic integrals. Separate nonexistence flags, no curvature clipping or silent fallback. Local eigen extrema omit the extra zero modes of full whitening. Centered likelihood explicitly refused as a deletion target. Fixed-x FIML and cluster units still unsupported. Dense final moment arrays, repeated per-chunk observed-pattern factorization and per-row R integration remain. Test equivalence to full row reference, not actual posterior accuracy. Explicit Gaussian carrier only; independent refits/posterior accuracy and production dispatch remain open.


### Checkpoint 5A acceptance / 5B actual posterior pilot

v43 accepted (640 assertions, 162 gaps max 3.50103e-15, all 24 batch records within bounds). v44 moves to independent posterior accuracy for a proper two-coordinate regression. With t=log variance, slope prior N(0,4), conditional slope posterior variance v/(sum x^2+v/4) and mean sum xy/(sum x^2+v/4). Integrate the normalized Gaussian slope analytically; refine positive one-dimensional quadrature for full/deleted log normalizers and predictive moments. Validate fitted target and raw analytic joint curvature before using stored mode/covariance. Compare actual posterior lpd, WAIC penalty, CPO (full/deleted evidence ratio plus direct deleted prediction) and nonlinear Gaussian-carrier lpd/WAIC against quadratic/first-order outputs. Inverse likelihood under unconditioned Gaussian slope/log variance carrier diverges for any nonzero x: conditional slope variance positive, and for sufficiently negative t the positive quadratic in b exceeds Gaussian decay. Thus do not interpret finite quadratic CPO as actual Gaussian-carrier inverse expectation. Pilot statistical error thresholds are descriptive; preserve adverse results. Actual R execution pending; no general accuracy or public API claim.


### Checkpoint 5B numerical acceptance / statistical REVIEW / 5C candidate

v44 numerical gate 63/63, but small/outlier statistical approximations fail; outlier quadratic log CPO error 9.10698, despite finite quadratic integrals. Preserve no-default conclusion. v45 uses separately adapted full/deleted positive Gaussian quadrature of the actual verified two-coordinate target, not Gaussian-carrier inverse expectation. Reuse frozen v44 case references, assess full and deleted normalizer ratios, direct deleted predictions, lpd and pWAIC, refinement and Laplace baseline. Preliminary Python feasibility passed at order65; actual R execution pending. This is a low-dimensional pilot, not general SEM refit or scalable high-q default. See NATIVE_PORT_TECHNICAL_REPORT.md for consolidated mathematical findings and efficient binary fitting roadmap.


### Checkpoint 5C numerical REVIEW / 5D targeted refinement

v45 all evidence-ratio/reference accuracy gates pass (max CPO error 2.17181e-10), but direct deleted prediction on outlier 12 exceeds unchanged 1e-7 consistency tolerance (1.085485e-7), exit 1. Preserve original failure. v46 refines only that deleted expectation with positive 97/129-order rules against frozen original ratio and reference. See technical report section 13 for actual R results and proposed scalable deletion-specific Newton warm-start; no general LOO or binary release claim.


### Checkpoint 5D acceptance / 5E low-rank deletion pilot

v46 accepted, original v45 direct failure repaired at orders97/129 without tolerance change; max refined ratio gap 4.72294e-10. v47 investigates exact rank-two signed local deletion precision updates for multivariate Gaussian regression, reusing full precision factor and small reduced PD check, followed by actual deleted-target safeguarded mode refinement. Frozen 104 cases plus 148 new multivariate deletion cases with independent SVD/log-variance reference. Report one-step and refit errors, mode/evaluation costs; no general SEM or public scoring claim. See technical report section 14. R execution pending.

### Checkpoint 5E acceptance / 5F actual fitted SEM transfer

v47 passed 252 cases; refined Laplace pilot max error .0192572, one-step outlier nonfinite and stress error .658222 retained. v48 checks actual independently refitted SEM target/mode/Laplace equivalence, not exact posterior accuracy. No assumed rank-two SEM update. See report section 15; binary posterior correction remains a priority.

### Checkpoint 5F target equivalence / stationarity REVIEW / 5G targeted polish

v48 all six target comparisons pass; five full refit-equivalence gates pass, ordinary case9 stationarity 1.5296883e-4 misses unchanged 1e-4 gate despite BFGS convergence. Preserve exit1. v49 reconstructs only case9 and checks raw-curvature safeguarded Newton polishing against unmodified independent refit and frozen v48 evidence. See report section 16. Actual R pending; binary correction work remains next priority.

### Checkpoint 5G accepted / binary posterior correction resumes

v49 passes unchanged stationarity/refit gates; combined v48/v49 six accepted. v50 isolates positive conditional Student integration inside frozen mixture RQMC and validates actual binary target slices before end-to-end frozen posterior comparisons. No new public predictive or binary release claim.

### Binary posterior component v50 accepted / v51 adaptive slice refinement

v50 numerical contract passes, conditional SD/skew improve at all tested matched budgets but mean/normalizer trade-offs and slow balanced_5 slice convergence retained. Frozen v11/v12/v17 archives missing from Downloads; full posterior gate blocked on recovery. v51 tests adaptive positive panels on one frozen difficult slice and a new analytic mixture, with full evaluation counts. See technical report section 18. No production claim.

### v51 REVIEW / reference archives recovered / v52 candidate

v51 completed synthetic adaptive budgets but failed on inherited scalar names (mean NA); binary slice never started. Original exit1 retained. All three frozen reference archives recovered by local scanner with exact SHA matches; object schemas still pending. v52 recovers final synthetic mean from saved nodes, fixes naming, runs only unexecuted slice and inspects reference schemas without repeating MCMC. See report section 19.

### v52 accepted / v53 frozen full binary posterior pilot

v52 exits 0/0/0; recovered mean 7.27e-15 error and difficult binary slice skew 2.33e-12 final; pilot passes at 522 total evaluations. All three member hashes and schema records verified locally. v53 recovers original balanced chains and rare fresh proposal too, uses frozen v12 independent pilot/proposals for matched joint/fixed conditional/panel conditional comparison against pooled balanced and rare references. No repeats of MCMC or proposal training; no production claim. See report section 20.

### v53 numerical contract accepted / posterior REVIEW / v54 proposal pilot

All 12 v53 statistical screens REVIEW; joint RQMC wins max SD at equal budgets. Preserve conditional failures, reuse evaluated joint nodes for fresh posterior and multi-estimand envelope Student mixture training with fixed defensive component; independent matched-budget evaluation. See report section 21. No production claim.

### v54 rare pilot passed / balanced REVIEW / v55 pooled balance pilot

Both rare proposals meet original thresholds, balanced SD still REVIEW despite substantial gains. v55 reuses frozen paired balanced rules for offline plain/balance pooling and one fresh 32768-node mixture validation; no rare repetition or reference retraining. See report section 22.

### v55 numerical contract accepted / balanced REVIEW / v56 offline diagnostic gate

v55 fresh balance fails equal-budget improvement; all three statistical gates REVIEW. Retain rare v54 PASS and all failures. v56 uses zero new calls, existing pooled/fresh rules, reference batch-mean uncertainty and first faceted scientific plots/common-bin Shannon metrics. No new production claim.

### v56 offline accepted / fast binary tier v57

Zero new evaluations, pooled balanced SD .03178075 remains REVIEW; discrete JS and 13-facet plot accepted as interim evidence. Stop proposal-only tuning; v57 tests fixed-covariance cubature mean correction and pilot-calibrated Gaussian/empirical quantile copula summaries on frozen targets. No full VB, skew-normal or speed certification. QMD interim evidence adapter added.

### v57 numerical accepted / fast tier REVIEW / v58 warped full Gaussian VI

All v57 approximation screens REVIEW, both rotated cubature checks fail; empirical copula preserves pilot marginal moments but not full posterior accuracy. v58 bounded full covariance warped VI with positive moment-balanced rule, independent audit and Gaussian oracle; no production claim. See report section 25.

### v58 Gaussian VI REVIEW / v59 opt-in native score bridge

v58 Gaussian oracle and numerical execution passed, both independent variational audits and all four statistical screens REVIEW. v59 integrates existing masked reverse score into internal CFA fitter as opt-in, full output and log-domain fallback preserved. Same target; actual R gate pending. No public binary dispatch. See report section 26.

### v59 Linux score-path accepted / v60 controlled complete fits

All v59 gates passed on Linux; keep opt-in default and unfavorable one-factor timing. v60 uses fresh processes to compare same-version continuous R/native and binary score implementations, with equivalence and memory records. Actual upstream comparisons remain pending.

### v60 six fit configurations accepted / Political Democracy REVIEW / v61 repair

42 workers pass execution, 18/21 pairs meet equivalence. Political Democracy light/full discrepancy retained; candidate correction to ML sample covariance normalization, with nonstandard options deferred to lavaan. v61 uses frozen common probes and prior fits, only corrected native repetitions. Actual verification pending.
