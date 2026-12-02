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
