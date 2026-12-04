# INLAvaan native audit: reconciliation checkpoint (2026-12-01)

Status: **development / not independently certified**. Do not squash, merge, rebase or push to PR #21. All changes are descendants of the isolated audit branch. R/Rcpp compilation has not been available in the audit environment.

## Frozen inputs

| Branch | Commit |
|---|---|
| haziqj/main | 8daf2daccf38ffcae3fa03ac4e5e6374e0320569 |
| haziqj/corr | unavailable: branch endpoint returned 404 and branch listing did not include corr |
| haziqj/cpp_port | b1874b96dd32ee42d30f00ffe88fd65f89c81fd9 |
| AlexandreBSimas/cpp_port (PR #21) | cb84fa6a3e3bf3791e24f671e2b208c9b5bc8e1b |
| previous audit checkpoint | 1dafe4fe220af5fd514c4ef1cbe4d7eca529a9da |
| current code checkpoint | 8ccb68bbd983cd67959b5668107cde25de5148b1 |

Haziq's June 10 PR #21 comment identified corr and his cpp_port as pointing at the same commit at that time. This is evidence for a historical common baseline, NOT verification of corr today. No substitute corr revision has been invented. Request an exact SHA or archive if subsequent corr changes exist.

The accompanying branch-inventory.tsv enumerates every tracked blob and its exact SHA across the four obtainable source snapshots (including development code); '-' means absent. Upstream cpp_port to main differs in 266 files, upstream cpp_port to fork cpp_port in 52, fork cpp_port to previous audit in 15. This is a complete file-level inventory, not a completed line-by-line mathematical certification.

## Reconciliation decisions

| Area | Observed source differences and action |
|---|---|
| Architecture | main uses an inlavanilla adapter/vendor R inference implementation, while the fork ports kernels to C++/RcppEigen and maintains its own native dispatch. Preserve native architecture. Do not wholesale import engine or rebase. Review algorithms independently. |
| GCP | main removed GCP. Historical cpp_port and fork retain precision-graph construction. Preserve all existing functions. Fixed structural Cholesky mask and derivative caching; added separate covariance-graph experimental parameterization. Sparse SEM graph issue remains open. |
| Parameter mapping | upstream main includes cached transforms and wider constraints support. Fork has native transforms, packed/free indexing, and GCP Jacobians. Fixed sparse prior gradient assembly. Need exact mixed fixed/free covariance scaling and equality constraints audits; vectorized Jacobian reuse is suspect. |
| Priors | main uses normalized truncated normal variance priors, explicit scale semantics and validation. Reconciled normalization, normal/gamma var/SD/precision scales and sampling in existing R/native code. Need compiled equivalence across all scan/VB/optimization call sites and joint GCP support normalization. |
| Marginals | main offers improved skew-normal moments and linear/plain/exact/laplace marginal scans. Selectively incorporated stable skew-normal moments, preserving API. Conditional positive quadrature added separately. Need actual native end-to-end comparisons and diagnostics. |
| Multilevel | upstream main contains moment likelihood and gradient kernels, random slopes, fixed-x correction. Prior isolated work fixes candidate multilevel derivatives; 50 mathematical configurations checked independently. Need lavaan-based compiled tests, random slopes and mediation before acceptance. |
| FIML / constraints / composites | upstream has newer support. Review and port only validated relevant functionality. Not incorporated wholesale; not certified. |
| Interfaces / diagnostics | main adds controls, LOO/WAIC, prediction and diagnostics and changes dependencies. Retain fork API, including theta_star_trans restoration; defer wider interface changes pending compatibility tests. |
| Binary | existing public binary path remains PML. New full-likelihood and adaptive marginal prototypes are not yet connected to that public path. Never silently label PML as full likelihood. |
| Numerical optimization | previous checkpoint replaces silent invalid Hessian repair with rejection; GCP cache disabled for perturbed states; stable LU log determinant. Need compiled Hessian, convergence, invalid-support, line-search and edge cases. |

## New code checkpoints
- f089edaf91d2ff2852024cadc9b9061034179f3a: GCP Jacobian and prior score corrections; upstream skew-normal moment improvements.
- f3402a952d7d8a1ed9f16ae9e3c836c3870bcdfe: structural GCP fix, covariance graph candidate, adaptive positive marginal quadrature.
- 8ccb68bbd983cd67959b5668107cde25de5148b1: normalized variance priors across R/native paths.

The original precision graph and covariance graph are not equivalent. For p=3, d0=(3,2,1), chain edges with free Cholesky coefficients (2,2), projecting the precision-graph correlations to the SEM covariance zero pattern gives minimum eigenvalue -0.2780193. The alternative covariance-graph construction guarantees its structural covariance zeros and PD in exact arithmetic, but its prior and integration semantics must be verified before replacing any default.

## Reproducible numerical evidence

Archive numerical-audits.tar.xz contains Python scripts, JSON, and logs from earlier and current audits, including warnings and less successful methods. SHA256: 411e2aaf56bcd234aac55993f12be3409551fdca08d0c9a3828c32a73ae25d4d.

These are independent mathematical calculations, not compiled package results.
- Multilevel score, 50 cases: maximum error 1.3296e-9.
- Binary factor score: maximum error 6.85e-10.
- Rectangle score, 30 cases: maximum error 8.216e-10.
- Covariance pullback: maximum error 2.38e-10.
- Inner Laplace score, 40 cases: maximum error 4.2687e-10.
- Covariance graph, 90 cases: maximum Jacobian error 4.386e-11; minimum eigenvalue 5.13868e-4; maximum fixed-zero violation 2.276e-17.
- Variance prior derivatives, 378 comparisons: maximum scaled error 5.4572e-10; normalization error 1.59e-13.

### Binary full-likelihood outer posterior pilot
Two-item binary model; unknown log-positive first loading and threshold; remaining parameters fixed. Independent deterministic bivariate Gaussian integral and grid reference, and four random-walk MCMC chains with 6000 retained draws per chain after 1000 warmup. Counts rare [2,0,0,18], balanced [14,6,7,13], discordant [1,10,9,2]. Refined 32-to-64-node inner log likelihood differs by at most 1.14e-13 in tested points. Grid 401-to-601 refinement agrees to approximately 1.2e-12 for moments on the same finite box; finite box tail mass is not rigorously bounded.

| Method (marginal TV error) | Rare | Balanced | Discordant |
|---|---:|---:|---:|
| Joint Gaussian | .1118798 | .3915196 | .0776586 |
| Conditional Laplace | .00114516 | .000113812 | .0000192205 |
| Skew-normal fit to conditional scan | .02788958 | .05253561 | .00535254 |
| Fixed positive GH41 | .0000302031 | .00795675 | 1.0513e-8 |
| Adaptive positive GH9 | 5.1179e-7 | below 1e-9 | below 1e-9 |

Small discrepancies below reference tail uncertainty must not be interpreted as certified full-support errors. Conditional Laplace pilot took roughly .50-.60 seconds per scan; adaptive GH9 approximately .50-.61 seconds total. Timings are illustrative, not production-scale performance. MCMC classic Rhat 1.00032/1.00204/1.00011; mean differences within about two batch-means MCSEs. This is not a high-dimensional benchmark. The earlier fixed inner 81-node GH reference had detectable approximation bias; retained, not treated as truth.

## Release-blocking gates
1. Local compiled R/Rcpp build and full test suite, retaining every failure, warning, and version.
2. Independent checks of complete R/native objectives, gradients, Hessians, transformations, fixed non-unit variances, shared/equality constraints, GCP dense/sparse graphs, PD support and prior sampling. Resolve potential vectorized reference-Jacobian reuse, correlation clipping semantics, joint normalization, GCP inverse sampling and scan prior curvature.
3. Multilevel/mediation and fixed-x tests, missing-data, multigroup, random-slope cases and original PR examples; compare with lavaan and upstream references as appropriate.
4. Integrate full binary likelihood explicitly, with honest fallback and robust diagnostics; evaluate identifiability, high-dimensional integration, rare events, accuracy/cost and MCMC with more parameters. Compare conditional Laplace, skew-normal, positive adaptive corrections; do not infer accuracy solely from skewness.
5. Audit optimization and posterior summaries in compiled end-to-end models; no release on invalid Hessian, non-convergence or unsupported graph configurations.
6. Obtain corr exact revision if possible and reconcile any unreviewed work.
7. Separate independent audit of pinned final candidate, then prepare a single final PR commit only with explicit approval. This checkpoint is not that candidate.
