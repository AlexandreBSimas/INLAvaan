# Native binary audit checkpoint — 2026-12-01

Working branch only. Original PR #21 head: cb84fa6a3e3bf3791e24f671e2b208c9b5bc8e1b.
Do not update cpp_port until the complete package passes acceptance.

## Evidence and limits
Independent Python/SciPy mathematical tests (not compiled Rcpp tests):
- 50 multilevel covariance pullbacks: maximum absolute discrepancy 1.33e-9.
- Binary factor rule, three items: probability error 1.11e-16 against adaptive integration; probability sum 1; score discrepancy 6.85e-10.
- 30 Gaussian rectangle reverse-mode tests: score discrepancy 8.22e-10; Cholesky pullback discrepancy 2.38e-10.
- 40 factor Laplace score tests: discrepancy 4.27e-10. This checks differentiation of the approximation, not its statistical accuracy.
- Illustrative two-dimensional skewed posterior, conditional on the same fixed 81-node inner likelihood: grid reference mean 0.69806729 and SD 0.7769310; Gaussian mean 0.61864454 and SD 0.61570482; positive conditional 41-node quadrature mean 0.69804054 and SD 0.77687685. Grid-based TV discrepancy 8.46e-6. This is not a full model benchmark or exact likelihood certification.

## Open gates
R and Rcpp build not available in audit environment. New testthat tests have not been executed.
Binary kernels are internal prototypes, not wired into acfa/asem. Existing binary fit remains PML.
Choose a fixed inner rule and method from model structure, never switch at an individual trial point. Refine rule independently and test extreme thresholds/loadings, rare patterns, correlations and larger factor dimension.
Audit fixed/free and nonunit covariance scales, equality constraints, mediation and multilevel behavior, and full chain rules and prior Jacobians in unrestricted coordinates.
For binary public fitting preserve threshold identification and sign conventions; reject unsupported ordinal/missing cases rather than silently substitute PML.
Positive conditional correction is a low-dimensional R prototype; assess sparse/scalable native alternatives for larger parameter dimension and compare tails, joint moments and predictive probabilities to full-likelihood references. Measure runtime and memory.
No release or final squash until end-to-end correctness and accuracy gates pass.
