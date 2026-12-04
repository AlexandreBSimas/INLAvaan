# Scientific covariance support and prior normalization

Let the raw unrestricted prior kernel be \(\tilde p(\theta)\), with all specified Jacobian factors, and let \(\mathcal S\) denote the installed scientific covariance support. The missing constant for this restricted kernel is
\[
 A=\int \tilde p(\theta)\mathbf 1_{\mathcal S}(\theta)\,d\theta.
\]
A normalized scientific-support prior is \(\tilde p\mathbf 1_{\mathcal S}/A\); a log joint integral must therefore subtract \(\log A\). This does not correct Laplace, VB, or copula approximation error. If the model has other support restrictions, their normalization is a separate question.

## GCP edge coordinates

For a graph with free edge correlations r, consider positive-definite completions C of the partially specified correlation matrix (fixed unit diagonal and edge entries). The set of feasible PSD completions is compact. If a PD completion exists, the maximum of log det C exists in the interior (log det tends to negative infinity at a singular boundary), and is unique by strict concavity. Its first-order equations are (C^{-1})_ij=0 at every unspecified off-diagonal entry. This is exactly the precision sparsity of the legacy GCP.

Conversely, the precision-graph correlation matrix obtained by legacy GCP is such a unique maximizer. Given a correlation C with this precision sparsity, let L be the lower Cholesky factor of C^{-1}. Positive diagonal scaling D with D_ii=d0_i/L_ii gives precision D C^{-1} D=(DL)(DL)^T; the normalized inverse is again C, and DL has the prescribed Cholesky diagonal. This proves existence and uniqueness of the raw GCP coordinates for each interior completable edge vector. The free nonedge completion Hessian of log det is strictly negative definite; the implicit function theorem gives a smooth completion on the open edge domain, and the Cholesky and scaling maps are smooth. Hence the edge-coordinate map is a diffeomorphism there. Its square Jacobian in the existing prior converts it into the specified product density restricted to completable edge vectors. No GCP substitution is necessary.

When all installed associated variances are positive, a scientifically positive-definite covariance matrix, scaled by its SDs, provides a PD completion of its GCP edge correlations (including the case of fixed nonzero nonedges). Exact deterministic zero rows require separate care; GCP free incident covariances need positive variances. Singular active blocks lie on a measure-zero boundary for the unconstrained continuous, nondegenerate cases considered here. Tied GCP coordinates are explicitly rejected in the current implementation.

## Ordinary coordinates and actual kernel

The ordinary likelihood uses rho=tanh(theta), but the prior uses s*rho, s=1-1e-6. For boxed beta(a,b), the raw independent rectangular mass is P((1-s)/2 < U < (1+s)/2), U~Beta(a,b). Sample from this truncated beta law and map rho=(2U-1)/s. The native beta density constant is exact log(2); R uses the rounded 0.69314718, retained as a known tiny multiplicative factor in the diagnostic. Variance priors are normalized on their declared variance, SD, or precision scale. Fully proper other independent coordinates integrate out for scientific covariance support. Shared covariance rows retain the representative-row convention (not invariant under all orderings).

The implemented estimator uses positive independent shifted Sobol rules or IID draws, reconstructs the packed scientific covariance coordinates, and measures support probability. Replicate uncertainty is not a rigorous error bound. All-zero or all-one acceptance is REVIEW, not proof of zero or full mass. No default evidence correction or prior change until validated. Additional inequality constraints, cross-type ties, multilevel and missing priors are excluded.

## Exact fixtures

With unit variances and only two free correlations forming a three-node chain, support a^2+b^2<1 yields mass pi/4 under independent Uniform(-1,1). For a dense 3x3 correlation matrix, conditioning on two correlations a,b gives third-correlation interval ab +/- sqrt((1-a^2)(1-b^2)), giving volume pi^2/16 relative to the cube. The ordinary uniform prior kernel multiplies these masses by s^2 and s^3 respectively. Shared covariances with fixed differing variance products have support equal to the intersection of their allowable intervals. These constants distinguish support mass from arbitrary posterior approximations.
