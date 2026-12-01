# Experimental positive conditional-quadrature correction to a marginal.
# Inputs are in unconstrained posterior coordinates. log_posterior must
# include all prior/Jacobian terms defining the intended posterior.
# No fallback to a Gaussian marginal is made when integration fails.
# The supplied grid and rule must be refined independently.
binary_positive_marginal <- function(log_posterior, mode, Sigma, j, grid,
                                    order = 15L, max_nodes = 100000L) {
  d <- length(mode)
  stopifnot(is.function(log_posterior), d >= 1L,
            all(is.finite(mode)), identical(dim(Sigma), c(d,d)),
            all(is.finite(Sigma)), isSymmetric(Sigma),
            length(j) == 1L, is.finite(j), j == floor(j), j >= 1, j <= d,
            length(grid) >= 3L, all(is.finite(grid)), all(diff(grid)>0))
  invisible(chol(Sigma))
  k <- setdiff(seq_len(d),j)
  if (length(k)) {
    slope <- Sigma[k,j] / Sigma[j,j]
    C <- Sigma[k,k,drop=FALSE] -
         tcrossprod(Sigma[k,j,drop=FALSE])/Sigma[j,j]
    L <- t(chol((C+t(C))/2))
    rule <- binary_normal_rule(length(k),order,max_nodes)
    positive <- rule$weights > 0
    z <- rule$nodes[positive,,drop=FALSE]
    offsets <- z %*% t(L)
    logweights <- log(rule$weights[positive])
    logproposal <- -length(k)*log(2*pi)/2 -
                   sum(log(diag(L))) - rowSums(z*z)/2
  } else {
    offsets <- matrix(numeric(0),1L,0L)
    logweights <- logproposal <- 0
  }
  logsum <- function(a) {
    M <- max(a)
    if (M == -Inf) return(-Inf)
    M + log(sum(exp(a-M)))
  }
  evaluate <- function(t) {
    x <- mode
    x[j] <- t
    if (length(k)) x[k] <- mode[k] + slope*(t-mode[j])
    vals <- vapply(seq_len(nrow(offsets)),function(i) {
      xx <- x
      if (length(k)) xx[k] <- x[k]+offsets[i,]
      lp <- log_posterior(xx)
      if (length(lp)!=1L || is.na(lp) || lp==Inf)
        stop("Invalid log posterior in conditional quadrature")
      lp
    },numeric(1))
    logsum(vals + logweights - logproposal)
  }
  lm <- vapply(grid,evaluate,numeric(1))
  dx <- diff(grid)
  trap <- c(dx[1]/2,(head(dx,-1)+tail(dx,-1))/2,tail(dx,1)/2)
  logZ <- logsum(lm+log(trap))
  if (!is.finite(logZ)) stop("Marginal normalization failed")
  density <- exp(lm-logZ)
  mass <- density*trap
  mu <- sum(grid*mass)
  sd <- sqrt(sum((grid-mu)^2*mass))
  cdf <- c(0,cumsum(dx*(head(density,-1)+tail(density,-1))/2))
  cdf[length(cdf)] <- 1
  # This is only a boundary-density diagnostic, not a proven tail bound.
  list(grid=grid,density=density,cdf=cdf,mean=mu,sd=sd,
       skewness=if(sd>0) sum(((grid-mu)/sd)^3*mass) else NA_real_,
       log_normalizer=logZ,
       boundary_density_ratio=max(density[c(1,length(grid))])/max(density),
       order=order, nodes_per_grid=nrow(offsets),
       status="experimental: refine grid, order and proposal")
}

# Experimental ridge-following positive quadrature. Refit nuisance coordinates
# at each fixed target value; use the observed conditional curvature as the
# proposal. Do not use this tensor rule unconditionally in high dimension.
binary_adaptive_marginal <- function(log_posterior, mode, Sigma, j, grid,
                                    order=9L, max_nodes=100000L,
                                    log_grad=NULL, stationarity_tol=1e-4) {
  d <- length(mode)
  stopifnot(is.function(log_posterior),d>=1L,length(j)==1L,j>=1,j<=d,
            j==floor(j),all(is.finite(mode)),identical(dim(Sigma),c(d,d)),
            isSymmetric(Sigma),all(is.finite(Sigma)),length(grid)>=3,
            all(is.finite(grid)),all(diff(grid)>0))
  invisible(chol(Sigma))
  k <- setdiff(seq_len(d),j)
  if (!length(k)) return(binary_positive_marginal(log_posterior,mode,Sigma,j,grid,order,max_nodes))
  rule <- binary_normal_rule(length(k),order,max_nodes)
  keep <- rule$weights>0
  z <- rule$nodes[keep,,drop=FALSE]
  lw <- log(rule$weights[keep])
  slope <- Sigma[k,j]/Sigma[j,j]
  logsum <- function(a) {
    M <- max(a); if (M == -Inf) return(-Inf)
    M+log(sum(exp(a-M)))
  }
  assemble <- function(t,x) {
    ans <- mode; ans[j] <- t; ans[k] <- x; ans
  }
  lm <- cl <- residual <- numeric(length(grid))
  # Warm-start in adjacent grid order, also compare the linear proposal.
  last <- NULL
  for (i in seq_along(grid)) {
    t <- grid[i]
    fn <- function(x) -log_posterior(assemble(t,x))
    gr <- if (is.null(log_grad)) NULL else function(x) -log_grad(assemble(t,x))[k]
    initial <- mode[k]+slope*(t-mode[j])
    if (!is.null(last) && is.finite(fn(last)) && fn(last)<fn(initial)) initial <- last
    fit <- stats::optim(initial,fn,gr,method="BFGS",
                        control=list(reltol=1e-11,maxit=300))
    if (fit$convergence!=0L || !is.finite(fit$value))
      stop("Conditional optimisation failed at marginal grid index ",i)
    score <- if (is.null(gr)) cpp_fast_grad(fn,fit$par) else gr(fit$par)
    residual[i] <- max(abs(score))
    if (!is.finite(residual[i]) || residual[i]>stationarity_tol)
      stop("Conditional stationarity failed at marginal grid index ",i)
    H <- stats::optimHess(fit$par,fn,gr)
    if (any(!is.finite(H))) stop("Nonfinite conditional Hessian")
    R <- tryCatch(chol((H+t(H))/2),error=function(e) NULL)
    if (is.null(R)) stop("Conditional curvature not positive definite at grid index ",i)
    L <- backsolve(R,diag(length(k)))
    offsets <- z %*% t(L)
    lq <- -length(k)*log(2*pi)/2+sum(log(diag(R)))-rowSums(z*z)/2
    vals <- vapply(seq_len(nrow(z)),function(h)
      log_posterior(assemble(t,fit$par+offsets[h,])),numeric(1))
    if (anyNA(vals)||any(vals==Inf)) stop("Invalid conditional integrand")
    lm[i] <- logsum(vals+lw-lq)
    cl[i] <- -fit$value+length(k)*log(2*pi)/2-sum(log(diag(R)))
    last <- fit$par
  }
  dx <- diff(grid)
  trap <- c(dx[1]/2,(head(dx,-1)+tail(dx,-1))/2,tail(dx,1)/2)
  logZ <- logsum(lm+log(trap)); density <- exp(lm-logZ); mass <- density*trap
  if (!is.finite(logZ)) stop("Marginal normalization failed")
  mu <- sum(grid*mass); sd <- sqrt(sum((grid-mu)^2*mass))
  cdf <- c(0,cumsum(dx*(head(density,-1)+tail(density,-1))/2))
  cdf[length(cdf)] <- 1
  list(grid=grid,density=density,cdf=cdf,mean=mu,sd=sd,
       skewness=if(sd>0) sum(((grid-mu)/sd)^3*mass) else NA_real_,
       log_normalizer=logZ,conditional_laplace_logdensity=cl,
       mode_residual=residual,
       boundary_density_ratio=max(density[c(1,length(grid))])/max(density),
       order=order,nodes_per_grid=nrow(z),
       status="experimental: refine grid, conditional modes, rule and tails")
}
