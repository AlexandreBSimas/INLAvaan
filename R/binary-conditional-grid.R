# Positive integration rules in standardized conditional coordinates.
# Each entry supplies actual quadrature probability weights and the log
# proposal density at its nodes. The mode/Hessian carrier is shared across
# refinement rules; no posterior correction is silently selected.
binary_conditional_gh_rule <- function(d,order,max_nodes=100000L) {
  r <- binary_normal_rule(d,order,max_nodes)
  keep <- r$weights>0; z <- r$nodes[keep,,drop=FALSE]
  list(z=z,weights=r$weights[keep],
       logq=-d*log(2*pi)/2-rowSums(z*z)/2,
       label=paste0("GH",order))
}

# Randomized, shifted Halton rule. The caller provides the shifts explicitly
# to make independent replications and nested resolution comparisons possible.
# A two-scale Gaussian mixture has heavier tails than a single Gaussian.
# Deterministic stratification: n points per mixture component (total 2*n).
binary_conditional_qmc_rule <- function(d,n,shift,scale=2) {
  stopifnot(d>=1,d==floor(d),n>=2,n==floor(n),
            length(shift)==d,all(is.finite(shift)),
            all(shift>=0 & shift<1),length(scale)==1L,is.finite(scale),scale>=1)
  u <- binary_rectangle_rule(d+1L,n)$nodes
  u <- sweep(u,2L,shift,"+") %% 1
  u <- pmin(pmax(u,1e-15),1-1e-15)
  z <- qnorm(u); z <- matrix(z,ncol=d)
  z <- rbind(z,scale*z)
  ss <- rowSums(z*z)
  a <- -d*log(2*pi)/2-ss/2
  b <- -d*log(2*pi)/2-d*log(scale)-ss/(2*scale^2)
  mx <- pmax(a,b)
  lq <- mx+log(exp(a-mx)+exp(b-mx))-log(2)
  list(z=z,weights=rep(1/nrow(z),nrow(z)),logq=lq,
       label=paste0("QMCmix",nrow(z)),shift=shift,scale=scale)
}

binary_conditional_grid <- function(log_posterior,mode,Sigma,j,grid,rules,
                                     log_grad=NULL,stationarity_tol=1e-4) {
  d <- length(mode); k <- setdiff(seq_len(d),j); r <- length(k)
  stopifnot(is.function(log_posterior),r>=1,all(is.finite(mode)),
    length(j)==1L,j==floor(j),j>=1,j<=d,
    identical(dim(Sigma),c(d,d)),isSymmetric(Sigma),
    all(is.finite(Sigma)),length(grid)>=3,all(is.finite(grid)),all(diff(grid)>0),
    length(rules)>0,!is.null(names(rules)),!anyDuplicated(names(rules)),
    all(nzchar(names(rules))))
  invisible(chol(Sigma))
  for (u in rules) {
    stopifnot(is.matrix(u$z),ncol(u$z)==r,nrow(u$z)>0,
       length(u$weights)==nrow(u$z),length(u$logq)==nrow(u$z),
       all(is.finite(u$z)),all(is.finite(u$weights)),all(u$weights>0),
       all(is.finite(u$logq)),abs(sum(u$weights)-1)<1e-10)
  }
  lse <- function(x) {
    m <- max(x)
    if(m == -Inf) return(-Inf)
    m+log(sum(exp(x-m)))
  }
  assemble <- function(t,x) {
    a <- mode; a[j] <- t; a[k] <- x; a
  }
  slope <- Sigma[k,j]/Sigma[j,j]
  # Fit once for all rules; allow warm starts but always compare with linear
  # predictor. Retain diagnostics instead of repairing indefinite curvature.
  lm <- matrix(NA_real_,length(grid),length(rules),dimnames=list(NULL,names(rules)))
  ess <- lm
  residual <- mineig <- numeric(length(grid)); modes <- matrix(NA_real_,length(grid),r)
  carrier_seconds <- 0; integration_seconds <- setNames(numeric(length(rules)),names(rules))
  last <- NULL
  for(i in seq_along(grid)) {
    tick <- proc.time()[3]
    t <- grid[i]
    fn <- function(x) -log_posterior(assemble(t,x))
    gr <- if(is.null(log_grad)) NULL else function(x) -log_grad(assemble(t,x))[k]
    ini <- mode[k]+slope*(t-mode[j])
    if(!is.null(last)&&is.finite(fn(last))&&fn(last)<fn(ini)) ini <- last
    fit <- stats::optim(ini,fn,gr,method="BFGS",
                       control=list(reltol=1e-12,maxit=400))
    if(fit$convergence!=0L||!is.finite(fit$value))
      stop("Conditional mode search failed at index ",i)
    score <- if(is.null(gr)) cpp_fast_grad(fn,fit$par) else gr(fit$par)
    residual[i] <- max(abs(score))
    if(!is.finite(residual[i])||residual[i]>stationarity_tol)
      stop("Conditional stationarity gate failed at index ",i,": ",residual[i])
    H <- stats::optimHess(fit$par,fn,gr)
    H <- (H+t(H))/2
    if(any(!is.finite(H))) stop("Nonfinite conditional curvature at index ",i)
    R <- tryCatch(chol(H),error=function(e) NULL)
    if(is.null(R)) stop("Indefinite conditional curvature at index ",i)
    mineig[i] <- min(eigen(H,symmetric=TRUE,only.values=TRUE)$values)
    L <- backsolve(R,diag(r))
    ld <- sum(log(diag(R)))
    modes[i,] <- fit$par; last <- fit$par
    carrier_seconds <- carrier_seconds+proc.time()[3]-tick
    for(b in seq_along(rules)) {
      tick <- proc.time()[3]
      u <- rules[[b]]
      offsets <- u$z%*%t(L)
      vals <- vapply(seq_len(nrow(offsets)),function(h)
        log_posterior(assemble(t,fit$par+offsets[h,])),numeric(1))
      if(anyNA(vals)||any(vals==Inf)) stop("Invalid conditional integrand at index ",i)
      a <- vals+log(u$weights)-u$logq-ld
      lm[i,b] <- lse(a)
      ess[i,b] <- if(is.finite(lm[i,b])) exp(-lse(2*(a-lm[i,b]))) else 0
      integration_seconds[b] <- integration_seconds[b]+proc.time()[3]-tick
    }
  }
  dx <- diff(grid); trap <- c(dx[1]/2,(head(dx,-1)+tail(dx,-1))/2,tail(dx,1)/2)
  results <- lapply(seq_along(rules),function(b) {
    v <- lm[,b]; logZ <- lse(v+log(trap))
    if(!is.finite(logZ)) stop("Marginal normalization failed")
    density <- exp(v-logZ); mass <- density*trap
    mu <- sum(grid*mass); sd <- sqrt(sum((grid-mu)^2*mass))
    cdf <- c(0,cumsum(dx*(head(density,-1)+tail(density,-1))/2))
    cdf[length(cdf)] <- 1
    list(grid=grid,density=density,cdf=cdf,mean=mu,sd=sd,
      log_normalizer=logZ,logdensity=v,
      boundary_density_ratio=max(density[c(1,length(grid))])/max(density),
      nodes=nrow(rules[[b]]$z),weight_concentration_ess=ess[,b],
      seconds=unname(integration_seconds[b]))
  })
  names(results) <- names(rules)
  list(results=results,conditional_modes=modes,mode_residual=residual,
       min_curvature=mineig,carrier_seconds=carrier_seconds,
       status="experimental: compare rule resolutions, shifts, tails and independent reference")
}
