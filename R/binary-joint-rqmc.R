# Experimental positive, stratified, digitally shifted Sobol integration.
# Proposal training is separate; all evaluation replicates use frozen
# proposal parameters and independent shifts. The component measure
# is alpha_j / n_j, not 1 / total_n for unequal allocations.
binary_joint_rqmc <- function(log_posterior, proposal, warp,
                              n=4096L, reps=8L, seed=1L) {
  if(!requireNamespace("qrng",quietly=TRUE))
    stop("binary_joint_rqmc requires qrng")
  prop <- binary_t_mixture(proposal$centers,proposal$covs,
                           proposal$weights,proposal$df)
  d <- ncol(prop$centers); k <- length(prop$weights)
  stopifnot(is.function(log_posterior),warp$dimension==d,
    length(n)==1L,is.finite(n),n==floor(n),n>=32L*k,
    length(reps)==1L,reps==floor(reps),reps>=2L,
    length(seed)==1L,is.finite(seed),seed==floor(seed),seed>=0,
    seed+reps*(k+1L)+k < .Machine$integer.max)
  # Nested power-of-two blocks. The actual sample count is exported.
  alloc <- as.integer(pmax(32,2^floor(log2(pmax(1,(n-32*k)*prop$weights)))))
  R <- lapply(prop$covs,chol)
  one <- function(i) {
    zz <- bw <- vector("list",k)
    for(j in seq_len(k)) {
      u <- qrng::sobol(alloc[j],d+1L,randomize="digital.shift",
                       seed=as.integer(seed+(i-1L)*(k+1L)+j))
      # Guard endpoints of the finite precision sequence, not its interior.
      u[u<=0] <- .Machine$double.eps/2
      u[u>=1] <- 1-.Machine$double.eps/2
      A <- matrix(qnorm(u[,seq_len(d),drop=FALSE]),ncol=d)%*%R[[j]]
      A <- A*sqrt(prop$df/qchisq(u[,d+1L],prop$df))
      zz[[j]] <- sweep(A,2,prop$centers[j,],"+")
      bw[[j]] <- rep(log(prop$weights[j])-log(alloc[j]),alloc[j])
    }
    z <- do.call(rbind,zz)
    x <- t(vapply(seq_len(nrow(z)),function(j) warp$inverse(z[j,]),numeric(d)))
    lp <- vapply(seq_len(nrow(z)),function(j) {
      if(any(!is.finite(x[j,]))) return(-Inf)
      v <- log_posterior(x[j,])+warp$log_jac_inverse(z[j,])
      if(is.na(v)||v==Inf) stop("Invalid warped integrand")
      v
    },numeric(1))
    lw <- unlist(bw,use.names=FALSE)+lp-prop$logq_batch(z)
    if(anyNA(lw)||any(lw==Inf)||!any(is.finite(lw))) stop("Invalid RQMC weights")
    m <- max(lw); w <- exp(lw-m); logZ <- m+log(sum(w));w <- w/sum(w)
    keep <- w>0
    if(any(!is.finite(x[keep,,drop=FALSE]))) stop("Nonfinite positive-weight state")
    x <- x[keep,,drop=FALSE];w <- w[keep]
    list(x=x,w=w,logZ=logZ,mean=colSums(x*w),
         second=colSums(x*x*w),ess=1/sum(w*w),nodes=nrow(z))
  }
  raw <- lapply(seq_len(reps),one)
  lz <- vapply(raw,`[[`,numeric(1),"logZ")
  mass <- exp(lz-max(lz))
  Z <- mean(mass);logZ <- max(lz)+log(Z)
  v <- mass/sum(mass)
  x <- do.call(rbind,lapply(raw,`[[`,"x"))
  w <- unlist(Map(function(a,b)a$w*b,raw,v),use.names=FALSE)
  mu <- colSums(x*w)
  sd <- sqrt(colSums(sweep(x,2,mu,"-")^2*w))
  # Ratio-estimator delta method across independent shifts.
  # The ESS below measures concentration only, not RQMC accuracy.
  means <- do.call(rbind,lapply(raw,`[[`,"mean"))
  second <- do.call(rbind,lapply(raw,`[[`,"second"))
  delta <- sweep(means,2,mu,"-")*mass/Z
  cent2 <- second-2*sweep(means,2,mu,"*")+
    matrix(mu^2,reps,d,byrow=TRUE)
  delta2 <- sweep(cent2,2,sd^2,"-")*mass/Z
  list(x=x,w=w,mean=mu,sd=sd,logZ=logZ,
       mcse=apply(delta,2,stats::sd)/sqrt(reps),
       sd_mcse=apply(delta2,2,stats::sd)/sqrt(reps)/(2*sd),
       logZ_mcse=stats::sd(mass)/sqrt(reps)/Z,
       ess=1/sum(w*w),min_rep_ess=min(vapply(raw,`[[`,numeric(1),"ess")),
       rep_ess=vapply(raw,`[[`,numeric(1),"ess"),
       logZ_rep=lz,replicates=raw,nodes=sum(alloc)*reps,
       allocation=alloc,randomization="digital.shift",
       status="experimental: independent-shift error estimates, not certified bounds")
}
