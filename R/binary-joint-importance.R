# Experimental positive joint posterior integration. All fitted proposal
# parameters are frozen before independent evaluation samples are generated.
# Reusing joint evaluations for all marginals avoids a separate conditional
# integration for each coordinate.
binary_identity_warp <- function(d) {
  list(forward=function(x) as.numeric(x),inverse=function(z) as.numeric(z),
       log_jac_inverse=function(z) 0,dimension=d)
}

# Coordinates for simple-structure binary probit CFA. Standardized item
# thresholds remove loading-dependent scale; asinh on signed loadings
# moderates the tails. Raw log markers and factor correlation coordinates
# are unchanged. This is a change of integration coordinates, NOT a prior
# or statistical-model change.
binary_cfa_warp <- function(factor) {
  p <- length(factor); q <- max(factor); d <- 2L*p+q*(q-1L)/2L
  marker <- match(seq_len(q),factor); other <- setdiff(seq_len(p),marker)
  inverse <- function(z) {
    x <- as.numeric(z)
    x[other] <- sinh(z[other])
    a <- x[seq_len(p)]; a[marker] <- exp(a[marker])
    x[p+seq_len(p)] <- z[p+seq_len(p)]*sqrt(1+a*a)
    x
  }
  forward <- function(x) {
    z <- as.numeric(x); a <- x[seq_len(p)]; a[marker] <- exp(a[marker])
    z[other] <- asinh(x[other])
    z[p+seq_len(p)] <- x[p+seq_len(p)]/sqrt(1+a*a)
    z
  }
  logjac <- function(z) {
    a <- z[seq_len(p)]; a[marker] <- exp(a[marker])
    a[other] <- sinh(a[other])
    sum(log(cosh(z[other])))+.5*sum(log1p(a*a))
  }
  list(forward=forward,inverse=inverse,log_jac_inverse=logjac,dimension=d)
}

# Normalized multivariate Student mixture with batch log density.
binary_t_mixture <- function(centers,covs,weights,df=7) {
  centers <- as.matrix(centers); k <- nrow(centers); d <- ncol(centers)
  stopifnot(k>=1,d>=1,length(covs)==k,length(weights)==k,
            all(is.finite(centers)),all(is.finite(weights)),all(weights>0),
            length(df)==1,is.finite(df),df>2)
  weights <- weights/sum(weights)
  R <- lapply(covs,function(S) {
    stopifnot(identical(dim(S),c(d,d)),all(is.finite(S)),isSymmetric(S))
    chol(S)
  })
  constant <- lgamma((df+d)/2)-lgamma(df/2)-d/2*log(df*pi)
  const <- log(weights)+constant-vapply(R,function(a) sum(log(diag(a))),numeric(1))
  logq_batch <- function(z) {
    z <- matrix(z,ncol=d)
    M <- vapply(seq_len(k),function(j) {
      D <- sweep(z,2,centers[j,],"-")
      a <- forwardsolve(t(R[[j]]),t(D))
      const[j]-(df+d)/2*log1p(colSums(a*a)/df)
    },numeric(nrow(z)))
    M <- matrix(M,nrow=nrow(z),ncol=k)
    mx <- apply(M,1,max)
    mx+log(rowSums(exp(M-mx)))
  }
  draw <- function(n) {
    id <- sample.int(k,n,replace=TRUE,prob=weights)
    z <- matrix(NA_real_,n,d)
    for(j in seq_len(k)) {
      ii <- which(id==j); m <- length(ii)
      if(!m) next
      a <- matrix(rnorm(m*d),m,d)%*%R[[j]]
      a <- a*sqrt(df/rchisq(m,df))
      z[ii,] <- sweep(a,2,centers[j,],"+")
    }
    z
  }
  list(draw=draw,logq_batch=logq_batch,logq=function(z) logq_batch(matrix(z,nrow=1L))[1L],
       centers=centers,covs=covs,weights=weights,df=df)
}

# Weighted pilot -> positive mixture. Whitening uses a regularized sample
# covariance only for proposal construction, not posterior curvature repair.
# A global component protects against over-specialized local clusters.
binary_fit_joint_proposal <- function(z,w=NULL,components=6L,df=7,
                                       resample_n=12000L,global_weight=.2) {
  z <- as.matrix(z); n <- nrow(z); d <- ncol(z)
  stopifnot(n>d+2,d>=1,all(is.finite(z)),components>=1,
            components==floor(components),resample_n>d+2,
            global_weight>0,global_weight<1)
  if(is.null(w)) w <- rep(1/n,n)
  stopifnot(length(w)==n,all(is.finite(w)),all(w>=0),sum(w)>0)
  w <- w/sum(w)
  mu <- colSums(z*w); D <- sweep(z,2,mu,"-")
  S <- crossprod(D*sqrt(w))
  ev <- eigen((S+t(S))/2,symmetric=TRUE)
  floor <- max(max(ev$values)*1e-6,1e-8)
  S <- tcrossprod(sweep(ev$vectors,2,sqrt(pmax(ev$values,floor)),"*"))
  R <- chol(S)
  # systematic resampling of pilot weights; random offset reproducible via seed
  ii <- pmin(n,1L+findInterval((runif(1)+0:(resample_n-1L))/resample_n,cumsum(w)))
  W <- t(forwardsolve(t(R),t(D[ii,,drop=FALSE])))
  # Fit clusters on the resampled whitened points, then map back.
  components <- min(components,nrow(unique(W)))
  if(components>1L) {
    cl <- stats::kmeans(W,centers=components,iter.max=100L,nstart=3L,algorithm="Lloyd")$cluster
  } else cl <- rep(1L,nrow(W))
  centers <- matrix(mu,1,d); covs <- list(2*S); prob <- global_weight
  for(j in sort(unique(cl))) {
    Wj <- W[cl==j,,drop=FALSE]; m <- nrow(Wj)
    if(m<d+2L) next
    C <- stats::cov(Wj)
    C <- (C+t(C))/2
    # Modest global shrinkage and tail inflation in proposal space.
    C <- 1.25*(.92*C+.08*diag(d))
    centers <- rbind(centers,mu+as.numeric(colMeans(Wj)%*%R))
    covs[[length(covs)+1L]] <- crossprod(R,C%*%R)
    prob <- c(prob,(1-global_weight)*m/nrow(W))
  }
  binary_t_mixture(centers,covs,prob,df)
}

binary_joint_importance <- function(log_posterior,mode,Sigma,
                                      warp=binary_identity_warp(length(mode)),
                                      pilot_n=4096L,final_n=4096L,reps=4L,
                                      components=6L,seed=1L) {
  d <- length(mode)
  stopifnot(is.function(log_posterior),warp$dimension==d,
            identical(dim(Sigma),c(d,d)),isSymmetric(Sigma),
            pilot_n>d+2,final_n>d+2,reps>=2)
  invisible(chol(Sigma))
  # Delta-method transformed proposal covariance, for initialization only.
  z0 <- warp$forward(mode)
  J <- vapply(seq_len(d),function(j) {
    a <- b <- mode; h <- 1e-5*max(1,abs(mode[j]))
    a[j] <- a[j]+h;b[j] <- b[j]-h
    (warp$forward(a)-warp$forward(b))/(2*h)
  },numeric(d))
  S <- J%*%Sigma%*%t(J); S <- (S+t(S))/2
  initial <- binary_t_mixture(rbind(z0,z0),list(S,4*S),c(.8,.2))
  evaluate <- function(z,prop) {
    x <- t(vapply(seq_len(nrow(z)),function(i) warp$inverse(z[i,]),numeric(d)))
    lp <- vapply(seq_len(nrow(z)),function(i) {
      if(any(!is.finite(x[i,]))) return(-Inf)
      a <- log_posterior(x[i,])+warp$log_jac_inverse(z[i,])
      if(is.na(a)||a==Inf) stop("Invalid warped posterior")
      a
    },numeric(1))
    lw <- lp-prop$logq_batch(z)
    if(anyNA(lw)||any(lw==Inf)||!any(is.finite(lw))) stop("Invalid importance weights")
    m <- max(lw); w <- exp(lw-m); Z <- m+log(mean(w)); w <- w/sum(w)
    # Discard invalid coordinates only when their mathematical weight is zero.
    keep <- w>0 & apply(is.finite(x),1,all)
    x <- x[keep,,drop=FALSE]; w <- w[keep]; w <- w/sum(w)
    list(x=x,w=w,logZ=Z,ess=1/sum(w*w),max_weight=max(w),mean=colSums(x*w))
  }
  tick <- proc.time()[3]
  set.seed(seed)
  pilot_z <- initial$draw(pilot_n)
  pilot <- evaluate(pilot_z,initial)
  # Recover matching warped pilot coordinates after dropping zero weights.
  pilot_z <- t(vapply(seq_len(nrow(pilot$x)),function(i) warp$forward(pilot$x[i,]),numeric(d)))
  prop <- binary_fit_joint_proposal(pilot_z,pilot$w,components=components)
  pilot_seconds <- proc.time()[3]-tick
  tick <- proc.time()[3]
  final <- lapply(seq_len(reps),function(i) {
    set.seed(seed+10000L+i)
    evaluate(prop$draw(final_n),prop)
  })
  lz <- vapply(final,function(a) a$logZ,numeric(1)); mx <- max(lz)
  mass <- exp(lz-mx); logZ <- mx+log(mean(mass)); mass <- mass/sum(mass)
  x <- do.call(rbind,lapply(final,function(a)a$x))
  w <- unlist(Map(function(a,b)a$w*b,final,mass),use.names=FALSE)
  mu <- colSums(x*w)
  s <- sqrt(colSums(sweep(x,2,mu,"-")^2*w))
  means <- do.call(rbind,lapply(final,function(a)a$mean))
  list(draws=x,weights=w,mean=mu,sd=s,log_evidence=logZ,
       log_evidence_mcse=stats::sd(lz)/sqrt(reps),
       mean_mcse=apply(means,2,stats::sd)/sqrt(reps),
       ess=1/sum(w*w),rep_ess=vapply(final,function(a)a$ess,numeric(1)),
       max_weight=max(w),pilot_ess=pilot$ess,replicates=final,
       proposal=list(centers=prop$centers,covs=prop$covs,weights=prop$weights,df=prop$df),
       pilot_seconds=pilot_seconds,final_seconds=proc.time()[3]-tick,
       status="experimental: independent replicate agreement and weight concentration required")
}
