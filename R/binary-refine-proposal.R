# Weighted fixed-df Student mixture EM in whitened pilot coordinates.
# The first (defensive) component, including its mass, stays fixed.
# Training samples must be independent of subsequent evaluation draws.
# Covariance regularization is proposal-only and never changes the target.
binary_refine_t_proposal <- function(z,w,proposal,max_iter=30L,
                                     tol=1e-6,eigen_floor=1e-5) {
  z <- as.matrix(z); n <- nrow(z); d <- ncol(z)
  p <- binary_t_mixture(proposal$centers,proposal$covs,
                        proposal$weights,proposal$df)
  k <- length(p$weights); nu <- p$df
  stopifnot(d==ncol(p$centers),n>d+2L,length(w)==n,
            all(is.finite(z)),all(is.finite(w)),all(w>=0),sum(w)>0,
            max_iter>=1L,max_iter==floor(max_iter),
            is.finite(tol),tol>0,is.finite(eigen_floor),eigen_floor>0)
  w <- w/sum(w)
  # Use the initial defensive component as a fixed whitening transform.
  m0 <- p$centers[1L,]; R0 <- chol(p$covs[[1L]])
  Q <- backsolve(R0,diag(d))
  X <- sweep(z,2,m0,"-")%*%Q
  mu <- sweep(p$centers,2,m0,"-")%*%Q
  S <- lapply(p$covs,function(a) {
    b <- crossprod(Q,a%*%Q);(b+t(b))/2
  })
  pi <- p$weights
  # Constant common to components omitted only in the training objective.
  estep <- function(mu,S,pi) {
    delta <- logp <- matrix(0,n,k)
    for(j in seq_len(k)) {
      R <- chol(S[[j]])
      A <- forwardsolve(t(R),t(sweep(X,2,mu[j,],"-")))
      delta[,j] <- colSums(A*A)
      logp[,j] <- log(pi[j])-sum(log(diag(R)))-
        (nu+d)/2*log1p(delta[,j]/nu)
    }
    top <- apply(logp,1,max)
    a <- exp(logp-top); den <- rowSums(a)
    list(objective=sum(w*(top+log(den))),resp=a/den,
         tau=(nu+d)/(nu+delta))
  }
  e <- estep(mu,S,pi); trace <- e$objective; status <- "max_iter"
  if(k>1L) for(it in seq_len(max_iter)) {
    mm <- mu; SS <- S; pp <- pi
    a <- e$resp*w; mass <- colSums(a)
    for(j in 2:k) {
      # An empty local component is retained rather than divided by zero.
      if(mass[j]<1e-10) next
      b <- a[,j]*e$tau[,j]
      if(sum(b)<=0) next
      mm[j,] <- colSums(X*b)/sum(b)
      D <- sweep(X,2,mm[j,],"-")
      C <- crossprod(D*sqrt(b))/mass[j]
      v <- eigen((C+t(C))/2,symmetric=TRUE)
      SS[[j]] <- tcrossprod(sweep(v$vectors,2,
                                sqrt(pmax(v$values,eigen_floor)),"*"))
    }
    pp[-1L] <- (1-pi[1L])*pmax(mass[-1L],1e-10)/sum(pmax(mass[-1L],1e-10))
    ee <- estep(mm,SS,pp)
    # Flooring may break EM ascent. Accept only nondecreasing candidates.
    if(!is.finite(ee$objective)||ee$objective<e$objective) {
      status <- "regularized_step_rejected";break
    }
    change <- ee$objective-e$objective
    mu<-mm;S<-SS;pi<-pp;e<-ee;trace<-c(trace,e$objective)
    if(change<tol*(1+abs(e$objective))) {status<-"converged";break}
  } else status <- "defensive_only"
  centers <- sweep(mu%*%R0,2,m0,"+")
  covs <- lapply(S,function(a) {
    b <- crossprod(R0,a%*%R0);(b+t(b))/2
  })
  # Preserve the original defensive component exactly.
  centers[1L,] <- p$centers[1L,];covs[[1L]] <- p$covs[[1L]]
  ans <- binary_t_mixture(centers,covs,pi,nu)
  ans$training <- list(objective=trace,status=status,iterations=length(trace)-1L,
                       defensive_mass=pi[1L],training_ess=1/sum(w*w))
  ans
}
