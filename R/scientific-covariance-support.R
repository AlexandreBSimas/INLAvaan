# Diagnostic only: inspect the scientific covariance matrices, not just
# the implied observation covariance or the GCP internal correlation.
# Exact fixed-zero rows are allowed; a nonzero covariance incident to
# a zero-variance row is invalid. No eigenvalue clipping or repair.
sem_covariance_support <- function(blocks, tol=64*.Machine$double.eps) {
  stopifnot(is.list(blocks),length(tol)==1L,is.finite(tol),tol>=0)
  rows<-lapply(seq_along(blocks),function(i) {
    A<-as.matrix(blocks[[i]])
    invalid<-function(reason,mineig=NA_real_)list(ok=FALSE,reason=reason,
        min_scaled_eigen=mineig,dimension=nrow(A))
    if(nrow(A)!=ncol(A)||any(!is.finite(A)))return(invalid("nonfinite_or_nonsquare"))
    if(!nrow(A))return(list(ok=TRUE,reason="empty",min_scaled_eigen=NA_real_,dimension=0L))
    if(!isSymmetric(A,tol=tol))return(invalid("asymmetric"))
    v<-diag(A)
    if(any(v<0))return(invalid("negative_variance"))
    z<-which(v==0)
    if(length(z)&&any(A[z,,drop=FALSE]!=0))return(invalid("nonzero_covariance_at_zero_variance"))
    keep<-which(v>0)
    if(!length(keep))return(list(ok=TRUE,reason="structural_zero",
         min_scaled_eigen=NA_real_,dimension=nrow(A)))
    C<-A[keep,keep,drop=FALSE]/outer(sqrt(v[keep]),sqrt(v[keep]))
    if(any(!is.finite(C)))return(invalid("nonfinite_scaled_covariance"))
    C<-(C+t(C))/2
    eig<-min(eigen(C,symmetric=TRUE,only.values=TRUE)$values)
    ok<-!is.null(tryCatch(chol(C),error=function(e)NULL))&&eig>tol
    list(ok=ok,reason=if(ok)"positive_active_block" else "nonpositive_or_unresolved",
         min_scaled_eigen=eig,dimension=nrow(A))
  })
  list(ok=all(vapply(rows,`[[`,logical(1),"ok")),blocks=rows)
}

# Diagnostic for the installed scientific covariance blocks. The
# caller supplies a lavaan model already populated on the scientific
# scale. This does not change the fitted target or prior.
sem_installed_covariance_support <- function(lavmodel) {
  G<-lavmodel@GLIST
  sem_covariance_support(G[names(G)%in%c("theta","psi")])
}

# Exact open interval in one shared scientific covariance c, with
# all other entries frozen. Each active block is A(c)=A0+(c-anchor)E.
# Given a strictly positive definite feasible anchor A0, congruence
# by its Cholesky factor turns the condition into 1+(c-anchor)lambda>0.
# Does not define a joint chart for simultaneously varying covariances.
shared_covariance_interval <- function(blocks,directions,anchor=0) {
  stopifnot(is.list(blocks),length(blocks)>0L,length(blocks)==length(directions),
     length(anchor)==1L,is.finite(anchor))
  bounds<-lapply(seq_along(blocks),function(i) {
    A<-as.matrix(blocks[[i]]);E<-as.matrix(directions[[i]])
    stopifnot(nrow(A)>0L,nrow(A)==ncol(A),identical(dim(A),dim(E)),
       all(is.finite(A)),all(is.finite(E)),isSymmetric(A),isSymmetric(E),
       all(diag(E)==0))
    R<-chol(A)
    # Q=R^{-1}; Q' A Q=I.
    Q<-backsolve(R,diag(nrow(A)))
    M<-crossprod(Q,E%*%Q);M<-(M+t(M))/2
    ev<-eigen(M,symmetric=TRUE,only.values=TRUE)$values
    c(lower=if(any(ev>0))anchor+max(-1/ev[ev>0]) else -Inf,
      upper=if(any(ev<0))anchor+min(-1/ev[ev<0]) else Inf)
  })
  b<-do.call(rbind,bounds);lo<-max(b[,1]);hi<-min(b[,2])
  if(!is.finite(lo)||!is.finite(hi)||!(lo<anchor&&anchor<hi))
    stop("No finite resolved shared-covariance interval")
  list(lower=lo,upper=hi,anchor=anchor,per_block=b)
}

# Experimental normalized *conditional* beta prior on the feasible
# interval. No choice of representative group. Not integrated into
# INLAvaan: other-coordinate derivatives and joint prior semantics
# still require design. The logistic chart is equivalent to tanh.
shared_covariance_chart <- function(z,interval,shape1=1,shape2=1) {
  stopifnot(all(is.finite(z)),length(shape1)==1L,length(shape2)==1L,
    is.finite(shape1),is.finite(shape2),shape1>0,shape2>0)
  lo<-interval$lower;hi<-interval$upper
  stopifnot(is.finite(lo),is.finite(hi),hi>lo)
  u<-plogis(2*z)
  logu<-plogis(2*z,log.p=TRUE)
  log1u<-plogis(2*z,lower.tail=FALSE,log.p=TRUE)
  list(covariance=lo+(hi-lo)*u,
       log_jacobian=log(2)+log(hi-lo)+logu+log1u,
       log_prior_z=log(2)-lbeta(shape1,shape2)+shape1*logu+shape2*log1u,
       score_z=2*(shape1-(shape1+shape2)*u),
       interior=(u>0 & u<1))
}

# Production support predicate: PSD, including exact deterministic rows.
# The stricter diagnostic above intentionally flags singular active blocks.
# No covariance is clipped or modified. Only roundoff-scale negative
# eigenvalues of the standardized block are tolerated.
scientific_covariance_ok <- function(A) {
  A<-as.matrix(A)
  if(nrow(A)!=ncol(A)||any(!is.finite(A)))return(FALSE)
  v<-diag(A)
  if(any(v<0))return(FALSE)
  z<-which(v==0)
  if(length(z)&&(any(A[z,,drop=FALSE]!=0)||any(A[,z,drop=FALSE]!=0)))return(FALSE)
  k<-which(v>0)
  if(!length(k))return(TRUE)
  C<-sweep(sweep(A[k,k,drop=FALSE],1,sqrt(v[k]),"/"),2,sqrt(v[k]),"/")
  tol<-64*.Machine$double.eps*max(1,length(k))
  if(any(!is.finite(C))||max(abs(C-t(C)))>tol)return(FALSE)
  C<-(C+t(C))/2
  if(!is.null(tryCatch(chol(C),error=function(e)NULL)))return(TRUE)
  min(eigen(C,symmetric=TRUE,only.values=TRUE)$values)>=-tol
}

scientific_lavmodel_support <- function(lavmodel) {
  G<-lavmodel@GLIST
  all(vapply(G[names(G)%in%c("theta","psi")],scientific_covariance_ok,logical(1)))
}
