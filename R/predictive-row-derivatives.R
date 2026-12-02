# Exact Gaussian row derivatives given moment derivatives in a common
# coordinate system. This does NOT construct a fitted SEM theta jet.
# dmu: p x q, dSigma: p x p x q, ddmu: p x q x q,
# ddSigma: p x p x q x q. Derivatives include all chain-rule terms.
# The covariance and each covariance derivative must be symmetric.
# Keep signed observed curvature; no prior, clipping, or fallback.
predictive_mvn_row_derivatives <- function(Y, mu, Sigma, dmu, dSigma,
                                           ddmu, ddSigma, patterns=NULL,
                                           row_hessian=FALSE) {
  stopifnot(is.matrix(Y),is.numeric(Y),!any(is.infinite(Y)),
            is.matrix(dmu),is.numeric(dmu),is.logical(row_hessian),
            length(row_hessian)==1L,!is.na(row_hessian))
  p<-ncol(Y);q<-ncol(dmu);n<-nrow(Y)
  stopifnot(p>0L,q>0L,length(mu)==p,
            identical(dim(Sigma),c(p,p)),identical(dim(dmu),c(p,q)),
            identical(dim(dSigma),c(p,p,q)),
            identical(dim(ddmu),c(p,q,q)),
            identical(dim(ddSigma),c(p,p,q,q)))
  for(x in list(mu,Sigma,dmu,dSigma,ddmu,ddSigma))
    stopifnot(is.numeric(x),all(is.finite(x)))
  symmetric<-function(x) isSymmetric(x,tol=1e-10,check.attributes=FALSE)
  stopifnot(symmetric(Sigma))
  for(a in seq_len(q)) {
    stopifnot(symmetric(matrix(dSigma[,,a],p,p)))
    for(b in seq_len(q)) {
      stopifnot(symmetric(matrix(ddSigma[,,a,b],p,p)),
        isTRUE(all.equal(ddmu[,a,b],ddmu[,b,a],tolerance=1e-10)),
        isTRUE(all.equal(ddSigma[,,a,b],ddSigma[,,b,a],tolerance=1e-10)))
    }
  }
  if(is.null(patterns)) {
    obs<-!is.na(Y)
    key<-apply(obs,1,paste0,collapse="")
    patterns<-if(n) lapply(split(seq_len(n),key),function(i)
      list(rows=i,cols=which(obs[i[1L],]))) else list()
  }
  # A supplied plan must partition rows and exactly describe observed columns.
  allrows<-unlist(lapply(patterns,function(z)z$rows),use.names=FALSE)
  if(length(allrows)!=n||anyNA(allrows)||anyDuplicated(allrows)||
     !all(allrows%in%seq_len(n))) stop("Invalid predictive row partition")
  loglik<-numeric(n);score<-matrix(0,n,q);Hsum<-matrix(0,q,q)
  Hrow<-if(row_hessian)array(0,c(n,q,q)) else NULL
  for(pat in patterns) {
    i<-pat$rows;k<-pat$cols
    if(!length(i)||anyNA(k)||anyDuplicated(k)||!all(k%in%seq_len(p))||
       anyNA(Y[i,k,drop=FALSE])||
       any(!is.na(Y[i,setdiff(seq_len(p),k),drop=FALSE])))
      stop("Predictive pattern does not match observed rows")
    if(!length(k))next
    d<-length(k);L<-t(chol(Sigma[k,k,drop=FALSE]))
    Z<-forwardsolve(L,t(sweep(Y[i,k,drop=FALSE],2,mu[k],"-")))
    whiten<-function(X) t(forwardsolve(L,t(forwardsolve(L,X))))
    A<-forwardsolve(L,dmu[k,,drop=FALSE])
    B<-lapply(seq_len(q),function(a)whiten(matrix(dSigma[k,k,a],d,d)))
    BZ<-lapply(B,function(b)b%*%Z)
    loglik[i]<--.5*(d*log(2*pi)+2*sum(log(diag(L)))+colSums(Z^2))
    for(a in seq_len(q)) {
      score[i,a]<-as.numeric(crossprod(A[,a],Z))+
        .5*(colSums(Z*BZ[[a]])-sum(diag(B[[a]])))
      for(b in seq_len(a)) {
        Aab<-forwardsolve(L,matrix(ddmu[k,a,b],d,1L))
        Bab<-whiten(matrix(ddSigma[k,k,a,b],d,d))
        # z'(B_a B_b+B_b B_a)z/2 = (B_a z)'(B_b z).
        v<-as.numeric(crossprod(Aab,Z))-sum(A[,a]*A[,b])-
          as.numeric(crossprod(A[,a],BZ[[b]]))-
          as.numeric(crossprod(A[,b],BZ[[a]]))+
          .5*sum(B[[a]]*B[[b]])-colSums(BZ[[a]]*BZ[[b]])+
          .5*(colSums(Z*(Bab%*%Z))-sum(diag(Bab)))
        Hsum[a,b]<-Hsum[a,b]+sum(v)
        Hsum[b,a]<-Hsum[a,b]
        if(row_hessian) {
          Hrow[i,a,b]<-v
          Hrow[i,b,a]<-v
        }
      }
    }
  }
  if(any(!is.finite(loglik))||any(!is.finite(score))||
     any(!is.finite(Hsum))||(row_hessian&&any(!is.finite(Hrow))))
    stop("Nonfinite predictive derivative")
  list(loglik=loglik,score=score,score_sum=colSums(score),
       hessian_sum=Hsum,hessian=Hrow)
}
