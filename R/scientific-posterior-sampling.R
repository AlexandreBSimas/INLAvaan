# Compile the same scientific matrix map used by lavaan/native LISREL.
# Use a batch diagonal fast path and a two-dimensional scalar PSD test;
# general blocks use the existing scientific covariance predicate.
# No per-draw lavaan model reconstruction is required.
scientific_draw_support_checker <- function(lavmodel, native = !inlavaan_force_r_path()) {
  G<-lavmodel@GLIST
  ids<-which(names(G)%in%c("theta","psi"))
  specs<-lapply(ids,function(i) {
    A<-G[[i]]
    pos<-lavmodel@m.free.idx[[i]]
    ix<-lavmodel@x.free.idx[[i]]
    stopifnot(is.matrix(A),nrow(A)==ncol(A),length(pos)==length(ix),
              all(pos>=1L&pos<=length(A)),all(ix>=1L))
    n<-nrow(A);free<-matrix(FALSE,n,n);free[pos]<-TRUE
    diagonal<-all(A[row(A)!=col(A)]==0)&&!any(free[row(A)!=col(A)])
    list(A=A,pos=pos,ix=ix,n=n,diagonal=diagonal)
  })
  if(isTRUE(native))return(function(X)cpp_scientific_draw_support(as.matrix(X),specs))
  function(X) {
    X<-as.matrix(X)
    ok<-rowSums(!is.finite(X))==0L
    for(b in specs) {
      if(!any(ok))break
      if(!b$n)next
      if(length(b$ix)&&max(b$ix)>ncol(X))stop("Scientific support index outside packed sample")
      if(b$diagonal) {
        if(!length(b$pos)) {
          if(!scientific_covariance_ok(b$A))ok[]<-FALSE
        } else {
          fixed<-setdiff(seq_len(b$n),((b$pos-1L)%%b$n)+1L)
          if(any(!is.finite(diag(b$A)[fixed]))||any(diag(b$A)[fixed]<0))ok[]<-FALSE
          ok<-ok & rowSums(X[,b$ix,drop=FALSE]<0,na.rm=TRUE)==0L
        }
        next
      }
      if(!length(b$pos)) {
        if(!scientific_covariance_ok(b$A))ok[]<-FALSE
        next
      }
      for(i in which(ok)) {
        A<-b$A;A[b$pos]<-X[i,b$ix]
        ok[i]<-scientific_covariance_ok(A)
      }
    }
    ok
  }
}

# Reject/redraw from a fixed approximate carrier. This conditions q on
# scientific covariance support, not the full target posterior. Never
# clip covariances, return an incomplete sample, or substitute the mode.
# Fixed batch sizes preserve the native sampler's interpolation grid.
support_conditioned_draws <- function(draw,check,n,max_batches=20L) {
  stopifnot(is.function(draw),is.function(check),length(n)==1L,
    is.finite(n),n>=1,n==floor(n),max_batches>=1L)
  xx<-tt<-list();nvalid<-nproposed<-0L;rejected<-0L;used<-0L
  for(b in seq_len(max_batches)) {
    a<-draw(n)
    stopifnot(is.matrix(a$x_samp),is.matrix(a$theta_samp),
      nrow(a$x_samp)==n,nrow(a$theta_samp)==n)
    ok<-check(a$x_samp)&rowSums(!is.finite(a$theta_samp))==0L
    stopifnot(length(ok)==n,!anyNA(ok))
    nproposed<-nproposed+n;rejected<-rejected+sum(!ok)
    k<-head(which(ok),n-nvalid)
    if(length(k)) {
      xx[[b]]<-a$x_samp[k,,drop=FALSE]
      tt[[b]]<-a$theta_samp[k,,drop=FALSE]
      nvalid<-nvalid+length(k)
    }
    if(nvalid>=n){used<-b;break}
  }
  if(nvalid<n)stop("Posterior carrier support conditioning exhausted budget: ",
    nvalid,"/",n," retained; ",rejected,"/",nproposed," rejected.",
    call.=FALSE)
  list(x_samp=do.call(rbind,xx),theta_samp=do.call(rbind,tt),
       support=list(proposed=nproposed,rejected=rejected,
          rejection_fraction=rejected/nproposed,retained=nvalid,batches=used,
          law="approximate carrier conditional on scientific covariance support",
          evidence_corrected=FALSE))
}

# Generate from a PSD covariance without perturbing deterministic
# components. Any substantial negative eigenvalue is an error, not
# permission to replace the covariance by a different matrix.
scientific_gaussian_noise <- function(A) {
  if(!scientific_covariance_ok(A))stop("Invalid scientific covariance in generative draw")
  n<-nrow(A);if(!n)return(numeric())
  z<-numeric(n);k<-which(diag(A)>0)
  if(!length(k))return(z)
  sd<-sqrt(diag(A)[k])
  C<-sweep(sweep(A[k,k,drop=FALSE],1,sd,"/"),2,sd,"/")
  C<-(C+t(C))/2
  R<-tryCatch(chol(C),error=function(e)NULL)
  u<-rnorm(length(k))
  if(!is.null(R))z[k]<-sd*as.numeric(crossprod(R,u)) else {
    e<-eigen(C,symmetric=TRUE)
    # Only numerical roundoff at the PSD boundary is truncated.
    z[k]<-sd*as.numeric(e$vectors%*%(sqrt(pmax(0,e$values))*u))
  }
  z
}
