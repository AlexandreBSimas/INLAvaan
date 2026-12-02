# Reference second-order LISREL moment jets in the packed scientific
# x coordinates, NOT the unconstrained theta coordinates. The native
# backend matrix specification is affine in x, including repeated
# indices in symmetric matrices and across groups. This deliberately
# dense small-model oracle is not the production derivative algorithm.
predictive_lisrel_moment_jet <- function(group,x,max_bytes=128*1024^2) {
  stopifnot(is.numeric(x),length(x)>0L,all(is.finite(x)),
            length(max_bytes)==1L,is.finite(max_bytes),max_bytes>0)
  q<-length(x);m<-group$matrices
  required<-c("lambda","theta","psi",
              if(isTRUE(group$has_beta))"beta",
              if(isTRUE(group$has_mean))c("nu","alpha"))
  if(anyDuplicated(names(m))||!setequal(names(m),required))
    stop("Unsupported LISREL matrix specification")
  p<-m$lambda$nrow;d<-m$lambda$ncol
  stopifnot(length(p)==1L,length(d)==1L,p>0L,d>0L,
            p==as.integer(p),d==as.integer(d))
  # Conservative working-set screen for this dense oracle, not a
  # measured RSS guarantee. Production should use directional/block jets.
  if(8*20*(max(p,d)^2)*(1+q+as.double(q)^2)>max_bytes)
    stop("Dense LISREL reference jet exceeds memory budget")
  zero<-function(nr,nc)list(v=matrix(0,nr,nc),
    g=array(0,c(nr,nc,q)),h=array(0,c(nr,nc,q,q)))
  affine<-function(s,nr,nc) {
    if(s$nrow!=nr||s$ncol!=nc||length(s$values)!=nr*nc||
       !is.numeric(s$values)||any(!is.finite(s$values)))
      stop("Invalid LISREL matrix dimensions or values")
    ii<-s$free_x_idx;jj<-s$free_pos_idx
    if(length(ii)!=length(jj)||anyNA(ii)||anyNA(jj)||
       any(!ii%in%seq_len(q))||any(!jj%in%seq_len(nr*nc))||
       anyDuplicated(jj))stop("Invalid LISREL free-index map")
    a<-zero(nr,nc);a$v[]<-s$values
    a$v[jj]<-x[ii]
    if(length(ii))a$g[jj+(ii-1L)*nr*nc]<-1
    a
  }
  slice<-function(a,i,j=NULL) {
    dims<-dim(a$v)
    matrix(if(is.null(j))a$g[,,i] else a$h[,,i,j],dims[1],dims[2])
  }
  add<-function(a,b)list(v=a$v+b$v,g=a$g+b$g,h=a$h+b$h)
  transpose<-function(a)list(v=t(a$v),g=aperm(a$g,c(2,1,3)),
                              h=aperm(a$h,c(2,1,3,4)))
  product<-function(a,b) {
    z<-zero(nrow(a$v),ncol(b$v));z$v<-a$v%*%b$v
    for(i in seq_len(q)) {
      ai<-slice(a,i);bi<-slice(b,i)
      z$g[,,i]<-ai%*%b$v+a$v%*%bi
      for(j in seq_len(i)) {
        v<-slice(a,i,j)%*%b$v+ai%*%slice(b,j)+
          slice(a,j)%*%bi+a$v%*%slice(b,i,j)
        z$h[,,i,j]<-v;z$h[,,j,i]<-v
      }
    }
    z
  }
  lambda<-affine(m$lambda,p,d);theta<-affine(m$theta,p,p)
  psi<-affine(m$psi,d,d)
  T<-zero(d,d);T$v<-diag(d)
  if(isTRUE(group$has_beta)) {
    B<-affine(m$beta,d,d)
    # Exact derivatives of (I-B)^{-1} for affine B.
    T$v<-solve(diag(d)-B$v)
    for(i in seq_len(q))T$g[,,i]<-T$v%*%slice(B,i)%*%T$v
    for(i in seq_len(q))for(j in seq_len(i)) {
      v<-slice(T,i)%*%slice(B,j)%*%T$v+
        slice(T,j)%*%slice(B,i)%*%T$v
      T$h[,,i,j]<-v;T$h[,,j,i]<-v
    }
  }
  A<-product(lambda,T)
  S<-add(product(product(A,psi),transpose(A)),theta)
  mu<-zero(p,1L)
  if(isTRUE(group$has_mean))
    mu<-add(affine(m$nu,p,1L),product(A,affine(m$alpha,d,1L)))
  for(a in list(S,mu))for(v in a)
    if(any(!is.finite(v)))stop("Nonfinite LISREL moment jet")
  list(mu=as.numeric(mu$v),Sigma=S$v,dmu=matrix(mu$g,p,q),
       dSigma=S$g,ddmu=array(mu$h,c(p,q,q)),ddSigma=S$h)
}

# Complete fixed-x likelihood subtracts the empirical covariate density.
# Its derivatives vanish in the fitted scientific coordinates only when
# the implied covariate marginal is fixed. Check value and BOTH derivative
# orders before allowing the existing conditional-likelihood factorization.
predictive_fixed_x_constant <- function(Y,jet,k,mx,sx,tol=1e-10) {
  if(!length(k))return(numeric(nrow(Y)))
  if(anyNA(Y)||anyNA(k)||anyDuplicated(k)||!all(k%in%seq_len(ncol(Y)))||
     length(mx)!=length(k)||!identical(dim(sx),c(length(k),length(k)))||
     any(!is.finite(c(mx,sx))))stop("Invalid complete fixed-x marginal")
  # Drop array dimensions only after slicing. A single covariate is valid.
  d<-c(jet$dmu[k,,drop=FALSE],jet$dSigma[k,k,,drop=FALSE],
       jet$ddmu[k,,,drop=FALSE],jet$ddSigma[k,k,,,drop=FALSE])
  if(any(!is.finite(d))||max(abs(d))>tol)
    stop("Fixed-x implied marginal has nonzero scientific derivatives")
  gap<-max(abs(jet$mu[k]-mx)/(1+abs(mx)),
           abs(jet$Sigma[k,k,drop=FALSE]-sx)/(1+abs(sx)))
  if(!is.finite(gap)||gap>tol)stop("Fixed-x implied marginal differs from empirical marginal")
  predictive_mvn_rows(Y[,k,drop=FALSE],mx,sx)
}

# Fit-level scientific-coordinate bridge. Match fitted moments to lavaan
# at each evaluated state before using the jet. Complete fixed-x is
# allowed only after a zero-derivative and empirical-marginal check.
# Centered likelihood is factorization only.
predictive_lisrel_x_derivatives <- function(int,x,plan=predictive_row_plan(int),
    row_hessian=FALSE,max_bytes=128*1024^2,check_tol=1e-8) {
  lm<-int$lavmodel;ss<-int$lavsamplestats;ld<-int$lavdata
  stopifnot(length(check_tol)==1L,is.finite(check_tol),check_tol>0)
  if(!native_lisrel_backend_supported_components(lm,ss,ld)||
     ld@nlevels!=1L)
    stop("Scientific-coordinate derivative bridge requires supported single-level LISREL")
  if(isTRUE(ss@missing.flag)&&any(lengths(plan$fixed)>0L))
    stop("Fixed-x FIML derivative target not yet supported")
  x<-as.numeric(x)
  lx<-lavaan::lav_model_set_parameters(lm,x)
  if(!scientific_lavmodel_support(lx))stop("Invalid scientific covariance support")
  backend<-native_lisrel_backend_extract_components(lx,ss,ld)
  if(length(x)!=length(backend$x_free_start)||
     max(abs(x-backend$x_free_start)/(1+abs(x)))>check_tol)
    stop("Scientific free-index roundtrip mismatch")
  imp<-lavaan::lav_model_implied(lx)
  out<-lapply(seq_along(plan$Y),function(g) {
    jet<-predictive_lisrel_moment_jet(backend$groups[[g]],x,max_bytes)
    p<-ncol(plan$Y[[g]])
    mu<-if(plan$centred||is.null(imp$mean[[g]]))rep(0,p) else as.numeric(imp$mean[[g]])
    gap<-max(abs(jet$Sigma-imp$cov[[g]])/(1+abs(imp$cov[[g]])),
             abs(jet$mu-mu)/(1+abs(mu)))
    if(!is.finite(gap)||gap>check_tol)stop("LISREL moment jet does not match lavaan")
    a<-do.call(predictive_mvn_row_derivatives,c(list(Y=plan$Y[[g]],
      patterns=plan$patterns[[g]],row_hessian=row_hessian),jet))
    k<-plan$fixed[[g]]
    if(length(k)) {
      mx<-if(plan$centred)rep(0,length(k)) else as.numeric(ss@mean.x[[g]])
      a$loglik<-a$loglik-predictive_fixed_x_constant(plan$Y[[g]],jet,k,mx,ss@cov.x[[g]])
    }
    a
  })
  ll<-unlist(lapply(out,function(a)a$loglik),use.names=FALSE)
  target<-model_loglik_dispatch(x,lm,ss,ld,int$lavoptions,int$lavcache,
                                native_backend=int$native_backend)
  gap<-abs(sum(ll)-target)
  if(!is.finite(target)||target<=-1e40||!is.finite(gap)||
     gap>check_tol*(1+abs(target)))stop("LISREL derivative likelihood does not match fitted target")
  list(loglik=ll,score=do.call(rbind,lapply(out,function(a)a$score)),
       score_sum=Reduce("+",lapply(out,function(a)a$score_sum)),
       hessian_sum=Reduce("+",lapply(out,function(a)a$hessian_sum)),
       group_hessian=if(row_hessian)lapply(out,function(a)a$hessian) else NULL,
       units=plan$units,target=target,gap=gap,
       coordinates="packed scientific x",scope=plan$scope)
}
