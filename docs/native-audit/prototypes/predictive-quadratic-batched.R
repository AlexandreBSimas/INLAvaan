# Experimental bounded quadratic predictive scoring with explicit Gaussian
# carrier N(theta, Omega) in the packed unrestricted coordinates.
# Integrates the local likelihood SURROGATE, not the nonlinear posterior.
# No automatic posterior covariance choice or public LOO/WAIC dispatch.
predictive_quadratic_factored <- function(l0,s,H,L) {
  v<-as.numeric(crossprod(L,s))
  B<-crossprod(L,H%*%L);B<-(B+t(B))/2
  if(any(!is.finite(c(v,B))))stop("Nonfinite whitened quadratic")
  ev<-eigen(B,symmetric=TRUE,only.values=TRUE)$values
  integ<-function(sign) {
    R<-tryCatch(chol(diag(length(s))-sign*B),error=function(e)NULL)
    if(is.null(R))return(NA_real_)
    z<-sign*l0-sum(log(diag(R)))+.5*sum(forwardsolve(t(R),v)^2)
    if(!is.finite(z))return(NA_real_)
    z
  }
  lpd<-integ(1);cpo<--integ(-1)
  penalty<-sum(v^2)+.5*sum(B^2)
  if(!is.finite(penalty))stop("Nonfinite quadratic variance")
  c(lpd=lpd,log_cpo=cpo,p_waic=penalty,elpd_waic=lpd-penalty,
    p_loo=lpd-cpo,lpd_first=l0+.5*sum(v^2),log_cpo_first=l0-.5*sum(v^2),
    lpd_exists=as.numeric(is.finite(lpd)),cpo_exists=as.numeric(is.finite(cpo)),
    min_whitened_eigen=min(ev),max_whitened_eigen=max(ev))
}

# Keep only the actual unrestricted support of this group.
# Cross-covariance with omitted coordinates is already accounted for
# by the Gaussian marginal on u. No Schur/conditional covariance here.
predictive_quadratic_local_map <- function(map,ids,Omega) {
  a<-map$rows[ids]
  u<-sort(unique(unlist(lapply(a,function(z)z$ids))))
  if(!length(u))stop("Empty group coordinate support")
  j<-lapply(a,function(z)match(z$ids,u))
  J<-matrix(0,length(ids),length(u))
  for(k in seq_along(a))if(length(j[[k]]))J[k,j[[k]]]<-a[[k]]$g
  L<-t(chol(Omega[u,u,drop=FALSE]))
  list(u=u,j=j,J=J,L=L,rows=a)
}

predictive_quadratic_local_batch <- function(a,local) {
  n<-length(a$loglik);m<-ncol(a$score);w<-length(local$u)
  stopifnot(identical(dim(a$hessian),c(n,m,m)),nrow(local$J)==m)
  score<-a$score%*%local$J
  ans<-matrix(NA_real_,n,11L)
  for(i in seq_len(n)) {
    H<-crossprod(local$J,matrix(a$hessian[i,,],m,m)%*%local$J)
    for(k in seq_len(m)) {
      j<-local$j[[k]]
      if(length(j))H[j,j]<-H[j,j,drop=FALSE]+a$score[i,k]*local$rows[[k]]$H
    }
    z<-predictive_quadratic_factored(a$loglik[i],score[i,],H,local$L)
    if(i==1L)colnames(ans)<-names(z)
    ans[i,]<-z
  }
  ans
}

# Split each missing pattern into bounded chunks. Each moment jet and
# group-local map is constructed once; the native contraction currently
# refactorizes the observed covariance per chunk. This is a memory-first
# implementation, not the final streaming native contraction.
predictive_fitted_quadratic_batched <- function(int,theta,Omega,
    plan=predictive_row_plan(int),batch_size=64L,max_bytes=128*1024^2,
    check_tol=1e-8) {
  lm<-int$lavmodel;ss<-int$lavsamplestats;ld<-int$lavdata
  q<-length(theta)
  stopifnot(q>0L,is.numeric(theta),all(is.finite(theta)),
    q==length(int$theta_star),identical(dim(Omega),c(q,q)),
    all(is.finite(Omega)),isSymmetric(Omega,tol=1e-10),
    length(batch_size)==1L,is.finite(batch_size),batch_size>=1,
    batch_size==floor(batch_size),batch_size<=.Machine$integer.max,
    length(max_bytes)==1L,is.finite(max_bytes),max_bytes>0,
    length(check_tol)==1L,is.finite(check_tol),check_tol>0)
  if(isTRUE(plan$centred))stop("Centered factorization is not a deletion target")
  if(!native_lisrel_backend_supported_components(lm,ss,ld)||ld@nlevels!=1L)
    stop("Quadratic prototype requires supported single-level LISREL")
  if(isTRUE(ss@missing.flag)&&any(lengths(plan$fixed)>0L))
    stop("Fixed-x FIML derivative target not yet supported")
  n<-nrow(plan$units)
  if(8*(3*as.double(q)^2+24*as.double(n))>max_bytes)
    stop("Quadratic output/carrier exceeds memory budget")
  chol(Omega) # validate full carrier, not just local marginals
  map<-predictive_structured_map_jet(theta,int$partable,max_bytes)
  x<-as.numeric(map$x)
  lx<-lavaan::lav_model_set_parameters(lm,x)
  if(!scientific_lavmodel_support(lx))stop("Invalid scientific covariance support")
  backend<-native_lisrel_backend_extract_components(lx,ss,ld)
  if(length(x)!=length(backend$x_free_start)||
    max(abs(x-backend$x_free_start)/(1+abs(x)))>check_tol)
    stop("Scientific free-index roundtrip mismatch")
  imp<-lavaan::lav_model_implied(lx)
  out<-vector("list",length(plan$Y));ll<-out;diagnostics<-out
  for(g in seq_along(plan$Y)) {
    Y<-plan$Y[[g]];p<-ncol(Y);ng<-nrow(Y)
    loc<-predictive_local_group_spec(backend$groups[[g]],q)
    ids<-loc$ids;m<-length(ids)
    jet<-predictive_native_lisrel_jet_cpp(loc$group,x[ids],max_bytes)
    mu<-as.numeric(imp$mean[[g]])
    gap<-max(abs(jet$Sigma-imp$cov[[g]])/(1+abs(imp$cov[[g]])),
             abs(jet$mu-mu)/(1+abs(mu)))
    if(length(mu)!=p||!is.finite(gap)||gap>check_tol)
      stop("Quadratic local moments do not match lavaan")
    local<-predictive_quadratic_local_map(map,ids,Omega)
    w<-length(local$u)
    # Budget is a numerical workspace screen, not a total RSS bound.
    # Include chunk row Hessians, local whitening and contraction work.
    # Final dense scientific jets are still bounded by their own guard.
    fixed_bytes<-8*(8*as.double(p)^2*(m+1)+8*as.double(w)^2+
      3*as.double(m)^2+as.double(m)*w)
    per_row<-8*(2*as.double(m)^2+3*as.double(m)+6*p+24)
    cap<-min(batch_size,floor((max_bytes-fixed_bytes)/per_row))
    if(!is.finite(cap)||cap<1)stop("Quadratic batch exceeds memory budget")
    cap<-as.integer(cap)
    k<-plan$fixed[[g]]
    fixed<-if(length(k))predictive_fixed_x_constant(Y,jet,k,
      as.numeric(ss@mean.x[[g]]),ss@cov.x[[g]]) else numeric(ng)
    z<-matrix(NA_real_,ng,11L);l<-numeric(ng);seen<-integer(ng)
    peak<-0L;chunks<-0L
    for(pat in plan$patterns[[g]]) {
      ii<-pat$rows
      if(!length(ii)||anyNA(ii)||anyDuplicated(ii)||!all(ii%in%seq_len(ng))||
         any(seen[ii]!=0L))stop("Invalid quadratic row partition")
      seen[ii]<-1L
      for(start in seq.int(1L,length(ii),by=cap)) {
        take<-ii[seq.int(start,min(length(ii),start+cap-1L))]
        r<-length(take)
        pats<-list(list(rows=seq_len(r),cols=as.integer(pat$cols)))
        a<-do.call(predictive_native_rows_cpp,c(list(Y=Y[take,,drop=FALSE],
          patterns=pats,row_hessian=TRUE,max_bytes=max_bytes),jet))
        a$loglik<-a$loglik-fixed[take]
        b<-predictive_quadratic_local_batch(a,local)
        if(is.null(colnames(z)))colnames(z)<-colnames(b)
        z[take,]<-b;l[take]<-a$loglik
        peak<-max(peak,r);chunks<-chunks+1L
      }
    }
    if(any(seen!=1L))stop("Incomplete quadratic row partition")
    out[[g]]<-z;ll[[g]]<-l
    diagnostics[[g]]<-data.frame(group=g,scientific=m,unrestricted=w,
      rows=ng,requested_batch=batch_size,actual_max_batch=peak,chunks=chunks)
  }
  ll<-unlist(ll,use.names=FALSE)
  target<-model_loglik_dispatch(x,lm,ss,ld,int$lavoptions,int$lavcache,
    native_backend=int$native_backend)
  gap<-abs(sum(ll)-target)
  if(any(!is.finite(ll))||!is.finite(target)||target<=-1e40||
     !is.finite(gap)||gap>check_tol*(1+abs(target)))
    stop("Quadratic likelihood does not match fitted target")
  z<-as.data.frame(do.call(rbind,out))
  z$lpd_exists<-as.logical(z$lpd_exists);z$cpo_exists<-as.logical(z$cpo_exists)
  list(units=plan$units,loglik=ll,quadratic=z,diagnostics=do.call(rbind,diagnostics),
    target=target,gap=gap,scope=plan$scope,
    carrier="explicit Gaussian in packed unrestricted coordinates",
    approximation="local second-order likelihood surrogate; not validated LOO/WAIC")
}
