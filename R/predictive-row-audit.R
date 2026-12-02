# Selective reconciliation with upstream loo.R (416ec811...).
# A pointwise *factorization* of the fitted likelihood must be checked
# before adding case-deletion approximations. Scope is deliberately
# limited to continuous, unweighted, single-level ML raw data.
# For no-meanstructure models, distinguish centred fitted likelihood
# contributions from a genuine leave-one-case-out refitting target.
predictive_row_plan <- function(int) {
  lm<-int$lavmodel;ld<-int$lavdata;ss<-int$lavsamplestats
  if(!identical(lm@estimator,"ML")||length(ld@ordered)||
     ld@nlevels!=1L||isTRUE(lm@conditional.x))
    stop("Pointwise audit requires continuous single-level ML without conditional.x")
  if("weights"%in%slotNames(ld)&&length(unlist(slot(ld,"weights"))))
    stop("Sampling weights are not supported")
  if(!is.null(int$lavoptions$sampling.weights)&&
     length(int$lavoptions$sampling.weights)>0L&&
     !identical(int$lavoptions$sampling.weights,"none")&&
     !identical(int$lavoptions$sampling.weights,""))
    stop("Sampling weights are not supported")
  G<-lm@ngroups
  Y<-ld@X[seq_len(G)]
  if(length(Y)!=G||any(!vapply(Y,is.matrix,logical(1)))||
     any(vapply(Y,nrow,integer(1))!=as.integer(unlist(ss@nobs))))
    stop("Raw data and fitted sample counts required")
  if(any(vapply(Y,function(y)any(is.infinite(y)),logical(1))))
    stop("Nonfinite observed values")
  fixed<-lapply(ss@x.idx[seq_len(G)],as.integer)
  if(isTRUE(ss@missing.flag)&&any(lengths(fixed)>0L))
    stop("Fixed-x FIML pointwise target not yet supported")
  if(!isTRUE(lm@meanstructure)&&any(vapply(Y,anyNA,logical(1))))
    stop("Missing data without mean structure not supported")
  # ML and Wishart-style covariance rescaling have different
  # conventions. Match the fitted scatter, not a guessed n/(n-1).
  # These pseudo-observations are only a factorization of the fitted
  # centred likelihood; deletion also changes centring.
  centre<-!isTRUE(lm@meanstructure)
  if(centre)for(g in seq_len(G)) {
    y<-sweep(Y[[g]],2,colMeans(Y[[g]]),"-")
    S<-crossprod(y)/nrow(y);T<-ss@cov[[g]]
    k<-which.max(diag(S));scale<-T[k,k]/S[k,k]
    if(!is.finite(scale)||scale<=0||
       max(abs(scale*S-T)/(1+abs(T)))>1e-9)
      stop("Cannot reconstruct fitted centred scatter")
    # A non-unit covariance rescaling is a different data measure.
    # Do not infer its density constants from scatter agreement.
    if(abs(scale-1)>1e-9)stop("Nonstandard covariance rescaling not supported")
    Y[[g]]<-y
  }
  patterns<-lapply(Y,function(y) {
    obs<-!is.na(y)
    key<-apply(obs,1,paste0,collapse="")
    lapply(split(seq_len(nrow(y)),key),function(i)
       list(rows=i,cols=which(obs[i[1L],])))
  })
  units<-data.frame(group=rep(seq_len(G),vapply(Y,nrow,integer(1))),
    case=as.integer(unlist(ld@case.idx[seq_len(G)])))
  if(nrow(units)!=sum(vapply(Y,nrow,integer(1)))||anyDuplicated(units$case))
    stop("Cannot identify original case indices")
  list(Y=Y,patterns=patterns,fixed=fixed,units=units,centred=centre,
       scope=if(centre)"fitted centred likelihood factorization; not deletion target"
             else "observed-data individual likelihood")
}

predictive_mvn_rows <- function(Y,mu,Sigma,patterns=NULL) {
  if(is.null(patterns))patterns<-list(list(rows=seq_len(nrow(Y)),cols=seq_len(ncol(Y))))
  if(length(mu)!=ncol(Y)||!identical(dim(Sigma),c(ncol(Y),ncol(Y))))
    stop("Inconsistent predictive moments")
  out<-numeric(nrow(Y))
  for(p in patterns) {
    k<-p$cols;i<-p$rows
    if(!length(k))next
    R<-chol(Sigma[k,k,drop=FALSE])
    D<-sweep(Y[i,k,drop=FALSE],2,mu[k],"-")
    W<-forwardsolve(t(R),t(D))
    out[i]<--.5*(length(k)*log(2*pi)+2*sum(log(diag(R)))+colSums(W^2))
  }
  out
}

predictive_row_loglik <- function(int,theta,plan=predictive_row_plan(int),
                                    check_tol=1e-8) {
  stopifnot(length(theta)==length(int$theta_star),all(is.finite(theta)),
            is.finite(check_tol),check_tol>0)
  lm<-int$lavmodel
  x<-as.numeric(pars_to_x(theta,int$partable,compute_jac=FALSE))
  lx<-lavaan::lav_model_set_parameters(lm,x)
  if(!scientific_lavmodel_support(lx))stop("Invalid scientific covariance support")
  imp<-lavaan::lav_model_implied(lx)
  ans<-lapply(seq_along(plan$Y),function(g) {
    Y<-plan$Y[[g]];S<-imp$cov[[g]]
    mu<-if(plan$centred||is.null(imp$mean[[g]]))rep(0,ncol(Y)) else as.numeric(imp$mean[[g]])
    ll<-predictive_mvn_rows(Y,mu,S,plan$patterns[[g]])
    k<-plan$fixed[[g]]
    if(length(k)) {
      # Subtract the fixed covariate marginal from the joint
      # observation likelihood. Verify the fitted total at every state.
      ss<-int$lavsamplestats
      mx<-if(plan$centred)rep(0,length(k)) else as.numeric(ss@mean.x[[g]])
      sx<-ss@cov.x[[g]]
      ll<-ll-predictive_mvn_rows(Y[,k,drop=FALSE],mx,sx)
    }
    ll
  })
  ll<-unlist(ans,use.names=FALSE)
  target<-model_loglik_dispatch(x,lm,int$lavsamplestats,int$lavdata,
     int$lavoptions,int$lavcache,native_backend=int$native_backend)
  gap<-abs(sum(ll)-target)
  if(any(!is.finite(ll))||!is.finite(target)||target<=-1e40||
      !is.finite(gap)||gap>check_tol*(1+abs(target)))
    stop("Pointwise likelihood does not match fitted target: gap ",format(gap))
  list(loglik=ll,units=plan$units,target=target,gap=gap,scope=plan$scope)
}

# Exact Gaussian integrals of a local quadratic likelihood surrogate.
# Given theta~N(mu,Omega), l(theta)=l0+s'(theta-mu)+
# .5*(theta-mu)'H*(theta-mu), use L' H L, L L'=Omega.
# This is not an exact integration of the original nonlinear posterior.
# No artificial curvature clipping or silent fallback.
predictive_quadratic_unit <- function(l0,s,H,Omega) {
  m<-length(s)
  stopifnot(length(l0)==1L,is.finite(l0),all(is.finite(s)),
    identical(dim(H),c(m,m)),identical(dim(Omega),c(m,m)),
    all(is.finite(H)),all(is.finite(Omega)),
    isSymmetric(H,tol=1e-8),isSymmetric(Omega,tol=1e-10))
  L<-t(chol(Omega));v<-as.numeric(crossprod(L,s))
  B<-crossprod(L,H%*%L);B<-(B+t(B))/2
  ev<-eigen(B,symmetric=TRUE,only.values=TRUE)$values
  integ<-function(sign) {
    R<-tryCatch(chol(diag(m)-sign*B),error=function(e)NULL)
    if(is.null(R))return(NA_real_)
    sign*l0-sum(log(diag(R)))+.5*sum(forwardsolve(t(R),v)^2)
  }
  lpd<-integ(1);cpo<--integ(-1)
  penalty<-sum(v^2)+.5*sum(B^2)
  list(lpd=lpd,log_cpo=cpo,p_waic=penalty,
    elpd_waic=lpd-penalty,p_loo=lpd-cpo,
    lpd_first=l0+.5*sum(v^2),log_cpo_first=l0-.5*sum(v^2),
    lpd_exists=is.finite(lpd),cpo_exists=is.finite(cpo),
    min_whitened_eigen=min(ev),max_whitened_eigen=max(ev))
}
