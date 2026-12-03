# v48: actual continuous fitted SEM deletion equivalence pilot.
# The rank-two regression identity is NOT assumed for general SEMs.
# Dense initial update and raw numerical joint curvature are research
# references. No public scoring or end-to-end performance claim.
sem48_fit <- function(d,gcp,missing="listwise") {
  acfa("visual =~ x1+x2+x3\ntextual =~ x4+x5+x6",d,
    meanstructure=TRUE,use_gcp=gcp,missing=missing,verbose=FALSE,
    nsamp=32,vb_correction=FALSE,test="none",marginal_method="marggaus")
}
sem48_keys <- function(int) {
  pt<-int$partable
  i<-which(pt$free>0L & !duplicated(pt$free))
  stopifnot(identical(as.integer(pt$free[i]),seq_along(i)))
  paste(pt$group[i],pt$lhs[i],pt$op[i],pt$rhs[i],pt$mat[i],sep="|")
}
sem48_full <- function(int,plan,z) {
  r<-predictive_row_loglik(int,z,plan)
  h<-int$joint_lp(z);s<-as.numeric(int$joint_lp_grad(z))
  if(!is.finite(h)||h<=-1e40||any(!is.finite(s)))stop("Invalid joint target")
  list(h=h,s=s,ll=r$loglik)
}
# Exact row likelihood derivatives from accepted reference. This pilot
# intentionally uses the R oracle, not a new optimized SEM refitter.
sem48_rows <- function(int,plan,z,row_hessian=FALSE) {
  f<-if(length(attr(int$partable,"gcp_blocks")))predictive_lisrel_gcp_derivatives else predictive_lisrel_ordinary_derivatives
  f(int,z,plan,row_hessian)
}
sem48_deleted <- function(int,plan,i,z) {
  a<-sem48_full(int,plan,z)
  r<-sem48_rows(int,plan,z,FALSE)
  if(abs(r$loglik[i]-a$ll[i])>1e-8)stop("Row derivative value mismatch")
  list(h=a$h-a$ll[i],s=a$s-as.numeric(r$score[i,]))
}
sem48_raw <- function(eval,z,h=1e-4) {
  a<-eval(z);q<-length(z);P<-matrix(0,q,q)
  for(j in seq_len(q)) {
    d<-numeric(q);d[j]<-h
    P[,j]<--(eval(z+d)$s-eval(z-d)$s)/(2*h)
  }
  asym<-max(abs(P-t(P))/(1+abs(P)))
  P<-(P+t(P))/2
  R<-tryCatch(chol(P),error=function(e)NULL)
  st<-max(abs(a$s)/sqrt(pmax(abs(diag(P)),1e-12)))
  list(h=a$h,s=a$s,P=P,R=R,asym=asym,stationarity=st,
    logZ=if(is.null(R))NA_real_ else a$h+q*log(2*pi)/2-sum(log(diag(R))))
}
sem48_curvature <- function(eval,z) {
  a<-sem48_raw(eval,z,1e-4);b<-sem48_raw(eval,z,5e-5)
  b$refine<-max(abs(a$P-b$P)/(1+abs(b$P)))
  b$asym<-max(a$asym,b$asym)
  b
}
sem48_opt <- function(eval,z,maxit=100L) {
  # Invalid support is a rejected state, not a clipped covariance.
  # Use BFGS with an analytic score and reject invalid trial values.
  # The final raw curvature is checked independently.
  ne<-0L;bad<-0L;cache<-NULL;key<-NULL
  call<-function(x) {
    if(identical(x,key))return(cache)
    ne<<-ne+1L
    a<-tryCatch(eval(x),error=function(e)NULL)
    if(is.null(a)||!is.finite(a$h)||any(!is.finite(a$s))) {
      bad<<-bad+1L;return(NULL)
    }
    key<<-x;cache<<-a;a
  }
  fn<-function(x){a<-call(x);if(is.null(a))return(1e100);-a$h}
  gr<-function(x){a<-call(x);if(is.null(a))return(rep(0,length(x)));-a$s}
  fit<-optim(z,fn,gr,method="BFGS",control=list(maxit=maxit,reltol=1e-12))
  list(z=fit$par,convergence=fit$convergence,evaluations=ne,invalid=bad)
}
sem48_case <- function(d,gcp,missing,label,out) {
  set.seed(48001L)
  f<-sem48_fit(d,gcp,missing);int<-get_inlavaan_internal(f)
  plan<-predictive_row_plan(int)
  stopifnot(!plan$centred,length(plan$Y)==1L,!length(plan$fixed[[1]]),
    isTRUE(int$evidence_prior_included))
  keys<-sem48_keys(int);z<-as.numeric(int$theta_star)
  ef<-function(t)sem48_full(int,plan,t)
  a<-sem48_curvature(ef,z)
  if(is.null(a$R)||a$stationarity>1e-3||a$refine>1e-4||a$asym>1e-4)
    stop("Full fitted raw curvature/stationarity gate")
  rr<-sem48_rows(int,plan,z,TRUE)
  H<-rr$group_hessian[[1]]
  # Select maximum and median standardized score norm, predeclared.
  influence<-colSums(forwardsolve(t(a$R),t(rr$score))^2)
  rank<-order(influence,plan$units$case)
  chosen<-unique(c(tail(rank,1),rank[ceiling(length(rank)/2)]))
  stopifnot(length(chosen)==2L)
  cat(sprintf("FULL48\t%s\t%d\t%.17g\t%.17g\t%.17g\n",label,length(z),a$stationarity,a$refine,a$asym))
  ans<-list()
  for(i in chosen) {
    k<-plan$units$case[i]
    cat(sprintf("CASE48_BEGIN\t%s\t%d\n",label,k))
    ed<-function(t)sem48_deleted(int,plan,i,t)
    Pd<-a$P+matrix(H[i,,],length(z),length(z))
    Rd<-tryCatch(chol(Pd),error=function(e)NULL)
    u<-z;initial_pd<-!is.null(Rd);initial_used<-FALSE
    one_station<-NA_real_
    if(initial_pd) {
      # Retain finite full-mode residual score, unlike v47 warm start.
      delta<-as.numeric(backsolve(Rd,forwardsolve(t(Rd),a$s-rr$score[i,])))
      for(j in 0:12) {
        candidate<-z+2^(-j)*delta
        b<-tryCatch(ed(candidate),error=function(e)NULL)
        if(!is.null(b)&&b$h>=a$h-rr$loglik[i]) {
          u<-candidate;initial_used<-TRUE;break
        }
      }
    }
    warm<-sem48_opt(ed,u)
    w<-sem48_curvature(ed,warm$z)
    # Actual independent package refit to data with selected row removed.
    # Reconcile coordinate ordering by key, and verify equality of the
    # original-prior deleted target and newly constructed fit target.
    set.seed(48002L+k)
    fd<-sem48_fit(d[-k,,drop=FALSE],gcp,missing)
    di<-get_inlavaan_internal(fd);dp<-predictive_row_plan(di)
    dk<-sem48_keys(di);idx<-match(dk,keys)
    if(length(dk)!=length(keys)||anyNA(idx)||anyDuplicated(idx)||
       !isTRUE(di$evidence_prior_included))stop("Deleted model coordinate/prior mismatch")
    inv<-match(keys,dk)
    ei<-function(t) {
      x<-sem48_full(di,dp,t[idx])
      list(h=x$h,s=x$s[inv])
    }
    cold_z<-as.numeric(di$theta_star)[inv]
    hg<-sg<-0
    for(t in list(z,warm$z,cold_z,z+.001*sin(seq_along(z)))) {
      b<-ed(t);c<-ei(t)
      hg<-max(hg,abs(b$h-c$h))
      sg<-max(sg,max(abs(b$s-c$s)/(1+abs(c$s))))
    }
    if(hg>1e-7||sg>1e-6)stop("Independent refit target mismatch")
    cold<-sem48_curvature(ei,cold_z)
    # Compare actual package refit as returned; no silent extra polishing.
    # Numerical REVIEW is retained rather than claimed as a pass.
    modegap<-max(abs(warm$z-cold_z))
    logZgap<-abs(w$logZ-cold$logZ)
    pd<-!is.null(w$R)&&!is.null(cold$R)
    ok<-pd&&warm$convergence==0L&&w$stationarity<1e-4&&cold$stationarity<1e-4&&
      w$refine<1e-4&&cold$refine<1e-4&&w$asym<1e-4&&cold$asym<1e-4&&
      modegap<1e-3&&is.finite(logZgap)&&logZgap<1e-3
    row<-data.frame(label=label,case=k,q=length(z),influence=influence[i],
      initial_pd=initial_pd,initial_used=initial_used,warm_convergence=warm$convergence,
      warm_evals=warm$evaluations,invalid=warm$invalid,
      target_gap=hg,score_gap=sg,mode_gap=modegap,logZ_gap=logZgap,
      warm_stationarity=w$stationarity,cold_stationarity=cold$stationarity,
      warm_refinement=w$refine,cold_refinement=cold$refine,
      warm_asymmetry=w$asym,cold_asymmetry=cold$asym,
      warm_log_cpo=a$logZ-w$logZ,cold_log_cpo=a$logZ-cold$logZ,
      status=if(ok)"PASS_REFIT_EQUIVALENCE" else "REVIEW")
    ans[[length(ans)+1L]]<-row
    write.table(do.call(rbind,ans),file.path(out,paste0(label,".tsv")),
      sep="\t",row.names=FALSE,quote=FALSE)
    print(row,digits=12)
  }
  do.call(rbind,ans)
}
