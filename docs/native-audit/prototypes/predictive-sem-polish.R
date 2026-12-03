# v49 targeted optimizer repair. Retain v48 BFGS and raw curvature oracle.
# Polishing is on the same deleted target, not on the independent refit.
# No eigenvalue clipping or changed acceptance tolerance.
sem49_polish <- function(eval,fit,out,goal=1e-6,maxit=5L) {
  z<-fit$z;history<-list();ne<-0L;bad<-0L
  counted<-function(t) {ne<<-ne+1L;eval(t)}
  a<-sem48_curvature(counted,z)
  initial<-a
  saveRDS(list(z=z,raw=a,optimizer=fit),file.path(out,"before-polish.rds"))
  for(iter in 0:maxit) {
    record<-data.frame(iteration=iter,objective=a$h,stationarity=a$stationarity,
      refinement=a$refine,asymmetry=a$asym,pd=!is.null(a$R),
      scale=NA_real_,evaluations=ne)
    history[[length(history)+1L]]<-record
    write.table(do.call(rbind,history),file.path(out,"polish-history.tsv"),
      sep="\t",row.names=FALSE,quote=FALSE)
    saveRDS(list(z=z,raw=a),file.path(out,"latest-polish.rds"))
    if(is.null(a$R)||a$refine>=1e-4||a$asym>=1e-4)
      stop("Unreliable raw curvature in deletion polish")
    if(a$stationarity<goal||iter==maxit)break
    step<-as.numeric(backsolve(a$R,forwardsolve(t(a$R),a$s)))
    gain<-sum(a$s*step)
    if(!is.finite(gain)||gain<=0)stop("Invalid polishing direction")
    accepted<-FALSE
    for(j in 0:20) {
      scale<-2^(-j);candidate<-z+scale*step
      b<-tryCatch(counted(candidate),error=function(e)NULL)
      if(is.null(b)){bad<-bad+1L;next}
      if(!is.finite(b$h)||any(!is.finite(b$s))) {bad<-bad+1L;next}
      # Absolute roundoff allowance, not a stationarity relaxation.
      allowance<-8*.Machine$double.eps*(1+abs(a$h))
      if(b$h>=a$h+1e-4*scale*gain-allowance) {
        next_raw<-sem48_curvature(counted,candidate)
        if(!is.null(next_raw$R)&&next_raw$refine<1e-4&&
           next_raw$asym<1e-4&&next_raw$stationarity<a$stationarity) {
          z<-candidate;a<-next_raw;accepted<-TRUE
          history[[length(history)]]$scale<-scale
          break
        }
      }
    }
    if(!accepted)stop("No reliable ascent/stationarity-improving polish")
  }
  list(z=z,raw=a,initial=initial,iterations=length(history)-1L,
       evaluations=ne,invalid=bad)
}

sem49_case <- function(d,gcp,missing,label,out,frozen) {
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
  stopifnot(length(chosen)==2L,identical(as.integer(plan$units$case[chosen]),c(268L,9L)))
  chosen<-chosen[plan$units$case[chosen]==9L]
  stopifnot(length(chosen)==1L)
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
    original_z<-warm$z
    polished<-sem49_polish(ed,warm,out)
    warm$z<-polished$z
    w<-polished$raw
    cat(sprintf("POLISH49\t%.17g\t%.17g\t%d\t%d\n",polished$initial$stationarity,w$stationarity,polished$iterations,polished$evaluations))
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
    saveRDS(list(full=z,initial=u,bfgs=original_z,polished=warm$z,cold=cold_z,
      keys=keys,full_raw=a,cold_raw=cold,polished_raw=w),file.path(out,"modes.rds"))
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
      prepolish_stationarity=polished$initial$stationarity,
      frozen_stationarity=frozen$warm_stationarity,
      polish_iterations=polished$iterations,polish_evals=polished$evaluations,
      polish_invalid=polished$invalid,
      frozen_cold_cpo_gap=abs((a$logZ-cold$logZ)-frozen$cold_log_cpo),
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
