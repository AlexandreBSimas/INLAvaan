# v58: known Gaussian oracle, then actual warped binary VI.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==4L)
out<-args[1];stage<-args[2];.libPaths(c(args[3],args[4],.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==
 normalizePath(file.path(args[3],"INLAvaan")))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
env<-new.env(parent=asNamespace("INLAvaan"))
for(f in c("binary-conditional-rqmc.R","binary-frozen-comparison.R","binary-full-vb.R"))
 sys.source(file.path(out,"source",f),env)
with(env,{
  # Known normalized multivariate Gaussian, nontrivial covariance and
  # nonidentity affine whitening. Moment-balanced rule is exact here.
  mu<-c(.4,-.3,.7);S<-matrix(c(1,.2,.3,.2,1.4,-.1,.3,-.1,.8),3)
  P<-chol2inv(chol(S));cn<--1.5*log(2*pi)-sum(log(diag(chol(S))))
  ev<-function(x){r<-x-mu;list(value=cn-sum(r*(P%*%r))/2,grad=-as.numeric(P%*%r))}
  B<-t(chol(matrix(c(1.2,.1,.2,.1,.9,.1,.2,.1,1.1),3)))
  base<-c(-.1,.2,0);E<-bin58_rule(3L,128L,58000L)
  obj<-bin58_objective(ev,base,B,E)
  fd<-bin58_fd(obj,seq_along(obj$start)*.01)
  fit<-bin58_opt(obj,max_batches=80L,maxit=60L,tol=1e-8)
  m<-as.numeric(base+B%*%fit$parameters$m)
  L<-B%*%fit$parameters$L
  diag<-data.frame(fd_gap=fd,mean_gap=max(abs(m-mu)),
    covariance_gap=max(abs(tcrossprod(L)-S)),elbo_gap=abs(fit$value),
    stationarity=max(abs(fit$grad)),status=fit$status)
  write.table(diag,file.path(out,"gaussian-oracle.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  print(diag,digits=12)
  stopifnot(fd<1e-7,diag$mean_gap<1e-6,diag$covariance_gap<1e-6,
    diag$elbo_gap<1e-10)
  sums<-coords<-list()
  for(label in c("balanced","rare")) {
    cat("BEGIN58\t",label,"\n",sep="")
    tr<-readRDS(file.path(stage,paste0(label,"-v12.rds")))
    t<-binary_cfa_target(tr$y,tr$factor,order=81L)
    hi<-binary_cfa_target(tr$y,tr$factor,order=161L)
    wt<-binary_cfa_warped_target(t);wh<-binary_cfa_warped_target(hi)
    init<-bin58_init(tr$pilot,wt$warp);d<-length(init$base)
    stopifnot(d==13L)
    seed<-if(label=="balanced")58100L else 58200L
    E<-bin58_rule(d,128L,seed);A<-bin58_rule(d,128L,seed+1L)
    # Separate small paired rule audits likelihood order, not the
    # integration bias of either 128-node variational objective.
    F<-bin58_rule(d,32L,seed+2L)
    ob<-bin58_objective(wt$evaluate,init$base,init$B,E)
    au<-bin58_objective(wt$evaluate,init$base,init$B,A)
    a0<-au$at(ob$start)
    elapsed<-system.time(fit<-bin58_opt(ob))[["elapsed"]]
    a1<-au$at(fit$p)
    lo<-bin58_objective(wt$evaluate,init$base,init$B,F)
    high<-bin58_objective(wh$evaluate,init$base,init$B,F)
    l<-lo$at(fit$p);h<-high$at(fit$p)
    # Directional derivative test of actual transformed target at
    # independent deterministic probe states, not a target change.
    v<-sin(seq_len(d));v<-v/sqrt(sum(v*v))
    zz<-init$base;dh<-1e-5
    g<-wt$evaluate(zz)$grad
    fd<-abs(sum(g*v)-(wt$evaluate(zz+dh*v)$value-
      wt$evaluate(zz-dh*v)$value)/(2*dh))/(1+abs(sum(g*v)))
    stopifnot(is.finite(fd),fd<1e-5)
    dg<-data.frame(label=label,train_status=fit$status,iterations=fit$iterations,
      training_calls=unname(fit$counts["calls"]),training_batches=unname(fit$counts["batches"]),
      audit_calls=unname(au$counts()["calls"]),rule_refinement_calls=64L,
      warp_score_check_calls=3L,invalid=fit$invalid,training_stationarity=max(abs(fit$grad)),
      audit_stationarity=max(abs(a1$grad)),audit_elbo_change=a1$value-a0$value,
      rule_elbo_gap=abs(a1$value-fit$value),
      likelihood_refinement=abs(l$value-h$value),score_refinement=max(abs(l$grad-h$grad)),
      warp_fd_gap=fd,training_seconds=elapsed,
      status=if(max(abs(fit$grad))<1e-3&&max(abs(a1$grad))<1e-2&&
        a1$value>=a0$value&&abs(l$value-h$value)<1e-4&&
        max(abs(l$grad-h$grad))<1e-4)"PASS_VB_PILOT" else "REVIEW")
    stopifnot(fit$counts["batches"]<=30L,all(diff(fit$history$elbo)>=-1e-10))
    saveRDS(list(init=init,fit=fit,training_rule=E,audit_rule=A,refinement_rule=F,
      diagnostics=dg),file.path(out,paste0(label,"-full-vb.rds")))
    write.table(dg,file.path(out,paste0(label,"-full-vb-diagnostics.tsv")),
      sep="\t",row.names=FALSE,quote=FALSE)
    write.table(fit$history,file.path(out,paste0(label,"-full-vb-history.tsv")),
      sep="\t",row.names=FALSE,quote=FALSE)
    print(dg,digits=10)
    # Freeze fitted approximation before comparing against references.
    methods<-list(warped_pilot_gaussian=bin58_draw(init,ob$unpack(ob$start),wt$warp,seed=seed+3L),
      warped_full_vb=bin58_draw(init,fit$parameters,wt$warp,seed=seed+3L))
    r<-readRDS(file.path(stage,paste0(label,"-v11.rds")))
    refs<-bin53_reference(r,tr,t,label);rm(r,tr);gc()
    for(k in names(methods)) {
      a<-methods[[k]];s<-bin53_summary(a$x,a$w,t)
      M<-bin53_compare(s,refs$mcmc);I<-bin53_compare(s,refs$iid)
      M$reference<-"mcmc";I$reference<-"iid";D<-rbind(M,I)
      D$label<-label;D$method<-k
      key<-paste(label,k,sep="_");coords[[key]]<-D
      mx<-max(D$mean_error);ds<-max(D$sd_error);ks<-max(D$cdf_error)
      sums[[key]]<-data.frame(label=label,method=k,nodes=nrow(a$x),
        max_mean=mx,max_sd=ds,max_cdf=ks,max_skew=max(D$skew_error),
        max_quantile=max(D$quantile_error),
        max_correlation=max(abs(s$cor-refs$mcmc$cor),abs(s$cor-refs$iid$cor)),
        status=if(mx<=.03&&ds<=.03&&ks<=.02)"PASS_PILOT" else "REVIEW")
      saveRDS(a,file.path(out,paste0(key,".rds")))
      write.table(do.call(rbind,sums),file.path(out,"summary.tsv"),
        sep="\t",row.names=FALSE,quote=FALSE)
      write.table(do.call(rbind,coords),file.path(out,"coordinates.tsv"),
        sep="\t",row.names=FALSE,quote=FALSE)
    }
  }
  stopifnot(length(sums)==4L,all(is.finite(do.call(rbind,sums)$max_sd)))
  print(do.call(rbind,sums),digits=10)
  cat("V58_GATE\tPASS_NUMERICAL_CONTRACT\n")
})
