# v57: first fast tier comparison, no new MCMC/importance training,
# and no repetition of v53-v56 target integrations. Fresh cubature
# score evaluations only; Gaussian/copula samples need no likelihood.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==4L)
out<-args[1];stage<-args[2];.libPaths(c(args[3],args[4],.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==
 normalizePath(file.path(args[3],"INLAvaan")))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
env<-new.env(parent=asNamespace("INLAvaan"))
for(f in c("binary-conditional-rqmc.R","binary-frozen-comparison.R","binary-fast-tier.R"))
 sys.source(file.path(out,"source",f),env)
with(env,{
  sums<-coords<-list()
  for(label in c("balanced","rare")) {
    cat("BEGIN57\t",label,"\n",sep="")
    tr<-readRDS(file.path(stage,paste0(label,"-v12.rds")))
    mode<-as.numeric(tr$mode);S<-unname(tr$Sigma)
    stopifnot(length(mode)==13L,identical(dim(S),c(13L,13L)),
      all(is.finite(mode)),all(is.finite(S)),isSymmetric(S))
    invisible(chol(S))
    t<-binary_cfa_target(tr$y,tr$factor,order=81L)
    h<-binary_cfa_target(tr$y,tr$factor,order=161L)
    stopifnot(identical(names(tr$mode),t$names))
    a<-t$evaluate(mode);b<-h$evaluate(mode)
    md<-data.frame(label=label,score81=max(abs(a$grad)*sqrt(diag(S))),
      score161=max(abs(b$grad)*sqrt(diag(S))),
      value_gap=abs(a$value-b$value),
      score_gap=max(abs(a$grad-b$grad)*sqrt(diag(S))))
    write.table(md,file.path(out,paste0(label,"-mode-check.tsv")),
      sep="\t",row.names=FALSE,quote=FALSE)
    print(md,digits=12)
    # Verify archived raw mode belongs to the same target at sampled state.
    # No silent reoptimization of a mismatched archived mode.
    stopifnot(all(is.finite(as.matrix(md[,-1]))),
      md$score161<1e-3,md$value_gap<1e-4,md$score_gap<1e-4)
    vbtime<-system.time(vb<-bin57_mean(t,h,mode,S))[["elapsed"]]
    vb$diagnostics$elapsed<-vbtime
    vb$diagnostics$status<-if(vb$diagnostics$high_stationarity<1e-3&&
      vb$diagnostics$rotated_stationarity<1e-2&&
      vb$diagnostics$likelihood_refinement<1e-4&&
      vb$diagnostics$score_refinement<1e-4)"PASS_CUBATURE_PILOT" else "REVIEW"
    saveRDS(vb,file.path(out,paste0(label,"-vb.rds")))
    write.table(vb$history,file.path(out,paste0(label,"-vb-history.tsv")),
      sep="\t",row.names=FALSE,quote=FALSE)
    write.table(vb$diagnostics,file.path(out,paste0(label,"-vb-diagnostics.tsv")),
      sep="\t",row.names=FALSE,quote=FALSE)
    print(vb$diagnostics,digits=10)
    # Freeze pilot compression before reference summaries. No reference
    # draw, error, or posterior reference statistic trains the map.
    prep<-system.time(pilot<-bin57_pilot(tr$pilot,t))[["elapsed"]]
    tm<-system.time(Sa<-bin57_samples(mode,S,vb$mean,pilot,
      seed=if(label=="balanced")57001L else 57002L))[["elapsed"]]
    saveRDS(list(mode=mode,Sigma=S,vb=vb$mean,pilot_mean=pilot$mean,
      pilot_Sigma=pilot$Sigma,pilot_cor=pilot$cor,pilot_skew=pilot$skew,
      pilot_ess=pilot$ess,collapsed_knots=pilot$collapsed_knots,maps=pilot$maps),file.path(out,paste0(label,"-fast-design.rds")))
    r<-readRDS(file.path(stage,paste0(label,"-v11.rds")))
    refs<-bin53_reference(r,tr,t,label);rm(r,tr,pilot);gc()
    pilot_summary<-bin53_summary(Sa$pilot_positive$x,Sa$pilot_positive$w,t)
    compression<-list()
    for(k in names(Sa)) {
      P<-Sa[[k]];s<-bin53_summary(P$x,P$w,t)
      M<-bin53_compare(s,refs$mcmc);I<-bin53_compare(s,refs$iid)
      M$reference<-"mcmc";I$reference<-"iid";D<-rbind(M,I)
      D$label<-label;D$method<-k;D$nodes<-nrow(P$x)
      key<-paste(label,k,sep="_");coords[[key]]<-D
      if(k%in%c("pilot_gaussian","pilot_quantile_copula")) {
        cp<-bin53_compare(s,pilot_summary);cp$method<-k
        compression[[k]]<-cp
        write.table(do.call(rbind,compression),file.path(out,paste0(label,"-compression.tsv")),
          sep="\t",row.names=FALSE,quote=FALSE)
      }
      mx<-max(D$mean_error);ds<-max(D$sd_error);ks<-max(D$cdf_error)
      sums[[key]]<-data.frame(label=label,method=k,nodes=nrow(P$x),
        max_mean=mx,max_sd=ds,max_cdf=ks,max_skew=max(D$skew_error),
        max_quantile=max(D$quantile_error),
        max_correlation=max(abs(s$cor-refs$mcmc$cor),abs(s$cor-refs$iid$cor)),
        sd_mcmc=max(M$sd_error),sd_iid=max(I$sd_error),
        status=if(mx<=.03&&ds<=.03&&ks<=.02)"PASS_PILOT" else "REVIEW")
      saveRDS(P,file.path(out,paste0(key,".rds")))
      write.table(do.call(rbind,sums),file.path(out,"summary.tsv"),
        sep="\t",row.names=FALSE,quote=FALSE)
      write.table(do.call(rbind,coords),file.path(out,"coordinates.tsv"),
        sep="\t",row.names=FALSE,quote=FALSE)
    }
    write.table(data.frame(label=label,pilot_preparation_seconds=prep,
      all_sample_generation_seconds=tm,vb_seconds=vbtime,
      vb_training_calls=vb$diagnostics$training_calls,
      vb_audit_calls=vb$diagnostics$audit_calls,archived_mode_check_calls=2L),
      file.path(out,paste0(label,"-cost.tsv")),sep="\t",row.names=FALSE,quote=FALSE)
    print(do.call(rbind,sums),digits=8)
  }
  stopifnot(length(sums)==10L,length(coords)==10L,
    all(is.finite(do.call(rbind,sums)$max_sd)))
  cat("V57_GATE\tPASS_NUMERICAL_CONTRACT\n")
})
