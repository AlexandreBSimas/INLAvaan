# v54: new final shifts, training exclusively on frozen v53 joint nodes.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==5L)
out<-args[1];stage<-args[2];old<-args[3]
.libPaths(c(args[4],args[5],.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==
 normalizePath(file.path(args[4],"INLAvaan")))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
env<-new.env(parent=asNamespace("INLAvaan"))
for(f in c("binary-conditional-rqmc.R","binary-frozen-comparison.R","binary-moment-envelope.R"))
 sys.source(file.path(out,"source",f),env)
with(env,{
  oldtab<-read.delim(file.path(old,"summary.tsv"))
  stopifnot(nrow(oldtab)==12L,all(oldtab$status=="REVIEW"))
  summaries<-details<-list()
  for(label in c("balanced","rare")) {
    cat("BEGIN54\t",label,"\n",sep="")
    r<-readRDS(file.path(stage,paste0(label,"-v11.rds")))
    tr<-readRDS(file.path(stage,paste0(label,"-v12.rds")))
    stopifnot(identical(r$y,tr$y),identical(as.integer(r$factor),as.integer(tr$factor)))
    target<-binary_cfa_target(tr$y,tr$factor,order=161L)
    warp<-binary_cfa_warp(tr$factor)
    design<-readRDS(file.path(old,paste0(label,"-design.rds")))
    stopifnot(identical(design$target_names,target$names),
      identical(design$proposal,tr$proposal))
    a<-readRDS(file.path(old,paste0(label,"_1_joint.rds")))
    b<-readRDS(file.path(old,paste0(label,"_2_joint.rds")))
    baseline<-oldtab[oldtab$label==label&oldtab$budget==2L&oldtab$method=="joint",]
    stopifnot(nrow(baseline)==1L,abs(b$logZ-baseline$logZ)<1e-8)
    tm<-system.time(prep<-bin54_train(a,b,design$proposal,target,warp))[["elapsed"]]
    # Freeze training outputs before reading posterior reference draws
    # for summaries. The training function has no reference argument.
    saveRDS(prep,file.path(out,paste0(label,"-training.rds")))
    write.table(prep$diagnostics,file.path(out,paste0(label,"-training.tsv")),
      sep="\t",row.names=FALSE,quote=FALSE)
    write.table(prep$coordinates,file.path(out,paste0(label,"-training-coordinates.tsv")),
      sep="\t",row.names=FALSE,quote=FALSE)
    refs<-bin53_reference(r,tr,target,label)
    rm(r,tr,a,b);gc()
    # Same 32768 target evaluations as v53 larger budget, new shifts,
    # common random numbers across the two new proposals.
    seed<-if(label=="balanced")541001L else 542001L
    for(method in names(prep$proposals)) {
      key<-paste(label,method,sep="_");cat("RUN54\t",key,"\n",sep="")
      prop<-prep$proposals[[method]]
      before<-target$value_diagnostics()
      tt<-system.time(a<-bin53_integrate(target$log_posterior,prop,warp,
        j=design$coordinate,outer=128L,order=16L,reps=4L,seed=seed,
        method="joint"))[["elapsed"]]
      after<-target$value_diagnostics()
      stopifnot(a$nodes==32768L,all(is.finite(c(a$mean,a$sd,a$skew,a$logZ))))
      P<-bin53_pool(a);S<-bin53_summary(P$x,P$w,target)
      M<-bin53_compare(S,refs$mcmc);I<-bin53_compare(S,refs$iid)
      M$reference<-"mcmc";I$reference<-"iid";D<-rbind(M,I)
      D$label<-label;D$method<-method;D$nodes<-a$nodes
      details[[key]]<-D
      mx<-max(D$mean_error);sd<-max(D$sd_error);ks<-max(D$cdf_error)
      summaries[[key]]<-data.frame(label=label,method=method,nodes=a$nodes,
        max_mean=mx,max_sd=sd,max_cdf=ks,max_skew=max(D$skew_error),
        max_quantile=max(D$quantile_error),
        max_correlation=max(abs(S$cor-refs$mcmc$cor),abs(S$cor-refs$iid$cor)),
        baseline_sd=baseline$max_sd,baseline_mean=baseline$max_mean,
        baseline_cdf=baseline$max_cdf,
        logZ=a$logZ,logZ_gap=abs(a$logZ-refs$iid_logZ),ess=a$ess,
        max_sd_mcse_rel=max(a$sd_mcse/a$sd),max_variance_top1=max(a$top1_variance),
        training_seconds=tm,evaluation_seconds=tt,
        native_calls=after$calls-before$calls,fallbacks=after$fallbacks-before$fallbacks,
        status=if(mx<=.03&&sd<=.03&&ks<=.02)"PASS_PILOT" else "REVIEW")
      a$replicates<-lapply(a$replicates,function(b){b$V<-NULL;b})
      saveRDS(a,file.path(out,paste0(key,".rds")))
      write.table(do.call(rbind,summaries),file.path(out,"summary.tsv"),
        sep="\t",row.names=FALSE,quote=FALSE)
      write.table(do.call(rbind,details),file.path(out,"coordinates.tsv"),
        sep="\t",row.names=FALSE,quote=FALSE)
      print(summaries[[key]],digits=10)
    }
  }
  z<-do.call(rbind,summaries)
  stopifnot(nrow(z)==4L,all(z$nodes==32768L),
    all(is.finite(z$max_sd)),all(z$native_calls==z$nodes))
  cat("V54_GATE\tPASS_NUMERICAL_CONTRACT\n")
})
