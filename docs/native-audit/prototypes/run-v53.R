# v53 full frozen balanced/rare comparison, no new MCMC or fit training.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==4L)
out<-args[1];stage<-args[2];.libPaths(c(args[3],args[4],.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==
 normalizePath(file.path(args[3],"INLAvaan")))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
env<-new.env(parent=asNamespace("INLAvaan"))
for(f in c("binary-conditional-rqmc.R","binary-frozen-comparison.R"))
 sys.source(file.path(out,"source",f),env)
with(env,{
  summaries<-details<-list()
  write_checkpoint<-function() {
    write.table(do.call(rbind,summaries),file.path(out,"summary.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
    write.table(do.call(rbind,details),file.path(out,"coordinates.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  }
  for(label in c("balanced","rare")) {
    cat("BEGIN53\t",label,"\n",sep="")
    r<-readRDS(file.path(stage,paste0(label,"-v11.rds")))
    train<-readRDS(file.path(stage,paste0(label,"-v12.rds")))
    stopifnot(identical(r$y,train$y),identical(as.integer(r$factor),as.integer(train$factor)),
      ncol(train$y)==6L,max(train$factor)==2L)
    target<-binary_cfa_target(train$y,train$factor,order=161L)
    high<-binary_cfa_target(train$y,train$factor,order=201L)
    prep_tm<-system.time(prep<-bin53_prepare(train,target))[["elapsed"]]
    # Independent original reference cross-comparison; do not use it
    # in selecting coordinate, cuts, proposal, or final seed.
    refs<-bin53_reference(r,train,target,label)
    cmp<-refs$compare
    write.table(cmp,file.path(out,paste0(label,"-reference-agreement.tsv")),
      sep="\t",row.names=FALSE,quote=FALSE)
    cat(sprintf("REFERENCE53\t%s\t%d\t%d\t%d\t%.17g\t%.17g\t%.17g\n",
      label,refs$nchain,refs$n,refs$iid_n,max(cmp$mean_error),max(cmp$sd_error),max(cmp$cdf_error)))
    # Check actual full-target likelihood and native value-only vs
    # fused evaluator at pilot states including variance contributors.
    j<-prep$coordinate;X<-prep$pilot_x;w<-prep$pilot_w
    f<-w*(X[,j]-sum(w*X[,j]))^2
    ii<-unique(c(order(w,decreasing=TRUE)[1:4],order(f,decreasing=TRUE)[1:4]))
    diag<-t(vapply(ii,function(i) {
      z<-X[i,];a<-target$log_posterior(z);b<-target$evaluate(z)$value
      c(value=a,fused=b,gh201=high$log_posterior(z))
    },numeric(3)))
    dg<-data.frame(index=ii,diag,value_gap=abs(diag[,1]-diag[,2]),
      rule_gap=abs(diag[,1]-diag[,3]))
    write.table(dg,file.path(out,paste0(label,"-target-check.tsv")),sep="\t",row.names=FALSE,quote=FALSE)
    stopifnot(all(is.finite(as.matrix(dg))),max(dg$value_gap)<1e-8,max(dg$rule_gap)<1e-4)
    saveRDS(list(proposal=train$proposal,coordinate=j,cuts=prep$cuts,
      pilot_ess=prep$pilot_ess,second_ess=prep$second_ess,
      target_names=target$names,reference_n=refs$n,reference_iid_n=refs$iid_n),
      file.path(out,paste0(label,"-design.rds")))
    cat("DESIGN53\t",label,"\t",j,"\t",paste(prep$cuts,collapse=","),"\n",sep="")
    rm(r,train);gc()
    # Equal full-target evaluation budgets, not equal outer nodes.
    # Two budgets for each method; all final seeds new and frozen.
    for(B in c(1L,2L)) {
      outer<-c(64L,128L)[B];order<-c(8L,16L)[B]
      seed<-530000L+if(label=="rare")10000L else 0L
      seed<-seed+1000L*B
      for(method in c("joint","conditional","panel")) {
        key<-paste(label,B,method,sep="_");cat("RUN53\t",key,"\n",sep="")
        before<-target$value_diagnostics()
        tm<-system.time(a<-bin53_integrate(target$log_posterior,prep$proposal,
          prep$warp,j,outer=outer,order=order,reps=4L,seed=seed,
          method=if(method=="joint")"joint" else "conditional",
          panel_cuts=if(method=="panel")prep$cuts else NULL))[["elapsed"]]
        after<-target$value_diagnostics()
        n<-outer*order*length(prep$proposal$weights)*4L
        stopifnot(a$nodes==n,all(is.finite(c(a$mean,a$sd,a$skew,a$logZ))))
        P<-bin53_pool(a);S<-bin53_summary(P$x,P$w,target)
        # Raw and scientific posterior moments from the same positive rule.
        M<-bin53_compare(S,refs$mcmc);I<-bin53_compare(S,refs$iid)
        M$reference<-"mcmc";I$reference<-"iid"
        D<-rbind(M,I);D$label<-label;D$budget<-B;D$method<-method;D$nodes<-n
        details[[key]]<-D
        maxmean<-max(D$mean_error);maxsd<-max(D$sd_error);maxcdf<-max(D$cdf_error)
        # Predeclared descriptive pilot screens, not production certification.
        status<-if(maxmean<=.03&&maxsd<=.03&&maxcdf<=.02)"PASS_PILOT" else "REVIEW"
        summaries[[key]]<-data.frame(label=label,budget=B,method=method,nodes=n,
          coordinate=j,components=length(prep$proposal$weights),
          max_mean=maxmean,max_sd=maxsd,max_cdf=maxcdf,max_skew=max(D$skew_error),
          max_quantile=max(D$quantile_error),
          selected_raw_sd=max(D$sd_error[D$coordinate==paste0("raw:",target$names[j])]),
          selected_raw_skew=max(D$skew_error[D$coordinate==paste0("raw:",target$names[j])]),
          max_correlation=max(abs(S$cor-refs$mcmc$cor),abs(S$cor-refs$iid$cor)),
          logZ=a$logZ,logZ_gap=abs(a$logZ-refs$iid_logZ),
          ess=a$ess,max_sd_mcse_rel=max(a$sd_mcse/a$sd),
          max_variance_top1=max(a$top1_variance),
          proposal_reuse_setup_seconds=prep_tm,evaluation_seconds=tm,
          native_calls=after$calls-before$calls,fallbacks=after$fallbacks-before$fallbacks,
          status=status)
        # Save raw new nodes and weights, not reference samples or
        # duplicated estimand matrices. Keep independent shift masses.
        a$replicates<-lapply(a$replicates,function(b){b$V<-NULL;b})
        saveRDS(a,file.path(out,paste0(key,".rds")))
        write_checkpoint()
        print(summaries[[key]],digits=8)
      }
    }
  }
  a<-do.call(rbind,summaries)
  stopifnot(nrow(a)==12L,all(is.finite(a$max_sd)),
    all(vapply(split(a$nodes,list(a$label,a$budget)),function(n)length(unique(n))==1L,logical(1))))
  cat("V53_GATE\tPASS_NUMERICAL_CONTRACT\n")
})
