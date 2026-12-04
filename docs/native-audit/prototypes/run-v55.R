# v55: no old target evaluations repeated. Offline pair pooling,
# then one new 32768-evaluation balanced mixture rule.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==5L)
out<-args[1];stage<-args[2];old<-args[3]
.libPaths(c(args[4],args[5],.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==
 normalizePath(file.path(args[4],"INLAvaan")))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
env<-new.env(parent=asNamespace("INLAvaan"))
for(f in c("binary-conditional-rqmc.R","binary-frozen-comparison.R","binary-balance-pool.R"))
 sys.source(file.path(out,"source",f),env)
with(env,{
  oldtab<-read.delim(file.path(old,"summary.tsv"))
  stopifnot(nrow(oldtab)==4L,
    all(oldtab$status[oldtab$label=="balanced"]=="REVIEW"),
    all(oldtab$status[oldtab$label=="rare"]=="PASS_PILOT"))
  train<-readRDS(file.path(old,"balanced-training.rds"))
  p<-bin55_proposal(train$proposals$posterior)
  q<-bin55_proposal(train$proposals$moment)
  mix<-bin55_mix(p,q)
  A<-readRDS(file.path(old,"balanced_posterior.rds"))
  B<-readRDS(file.path(old,"balanced_moment.rds"))
  r<-readRDS(file.path(stage,"balanced-v11.rds"))
  tr<-readRDS(file.path(stage,"balanced-v12.rds"))
  target<-binary_cfa_target(tr$y,tr$factor,order=161L)
  warp<-binary_cfa_warp(tr$factor)
  stopifnot(identical(r$y,tr$y),identical(as.integer(r$factor),as.integer(tr$factor)))
  refs<-bin53_reference(r,tr,target,"balanced")
  rm(r,tr);gc()
  # Algebraic density identity for the eight-component mixture.
  zz<-t(vapply(seq_len(32L),function(i)warp$forward(A$replicates[[1]]$x[i,]),
               numeric(13L)))
  a<-p$logq_batch(zz);b<-q$logq_batch(zz);top<-pmax(a,b)
  truth<-top+log((exp(a-top)+exp(b-top))/2)
  gap<-max(abs(mix$logq_batch(zz)-truth))
  stopifnot(gap<1e-10)
  saveRDS(list(centers=mix$centers,covs=mix$covs,weights=mix$weights,df=mix$df),
          file.path(out,"balanced-mixture-design.rds"))
  cat(sprintf("DENSITY55\t%.17g\n",gap))
  summaries<-details<-list()
  record<-function(a,key,calls,elapsed,fallbacks) {
    P<-bin53_pool(a);S<-bin53_summary(P$x,P$w,target)
    M<-bin53_compare(S,refs$mcmc);I<-bin53_compare(S,refs$iid)
    M$reference<-"mcmc";I$reference<-"iid";D<-rbind(M,I)
    dg<-bin55_diag(a,target)
    D$method<-key;D$nodes<-a$nodes
    D$sd_mcse_rel<-dg$sd_mcse[match(D$coordinate,names(dg$sd_mcse))]
    stopifnot(all(is.finite(D$sd_mcse_rel)))
    mx<-max(D$mean_error);sd<-max(D$sd_error);ks<-max(D$cdf_error)
    details[[key]]<<-D
    summaries[[key]]<<-data.frame(method=key,nodes=a$nodes,new_calls=calls,
      max_mean=mx,max_sd=sd,max_cdf=ks,max_skew=max(D$skew_error),
      max_quantile=max(D$quantile_error),
      max_correlation=max(abs(S$cor-refs$mcmc$cor),abs(S$cor-refs$iid$cor)),
      sd_mcmc=max(M$sd_error),sd_iid=max(I$sd_error),
      logZ=a$logZ,logZ_gap=abs(a$logZ-refs$iid_logZ),ess=dg$ess,
      max_sd_mcse_rel=max(dg$sd_mcse),logZ_mcse=dg$logZ_mcse,
      elapsed=elapsed,fallbacks=fallbacks,
      status=if(mx<=.03&&sd<=.03&&ks<=.02)"PASS_PILOT" else "REVIEW")
    a$replicates<-lapply(a$replicates,function(b){b$V<-NULL;b})
    saveRDS(a,file.path(out,paste0(key,".rds")))
    write.table(do.call(rbind,summaries),file.path(out,"summary.tsv"),
      sep="\t",row.names=FALSE,quote=FALSE)
    write.table(do.call(rbind,details),file.path(out,"coordinates.tsv"),
      sep="\t",row.names=FALSE,quote=FALSE)
    print(summaries[[key]],digits=10)
  }
  before<-target$value_diagnostics()
  for(balance in c(FALSE,TRUE)) {
    tm<-system.time(a<-bin55_reweight(A,B,p,q,mix,warp,balance))[["elapsed"]]
    if(!balance)stopifnot(abs(a$logZ-(bin50_lse(c(A$logZ,B$logZ))-log(2)))<1e-10)
    record(a,if(balance)"offline_balance" else "offline_plain",0L,tm,0L)
  }
  stopifnot(target$value_diagnostics()$calls==before$calls)
  rm(A,B);gc()
  # Fresh independent shifts; eight components (duplicate defensive
  # components kept as separate strata), total 32768 evaluations.
  # This is a different randomization from v53 and v54.
  before<-target$value_diagnostics()
  tm<-system.time(a<-bin53_integrate(target$log_posterior,mix,warp,
    j=2L,outer=64L,order=16L,reps=4L,seed=550001L,method="joint"))[["elapsed"]]
  after<-target$value_diagnostics()
  stopifnot(a$nodes==32768L,after$calls-before$calls==32768L)
  record(a,"fresh_balance",32768L,tm,after$fallbacks-before$fallbacks)
  stopifnot(length(summaries)==3L,all(is.finite(do.call(rbind,summaries)$max_sd)))
  cat("V55_GATE\tPASS_NUMERICAL_CONTRACT\n")
})
