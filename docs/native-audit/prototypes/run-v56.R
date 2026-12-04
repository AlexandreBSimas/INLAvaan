# v56: zero new target evaluations. Reference uncertainty, offline
# combination and showcase-ready faceted plots / discretized JS.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==5L)
out<-args[1];stage<-args[2];old<-args[3]
.libPaths(c(args[4],args[5],.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==
 normalizePath(file.path(args[4],"INLAvaan")))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
env<-new.env(parent=asNamespace("INLAvaan"))
for(f in c("binary-conditional-rqmc.R","binary-frozen-comparison.R",
           "binary-balance-pool.R","binary-offline-diagnostics.R"))
 sys.source(file.path(out,"source",f),env)
with(env,{
  tab<-read.delim(file.path(old,"summary.tsv"))
  stopifnot(nrow(tab)==3L,all(tab$status=="REVIEW"))
  r<-readRDS(file.path(stage,"balanced-v11.rds"))
  tr<-readRDS(file.path(stage,"balanced-v12.rds"))
  stopifnot(identical(r$y,tr$y),identical(as.integer(r$factor),as.integer(tr$factor)))
  target<-binary_cfa_target(tr$y,tr$factor,order=161L)
  before<-target$value_diagnostics()
  refs<-bin53_reference(r,tr,target,"balanced")
  ch<-bin56_chain(c(r$chains,tr$chains),target)
  stopifnot(max(abs(ch$mean-refs$mcmc$mean))<1e-10,
    max(abs(ch$sd-refs$mcmc$sd))<1e-10)
  for(k in c("batch","chain","group"))write.table(ch[[k]],
    file.path(out,paste0("reference-",k,".tsv")),sep="\t",row.names=FALSE,quote=FALSE)
  I<-tr$reference_iid$ans
  ix<-bin53_science(I$x,target);iw<-I$w/sum(I$w)
  # IID reference contains pooled weighted nodes, with zero-weight
  # nodes dropped and no original replicate boundaries. Do not invent
  # replicate membership. Point-level concentration is descriptive.
  samples<-list(mcmc=list(X=ch$X,w=rep(1/nrow(ch$X),nrow(ch$X))),
    iid=list(X=ix,w=iw))
  rm(r,tr,I,ix,iw);gc()
  A<-readRDS(file.path(old,"offline_plain.rds"))
  B<-readRDS(file.path(old,"offline_balance.rds"))
  C<-readRDS(file.path(old,"fresh_balance.rds"))
  rules<-list(plain=A,balance=B,fresh=C,pooled_plain=bin56_pool(A,C),
    pooled_balance=bin56_pool(B,C))
  rm(A,B,C);gc()
  sums<-coords<-list()
  for(k in names(rules)) {
    a<-rules[[k]];P<-bin53_pool(a);S<-bin53_summary(P$x,P$w,target)
    samples[[k]]<-list(X=bin53_science(P$x,target),w=P$w)
    dg<-bin55_diag(a,target)
    M<-bin53_compare(S,refs$mcmc);I<-bin53_compare(S,refs$iid)
    M$reference<-"mcmc";I$reference<-"iid"
    for(j in c("mcmc","iid")) {
      ref<-refs[[j]];D<-if(j=="mcmc")M else I
      D$method<-k;D$signed_sd<-as.numeric(S$sd/ref$sd-1)
      D$sd_mcse_rel<-as.numeric(dg$sd_mcse)
      coords[[paste(k,j)]]<-D
    }
    D<-rbind(M,I)
    sums[[k]]<-data.frame(method=k,nodes=a$nodes,new_calls=0L,
      max_mean=max(D$mean_error),max_sd=max(D$sd_error),max_cdf=max(D$cdf_error),
      max_skew=max(D$skew_error),max_quantile=max(D$quantile_error),
      max_correlation=max(abs(S$cor-refs$mcmc$cor),abs(S$cor-refs$iid$cor)),
      sd_mcmc=max(M$sd_error),sd_iid=max(I$sd_error),logZ=a$logZ,
      ess=dg$ess,max_sd_mcse_rel=max(dg$sd_mcse),logZ_mcse=dg$logZ_mcse,
      status=if(max(D$mean_error)<=.03&&max(D$sd_error)<=.03&&
        max(D$cdf_error)<=.02)"PASS_PILOT" else "REVIEW")
    write.table(do.call(rbind,sums),file.path(out,"summary.tsv"),
      sep="\t",row.names=FALSE,quote=FALSE)
    write.table(do.call(rbind,coords),file.path(out,"coordinates.tsv"),
      sep="\t",row.names=FALSE,quote=FALSE)
  }
  # Reproduce already saved accuracy *summaries*, not target evaluations.
  oldkeys<-c(plain="offline_plain",balance="offline_balance",fresh="fresh_balance")
  for(k in names(oldkeys)) {
    a<-sums[[k]];b<-tab[tab$method==oldkeys[k],]
    stopifnot(nrow(b)==1L,max(abs(unlist(a[,c("max_mean","max_sd","max_cdf","logZ")])-
      unlist(b[,c("max_mean","max_sd","max_cdf","logZ")])))<1e-8)
  }
  tailtab<-do.call(rbind,lapply(names(samples),function(k) {
    a<-samples[[k]];t<-bin56_tail(a$X,a$w);t$method<-k;t
  }))
  write.table(tailtab,file.path(out,"variance-concentration.tsv"),
    sep="\t",row.names=FALSE,quote=FALSE)
  # Exact common-bin discrete JS, TV, sensitivity at three resolutions.
  # Uniform bin edges +/-5 MCMC SD with explicit exterior tails.
  stopifnot(max(abs(bin56_js(c(.5,.5),c(.5,.5))-c(0,100,0)))<1e-12,
    max(abs(bin56_js(c(1,0),c(0,1))-c(log(2),0,1)))<1e-12)
  js<-list()
  for(n in c(64L,128L,256L))for(j in 1:26) {
    edges<-seq(ch$mean[j]-5*ch$sd[j],ch$mean[j]+5*ch$sd[j],length.out=n+1L)
    p<-lapply(samples,function(a)bin56_probs(a$X[,j],a$w,edges))
    for(k in setdiff(names(p),"mcmc"))for(ref in c("mcmc","iid")) {
      if(k==ref)next
      v<-bin56_js(p[[k]],p[[ref]])
      js[[length(js)+1L]]<-data.frame(method=k,reference=ref,
        coordinate=colnames(ch$X)[j],interior_bins=n,js=unname(v[1]),
        similarity=unname(v[2]),tv=unname(v[3]))
    }
  }
  jt<-do.call(rbind,js)
  write.table(jt,file.path(out,"shannon-agreement.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  bin56_plot(samples,ch$mean,ch$sd,file.path(out,"balanced-scientific-marginals.png"))
  stopifnot(length(sums)==5L,nrow(jt)==858L,
    all(is.finite(jt$similarity)),target$value_diagnostics()$calls==before$calls,
    target$value_diagnostics()$fallbacks==before$fallbacks)
  print(do.call(rbind,sums),digits=10)
  cat("V56_GATE\tPASS_OFFLINE_CONTRACT\n")
})
