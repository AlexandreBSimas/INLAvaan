# v60 fresh-process controlled fit benchmark. No reference simulation.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==8L)
out<-args[1];case<-args[2];method<-args[3];rep<-as.integer(args[4])
lib<-args[5];deps<-args[6];stage<-args[7];src<-args[8]
.libPaths(c(lib,deps,.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==normalizePath(file.path(lib,"INLAvaan")))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
options(inlavaan.backend=if(method=="reference")"r" else NULL,
  inlavaan.force_r_path=method=="reference")
set.seed(60000L+rep)
binary<-startsWith(case,"binary_")
probe_file<-file.path(dirname(out),"probe.rds")
if(binary) {
  env<-new.env(parent=asNamespace("INLAvaan"))
  sys.source(file.path(src,"binary-cfa-fit.R"),env)
  tr<-readRDS(file.path(stage,paste0(sub("binary_","",case),"-v12.rds")))
  y<-tr$y;factor<-tr$factor;rm(tr);gc()
  tm<-system.time(f<-env$binary_cfa_fit(y,factor,order=31L,refine_order=81L,
    fast_score=method=="native"))
  mode<-as.numeric(f$mode);S<-f$Sigma;key<-names(f$mode)
  joint<-f$target$evaluate;ev<-f$laplace_log_evidence
  backend<-if(method=="native")"accelerated_score" else "log_domain_score"
  init<-"binary_full_likelihood"
  calls<-f$diagnostics$score_coarse$calls+f$diagnostics$score_refined$calls
  fallbacks<-f$diagnostics$score_coarse$fallbacks+f$diagnostics$score_refined$fallbacks
  if(method=="native")stopifnot(calls>0)
  sample_seconds<-NA_real_;nsamp<-0L
} else {
  dat<-lavaan::HolzingerSwineford1939
  mod<-"visual =~ x1+x2+x3
textual =~ x4+x5+x6
speed =~ x7+x8+x9"
  args0<-list(model=mod,data=dat,meanstructure=TRUE,std.lv=TRUE,
    nsamp=1000L,verbose=FALSE,test="none",vb_correction=FALSE,
    marginal_method="marggaus",marginal_correction="none",
    cores=1L,use_gcp=case=="cfa_gcp")
  fun<-INLAvaan::acfa
  if(case=="sem_poldem") {
    args0$data<-lavaan::PoliticalDemocracy
    args0$model<-"ind60 =~ x1+x2+x3
dem60 =~ y1+y2+y3+y4
dem65 =~ y5+y6+y7+y8
dem60 ~ ind60
dem65 ~ ind60+dem60
y1 ~~ y5
y2 ~~ y4+y6
y3 ~~ y7
y4 ~~ y8
y6 ~~ y8"
    args0$std.lv<-FALSE;fun<-INLAvaan::asem
  } else if(case=="multigroup") {
    args0$group<-"school"
  } else if(case=="missing_fiml") {
    set.seed(60091L)
    for(j in paste0("x",1:9)) dat[sample.int(nrow(dat),20L),j]<-NA_real_
    args0$data<-dat;args0$missing<-"ML"
  } else stopifnot(case%in%c("cfa","cfa_gcp"))
  set.seed(60000L+rep)
  tm<-system.time(f<-do.call(fun,args0))
  a<-f@external$inlavaan_internal
  mode<-as.numeric(a$theta_star_novbc);S<-a$Sigma_theta;ev<-a$mloglik
  key<-as.character(a$partable$names[a$partable$free>0&!duplicated(a$partable$free)])
  stopifnot(length(key)==length(mode),!anyDuplicated(key))
  joint<-function(x)list(value=a$joint_lp(x),grad=a$joint_lp_grad(x))
  backend<-if(is.null(a$native_backend))"R" else "native"
  init<-a$init_method
  stopifnot(identical(backend,if(method=="native")"native" else "R"))
  set.seed(61000L+rep)
  st<-system.time(draws<-INLAvaan::sampling(f,type="lavaan",nsamp=1000L,silent=TRUE))
  stopifnot(nrow(draws)==1000L,all(is.finite(draws)))
  saveRDS(draws,file.path(out,"scientific-draws.rds"))
  sample_seconds<-unname(st["elapsed"]);nsamp<-nrow(draws)
  calls<-fallbacks<-NA_integer_
}
stopifnot(length(mode)==nrow(S),nrow(S)==ncol(S),all(is.finite(mode)),
  all(is.finite(S)),all(is.finite(ev)),all(diag(S)>0),length(key)==length(mode))
invisible(chol((S+t(S))/2))
# Freeze common raw probes using the first successful method, independently
# of reference posterior draws; check identical coordinate order on reuse.
if(!file.exists(probe_file)) {
  P<-rbind(mode,mode+.05*sqrt(diag(S))*sin(seq_along(mode)),
              mode-.05*sqrt(diag(S))*cos(seq_along(mode)))
  saveRDS(list(key=key,P=P),probe_file)
}
pr<-readRDS(probe_file);stopifnot(identical(pr$key,key))
V<-t(apply(pr$P,1,function(x){r<-joint(x);c(r$value,r$grad)}))
a0<-joint(mode)
stopifnot(all(is.finite(V)),all(V[,1]> -1e39),is.finite(a0$value),all(is.finite(a0$grad)))
saveRDS(list(key=key,mode=mode,Sigma=S,evidence=ev,probe=V,
  mode_value=a0$value,stationarity=max(abs(a0$grad)*sqrt(diag(S)))),
  file.path(out,"fit.rds"))
write.table(data.frame(case=case,method=method,repetition=rep,
  backend=backend,init=init,q=length(mode),fit_seconds=unname(tm["elapsed"]),
  fit_user=unname(tm["user.self"]),fit_system=unname(tm["sys.self"]),
  extraction_seconds=sample_seconds,draws=nsamp,score_calls=calls,fallbacks=fallbacks,
  stationarity=max(abs(a0$grad)*sqrt(diag(S))),log_evidence=ev),
  file.path(out,"fit.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
cat("V60_WORKER\tPASS\n")
