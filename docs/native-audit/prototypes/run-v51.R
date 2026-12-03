# v51: one difficult v50 slice plus a new analytic multimodal test.
# Reuse frozen reference RDS; no old slice integration or MCMC repetition.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==3L)
out<-args[1];.libPaths(c(args[2],args[3],.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==
 normalizePath(file.path(args[2],"INLAvaan")))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
env<-new.env(parent=asNamespace("INLAvaan"))
for(f in c("binary-conditional-rqmc.R","binary-adaptive-conditional.R"))
 sys.source(file.path(out,"source",f),env)
with(env,{
  old<-readRDS(file.path(out,"binary-slices50.rds"))
  tab<-read.delim(file.path(out,"binary-slices50.tsv"))
  stopifnot(length(old)==4L,"balanced_5"%in%names(old),
    nrow(tab)==20L,all(is.finite(old[["balanced_5"]]$reference)))
  r<-old[["balanced_5"]]$reference
  stopifnot(identical(names(r),c("logZ","mean","sd","skew")),
    old[["balanced_5"]]$refinement<1e-8)
  fields<-names(r)
  attach_errors<-function(a,r) {
    for(k in names(r))a[[paste0(k,"_error")]]<-abs(a[[k]]-r[k])
    a
  }
  # Known asymmetric two-normal mixture, displaced narrow second mode.
  mass<-c(.85,.15);m<-c(0,2.7);s<-c(.4,.16)
  lp<-function(x)bin50_lse(log(mass)+dnorm(x,m,s,log=TRUE))
  mean<-sum(mass*m);var<-sum(mass*(s^2+(m-mean)^2))
  truth<-c(logZ=0,mean=mean,sd=sqrt(var),
    skew=sum(mass*((m-mean)^3+3*(m-mean)*s^2))/var^1.5)
  a<-bin51_adapt(lp,0,.4)
  zz<-attach_errors(a$results,truth)
  write.table(zz,file.path(out,"synthetic-adaptive.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  saveRDS(a,file.path(out,"synthetic-adaptive.rds"))
  print(zz,digits=12)
  stopifnot(max(unlist(tail(zz[,paste0(fields,"_error")],1)))<1e-6,
    all(zz$evaluations<=zz$budget),abs(sum(a$nodes$w)-1)<1e-12)
  # Reconstruct the deterministic data and frozen slice only. Same seed,
  # likelihood order, transform and starting mode as v50.
  set.seed(50011L)
  n<-100L;eta<-matrix(rnorm(n*2),n,2);eta[,2]<-.4*eta[,1]+sqrt(.84)*eta[,2]
  fac<-rep(1:2,each=3);load<-c(.8,1.1,.7,.9,1.2,.8)
  threshold<-c(-.3,.1,.4,-.2,.2,.5)
  y<-1L*(sweep(eta[,fac]*rep(load,each=n)+matrix(rnorm(n*6),n,6),
    2,threshold,"-")>0)
  t<-binary_cfa_target(y,fac,order=81L);warp<-binary_cfa_warp(fac)
  z0<-warp$forward(t$start);j<-5L
  ne<-0L
  logf<-function(v) {
    ne<<-ne+1L;z<-z0;z[j]<-v
    t$log_posterior(warp$inverse(z))+warp$log_jac_inverse(z)
  }
  m<-optimize(logf,c(-3,3),maximum=TRUE)$maximum
  h<-1e-4;curv<--(logf(m+h)-2*logf(m)+logf(m-h))/h^2
  stopifnot(is.finite(curv),curv>0)
  setup_calls<-ne
  elapsed<-system.time(a<-bin51_adapt(logf,m,1/sqrt(curv)))[["elapsed"]]
  zz<-attach_errors(a$results,r)
  zz$setup_calls<-setup_calls;zz$total_calls<-zz$evaluations+setup_calls
  zz$elapsed_all_budgets<-elapsed
  write.table(zz,file.path(out,"balanced5-adaptive.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  saveRDS(a,file.path(out,"balanced5-adaptive.rds"))
  print(zz,digits=12)
  stopifnot(all(zz$evaluations<=zz$budget),ne==tail(zz$total_calls,1),
    abs(sum(a$nodes$w)-1)<1e-12)
  # Predeclared component pilot target; failure is preserved as REVIEW,
  # not a claim of full binary posterior certification.
  last<-tail(zz,1)
  review<-if(max(last$logZ_error,last$mean_error,last$sd_error)<1e-6&&
    last$skew_error<1e-5)"PASS_SLICE_PILOT" else "REVIEW"
  cat("SLICE51\t",review,"\n",sep="")
  cat("V51_GATE\tPASS_NUMERICAL_CONTRACT\n")
})
