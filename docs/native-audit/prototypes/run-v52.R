# v52: recover final synthetic mean from saved nodes; run only the
# previously unexecuted balanced_5 slice. No completed quadrature repeated.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==3L)
out<-args[1];.libPaths(c(args[2],args[3],.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==
 normalizePath(file.path(args[2],"INLAvaan")))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
env<-new.env(parent=asNamespace("INLAvaan"))
for(f in c("binary-conditional-rqmc.R","binary-adaptive-conditional-v52.R"))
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
  # Reconstruct final normalized moments from the ORIGINAL v51 retained
  # nodes. No density evaluations and no repeat of completed integrals.
  oldsyn<-readRDS(file.path(out,"synthetic-adaptive51.rds"))
  oldtab<-read.delim(file.path(out,"synthetic-adaptive51.tsv"))
  stopifnot(nrow(oldtab)==4L,all(is.na(oldtab$mean)),nrow(oldsyn$nodes)==488L,
    all(is.finite(oldsyn$nodes$v)),all(is.finite(oldsyn$nodes$w)),
    all(oldsyn$nodes$w>=0),abs(sum(oldsyn$nodes$w)-1)<1e-12)
  w<-oldsyn$nodes$w;v<-oldsyn$nodes$v
  mu<-sum(w*v);sdev<-sqrt(sum(w*(v-mu)^2))
  skew<-sum(w*((v-mu)/sdev)^3)
  last<-tail(oldtab,1)
  mass<-c(.85,.15);m<-c(0,2.7);s<-c(.4,.16)
  mean<-sum(mass*m);var<-sum(mass*(s^2+(m-mean)^2))
  truth<-c(logZ=0,mean=mean,sd=sqrt(var),
    skew=sum(mass*((m-mean)^3+3*(m-mean)*s^2))/var^1.5)
  recovered<-c(logZ=last$logZ,mean=mu,sd=sdev,skew=skew)
  tab52<-data.frame(quantity=names(truth),value=as.numeric(recovered),
    reference=as.numeric(truth),error=abs(as.numeric(recovered-truth)))
  write.table(tab52,file.path(out,"synthetic-recovered.tsv"),sep="\t",
    row.names=FALSE,quote=FALSE)
  print(tab52,digits=17)
  stopifnot(all(is.finite(tab52$error)),max(tab52$error)<1e-6,
    abs(sdev-last$sd)<1e-12,abs(skew-last$skew)<1e-12,
    all(oldtab$evaluations<=oldtab$budget),
    all(is.finite(as.matrix(oldtab[,c("logZ","sd","skew")]))))
  # Original earlier-budget means remain NA, not reconstructed from
  # final weights. Test name handling on a NEW simple named-scalar case.
  new<-bin52_adapt(function(x)dnorm(x,.25,1,log=TRUE),
    center=c(named_center=.25),scale=c(named_scale=1),
    budgets=c(256L,512L,1024L,2048L))
  a0<-tail(new$results,1)
  stopifnot(all(is.finite(as.matrix(new$results[,c("logZ","mean","sd","skew")]))),
    max(abs(c(a0$logZ,a0$mean-.25,a0$sd-1,a0$skew)))<1e-6)
  write.table(new$results,file.path(out,"named-scalar-regression.tsv"),
    sep="\t",row.names=FALSE,quote=FALSE)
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
  elapsed<-system.time(a<-bin52_adapt(logf,m,1/sqrt(curv)))[["elapsed"]]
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
  cat("SLICE52\t",review,"\n",sep="")
  cat("V52_GATE\tPASS_NUMERICAL_CONTRACT\n")
})
