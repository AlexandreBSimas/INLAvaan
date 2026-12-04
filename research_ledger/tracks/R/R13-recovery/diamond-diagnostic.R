# Development-only diagnostic for the original held-out diamond.
# Original fixture body is copied byte-for-byte from R12 source, not a new simulation.
# This does NOT waive the original off/on 1e-5 gate.
args<-commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
.libPaths(c(normalizePath(args[1]),.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==normalizePath(file.path(args[1],"INLAvaan")))
out<-args[2];stopifnot(!file.exists(out));dir.create(out,recursive=TRUE)
ns<-asNamespace("INLAvaan")
fn<-function(n)get(n,envir=ns,inherits=FALSE)
writeLines(c(capture.output(sessionInfo()),capture.output(RNGkind()),
  capture.output(fn("engine_lock")())),file.path(out,"session.txt"))
stopifnot(unname(fn("engine_lock")()[["commit"]])=="ab03ddc2f707864e8ef8f1dd99190ca877ada91c")
  set.seed(1202L)
  n<-17L;a<-rnorm(n,sd=sqrt(1.1))
  b<-.6*a+rnorm(n,sd=sqrt(.8));c<--.4*a+rnorm(n,sd=sqrt(.9))
  d<-.3*b+.7*c+rnorm(n,sd=sqrt(1.4));dat<-data.frame(a,b,c,d)
  mod<-paste("d ~ db*prior('normal(0.1,1.2)')*b + dc*prior('normal(-0.2,0.7)')*c",
    "b ~ ba*prior('normal(0,1.1)')*a","c ~ ca*prior('normal(0.3,0.9)')*a",
    "a ~~ 1.1*a","b ~~ 0.8*b","c ~~ 0.9*c","d ~~ 1.4*d",
    "a ~~ 0*b + 0*c + 0*d","b ~~ 0*c + 0*d","c ~~ 0*d",
    "a ~ 0*1","b ~ 0*1","c ~ 0*1","d ~ 0*1",sep="\n")
  fit<-function(on){
    withr::local_options(list(inlavaan.native_path=on,
      inlavaan.native_curvature=FALSE,inlavaan.native_taylor=FALSE))
    set.seed(1203L)
    asem(mod,dat,meanstructure=TRUE,fixed.x=FALSE,conditional.x=FALSE,
      auto.cov.y=FALSE,auto.cov.lv.x=FALSE,auto.var=FALSE,
      control=inlavaan_control(centring=FALSE),test="none",silent=TRUE,
      vb_correction=FALSE,marginal_method="gaussian",nsamp=8L,cores=1L)
  }
  off<-fit(FALSE);on<-fit(TRUE)
  x<-get_inlavaan_internal(off);y<-get_inlavaan_internal(on)

# Independent conditional Gaussian in observation space, not native normal equations.
saveRDS(list(dat=dat,model=mod,off=off,on=on),file.path(out,"original-fits.rds"))
write.csv(dat,file.path(out,"data.csv"),row.names=FALSE)
ids<-c("db","dc","ba","ca")
M<-setNames(numeric(4L),ids);Vpost<-matrix(0,4L,4L,dimnames=list(ids,ids))
logz<-sum(dnorm(a,0,sqrt(1.1),log=TRUE))
groups<-list(list(Y=d,D=cbind(b,c),mu=c(.1,-.2),sd=c(1.2,.7),v=1.4,ids=ids[1:2]),
  list(Y=b,D=matrix(a,ncol=1),mu=0,sd=1.1,v=.8,ids="ba"),
  list(Y=c,D=matrix(a,ncol=1),mu=.3,sd=.9,v=.9,ids="ca"))
for(g in groups) {
  P<-diag(g$sd^2,length(g$sd));DP<-g$D%*%P
  V<-diag(g$v,n)+tcrossprod(sweep(g$D,2,g$sd,"*"))
  L<-chol(V); r<-g$Y-drop(g$D%*%g$mu)
  solveV<-function(A)backsolve(L,forwardsolve(t(L),A))
  M[g$ids]<-g$mu+drop(t(DP)%*%solveV(r))
  Vpost[g$ids,g$ids]<-P-t(DP)%*%solveV(DP)
  logz<-logz-.5*(n*log(2*pi)+2*sum(log(diag(L)))+sum(forwardsolve(t(L),r)^2))
}
H<-chol2inv(chol(Vpost));dimnames(H)<-list(ids,ids)
names_actual<-function(i) i$partable$names[i$partable$free>0L & !duplicated(i$partable$free)]
nm<-names_actual(x);stopifnot(setequal(nm,ids),identical(nm,names_actual(y)))
native_error<-function(reason)stop(reason)
provenance<-function(i) {
  a<-i[["engine"]][["target_provenance"]];b<-i[["target_provenance"]]
  if(!is.null(a)&&!is.null(b))stopifnot(identical(a,b))
  if(is.null(a))b else a
}
pr<-provenance(y)
desc<-fn("r11_path_descriptor")(y$partable,y$lavmodel,y$lavdata,y$lavsamplestats,
  pr$lavoptions,y$cov_as_cor,native_error)
X<-desc$X;storage.mode(X)<-"double"
# Use registered symbol from the installed namespace, with the original inputs.
native<-.Call(fn("ivc_snapshot_path"),X,as.character(desc$vars),
  as.numeric(desc$variance),as.integer(desc$parent),as.integer(desc$child),
  as.numeric(desc$prior_mean),as.numeric(desc$prior_sd),1e8)
stopifnot(native$status==0L,identical(native$ids,seq_along(desc$names)),
  identical(desc$names,nm))
native_mode<-setNames(native$mode,nm)
native_cov<-native$cov;dimnames(native_cov)<-list(nm,nm)
pt<-x$partable;lm<-x$lavmodel;ss<-x$lavsamplestats;ld<-x$lavdata
opt<-provenance(x)$lavoptions
map<-fn("pars_to_x_map")(pt);cache<-fn("prepare_priors_for_optim")(pt)
fiml<-fn("fiml_setup")(lm,ss,ld);ml<-fn("multilevel_setup")(lm,ss,ld,NULL)
score<-function(t){
  xx<-fn("pars_to_x")(as.numeric(t),pt,map)
  ll<-fn("inlav_model_loglik")(xx,lm,ss,ld,opt,NULL,fiml=fiml,multilevel=ml)
  prior<-fn("prior_logdens_vectorized")(t,cache)
  gr<-fn("inlav_model_grad")(xx,lm,ss,ld,NULL,fiml=fiml,multilevel=ml)
  g<-fn("pars_chain_rule")(gr,t,xx,pt,map)+fn("prior_grad_vectorized")(t,cache)
  if(any(!is.finite(c(ll,prior,g)))||ll<=-1e39||prior<=-1e39)stop("failed evaluator")
  list(loglik=ll,prior=prior,joint=ll+prior,score=setNames(as.numeric(g),nm))
}
mode_ref<-M[nm];h<-H[nm,nm];v<-Vpost[nm,nm]
modes<-list(R_only=setNames(x$theta_star_novbc,nm),
  native_initialized_R=setNames(y$theta_star_novbc,nm),native_exact=native_mode,
  data_space_exact=mode_ref)
covs<-list(R_only=x$Omega,native_initialized_R=y$Omega,native_exact=native_cov,data_space_exact=v)
logzs<-c(R_only=x$mloglik,native_initialized_R=y$mloglik,native_exact=native$stats[2],data_space_exact=logz)
target_mode<-score(mode_ref)
evals<-lapply(names(modes),function(k){
  t<-modes[[k]];z<-score(t);delta<-t-mode_ref
  # Curvature and gradients measured with independent H. Also retain
  # full observed R Hessian from central differences of the score.
  fd<-vapply(seq_along(t),function(j){
    e<-numeric(length(t));e[j]<-1e-4/sqrt(h[j,j])
    -(score(t+e)$score-score(t-e)$score)/(2*e[j])
  },numeric(length(t)))
  data.frame(route=k,name=nm,mode=as.numeric(t),exact=as.numeric(mode_ref),
    raw_score=as.numeric(z$score),expected_score=as.numeric(-h%*%delta),
    scaled_score=as.numeric(z$score/sqrt(diag(h))),
    Newton_displacement=as.numeric(v%*%z$score),
    joint=z$joint,loglik=z$loglik,prior=z$prior,
    objective_quadratic_gap=z$joint-target_mode$joint+sum(delta*(h%*%delta))/2,
    hessian_gap=max(abs(fd-h)),covariance_gap=max(abs(covs[[k]]-v)),
    evidence=logzs[[k]],evidence_gap=logzs[[k]]-logz)
})
write.csv(do.call(rbind,evals),file.path(out,"comparison.csv"),row.names=FALSE)
write.csv(H,file.path(out,"independent-precision.csv"))
write.csv(Vpost,file.path(out,"independent-covariance.csv"))
saveRDS(list(modes=modes,covs=covs,logzs=logzs,oracle=M,precision=H,
  raw_native=native,off_opt=x$opt,on_opt=y$opt,
  off_engine=x$engine,on_engine=y$engine,control=inlavaan_control(centring=FALSE),
  nlminb_control=fn("mode_nlminb")(fn("vanilla_control")())),
  file.path(out,"diagnostic-arrays.rds"))
writeLines(c(capture.output(str(x$opt)),capture.output(str(y$opt)),
  capture.output(x$engine$restart),capture.output(y$engine$restart),
  capture.output(fn("mode_nlminb")(fn("vanilla_control")())),
  sprintf("original_mode_gap=%.17g",max(abs(modes$R_only-modes$native_initialized_R))),
  sprintf("original_gate_lt_1e-5=%s",max(abs(modes$R_only-modes$native_initialized_R))<1e-5),
  sprintf("R_only_exact_gap=%.17g",max(abs(modes$R_only-mode_ref))),
  sprintf("native_initialized_exact_gap=%.17g",max(abs(modes$native_initialized_R-mode_ref))),
  sprintf("native_exact_gap=%.17g",max(abs(native_mode-mode_ref))),
  sprintf("data_space_logZ=%.17g",logz)),file.path(out,"diagnostic.txt"))
# Report diagnostic execution success independently of scientific gate.
# Never turn a reported original nonpass into a pass.
