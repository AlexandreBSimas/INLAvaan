# v50 numerical gate for new binary posterior integration component.
# No old reference simulations or package build. Read-only reference
# inventory is a separate wrapper step; no archived draws train proposal.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==3L)
out<-args[1];.libPaths(c(args[2],args[3],.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==
          normalizePath(file.path(args[2],"INLAvaan")))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
env<-new.env(parent=asNamespace("INLAvaan"))
sys.source(file.path(out,"source","binary-conditional-rqmc.R"),env)
with(env,{
  # Exact Student marginal/conditional decomposition with nontrivial
  # correlations and all selected coordinates.
  mu<-c(.2,-.3,.7);S<-matrix(c(1,.3,-.2,.3,2,.5,-.2,.5,1.3),3)
  p<-binary_t_mixture(matrix(mu,1),list(S),1,7)
  zz<-rbind(mu,c(1,-2,.8),c(-4,3,2))
  gaps<-numeric(3)
  for(j in 1:3) {
    c<-bin50_component(mu,S,7,j);a<-bin50_conditional(c,zz[,c$k,drop=FALSE])
    v<-bin50_log_marginal(c,zz[,c$k,drop=FALSE])+
      dt((zz[,j]-a$mean)/a$scale,a$df,log=TRUE)-log(a$scale)
    gaps[j]<-max(abs(v-p$logq_batch(zz)))
  }
  for(o in c(8L,16L,64L,256L)) {
    a<-bin50_legendre(o)
    stopifnot(all(a$w>0),all(a$u>0&a$u<1),
      max(abs(vapply(0:6,function(k)sum(a$w*a$u^k),numeric(1))-1/(1:7)))<1e-12)
  }
  write.table(data.frame(coordinate=1:3,gap=gaps),file.path(out,"density-identity.tsv"),
    sep="\t",row.names=FALSE,quote=FALSE)
  stopifnot(max(gaps)<1e-12)
  # Independent normalized Gaussian with curved conditional mean;
  # X~N(0,1), Y|X~N(.6 X^2,.8^2). Exact moments and normalizer.
  lp<-function(x)dnorm(x[1],log=TRUE)+dnorm(x[2],.6*x[1]^2,.8,log=TRUE)
  prop<-binary_t_mixture(rbind(c(0,0),c(0,.8)),list(diag(2),diag(c(2,3))),c(.4,.6),7)
  results<-list();summ<-list()
  for(o in c(8L,16L,32L))for(method in c("joint","conditional")) {
    tm<-system.time(a<-bin50_integrate(lp,prop,binary_identity_warp(2),2L,
      outer=128L,order=o,reps=4L,seed=50100L+o,method=method))[["elapsed"]]
    key<-paste(method,o,sep="_");results[[key]]<-a
    # Y variance .6^2 Var(X^2)+.8^2=1.36; third moment 8*.6^3.
    truthmean<-c(0,.6);truthsd<-c(1,sqrt(1.36));truthskew<-c(0,8*.6^3/1.36^1.5)
    summ[[key]]<-data.frame(method=method,order=o,nodes=a$nodes,
      logZ_error=abs(a$logZ),mean_error=max(abs(a$mean-truthmean)),
      sd_error=max(abs(a$sd-truthsd)),skew_error=max(abs(a$skew-truthskew)),
      sd_mcse=max(a$sd_mcse),top1_variance=max(a$top1_variance),elapsed=tm)
    saveRDS(results,file.path(out,"synthetic-results.rds"))
    write.table(do.call(rbind,summ),file.path(out,"synthetic-summary.tsv"),
      sep="\t",row.names=FALSE,quote=FALSE)
    stopifnot(a$nodes==128L*o*2L*4L,all(is.finite(c(a$mean,a$sd,a$skew,a$logZ))))
  }
  # New conditional slice fixtures (not a repetition of frozen MCMC).
  # Use actual full-likelihood binary targets and same finite GH rule
  # in adaptive vs positive conditional quadrature. Signed nonmarker
  # loading in asinh coordinates has very rapidly decaying prior tails.
  slices<-list()
  for(rare in c(FALSE,TRUE)) {
    set.seed(if(rare)50012L else 50011L)
    n<-100L;eta<-matrix(rnorm(n*2),n,2);eta[,2]<-.4*eta[,1]+sqrt(.84)*eta[,2]
    fac<-rep(1:2,each=3);load<-c(.8,1.1,.7,.9,1.2,.8)
    threshold<-if(rare)c(1.5,1.8,2,1.4,1.7,1.9) else c(-.3,.1,.4,-.2,.2,.5)
    y<-1L*(sweep(eta[,fac]*rep(load,each=n)+matrix(rnorm(n*6),n,6),
                2,threshold,"-")>0)
    t<-binary_cfa_target(y,fac,order=81L);warp<-binary_cfa_warp(fac)
    z0<-warp$forward(t$start)
    for(j in c(2L,5L)) {
      logf<-function(v) {
        z<-z0;z[j]<-v
        t$log_posterior(warp$inverse(z))+warp$log_jac_inverse(z)
      }
      m<-optimize(logf,c(-3,3),maximum=TRUE)$maximum
      h<-1e-4;curv<--(logf(m+h)-2*logf(m)+logf(m-h))/h^2
      stopifnot(is.finite(curv),curv>0)
      a<-bin50_slice(logf,m,1/sqrt(curv))
      key<-paste(if(rare)"rare" else "balanced",j,sep="_")
      a$results$fixture<-key;slices[[key]]<-a
      saveRDS(slices,file.path(out,"binary-slices.rds"))
      write.table(do.call(rbind,lapply(slices,function(z)z$results)),
        file.path(out,"binary-slices.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
    }
  }
  # Conditional quadrature convergence/accuracy and cost are measured
  # outcomes, not a claimed production tolerance or posterior PASS.
  stopifnot(length(slices)==4L,all(vapply(slices,function(a)
    all(is.finite(as.matrix(a$results[,1:9]))),logical(1))))
  print(do.call(rbind,summ),digits=8)
  print(do.call(rbind,lapply(slices,function(a)a$results)),digits=8)
  cat("V50_GATE\tPASS_NUMERICAL_CONTRACT\n")
})
