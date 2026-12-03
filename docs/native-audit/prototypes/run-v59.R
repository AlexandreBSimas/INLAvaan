# v59 opt-in package score-path integration gate. Source actual revised
# package R functions over existing v32 compiled kernels. No C++ rebuild.
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==4L)
out<-args[1];stage<-args[2];.libPaths(c(args[3],args[4],.libPaths()))
library(INLAvaan)
stopifnot(normalizePath(find.package("INLAvaan"))==
 normalizePath(file.path(args[3],"INLAvaan")))
capture.output(sessionInfo(),file=file.path(out,"sessionInfo.txt"))
env<-new.env(parent=asNamespace("INLAvaan"))
for(f in c("binary-cfa-fit.R","binary-warped-mode.R"))
 sys.source(file.path(out,"source",f),env)
with(env,{
  # New one-factor fixture; original balanced/rare benchmark states
  # are reused from frozen independent pilot, not reference samples.
  set.seed(59001L)
  n<-120L;eta<-rnorm(n)
  y<-1L*(tcrossprod(eta,c(.8,.7,1.2,.9))+matrix(rnorm(n*4L),n,4L)>
    matrix(c(-.5,.2,.7,-.2),n,4L,byrow=TRUE))
  one<-list(y=y,factor=rep(1L,4L))
  configs<-list(one=one)
  for(label in c("balanced","rare")) {
    tr<-readRDS(file.path(stage,paste0(label,"-v12.rds")))
    X<-as.matrix(tr$pilot$x);w<-tr$pilot$w;w<-w/sum(w)
    m<-colSums(X*w);D<-sweep(X,2,m,"-")
    ss<-sqrt(colSums(D^2*w))
    k<-unique(c(order(w,decreasing=TRUE)[1:4],
      order(rowSums(sweep(D,2,ss,"/")^2),decreasing=TRUE)[1:4]))
    configs[[label]]<-list(y=tr$y,factor=tr$factor,
      states=rbind(as.numeric(tr$mode),X[k,,drop=FALSE]))
    rm(tr,X);gc()
  }
  records<-timings<-list();guards<-list();warpchecks<-list()
  checkpoint<-function() {
    for(k in c("records","timings","guards","warpchecks")) {
      a<-get(k,envir=parent.frame())
      if(length(a))write.table(do.call(rbind,a),file.path(out,paste0(k,".tsv")),
        sep="\t",row.names=FALSE,quote=FALSE)
    }
  }
  for(label in names(configs))for(order in c(31L,81L,161L)) {
    cat("BEGIN59\t",label,"\t",order,"\n",sep="")
    d<-configs[[label]]
    ref<-binary_cfa_target(d$y,d$factor,order=order)
    fast<-binary_cfa_target(d$y,d$factor,order=order,fast_score=TRUE)
    X<-d$states
    if(is.null(X))X<-t(vapply(1:8,function(i)
      ref$start+.15*sin(seq_along(ref$start)*i),numeric(length(ref$start))))
    stopifnot(nrow(X)>=5L)
    key<-paste(label,order,sep="_")
    # Verify every selected state, full output contract and score cache.
    rr<-lapply(seq_len(nrow(X)),function(i) {
      x<-X[i,];a<-ref$evaluate(x);b<-fast$evaluate_score(x)
      stopifnot(is.finite(a$value),is.finite(b$value),all(is.finite(a$grad)),
        all(is.finite(b$grad)),is.null(b$log_probability))
      c0<-fast$score_diagnostics()
      b2<-fast$evaluate_score(x)
      stopifnot(identical(b,b2),identical(c0,fast$score_diagnostics()))
      full<-fast$evaluate(x)
      stopifnot(identical(full$log_probability,a$log_probability),
                identical(full$grad,a$grad))
      data.frame(label=label,order=order,state=i,
        value_gap=abs(a$value-b$value),likelihood_gap=abs(a$loglik-b$loglik),
        prior_gap=abs(a$logprior-b$logprior),
        score_gap=max(abs(a$grad-b$grad)/(1+abs(a$grad))))
    })
    R<-do.call(rbind,rr);records[[key]]<-R
    stopifnot(max(R$value_gap)<1e-8,max(R$likelihood_gap)<1e-8,
      max(R$prior_gap)<1e-12,max(R$score_gap)<1e-8)
    # Force a genuine extreme-tail fallback: the ordinary log-domain
    # evaluator can resolve probabilities below the fast kernel guard.
    p<-length(d$factor);x<-ref$start;x[seq_len(p)]<-0
    x[ref$marker]<-log(.6);x[p+seq_len(p)]<-60
    before<-fast$score_diagnostics()
    a<-ref$evaluate(x);b<-fast$evaluate_score(x);after<-fast$score_diagnostics()
    stopifnot(is.finite(a$value),is.finite(b$value),all(is.finite(a$grad)),
      all(is.finite(b$grad)),after$fallbacks-before$fallbacks==1L,
      abs(a$value-b$value)<1e-8,max(abs(a$grad-b$grad)/(1+abs(a$grad)))<1e-8)
    guards[[key]]<-data.frame(label=label,order=order,forced_fallback=1L,
      logjoint=a$value,value_gap=abs(a$value-b$value),
      score_gap=max(abs(a$grad-b$grad)/(1+abs(a$grad))))
    # Warped score bridge at two states, identical Jacobian/chain rule.
    wr<-binary_cfa_warped_target(ref);wf<-binary_cfa_warped_target(fast)
    W<-lapply(1:2,function(i) {
      v<-wr$warp$forward(X[i,]);a<-wr$evaluate(v);b<-wf$evaluate(v)
      stopifnot(is.finite(a$value),is.finite(b$value),all(is.finite(a$grad)),all(is.finite(b$grad)))
      data.frame(label=label,order=order,state=i,value_gap=abs(a$value-b$value),
        score_gap=max(abs(a$grad-b$grad)/(1+abs(a$grad))))
    })
    W<-do.call(rbind,W);warpchecks[[key]]<-W
    stopifnot(max(W$value_gap)<1e-8,max(W$score_gap)<1e-8)
    checkpoint()
    # Three alternating paired batches. New target objects isolate
    # cache state from equivalence probes. Each state differs from
    # its predecessor; report all repetitions and actual fallback calls.
    for(rep in 1:3) {
      a<-binary_cfa_target(d$y,d$factor,order=order)
      b<-binary_cfa_target(d$y,d$factor,order=order,fast_score=TRUE)
      f<-list(reference=a,fast=b)
      for(k in if(rep%%2L)names(f) else rev(names(f))) {
        t<-f[[k]]
        tm<-system.time({
          for(i in seq_len(nrow(X))) v<-t$evaluate_score(X[i,])
        })[["elapsed"]]
        s<-t$score_diagnostics()
        if(k=="fast")stopifnot(s$calls==nrow(X))
        timings[[paste(key,rep,k)]]<-data.frame(label=label,order=order,
          repetition=rep,method=k,states=nrow(X),elapsed=tm,
          fast_calls=s$calls,fallbacks=s$fallbacks)
      }
      checkpoint()
    }
  }
  # Actual new one-factor full fit: both methods use identical starts,
  # priors and finite rules. End-to-end paired feasibility, not a
  # controlled repeated benchmark of full posterior inference.
  fit<-list();ft<-numeric(2);names(ft)<-c("reference","fast")
  for(k in names(ft)) {
    ft[k]<-system.time(fit[[k]]<-binary_cfa_fit(one$y,one$factor,
      order=17L,refine_order=31L,fast_score=(k=="fast")))[["elapsed"]]
    saveRDS(fit[[k]][setdiff(names(fit[[k]]),"target")],
      file.path(out,paste0("new-one-fit-",k,".rds")))
  }
  a<-fit$reference;b<-fit$fast
  F<-data.frame(mode_gap=max(abs(a$mode-b$mode)),
    joint_gap=abs(a$logjoint-b$logjoint),
    covariance_gap=max(abs(a$Sigma-b$Sigma)/(1+abs(a$Sigma))),
    evidence_gap=abs(a$laplace_log_evidence-b$laplace_log_evidence),
    reference_stationarity=a$diagnostics$stationarity,
    fast_stationarity=b$diagnostics$stationarity,
    reference_seconds=ft["reference"],fast_seconds=ft["fast"],
    coarse_fast_calls=b$diagnostics$score_coarse$calls,
    fine_fast_calls=b$diagnostics$score_refined$calls,
    fallback_calls=b$diagnostics$score_coarse$fallbacks+b$diagnostics$score_refined$fallbacks)
  write.table(F,file.path(out,"fit-equivalence.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  print(F,digits=12)
  stopifnot(F$mode_gap<1e-5,F$joint_gap<1e-7,F$covariance_gap<1e-5,
    F$evidence_gap<1e-5,F$reference_stationarity<=1e-4,F$fast_stationarity<=1e-4,
    F$coarse_fast_calls>0L,F$fine_fast_calls>0L,
    length(records)==9L,length(timings)==54L,length(guards)==9L,length(warpchecks)==9L)
  cat("V59_GATE\tPASS_SCORE_PATH_CONTRACT\n")
})
