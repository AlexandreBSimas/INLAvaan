# v53: frozen proposal comparison on actual two-factor binary posteriors.
# No reference draws used in proposal or panel selection. Conditional
# panel cuts are selected ONCE from the archived independent pilot.
# This is not adaptive integration at every nuisance node.
bin53_prepare <- function(train,target) {
  p<-train$proposal;warp<-binary_cfa_warp(train$factor)
  prop<-binary_t_mixture(p$centers,p$covs,p$weights,p$df)
  X<-as.matrix(train$pilot$x);w<-as.numeric(train$pilot$w)
  d<-length(target$start)
  stopifnot(ncol(X)==d,nrow(X)>d+2L,nrow(X)==length(w),
    all(is.finite(X)),all(is.finite(w)),all(w>=0),sum(w)>0,
    ncol(prop$centers)==d,warp$dimension==d)
  w<-w/sum(w)
  Z<-t(vapply(seq_len(nrow(X)),function(i)warp$forward(X[i,]),numeric(d)))
  stopifnot(all(is.finite(Z)))
  ids<-setdiff(seq_along(train$factor),target$marker)
  D<-sweep(X,2,colSums(X*w),"-")
  v<-colSums(D^2*w);stopifnot(all(v[ids]>0))
  F<-sweep(D[,ids,drop=FALSE]^2,2,v[ids],"/")
  ess<-1/colSums((F*w)^2)
  j<-ids[which.min(ess)]
  f<-1+F[,which.min(ess)]
  logq<-prop$logq_batch(Z)
  cuts<-vapply(seq_along(prop$weights),function(k) {
    c<-bin50_component(prop$centers[k,],prop$covs[[k]],prop$df,j)
    a<-bin50_conditional(c,Z[,c$k,drop=FALSE])
    u<-pt((Z[,j]-a$mean)/a$scale,a$df)
    comp<-binary_t_mixture(prop$centers[k,,drop=FALSE],list(prop$covs[[k]]),1,prop$df)
    lw<-log(w)+log(f)+log(prop$weights[k])+comp$logq_batch(Z)-logq
    stopifnot(any(is.finite(lw)),!anyNA(lw))
    ww<-exp(lw-bin50_lse(lw));o<-order(u)
    cut<-u[o][which(cumsum(ww[o])>=.5)[1L]]
    # Bounded split is a design choice, not a statistical guarantee.
    max(.05,min(.95,cut))
  },numeric(1))
  # Verify the selected coordinates and full target unpack convention.
  stopifnot(all(is.finite(cuts)),all(cuts>0&cuts<1))
  list(proposal=prop,warp=warp,coordinate=j,cuts=cuts,
       pilot_ess=1/sum(w*w),second_ess=setNames(ess,target$names[ids]),
       pilot_x=X,pilot_w=w)
}

# Same two-factor scientific map as target$unpack; retain both scales.
bin53_science <- function(X,target) {
  X<-as.matrix(X);stopifnot(ncol(X)==13L,length(target$factor)==6L,
    max(target$factor)==2L,all(is.finite(X)))
  Y<-X;Y[,target$marker]<-exp(X[,target$marker,drop=FALSE])
  a<-X[,13L];Y[,13L]<-a/sqrt(1+a*a)
  for(i in unique(c(1L,nrow(X),ceiling(nrow(X)/2)))) {
    s<-target$unpack(X[i,])
    stopifnot(max(abs(Y[i,]-c(s$loadings,s$threshold,s$Phi[2,1])))<1e-10)
  }
  colnames(X)<-paste0("raw:",target$names)
  colnames(Y)<-paste0("scientific:",c(paste0("loading_",1:6),paste0("threshold_",1:6),"correlation"))
  cbind(X,Y)
}
bin53_summary <- function(X,w,target) {
  stopifnot(nrow(X)==length(w),all(is.finite(w)),all(w>=0),sum(w)>0)
  V<-bin53_science(X,target);w<-w/sum(w)
  m<-colSums(V*w);D<-sweep(V,2,m,"-")
  s<-sqrt(colSums(D^2*w));stopifnot(all(is.finite(s)),all(s>0))
  skew<-colSums(sweep(D,2,s,"/")^3*w)
  cor<-crossprod(sweep(D,2,s,"/")*sqrt(w))
  ec<-lapply(seq_len(ncol(V)),function(k) {
    o<-order(V[,k]);list(x=V[o,k],F=c(0,cumsum(w[o])))
  })
  q<-vapply(ec,function(a)vapply(c(.025,.5,.975),function(t)
    a$x[which(a$F[-1L]>=t)[1L]],numeric(1)),numeric(3))
  list(mean=m,sd=s,skew=skew,cor=cor,ec=ec,quantiles=q)
}
bin53_compare <- function(a,b) {
  ks<-vapply(seq_along(a$ec),function(j) {
    x<-a$ec[[j]];y<-b$ec[[j]]
    # Evaluate both right-continuous CDFs at both supports; ties use
    # last index. This is a full empirical supremum, not a grid metric.
    xx<-unique(c(x$x,y$x))
    max(abs(x$F[findInterval(xx,x$x)+1L]-y$F[findInterval(xx,y$x)+1L]))
  },numeric(1))
  data.frame(coordinate=names(b$mean),
    mean_error=abs(a$mean-b$mean)/b$sd,sd_error=abs(a$sd/b$sd-1),
    skew_error=abs(a$skew-b$skew),cdf_error=ks,
    quantile_error=apply(abs(sweep(a$quantiles-b$quantiles,2,b$sd,"/")),2,max),
    row.names=NULL)
}
bin53_reference <- function(ref,extension,target,label) {
  stopifnot(identical(ref$y,extension$y),identical(as.integer(ref$factor),as.integer(extension$factor)))
  chains<-if(label=="balanced")c(ref$chains,extension$chains) else ref$chains
  stopifnot(length(chains)==if(label=="balanced")8L else 4L)
  X<-do.call(rbind,lapply(chains,function(a) {
    stopifnot(identical(dim(a$draws),c(40000L,13L)))
    a$draws
  }))
  I<-if(label=="balanced")extension$reference_iid$ans else ref$reference_iid$ans
  stopifnot(is.matrix(I$x),ncol(I$x)==13L,length(I$w)==nrow(I$x))
  report<-if(label=="balanced")extension$reference_report else ref$reference_report
  stopifnot(nrow(report)==1L,startsWith(as.character(report$status),"PASS"))
  A<-bin53_summary(X,rep(1/nrow(X),nrow(X)),target)
  B<-bin53_summary(I$x,I$w,target)
  cmp<-bin53_compare(A,B)
  # Compatibility screen only. Previously accepted frozen references
  # keep their original gates; full empirical KS may differ from old grid.
  stopifnot(max(cmp$mean_error)<.03,max(cmp$sd_error)<.03,max(cmp$cdf_error)<.03)
  list(mcmc=A,iid=B,compare=cmp,nchain=length(chains),n=nrow(X),
       iid_n=nrow(I$x),iid_logZ=I$logZ,reference_status=as.character(report$status))
}
bin53_pool <- function(a) {
  lz<-vapply(a$replicates,function(b)b$logZ,numeric(1))
  m<-exp(lz-max(lz));m<-m/sum(m)
  X<-do.call(rbind,lapply(a$replicates,function(b)b$x))
  w<-unlist(Map(function(b,c)b$w*c,a$replicates,m),use.names=FALSE)
  list(x=X,w=w/sum(w))
}
bin53_integrate <- function(logtarget,proposal,warp,j,outer=128L,order=8L,
                           reps=4L,seed=50001L,method=c("conditional","joint"),
                           estimand=function(x)x,max_nodes=100000L,panel_cuts=NULL) {
  method<-match.arg(method)
  if(!requireNamespace("qrng",quietly=TRUE))stop("qrng required")
  d<-ncol(proposal$centers);K<-length(proposal$weights)
  stopifnot(d>=2L,warp$dimension==d,is.function(logtarget),is.function(estimand),
    outer>=16L,outer==as.integer(outer),log2(outer)==floor(log2(outer)),
    order>=2L,order<=128L,log2(order)==floor(log2(order)),
    reps>=2L,reps==as.integer(reps),seed>=0,seed+reps*(K+1L)<.Machine$integer.max,
    as.double(outer)*order*K*reps<=max_nodes)
  cp<-lapply(seq_len(K),function(k)bin50_component(proposal$centers[k,],
    proposal$covs[[k]],proposal$df,j))
  rules<-rep(list(bin50_legendre(order)),K)
  if(!is.null(panel_cuts)) {
    stopifnot(method=="conditional",length(panel_cuts)==K,
      all(is.finite(panel_cuts)),all(panel_cuts>0&panel_cuts<1),order>=4L)
    r<-bin50_legendre(order/2L)
    rules<-lapply(panel_cuts,function(cut)list(u=c(cut*r$u,cut+(1-cut)*r$u),
      w=c(cut*r$w,(1-cut)*r$w)))
    stopifnot(all(vapply(rules,function(r)length(r$u)==order&&all(r$w>0)&&
       abs(sum(r$w)-1)<1e-12,logical(1))))
  }
  one<-function(rep) {
    raw<-lapply(seq_len(K),function(k) {
      c<-cp[[k]];rule<-rules[[k]]
      n<-if(method=="conditional")outer else outer*order
      U<-qrng::sobol(n,d+as.integer(method=="joint"),randomize="digital.shift",
        seed=as.integer(seed+(rep-1L)*(K+1L)+k))
      U[U<=0]<-.Machine$double.eps/2;U[U>=1]<-1-.Machine$double.eps/2
      u<-sweep((qnorm(U[,seq_len(d-1L),drop=FALSE])%*%c$R)*
        sqrt(c$df/qchisq(U[,d],c$df)),2,c$mu[c$k],"+")
      a<-bin50_conditional(c,u)
      if(method=="conditional") {
        v<-rep(a$mean,each=order)+rep(a$scale,each=order)*
          rep(qt(rule$u,a$df),times=n)
        ids<-rep(seq_len(n),each=order)
        lw0<-rep(log(rule$w),times=n)+log(proposal$weights[k])-log(n)
      } else {
        v<-a$mean+a$scale*qt(U[,d+1L],a$df)
        ids<-seq_len(n);lw0<-rep(log(proposal$weights[k])-log(n),n)
      }
      z<-matrix(0,length(v),d);z[,c$k]<-u[ids,,drop=FALSE];z[,j]<-v
      list(z=z,lw=lw0)
    })
    z<-do.call(rbind,lapply(raw,function(a)a$z))
    lw<-unlist(lapply(raw,function(a)a$lw),use.names=FALSE)
    # Balance density is the full joint mixture, not component density
    # and not its marginal. Include the warp Jacobian exactly once.
    lp<-numeric(nrow(z));x<-matrix(0,nrow(z),d)
    for(i in seq_len(nrow(z))) {
      x[i,]<-warp$inverse(z[i,])
      if(any(!is.finite(x[i,])))stop("Nonfinite inverse-warp node")
      lp[i]<-logtarget(x[i,])+warp$log_jac_inverse(z[i,])
    }
    lw<-lw+lp-proposal$logq_batch(z)
    if(anyNA(lw)||any(lw==Inf)||!any(is.finite(lw)))stop("Invalid importance weights")
    lz<-bin50_lse(lw);w<-exp(lw-lz);take<-w>0
    w<-w[take]/sum(w[take]);x<-x[take,,drop=FALSE]
    V<-t(vapply(seq_len(nrow(x)),function(i)as.numeric(estimand(x[i,])),
                numeric(length(estimand(x[1,])))))
    if(any(!is.finite(V)))stop("Nonfinite positive-weight estimand")
    list(x=x,V=V,w=w,logZ=lz,ess=1/sum(w^2),nodes=nrow(z))
  }
  a<-lapply(seq_len(reps),one)
  lz<-vapply(a,function(z)z$logZ,numeric(1));mass<-exp(lz-max(lz));alpha<-mass/sum(mass)
  V<-do.call(rbind,lapply(a,function(z)z$V))
  w<-unlist(Map(function(z,b)z$w*b,a,alpha),use.names=FALSE)
  mu<-colSums(V*w);D<-sweep(V,2,mu,"-");sd<-sqrt(colSums(D^2*w))
  if(any(!is.finite(sd))||any(sd<=0))stop("Degenerate estimand variance")
  skew<-colSums(sweep(D,2,sd,"/")^3*w)
  if(any(!is.finite(skew)))stop("Nonfinite skewness")
  means<-do.call(rbind,lapply(a,function(z)colSums(z$V*z$w)))
  seconds<-do.call(rbind,lapply(a,function(z)colSums(sweep(z$V,2,mu,"-")^2*z$w)))
  d1<-sweep(means,2,mu,"-")*mass/mean(mass)
  d2<-sweep(seconds,2,sd^2,"-")*mass/mean(mass)
  top1<-vapply(seq_len(ncol(V)),function(k) {
    v<-w*D[,k]^2;sum(head(sort(v,decreasing=TRUE),ceiling(.01*length(v))))/sum(v)
  },numeric(1))
  list(mean=mu,sd=sd,skew=skew,logZ=max(lz)+log(mean(mass)),
    mean_mcse=apply(d1,2,stats::sd)/sqrt(reps),
    sd_mcse=apply(d2,2,stats::sd)/sqrt(reps)/(2*sd),
    ess=1/sum(w^2),top1_variance=top1,nodes=sum(vapply(a,function(z)z$nodes,numeric(1))),
    replicates=a,method=method,order=order,outer=outer,panel_cuts=panel_cuts)
}
