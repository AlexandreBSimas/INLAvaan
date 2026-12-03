# v55: balanced CFA only. Combine frozen v54 final rules with a
# deterministic balance denominator, then validate with new shifts.
# Both v54 proposals were frozen before their paired final shifts.
bin55_proposal <- function(p) {
  binary_t_mixture(p$centers,p$covs,p$weights,p$df)
}
bin55_mix <- function(p,q) {
  stopifnot(p$df==q$df,length(p$weights)==4L,length(q$weights)==4L,
    identical(p$centers[1,],q$centers[1,]),identical(p$covs[[1]],q$covs[[1]]))
  binary_t_mixture(rbind(p$centers,q$centers),c(p$covs,q$covs),
    c(p$weights,q$weights)/2,p$df)
}
bin55_reweight <- function(A,B,p,q,mix,warp,balance=TRUE) {
  stopifnot(A$nodes==32768L,B$nodes==32768L,
    A$method=="joint",B$method=="joint",
    length(A$replicates)==4L,length(B$replicates)==4L)
  a<-lapply(seq_len(4L),function(i) {
    r<-list(A$replicates[[i]],B$replicates[[i]])
    P<-list(p,q)
    X<-do.call(rbind,lapply(r,function(b)b$x))
    lw<-unlist(lapply(seq_along(r),function(k) {
      b<-r[[k]]
      stopifnot(b$nodes==8192L,all(is.finite(b$x)),all(b$w>0),
        abs(sum(b$w)-1)<1e-12,is.finite(b$logZ))
      z<-t(vapply(seq_len(nrow(b$x)),function(j)warp$forward(b$x[j,]),
                  numeric(ncol(b$x))))
      lr<-P[[k]]$logq_batch(z)-mix$logq_batch(z)
      # q_mix>=q_k/2, so a balance correction cannot exceed two.
      stopifnot(all(is.finite(lr)),max(lr)<=log(2)+1e-10)
      log(b$w)+b$logZ-log(2)+if(balance)lr else 0
    }),use.names=FALSE)
    Z<-bin50_lse(lw);w<-exp(lw-Z);take<-w>0
    list(x=X[take,,drop=FALSE],w=w[take]/sum(w[take]),logZ=Z,
         nodes=sum(vapply(r,function(b)b$nodes,numeric(1))))
  })
  lz<-vapply(a,function(b)b$logZ,numeric(1))
  list(replicates=a,logZ=bin50_lse(lz)-log(length(lz)),nodes=A$nodes+B$nodes)
}
# Independent shifts are the units for uncertainty. The two methods
# shared random numbers in v54, so pool within each paired shift;
# do NOT treat eight method/shift combinations as independent.
bin55_diag <- function(a,target) {
  lz<-vapply(a$replicates,function(b)b$logZ,numeric(1))
  mass<-exp(lz-max(lz));alpha<-mass/sum(mass)
  V<-lapply(a$replicates,function(b)bin53_science(b$x,target))
  W<-unlist(Map(function(b,w)b$w*w,a$replicates,alpha),use.names=FALSE)
  X<-do.call(rbind,V);m<-colSums(X*W);D<-sweep(X,2,m,"-")
  s<-sqrt(colSums(D^2*W));stopifnot(all(is.finite(s)),all(s>0))
  means<-do.call(rbind,Map(function(x,b)colSums(x*b$w),V,a$replicates))
  seconds<-do.call(rbind,Map(function(x,b)colSums(sweep(x,2,m,"-")^2*b$w),
                             V,a$replicates))
  d1<-sweep(means,2,m,"-")*mass/mean(mass)
  d2<-sweep(seconds,2,s^2,"-")*mass/mean(mass)
  n<-length(lz)
  list(ess=1/sum(W^2),mean_mcse=apply(d1,2,sd)/sqrt(n)/s,
       sd_mcse=apply(d2,2,sd)/sqrt(n)/(2*s^2),
       logZ_mcse=sd(mass)/sqrt(n)/mean(mass))
}
