# v56 offline diagnostics. No likelihood evaluations, training or
# reference simulation. All rules are frozen before this analysis.
bin56_pool <- function(A,B) {
  stopifnot(A$nodes==65536L,B$nodes==32768L,
    length(A$replicates)==4L,length(B$replicates)==4L)
  r<-Map(function(a,b) {
    # Each paired v54 shift contains twice as many target evaluations
    # as the fresh v55 shift. Preserve unnormalized evidence masses.
    stopifnot(a$nodes==16384L,b$nodes==8192L)
    lw<-c(log(a$w)+a$logZ+log(2/3),log(b$w)+b$logZ+log(1/3))
    Z<-bin50_lse(lw);w<-exp(lw-Z);X<-rbind(a$x,b$x)
    keep<-w>0
    list(x=X[keep,,drop=FALSE],w=w[keep]/sum(w[keep]),logZ=Z,
         nodes=a$nodes+b$nodes)
  },A$replicates,B$replicates)
  lz<-vapply(r,function(a)a$logZ,numeric(1))
  ans<-list(replicates=r,logZ=bin50_lse(lz)-log(length(lz)),nodes=A$nodes+B$nodes)
  expected<-bin50_lse(c(A$logZ+log(2/3),B$logZ+log(1/3)))
  stopifnot(abs(ans$logZ-expected)<1e-10)
  ans
}
# Chain batch means of the centered squared estimand, with global
# center held fixed for the first-order variance influence. Equal
# batch size, no batch crosses a chain boundary. These are estimated
# Monte Carlo errors, NOT bounds or a new reference certification.
bin56_chain <- function(chains,target) {
  stopifnot(length(chains)==8L,all(vapply(chains,function(a)
    identical(dim(a$draws),c(40000L,13L)),logical(1))))
  X<-lapply(chains,function(a)bin53_science(a$draws,target))
  V<-do.call(rbind,X);mu<-colMeans(V)
  D<-sweep(V,2,mu,"-");var<-colMeans(D^2)
  stopifnot(all(var>0))
  rows<-lapply(c(1000L,2000L,4000L,8000L),function(b) {
    M<-do.call(rbind,lapply(X,function(x) {
      u<-sweep(x,2,mu,"-")^2
      rowsum(u,rep(seq_len(nrow(x)/b),each=b),reorder=FALSE)/b
    }))
    data.frame(coordinate=colnames(V),batch=b,batches=nrow(M),
      sd_mcse_rel=apply(M,2,stats::sd)/sqrt(nrow(M))/(2*var),
      stringsAsFactors=FALSE)
  })
  per<-do.call(rbind,lapply(seq_along(X),function(i) {
    x<-X[[i]];s<-sqrt(colMeans(sweep(x,2,colMeans(x),"-")^2))
    data.frame(chain=i,group=if(i<=4)"original" else "extension",
      coordinate=colnames(V),mean=colMeans(x),sd=s,
      relative_sd=s/sqrt(var)-1)
  }))
  group<-do.call(rbind,lapply(list(original=1:4,extension=5:8),function(i) {
    x<-do.call(rbind,X[i]);s<-sqrt(colMeans(sweep(x,2,colMeans(x),"-")^2))
    data.frame(coordinate=colnames(V),mean=colMeans(x),sd=s,
      relative_sd=s/sqrt(var)-1)
  }))
  group$group<-rep(c("original","extension"),each=ncol(V))
  list(batch=do.call(rbind,rows),chain=per,group=group,X=V,mean=mu,sd=sqrt(var))
}
# Positive weighted histogram probabilities with two explicit tail bins.
bin56_probs <- function(x,w,breaks) {
  stopifnot(length(x)==length(w),all(is.finite(x)),all(is.finite(w)),all(w>=0),
    sum(w)>0,all(diff(breaks)>0))
  k<-findInterval(x,breaks)+1L
  a<-rowsum(matrix(w,ncol=1),k,reorder=FALSE)
  p<-numeric(length(breaks)+1L);p[as.integer(rownames(a))]<-a[,1]
  p/sum(p)
}
bin56_js <- function(p,q) {
  stopifnot(length(p)==length(q),all(p>=0),all(q>=0),
    abs(sum(p)-1)<1e-12,abs(sum(q)-1)<1e-12)
  m<-(p+q)/2;f<-function(x){i<-x>0;sum(x[i]*log(x[i]/m[i]))}
  J<-(f(p)+f(q))/2
  stopifnot(J>=-1e-12,J<=log(2)+1e-12)
  c(js=J,similarity=100*(1-J/log(2)),tv=sum(abs(p-q))/2)
}
bin56_tail <- function(X,w) {
  w<-w/sum(w);m<-colSums(X*w);D<-sweep(X,2,m,"-")
  v<-colSums(D^2*w);Q<-D^2*w
  Q<-sweep(Q,2,v,"/")
  # Point-level concentration of positive variance contributions. Not
  # an independent-sample MCSE, especially for correlated chains/RQMC.
  data.frame(coordinate=colnames(X),second_ess=1/colSums(Q^2),
    top1_variance=vapply(seq_len(ncol(Q)),function(j)
      sum(head(sort(Q[,j],decreasing=TRUE),ceiling(.01*nrow(Q)))),numeric(1)),
    max_contribution=apply(Q,2,max))
}
bin56_plot <- function(samples,mu,sd,out) {
  # Common MCMC-derived bandwidth and display range; evaluation-only.
  # Curves are weighted KDE illustrations, not JS inputs.
  grDevices::png(out,width=2000,height=1800,res=160)
  on.exit(grDevices::dev.off(),add=TRUE)
  graphics::par(mfrow=c(4,4),mar=c(3.0,3.1,2.2,.6),oma=c(0,0,2,0))
  cols<-c(mcmc="grey55",iid="#222222",plain="#2878B5",
    balance="#A86C36",fresh="#B04276",pooled_plain="#138A62",pooled_balance="#6C5AA7")
  lty<-c(mcmc=1,iid=2,plain=1,balance=1,fresh=1,pooled_plain=1,pooled_balance=2)
  for(j in 14:26) {
    ref<-samples$mcmc$X[,j];bw<-stats::bw.nrd0(ref)
    if(!is.finite(bw)||bw<=0)bw<-sd[j]/10
    lo<-mu[j]-4*sd[j];hi<-mu[j]+4*sd[j]
    den<-lapply(samples,function(a)stats::density(a$X[,j],weights=a$w,
      bw=bw,from=lo,to=hi,n=512))
    ymax<-max(vapply(den,function(a)max(a$y),numeric(1)))
    graphics::plot(den$mcmc$x,den$mcmc$y,type="n",ylim=c(0,ymax*1.05),
      xlab="",ylab="Density",main=sub("scientific:","",colnames(samples$mcmc$X)[j]))
    graphics::polygon(c(lo,den$mcmc$x,hi),c(0,den$mcmc$y,0),
      col="grey85",border=NA)
    for(k in names(den))graphics::lines(den[[k]]$x,den[[k]]$y,col=cols[k],lty=lty[k],lwd=1.5)
  }
  graphics::plot.new()
  graphics::legend("center",legend=c("MCMC reference","IID reference",
    "v55 plain (65,536)","v55 balance (65,536)","v55 fresh (32,768)",
    "All plain (98,304)","All balance (98,304)"),
    col=cols,lty=lty,lwd=2,cex=.8,bty="n")
  graphics::mtext("Balanced two-factor binary CFA: scientific marginals",
    outer=TRUE,font=2,cex=1.1)
}
