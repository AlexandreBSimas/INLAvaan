# v45: positive mode-adapted quadrature and deletion-specific modes.
# Research pilot for the exact two-dimensional target verified in v44.
# Not a general SEM refitter or public LOO implementation.
pred45_rule <- function(order) {
  stopifnot(order>=2L,order==as.integer(order),order<=65L)
  J<-matrix(0,order,order)
  i<-seq_len(order-1L)
  J[cbind(i,i+1L)]<-J[cbind(i+1L,i)]<-sqrt(i)
  x<-sort(eigen(J,symmetric=TRUE,only.values=TRUE)$values)
  # Christoffel weights from orthonormal probabilists' Hermite recurrence:
  # avoid vanishing first eigenvector entries at extreme nodes.
  prev<-rep(0,order);cur<-rep(1,order);ss<-cur^2
  for(k in i) {
    nxt<-(x*cur-sqrt(k-1)*prev)/sqrt(k)
    ss<-ss+nxt^2;prev<-cur;cur<-nxt
  }
  w<-1/ss;w<-w/sum(w)
  stopifnot(all(is.finite(w)),all(w>0))
  Z<-as.matrix(expand.grid(x,x))
  list(z=t(Z),logw=as.numeric(log(outer(w,w))),x=x,w=w)
}
pred45_target <- function(x,y) {
  xx<-sum(x^2);xy<-sum(x*y);n<-length(y)
  stopifnot(xx>0,n>=1L,length(x)==n,all(is.finite(c(x,y))))
  bh<-xy/xx;rss<-sum((y-bh*x)^2)
  lp<-function(b,t) {
    -.5*n*log(2*pi)-(n/2+2)*t-exp(-t)*(1+.5*(rss+xx*(b-bh)^2))+
      dnorm(b,0,2,log=TRUE)
  }
  # At fixed log variance, conditional mode of b is analytic. Search
  # profile on a fixed wide grid and refine its best interior bracket.
  # This is a fixture-specific mode oracle, not a general SEM optimizer.
  prof<-function(t)lp(xy/(xx+exp(t)/4),t)
  grid<-seq(-12,12,by=.25);v<-prof(grid);k<-which.max(v)
  if(k==1L||k==length(grid))stop("Profile mode outside bracket")
  t<-optimize(prof,grid[c(k-1L,k+1L)],maximum=TRUE,tol=1e-12)$maximum
  b<-xy/(xx+exp(t)/4)
  d<-reg44_derivatives(b,t,x,y);P<-d$precision
  stationary<-max(abs(d$score)/sqrt(diag(P)))
  if(!is.finite(stationary)||stationary>1e-5)stop("Deletion mode not stationary")
  L<-t(chol(chol2inv(chol(P))))
  # Check normalized target against v44 direct density at dispersed points.
  for(delta in list(c(0,0),c(.13,-.17),c(-.21,.3))) {
    z<-c(b,t)+delta
    if(abs(lp(z[1],z[2])-reg44_joint(z[1],z[2],x,y))>1e-9)
      stop("Regression target mismatch")
  }
  list(lp=lp,mu=c(b,t),L=L,stationary=stationary,
       log_laplace=lp(b,t)+log(2*pi)+sum(log(diag(L))))
}
pred45_integrate <- function(target,rule) {
  v<-sweep(target$L%*%rule$z,1,target$mu,"+")
  # Integrate target/proposal density with positive Gaussian weights.
  # The Laplace Gaussian is a carrier, not the target.
  lw<-rule$logw+target$lp(v[1,],v[2,])+log(2*pi)+
    sum(log(diag(target$L)))+.5*colSums(rule$z^2)
  Z<-reg44_logsum(lw)
  if(!is.finite(Z))stop("Nonfinite quadrature evidence")
  list(v=v,logw=lw-Z,logZ=Z,ess=1/sum(exp(2*(lw-Z))))
}
pred45_predict <- function(g,x,y) {
  ll<-dnorm(y,x*g$v[1,],exp(g$v[2,]/2),log=TRUE)
  w<-exp(g$logw);e<-sum(w*ll)
  c(lpd=reg44_logsum(g$logw+ll),p_waic=sum(w*(ll-e)^2))
}
pred45_case <- function(d,reference,label,orders=c(9L,17L,33L,65L)) {
  n<-nrow(d);x<-d$x;y<-d$y
  stopifnot(identical(as.integer(reference$case),seq_len(n)))
  full<-pred45_target(x,y)
  deleted<-lapply(seq_len(n),function(i)pred45_target(x[-i],y[-i]))
  cat(sprintf("MODE45\t%s\t%.17g\t%.17g\n",label,full$stationary,
    max(vapply(deleted,function(z)z$stationary,numeric(1)))))
  prior<-NULL;results<-list()
  for(order in orders) {
    elapsed<-system.time({
      rule<-pred45_rule(order);g<-pred45_integrate(full,rule)
      z<-t(vapply(seq_len(n),function(i) {
        h<-pred45_integrate(deleted[[i]],rule)
        c(pred45_predict(g,x[i],y[i]),log_cpo=g$logZ-h$logZ,
          deleted_lpd=unname(pred45_predict(h,x[i],y[i])["lpd"]),
          laplace_cpo=full$log_laplace-deleted[[i]]$log_laplace,
          ess=h$ess)
      },numeric(6)))
    })[["elapsed"]]
    colnames(z)<-c("lpd","p_waic","log_cpo","deleted_lpd","laplace_cpo","ess")
    ref<-as.matrix(reference[,c("lpd","p_waic","log_cpo")])
    gap<-apply(abs(z[,1:3]-ref),2,max)
    direct<-max(abs(z[,"log_cpo"]-z[,"deleted_lpd"]))
    refine<-if(is.null(prior))NA_real_ else max(abs(z[,1:3]-prior[,1:3]))
    lap<-max(abs(z[,"laplace_cpo"]-ref[,3]))
    cat(sprintf("SUMMARY45\t%s\t%d\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.9g\n",
      label,order,gap[1],gap[2],gap[3],direct,refine,lap,elapsed))
    for(i in seq_len(n))cat(paste(c("CASE45",label,order,i,
      format(z[i,],digits=17,scientific=TRUE,trim=TRUE)),collapse="\t"),"\n",sep="")
    results[[as.character(order)]]<-list(gap=gap,direct=direct,refine=refine,z=z,
      elapsed=elapsed,laplace_error=lap,full_ess=g$ess)
    prior<-z
  }
  results
}
