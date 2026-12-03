# v44 independent low-dimensional posterior accuracy pilot.
# Model y_i | b,t ~ N(b*x_i,exp(t)), b~N(0,2^2), exp(-t)~Gamma(2,rate=1).
# No calls to INLAvaan likelihood or prior in this oracle.
reg44_logsum <- function(x) {
  m<-max(x);if(!is.finite(m))return(m)
  m+log(sum(exp(x-m)))
}
reg44_joint <- function(b,t,x,y) {
  sum(dnorm(y,b*x,exp(t/2),log=TRUE))+dnorm(b,0,2,log=TRUE)+
    dgamma(exp(-t),2,rate=1,log=TRUE)-t
}
reg44_derivatives <- function(b,t,x,y) {
  r<-y-b*x;w<-exp(-t);v<-sum(x*r)
  list(score=c(w*v-b/4,-length(y)/2-2+w*(1+sum(r^2)/2)),
    precision=matrix(c(w*sum(x^2)+1/4,w*v,w*v,w*(1+sum(r^2)/2)),2,2))
}
reg44_grid <- function(x,y,t) {
  v<-exp(t);xx<-sum(x^2);xy<-sum(x*y);yy<-sum(y^2)
  den<-xx+v/4
  b<-xy/den;V<-v/den
  # Integral over b under its normalized independent N(0,4) prior.
  ll<--.5*(length(y)*(log(2*pi)+t)+log1p(4*xx/v)+
    (yy-xy*b)/v)
  logw<-ll+dgamma(exp(-t),2,rate=1,log=TRUE)-t
  h<-t[2]-t[1];quad<-rep(h,length(t));quad[c(1,length(t))]<-h/2
  logZ<-reg44_logsum(logw+log(quad))
  w<-exp(logw+log(quad)-logZ)
  list(t=t,v=v,b=b,V=V,w=w,logZ=logZ,
       edge_mass=sum(w[c(seq_len(10),seq.int(length(w)-9,length(w)))]))
}
reg44_moments <- function(g,x,y) {
  r<-y-x*g$b;V<-x^2*g$V
  lp<-dnorm(y,x*g$b,sqrt(g$v+V),log=TRUE)
  e<--.5*(log(2*pi)+g$t+(r^2+V)/g$v)
  va<-(.5*V^2+r^2*V)/g$v^2
  mn<-sum(g$w*e)
  c(lpd=reg44_logsum(log(g$w)+lp),p_waic=sum(g$w*(va+(e-mn)^2)))
}
reg44_reference <- function(x,y,lim=12,h=.02) {
  t<-seq(-lim,lim,by=h);g<-reg44_grid(x,y,t)
  z<-t(vapply(seq_along(y),function(i) {
    d<-reg44_grid(x[-i],y[-i],t)
    a<-reg44_moments(g,x[i],y[i])
    c(a,log_cpo=g$logZ-d$logZ,
      deleted_lpd=reg44_moments(d,x[i],y[i])[["lpd"]],
      edge=max(g$edge_mass,d$edge_mass))
  },numeric(5)))
  colnames(z)<-c("lpd","p_waic","log_cpo","deleted_lpd","edge")
  mu<-c(sum(g$w*g$b),sum(g$w*g$t))
  cov<-matrix(c(sum(g$w*(g$V+(g$b-mu[1])^2)),
    sum(g$w*(g$b-mu[1])*(g$t-mu[2])),
    sum(g$w*(g$b-mu[1])*(g$t-mu[2])),
    sum(g$w*(g$t-mu[2])^2)),2)
  list(scores=z,logZ=g$logZ,mean=mu,cov=cov)
}
# Integrate exact nonlinear likelihood under the unconditioned Gaussian
# Laplace carrier. Given t, b is Gaussian. LPD and WAIC finite here.
# Inverse-likelihood integral is infinite for x != 0 and SPD carrier:
# conditional Var(b|t)>0, and exp(t) can be arbitrarily small.
# Do NOT report a finite Gaussian-carrier CPO from finite-grid truncation.
reg44_gaussian_reference <- function(mu,O,x,y,lim=12,h=.02) {
  sd<-sqrt(O[2,2]);t<-mu[2]+sd*seq(-lim,lim,by=h)
  w<-dnorm(t,mu[2],sd)*h*sd;w[c(1,length(w))]<-w[c(1,length(w))]/2
  w<-w/sum(w)
  b<-mu[1]+O[1,2]/O[2,2]*(t-mu[2])
  V<-O[1,1]-O[1,2]^2/O[2,2]
  if(!is.finite(V)||V<=0)stop("Invalid conditional Gaussian variance")
  g<-list(t=t,v=exp(t),b=b,V=rep(V,length(t)),w=w)
  z<-t(vapply(seq_along(y),function(i)reg44_moments(g,x[i],y[i]),numeric(2)))
  colnames(z)<-c("lpd","p_waic")
  z
}

reg44_fixtures <- function() {
  # No RNG dependence: deterministic x and residual pattern.
  make<-function(n,outlier=FALSE) {
    x<-seq(.4,2,length.out=n)
    y<-.65*x+.55*sin(seq_len(n)*2.17)+.24*cos(seq_len(n)*.71)
    if(outlier)y[n]<-y[n]+3
    data.frame(x=x,y=y)
  }
  list(concentrated=make(80),small=make(12),outlier=make(12,TRUE))
}
