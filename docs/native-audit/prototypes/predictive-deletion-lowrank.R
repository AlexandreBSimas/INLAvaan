# v47 research: efficient deletion warm starts for proper Gaussian
# regression, including a multivariate coefficient block. Not SEM dispatch.
# The same priors as v44: b~N(0,4 I), exp(-t)~Gamma(2,rate=1).
pred47_stats <- function(X,y) {
  list(n=nrow(X),A=crossprod(X),c=as.numeric(crossprod(X,y)),yy=sum(y^2))
}
pred47_delete <- function(S,x,y) {
  list(n=S$n-1L,A=S$A-tcrossprod(x),c=S$c-x*y,yy=S$yy-y*y)
}
pred47_eval <- function(S,z) {
  p<-length(S$c);b<-z[seq_len(p)];t<-z[p+1L];w<-exp(-t)
  u<-S$c-as.numeric(S$A%*%b)
  rss<-S$yy-2*sum(S$c*b)+sum(b*(S$A%*%b))
  if(!is.finite(rss)||rss<0||!is.finite(w))stop("Invalid regression state")
  h<--.5*S$n*log(2*pi)-(S$n/2+2)*t-w*(1+rss/2)-
    .5*p*log(8*pi)-sum(b^2)/8
  s<-c(w*u-b/4,-S$n/2-2+w*(1+rss/2))
  P<-rbind(cbind(w*S$A+diag(.25,p),w*u),
           c(w*u,w*(1+rss/2)))
  list(h=h,s=s,P=P)
}
pred47_row <- function(z,x,y) {
  p<-length(x);t<-z[p+1L];r<-y-sum(x*z[seq_len(p)]);w<-exp(-t)
  U<-cbind(c(x,0),c(rep(0,p),1))
  C<--w*matrix(c(1,r,r,r*r/2),2,2)
  list(h=dnorm(y,sum(x*z[seq_len(p)]),exp(t/2),log=TRUE),
    s=c(w*x*r,-.5+w*r*r/2),U=U,C=C)
}
# R'R=P. Whiten the rank-two modification and solve in its range.
# QR handles the indefinite signed C, without assuming C is invertible.
# Non-PD reduced matrix => explicit refusal, not precision clipping.
pred47_update <- function(R,row) {
  W<-forwardsolve(t(R),row$U)
  Q<-qr.Q(qr(W,LAPACK=TRUE))
  T<-crossprod(Q,W)
  K<-diag(ncol(Q))+T%*%row$C%*%t(T)
  K<-(K+t(K))/2
  Rk<-tryCatch(chol(K),error=function(e)NULL)
  if(is.null(Rk))return(list(ok=FALSE))
  g<-forwardsolve(t(R),-row$s);v<-crossprod(Q,g)
  u<-backsolve(Rk,forwardsolve(t(Rk),v))
  step<-as.numeric(backsolve(R,g+Q%*%(u-v)))
  list(ok=TRUE,step=step,logdet=2*sum(log(diag(R)))+2*sum(log(diag(Rk))),
    reduced_min=min(eigen(K,symmetric=TRUE,only.values=TRUE)$values))
}
pred47_station <- function(a) {
  max(abs(a$s)/sqrt(pmax(abs(diag(a$P)),1e-12)))
}
pred47_laplace <- function(a) {
  R<-tryCatch(chol(a$P),error=function(e)NULL)
  if(is.null(R))return(NA_real_)
  a$h+length(a$s)*log(2*pi)/2-sum(log(diag(R)))
}
# Full exact-target line search; if raw curvature is indefinite use
# an explicitly labeled scaled score direction. Final raw PD required.
pred47_opt <- function(S,z,tol=1e-6,maxit=50L) {
  a<-pred47_eval(S,z);evaluations<-1L;fallbacks<-0L
  for(iter in 0:maxit) {
    st<-pred47_station(a)
    if(st<tol&&is.finite(pred47_laplace(a)))
      return(list(z=z,a=a,iterations=iter,evaluations=evaluations,
        fallbacks=fallbacks,stationarity=st,laplace=pred47_laplace(a)))
    R<-tryCatch(chol(a$P),error=function(e)NULL)
    if(is.null(R)) {
      step<-a$s/pmax(abs(diag(a$P)),1)
      fallbacks<-fallbacks+1L
    } else step<-as.numeric(backsolve(R,forwardsolve(t(R),a$s)))
    descent<-sum(a$s*step)
    if(!is.finite(descent)||descent<=0)stop("Invalid ascent direction")
    accepted<-FALSE
    for(k in 0:30) {
      scale<-2^(-k);zn<-z+scale*step
      b<-tryCatch(pred47_eval(S,zn),error=function(e)NULL)
      evaluations<-evaluations+1L
      # Allow floating-point equality only near the requested ascent.
      if(!is.null(b)&&is.finite(b$h)&&
          b$h>=a$h+1e-4*scale*descent-8*.Machine$double.eps*(1+abs(a$h))) {
        z<-zn;a<-b;accepted<-TRUE;break
      }
    }
    if(!accepted)stop("Deletion line search failed")
  }
  stop("Deletion optimizer failed raw stationarity gate")
}
pred47_direct <- function(X,y,z) {
  p<-ncol(X);t<-z[p+1L];b<-z[seq_len(p)]
  sum(dnorm(y,as.numeric(X%*%b),exp(t/2),log=TRUE))+
    sum(dnorm(b,0,2,log=TRUE))+dgamma(exp(-t),2,rate=1,log=TRUE)-t
}

# Independent multivariate reference: integrate the coefficient block
# analytically using an SVD of the original design, then positive
# log-variance quadrature. This is NOT tensor quadrature in p+1 dims.
pred47_grid <- function(X,y,t,holdx=NULL,holdy=NULL) {
  p<-ncol(X);n<-nrow(X);s<-svd(X,nu=p,nv=p)
  if(length(s$d)!=p||min(s$d)<=0)stop("Reference fixture needs full rank")
  a<-as.numeric(crossprod(s$u,y));perp<-sum((y-s$u%*%a)^2)
  v<-exp(t);den<-outer(s$d^2,v/4,"+")
  # Avoid cancellation in the integrated residual sum of squares.
  rss<-perp+colSums(sweep(sweep(1/den,1,a^2,"*"),2,v/4,"*"))
  ld<-colSums(log1p(outer(4*s$d^2,1/v)))
  logw<--.5*(n*(log(2*pi)+t)+ld+rss/v)-2*t-1/v
  h<-t[2]-t[1];w<-rep(h,length(t));w[c(1,length(w))]<-h/2
  logw<-logw+log(w);Z<-reg44_logsum(logw);lw<-logw-Z
  edge<-sum(exp(lw[c(seq_len(10),seq.int(length(t)-9L,length(t)))]))
  lpd<-NA_real_
  if(!is.null(holdx)) {
    xx<-as.numeric(crossprod(s$v,holdx))
    mu<-colSums(sweep(1/den,1,xx*s$d*a,"*"))
    V<-v*colSums(sweep(1/den,1,xx^2,"*"))
    lpd<-reg44_logsum(lw+dnorm(holdy,mu,sqrt(v+V),log=TRUE))
  }
  c(logZ=Z,lpd=lpd,edge=edge)
}
pred47_reference <- function(X,y,lim=12,h=.02) {
  t<-seq(-lim,lim,by=h);full<-pred47_grid(X,y,t)
  out<-t(vapply(seq_along(y),function(i) {
    a<-pred47_grid(X[-i,,drop=FALSE],y[-i],t,X[i,],y[i])
    c(cpo=unname(full["logZ"]-a["logZ"]),direct=unname(a["lpd"]),
      edge=max(full["edge"],a["edge"]))
  },numeric(3)))
  colnames(out)<-c("cpo","direct","edge");out
}
pred47_new_fixtures <- function() {
  make<-function(n,p,stress=FALSE) {
    X<-cbind(1,sqrt(2)*cos(pi*outer((seq_len(n)-.5)/n,seq_len(p-1L))))
    if(stress)X[n,]<-3*X[n,]
    b<-cos(seq_len(p))*.45/sqrt(seq_len(p))
    y<-as.numeric(X%*%b)+.55*sin(seq_len(n)*2.17)+.24*cos(seq_len(n)*.71)
    if(stress)y[n]<-y[n]+3
    list(X=X,y=y)
  }
  list(multicoef=make(100L,8L),multicoef_stress=make(48L,12L,TRUE))
}
pred47_case <- function(X,y,reference,label,frozen_laplace=NULL) {
  p<-ncol(X);q<-p+1L;n<-length(y);S<-pred47_stats(X,y)
  start<-c(rep(0,p),log(mean(y^2)+.1))
  full<-pred47_opt(S,start);R<-chol(full$a$P)
  stopifnot(abs(full$a$h-pred47_direct(X,y,full$z))<1e-8)
  ans<-vector("list",n)
  for(i in seq_len(n)) {
    cat(sprintf("CASE47_BEGIN\t%s\t%d\n",label,i))
    x<-X[i,];row<-pred47_row(full$z,x,y[i]);D<-pred47_delete(S,x,y[i])
    a<-pred47_eval(D,full$z)
    # Verify exact deletion of likelihood and its derivatives, including
    # the nonzero residual full score (finite optimization tolerance).
    gap<-max(abs(a$h-(full$a$h-row$h)),abs(a$s-(full$a$s-row$s)),
      abs(a$P-(full$a$P+row$U%*%row$C%*%t(row$U))))
    stopifnot(gap<1e-8)
    u<-pred47_update(R,row)
    Rd<-tryCatch(chol(a$P),error=function(e)NULL)
    stopifnot(u$ok==!is.null(Rd))
    step_gap<-det_gap<-NA_real_;one<-NA_real_;st1<-NA_real_
    # One-step formula intentionally assumes full score zero; compare
    # exactly that formula, not the residual-corrected Newton step.
    z<-full$z
    if(u$ok) {
      dense<-as.numeric(backsolve(Rd,forwardsolve(t(Rd),-row$s)))
      step_gap<-max(abs(dense-u$step));det_gap<-abs(u$logdet-2*sum(log(diag(Rd))))
      stopifnot(step_gap<1e-9,det_gap<1e-9)
      z1<-z+u$step;b<-tryCatch(pred47_eval(D,z1),error=function(e)NULL)
      if(!is.null(b)&&is.finite(b$h)) {
        st1<-pred47_station(b)
        one<-full$laplace-pred47_laplace(b)
        if(b$h>=a$h)z<-z1
      }
    }
    warm<-pred47_opt(D,z)
    cold<-pred47_opt(D,start)
    exactgap<-abs(warm$a$h-pred47_direct(X[-i,,drop=FALSE],y[-i],warm$z))
    modegap<-max(abs(warm$z-cold$z))
    lapgap<-abs(warm$laplace-cold$laplace)
    stopifnot(exactgap<1e-8,modegap<1e-5,lapgap<2e-6)
    ratio<-full$laplace-warm$laplace
    fg<-if(is.null(frozen_laplace))NA_real_ else abs(ratio-frozen_laplace[i])
    if(!is.null(frozen_laplace))stopifnot(fg<2e-6)
    ans[[i]]<-data.frame(label=label,case=i,q=q,lowrank_pd=u$ok,
      step_gap=step_gap,logdet_gap=det_gap,delete_identity_gap=gap,
      one_step=one,one_stationarity=st1,refit_laplace=ratio,reference=reference[i],
      one_error=abs(one-reference[i]),refit_error=abs(ratio-reference[i]),
      one_vs_refit=abs(one-ratio),warm_stationarity=warm$stationarity,
      cold_stationarity=cold$stationarity,warm_iterations=warm$iterations,
      cold_iterations=cold$iterations,warm_evals=warm$evaluations,
      cold_evals=cold$evaluations,warm_fallbacks=warm$fallbacks,
      cold_fallbacks=cold$fallbacks,mode_gap=modegap,laplace_gap=lapgap,
      frozen_laplace_gap=fg,exact_target_gap=exactgap)
  }
  do.call(rbind,ans)
}
