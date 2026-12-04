# v50: positive conditional Student integration for full-target posterior
# moments. Component marginal proposals and conditional rules are exact
# measures; finite quadrature in the conditional CDF is an approximation.
# No reference samples are used to train the proposal. No public dispatch.
bin50_legendre <- function(order) {
  stopifnot(length(order)==1L,order>=2L,order<=256L,order==as.integer(order))
  i<-seq_len(order-1L);J<-matrix(0,order,order)
  J[cbind(i,i+1L)]<-J[cbind(i+1L,i)]<-i/sqrt(4*i*i-1)
  e<-eigen(J,symmetric=TRUE);ix<-order(e$values)
  list(u=(1+e$values[ix])/2,w=e$vectors[1,ix]^2)
}
# Student scale matrices, NOT covariance matrices.
# If v is one coordinate and u are the others, its conditional law is
# t_(nu+k)(mu_v+S_vu S_uu^-1 (u-mu_u),
#           S_vv.u*(nu+delta_u)/(nu+k)).
bin50_component <- function(mu,S,df,j) {
  d<-length(mu);k<-setdiff(seq_len(d),j)
  stopifnot(d>=2L,length(j)==1L,j%in%seq_len(d),
    identical(dim(S),c(d,d)),isSymmetric(S),all(is.finite(c(mu,S))),
    is.finite(df),df>2)
  invisible(chol(S))
  R<-chol(S[k,k,drop=FALSE])
  beta<-as.numeric(backsolve(R,forwardsolve(t(R),S[k,j])))
  sc<-S[j,j]-sum(S[j,k]*beta)
  if(!is.finite(sc)||sc<=0)stop("Nonpositive conditional Student scale")
  list(mu=mu,j=j,k=k,df=df,R=R,beta=beta,sc=sc)
}
bin50_conditional <- function(c,u) {
  u<-as.matrix(u);D<-sweep(u,2,c$mu[c$k],"-")
  a<-forwardsolve(t(c$R),t(D));delta<-colSums(a*a)
  list(mean=c$mu[c$j]+as.numeric(D%*%c$beta),
    scale=sqrt(c$sc*(c$df+delta)/(c$df+length(c$k))),
    df=c$df+length(c$k),delta=delta)
}
bin50_log_marginal <- function(c,u) {
  a<-bin50_conditional(c,u);k<-length(c$k);df<-c$df
  lgamma((df+k)/2)-lgamma(df/2)-k*log(df*pi)/2-
    sum(log(diag(c$R)))-(df+k)/2*log1p(a$delta/df)
}
bin50_lse <- function(x) {
  m<-max(x);if(!is.finite(m))return(m)
  m+log(sum(exp(x-m)))
}
# Matched full-target evaluations per component: joint draws or
# conditional positive integration. Outer Sobol blocks independently
# shifted. Order and outer count separately recorded; do not interpret
# between-shift error as a bound on conditional quadrature bias.
bin50_integrate <- function(logtarget,proposal,warp,j,outer=128L,order=8L,
                           reps=4L,seed=50001L,method=c("conditional","joint"),
                           estimand=function(x)x,max_nodes=100000L) {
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
  rule<-bin50_legendre(order)
  one<-function(rep) {
    raw<-lapply(seq_len(K),function(k) {
      c<-cp[[k]]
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
    replicates=a,method=method,order=order,outer=outer)
}
# Conditional slice audit. Independent adaptive integration uses a
# different coordinate measure (Lebesgue), positive rule uses t CDF.
bin50_slice <- function(logf,center,scale,df=7,orders=c(16L,32L,64L,128L,256L)) {
  base<-logf(center)
  f<-function(t,k) vapply(t,function(x) {
    a<-exp(logf(x)-base)
    if(a==0)return(0)
    a*x^k
  },numeric(1))
  ref<-vapply(0:3,function(k)integrate(function(x)f(x,k),-8,8,
       rel.tol=1e-10,abs.tol=1e-12,subdivisions=300L)$value,numeric(1))
  fine<-vapply(0:3,function(k)integrate(function(x)f(x,k),-10,10,
       rel.tol=1e-10,abs.tol=1e-12,subdivisions=400L)$value,numeric(1))
  stopifnot(ref[1]>0,fine[1]>0,max(abs(ref-fine)/(1+abs(fine)))<1e-8)
  summarize<-function(v,logZ) {
    m<-v[2]/v[1];s<-sqrt(v[3]/v[1]-m^2)
    c(logZ=logZ,mean=m,sd=s,skew=(v[4]/v[1]-3*m*v[3]/v[1]+2*m^3)/s^3)
  }
  truth<-summarize(fine,base+log(fine[1]))
  out<-lapply(orders,function(o) {
    a<-bin50_legendre(o);z<-center+scale*qt(a$u,df)
    lw<-log(a$w)+vapply(z,logf,numeric(1))-dt((z-center)/scale,df,log=TRUE)+log(scale)
    lz<-bin50_lse(lw);w<-exp(lw-lz)
    val<-summarize(vapply(0:3,function(k)sum(w*z^k),numeric(1)),lz)
    data.frame(order=o,logZ=val[1],mean=val[2],sd=val[3],skew=val[4],
      logZ_error=abs(val[1]-truth[1]),mean_error=abs(val[2]-truth[2]),
      sd_error=abs(val[3]-truth[3]),skew_error=abs(val[4]-truth[4]))
  })
  list(reference=truth,refinement=max(abs(ref-fine)/(1+abs(fine))),results=do.call(rbind,out))
}
