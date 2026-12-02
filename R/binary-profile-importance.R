# Exact normalized density of the interpolated approximate joint law
# sampled by binary_profile_laplace_draw. Used only as a proposal.
binary_profile_logq <- function(carrier,z) {
  z<-as.matrix(z);d<-carrier$d;j<-carrier$j;k<-carrier$k
  stopifnot(ncol(z)==d,all(is.finite(z)))
  g<-carrier$grid;l<-carrier$logm;dx<-diff(g)
  p<-exp(l-max(l));mass<-dx*(head(p,-1)+tail(p,-1))/2
  Z<-sum(mass);stopifnot(is.finite(Z),Z>0)
  ans<-rep(-Inf,nrow(z))
  ok<-which(z[,j]>=g[1L]&z[,j]<=tail(g,1L))
  for(i in ok) {
    h<-findInterval(z[i,j],g,all.inside=TRUE)
    v<-(z[i,j]-g[h])/dx[h]
    pm<-(1-v)*p[h]+v*p[h+1L]
    if(pm<=0)next
    R<-(1-v)*carrier$cholcov[[h]]+v*carrier$cholcov[[h+1L]]
    mu<-(1-v)*carrier$mu[h,]+v*carrier$mu[h+1L,]
    a<-forwardsolve(t(R),z[i,k]-mu)
    ans[i]<-log(pm)-log(Z)-length(k)*log(2*pi)/2-
      sum(log(diag(R)))-sum(a*a)/2
  }
  ans
}

# Positive stratified randomized integration with multiple profile carriers
# and a full-support Student component. Correct conditional Laplace bias
# with the *full* posterior at every evaluation node. Frozen proposal only.
# n is the number of evaluations per stratum per independent shift.
binary_profile_importance <- function(log_posterior,warp,carriers,mode,Sigma,
                                      n=512L,reps=4L,seed=1L,
                                      defensive_mass=.4,df=7) {
  if(!requireNamespace("qrng",quietly=TRUE))stop("qrng required")
  d<-length(mode);k<-length(carriers);K<-k+1L
  stopifnot(is.function(log_posterior),warp$dimension==d,k>=1L,
    all(vapply(carriers,function(a)a$d==d,logical(1))),
    identical(dim(Sigma),c(d,d)),isSymmetric(Sigma),
    n>=32L,n==floor(n),log2(n)==floor(log2(n)),reps>=2L,reps==floor(reps),
    seed>=0,seed==floor(seed),seed+reps*(K+1L)<.Machine$integer.max,
    defensive_mass>0,defensive_mass<1)
  R<-chol(2*Sigma)
  defense<-binary_t_mixture(matrix(mode,1,d),list(2*Sigma),1,df)
  alpha<-c(defensive_mass,rep((1-defensive_mass)/k,k))
  logq<-function(z) {
    M<-cbind(defense$logq_batch(z),
      vapply(carriers,function(a)binary_profile_logq(a,z),numeric(nrow(z))))
    M<-sweep(M,2,log(alpha),"+")
    top<-apply(M,1,max)
    top+log(rowSums(exp(M-top)))
  }
  one<-function(i) {
    s<-as.integer(seed+(i-1L)*(K+1L))
    u<-qrng::sobol(n,d+1L,randomize="digital.shift",seed=s+1L)
    u<-pmin(pmax(u,.Machine$double.eps/2),1-.Machine$double.eps/2)
    z<-sweep((qnorm(u[,seq_len(d),drop=FALSE])%*%R)*
      sqrt(df/qchisq(u[,d+1L],df)),2,mode,"+")
    z<-do.call(rbind,c(list(z),lapply(seq_len(k),function(j)
      binary_profile_laplace_draw(carriers[[j]],n,s+j+1L)$x)))
    x<-t(vapply(seq_len(nrow(z)),function(j)warp$inverse(z[j,]),numeric(d)))
    lp<-vapply(seq_len(nrow(z)),function(j) {
      if(any(!is.finite(x[j,])))return(-Inf)
      v<-log_posterior(x[j,])+warp$log_jac_inverse(z[j,])
      if(is.na(v)||v==Inf)stop("Invalid target")
      v
    },numeric(1))
    lw<-lp-logq(z)+rep(log(alpha/n),each=n)
    if(anyNA(lw)||any(lw==Inf)||!any(is.finite(lw)))stop("Invalid weights")
    top<-max(lw);w<-exp(lw-top);logZ<-top+log(sum(w));w<-w/sum(w)
    take<-w>0
    if(any(!is.finite(x[take,,drop=FALSE])))stop("Nonfinite positive-weight draw")
    x<-x[take,,drop=FALSE];w<-w[take];w<-w/sum(w)
    list(x=x,w=w,logZ=logZ,ess=1/sum(w*w),mean=colSums(x*w))
  }
  raw<-lapply(seq_len(reps),one)
  lz<-vapply(raw,`[[`,numeric(1),"logZ")
  mass<-exp(lz-max(lz));Z<-mean(mass);a<-mass/sum(mass)
  x<-do.call(rbind,lapply(raw,`[[`,"x"))
  w<-unlist(Map(function(v,b)v$w*b,raw,a),use.names=FALSE)
  mu<-colSums(x*w);sd<-sqrt(colSums(sweep(x,2,mu,"-")^2*w))
  delta<-do.call(rbind,lapply(raw,function(v)v$mean-mu))*mass/Z
  delta2<-do.call(rbind,lapply(raw,function(v)
      colSums(sweep(v$x,2,mu,"-")^2*v$w)-sd^2))*mass/Z
  list(x=x,w=w,mean=mu,sd=sd,logZ=max(lz)+log(Z),
       mcse=apply(delta,2,stats::sd)/sqrt(reps),
       sd_mcse=apply(delta2,2,stats::sd)/sqrt(reps)/(2*sd),
       logZ_mcse=stats::sd(mass)/sqrt(reps)/Z,
       ess=1/sum(w*w),rep_ess=vapply(raw,`[[`,numeric(1),"ess"),
       max_weight=max(w),nodes=n*K*reps,replicates=raw,
       status="experimental: full-target correction; replicate uncertainty is not a bound")
}
