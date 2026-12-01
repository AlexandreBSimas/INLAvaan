# Experimental one-coordinate conditional-Laplace joint approximation.
# Integrate a selected nonlinear direction on a positive grid and retain
# conditional modes/covariances of all nuisance coordinates. This is not
# exact conditional integration; conditional non-Gaussianity and omitted
# tails can bias it. No reference draws are used.
binary_profile_laplace <- function(target,mode,Sigma,j,grid,
                                   log_high=NULL,tol=1e-4) {
  d<-length(mode);k<-setdiff(seq_len(d),j);r<-length(k)
  stopifnot(d>=2L,length(j)==1L,j==floor(j),j>=1L,j<=d,
    identical(dim(Sigma),c(d,d)),isSymmetric(Sigma),
    all(is.finite(mode)),length(grid)>=5L,all(is.finite(grid)),
    all(diff(grid)>0),is.null(log_high)||is.function(log_high))
  invisible(chol(Sigma))
  # Process nodes from the centre outward; warm-start only on the same side.
  ix<-order(abs(grid-mode[j]))
  mu<-matrix(NA_real_,length(grid),r);cholcov<-vector("list",length(grid))
  logm<-loglow<-loggap<-residual<-numeric(length(grid))
  for(i in ix) {
    t<-grid[i];s<-mode[k]+Sigma[k,j]/Sigma[j,j]*(t-mode[j])
    assemble<-function(v) {x<-mode;x[j]<-t;x[k]<-v;x}
    ct<-list(evaluate=function(v) {
      a<-target$evaluate(assemble(v))
      list(value=a$value,grad=a$grad[k])
    })
    done<-which(is.finite(logm)&vapply(cholcov,function(a)!is.null(a),logical(1)))
    if(length(done)) {
      h<-done[which.min(abs(grid[done]-t))]
      if(is.finite(ct$evaluate(mu[h,])$value)&&
         ct$evaluate(mu[h,])$value>ct$evaluate(s)$value)s<-mu[h,]
    }
    fit<-tryCatch(binary_checked_mode(ct,list(s),tol=tol),
                  error=function(e)NULL)
    if(is.null(fit))stop("Conditional mode/curvature failed at grid index ",i)
    mu[i,]<-fit$mode;cholcov[[i]]<-chol(fit$Sigma)
    loglow[i]<-fit$log_evidence
    loggap[i]<-if(is.null(log_high))0 else log_high(assemble(fit$mode))-fit$value
    if(!is.finite(loggap[i]))stop("Nonfinite high-order correction")
    logm[i]<-loglow[i]+loggap[i]
    residual[i]<-max(abs(fit$gradient))
  }
  list(grid=grid,j=j,k=k,d=d,mu=mu,cholcov=cholcov,
       logm=logm,loglow=loglow,loggap=loggap,residual=residual,
       status="experimental conditional Laplace, not exact conditional inference")
}

# Continuous positive piecewise-linear marginal; no artificial point masses
# at the quadrature nodes. Interpolate conditional Cholesky factors (positive
# diagonals) and means. Draws describe this approximate joint law only.
binary_profile_laplace_draw <- function(carrier,n=8192L,seed=1L,
                                        index=seq_along(carrier$grid)) {
  if(!requireNamespace("qrng",quietly=TRUE))stop("qrng required")
  stopifnot(length(index)>=3L,all(diff(index)>0),all(index>=1L),
            all(index<=length(carrier$grid)),n>=32L,n==floor(n))
  g<-carrier$grid[index];l<-carrier$logm[index];dx<-diff(g)
  p<-exp(l-max(l));mass<-dx*(head(p,-1)+tail(p,-1))/2
  total<-sum(mass);stopifnot(is.finite(total),total>0)
  # cumsum(mass/total) can overshoot 1 by rounding, then replacing the
  # final value by 1 produces a nonmonotone CDF. Normalize the cumulative
  # sum by its own endpoint and exclude numerically zero-width intervals.
  cm<-c(0,cumsum(mass));cm<-cm/cm[length(cm)]
  cm[length(cm)]<-1
  stopifnot(all(is.finite(cm)),all(diff(cm)>=0))
  d<-carrier$d;k<-carrier$k;j<-carrier$j
  u<-qrng::sobol(n,d,randomize="digital.shift",seed=as.integer(seed))
  u<-pmin(pmax(u,.Machine$double.eps/2),1-.Machine$double.eps/2)
  h<-pmin(length(dx),findInterval(u[,1],cm,all.inside=TRUE))
  if(any(cm[h+1L]<=cm[h]))stop("Unresolved profile CDF interval")
  f<-pmin(pmax((u[,1]-cm[h])/(cm[h+1L]-cm[h]),0),1)
  a<-p[h];b<-p[h+1L]
  # Solve (a*t+(b-a)*t^2/2)/( (a+b)/2 )=f stably.
  denom<-a+sqrt(pmax(0,a*a+(b-a)*f*(a+b)))
  t<-ifelse(denom>0,f*(a+b)/denom,0)
  t<-pmin(pmax(t,0),1)
  x<-matrix(0,n,d);x[,j]<-g[h]+dx[h]*t
  Z<-matrix(qnorm(u[,-1,drop=FALSE]),n,ncol=length(k))
  for(i in unique(h)) {
    sel<-which(h==i);a<-index[i];b<-index[i+1L]
    v<-t[sel];R0<-carrier$cholcov[[a]];R1<-carrier$cholcov[[b]]
    x[sel,k]<-sweep(Z[sel,,drop=FALSE]%*%R0,2,carrier$mu[a,],"+")*(1-v)+
               sweep(Z[sel,,drop=FALSE]%*%R1,2,carrier$mu[b,],"+")*v
  }
  list(x=x,w=rep(1/n,n),logZ=max(l)+log(total),
       boundary_ratio=max(p[c(1,length(p))])/max(p),
       max_high_order_change=max(abs(carrier$loggap[index])),
       stationarity=max(carrier$residual[index]),
       nodes=length(index),conditional_dimension=length(k))
}

# A mode-only diagnostic: compare log target along Gaussian conditional
# ridges at fixed standardized offsets. Select directions without using
# external posterior samples or reference errors. Not a tail certificate.
binary_profile_rank <- function(target,mode,Sigma,coords,offsets=c(-4,-2,2,4)) {
  stopifnot(length(coords)>0L,all(coords%in%seq_along(mode)),
            all(is.finite(offsets)))
  base<-target$evaluate(mode)$value
  s<-vapply(coords,function(j) {
    z<-vapply(offsets,function(t)
      target$evaluate(mode+Sigma[,j]/sqrt(Sigma[j,j])*t)$value,numeric(1))
    if(any(!is.finite(z)))return(Inf)
    max(abs(z-base+offsets^2/2))
  },numeric(1))
  data.frame(coordinate=coords,departure=s)[order(s,decreasing=TRUE),,drop=FALSE]
}
