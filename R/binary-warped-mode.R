# Fit the density in integration coordinates, including the inverse
# Jacobian, rather than transporting the raw-coordinate Laplace Hessian.
# The scientific target is unchanged.
binary_cfa_warped_target <- function(target) {
  factor<-target$factor;p<-length(factor);d<-length(target$start)
  marker<-target$marker;other<-setdiff(seq_len(p),marker)
  it<-p+seq_len(p);warp<-binary_cfa_warp(factor)
  cache<-new.env(parent=emptyenv());cache$z<-NULL
  evaluate<-function(z) {
    z<-as.numeric(z)
    if(identical(z,cache$z)) return(cache$v)
    out<-tryCatch({
      x<-warp$inverse(z)
      a<-x[seq_len(p)];a[marker]<-exp(a[marker])
      s<-sqrt(1+a*a);da<-rep(1,p)
      da[marker]<-a[marker];da[other]<-cosh(z[other])
      raw<-if(is.function(target$evaluate_score))target$evaluate_score(x) else target$evaluate(x)
      g<-raw$grad
      if(!is.finite(raw$value)||any(!is.finite(g)))stop("Invalid raw target")
      # Raw marker coordinate is log(a), other raw coordinates are a.
      g[other]<-g[other]*da[other]
      g[seq_len(p)]<-g[seq_len(p)]+g[it]*z[it]*a*da/s+
                      a*da/(s*s)
      g[other]<-g[other]+tanh(z[other])
      g[it]<-g[it]*s
      v<-raw$value+warp$log_jac_inverse(z)
      if(!is.finite(v)||any(!is.finite(g)))stop("Invalid warped target")
      list(value=v,grad=g)
    },error=function(e)list(value=-Inf,grad=rep(NA_real_,d),
                              error=conditionMessage(e)))
    cache$z<-z;cache$v<-out;out
  }
  list(evaluate=evaluate,warp=warp,start=warp$forward(target$start),
       log_posterior=function(z) evaluate(z)$value,
       log_grad=function(z)evaluate(z)$grad)
}

# Shared experimental mode helper, no Hessian eigenvalue clipping.
binary_checked_mode <- function(target,starts,tol=1e-4,max_iter=1000L) {
  fn<-function(z)-target$evaluate(z)$value
  gr<-function(z)-target$evaluate(z)$grad
  Hfun<-function(z) {
    H<-vapply(seq_along(z),function(j) {
      a<-b<-z;h<-1e-5*max(1,abs(z[j]))
      a[j]<-a[j]+h;b[j]<-b[j]-h
      (gr(a)-gr(b))/(2*h)
    },numeric(length(z)))
    (H+t(H))/2
  }
  fits<-lapply(starts,function(s)tryCatch({
    a<-stats::optim(s,fn,gr,method="BFGS",
                    control=list(maxit=max_iter,reltol=1e-12))
    z<-a$par
    for(it in seq_len(10L)) {
      g<-gr(z)
      if(any(!is.finite(g)))stop("Nonfinite score")
      if(max(abs(g))<=tol)break
      H<-Hfun(z);R<-chol(H)
      direction<- -backsolve(R,forwardsolve(t(R),g))
      slope<-sum(direction*g);old<-fn(z);ok<-FALSE
      for(ls in 0:30) {
        trial<-z+2^(-ls)*direction;v<-fn(trial)
        if(is.finite(v)&&v<=old+1e-4*2^(-ls)*slope) {
          z<-trial;ok<-TRUE;break
        }
      }
      if(!ok)break
    }
    g<-gr(z);H<-Hfun(z)
    if(any(!is.finite(g))||max(abs(g))>tol)stop("Mode stationarity failed")
    R<-chol(H);v<- -fn(z)
    list(mode=z,value=v,gradient=-g,Hessian=H,Sigma=chol2inv(R),
         log_evidence=v+length(z)*log(2*pi)/2-sum(log(diag(R))),
         status="PASS")
  },error=function(e)list(value=-Inf,status="FAIL",message=conditionMessage(e))))
  vals<-vapply(fits,`[[`,numeric(1),"value")
  if(!any(is.finite(vals)))stop("No checked mode: ",paste(vapply(fits,
    function(a)if(is.null(a$message))"" else a$message,character(1)),collapse="; "))
  ans<-fits[[which.max(vals)]];ans$starts<-fits;ans
}

# Fresh warped-mode proposal with two deliberately dispersed scales.
# A second independent pilot is optional; no reference draws are used.
binary_cfa_warped_proposal <- function(y,factor,order=31L,refine_order=61L,
                                      pilot_n=2048L,pilot_reps=4L,seed=1L,
                                      adapt=TRUE) {
  tick<-proc.time()[3]
  fit<-binary_cfa_fit(y,factor,order,refine_order)
  wt<-binary_cfa_warped_target(fit$target)
  m<-binary_checked_mode(wt,list(wt$warp$forward(fit$mode),wt$start))
  d<-length(m$mode)
  initial<-binary_t_mixture(rbind(m$mode,m$mode,m$mode),
    list(4*m$Sigma,m$Sigma,.5*m$Sigma),c(.25,.5,.25))
  mode_seconds<-proc.time()[3]-tick
  if(!adapt)return(list(fit=fit,warped=m,warp=wt$warp,proposal=initial,
    initial=initial,pilot=NULL,mode_seconds=mode_seconds,total_seconds=proc.time()[3]-tick))
  pilot<-binary_joint_rqmc(fit$target$log_posterior,initial,wt$warp,
                            n=pilot_n,reps=pilot_reps,seed=seed)
  z<-t(vapply(seq_len(nrow(pilot$x)),function(i)
    wt$warp$forward(pilot$x[i,]),numeric(d)))
  prop<-binary_refine_t_proposal(z,pilot$w,initial)
  list(fit=fit,warped=m,warp=wt$warp,proposal=prop,initial=initial,pilot=pilot,
       mode_seconds=mode_seconds,total_seconds=proc.time()[3]-tick)
}
