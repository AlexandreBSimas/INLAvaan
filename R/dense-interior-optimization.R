# An auxiliary optimization chart, not a new posterior measure.
# Dense GCP is used only to keep correlation blocks interior while
# optimizing the ORIGINAL ordinary-tanh-coordinate log joint. Its
# Jacobian enters the score pullback, not the objective. A stationary
# point in the chart alone is insufficient near a singular boundary.
dense_interior_optimization_chart <- function(pt, m) {
  if(length(attr(pt,"gcp_blocks"))||"level" %in% names(pt))return(NULL)
  blocks<-gcp_blocks_from_pt(pt)
  tied<-pt$free[pt$free>0L&duplicated(pt$free)]
  blocks<-Filter(function(b) {
    ids<-pt$free[b$pt_cor_idx]
    isTRUE(b$is_dense)&&length(ids)>0L&&all(ids>=1L&ids<=m)&&
      !any(ids%in%tied)&&!anyDuplicated(ids)
  },blocks)
  if(!length(blocks))return(NULL)
  ids<-unlist(lapply(blocks,function(b)pt$free[b$pt_cor_idx]))
  if(anyDuplicated(ids))stop("Overlapping auxiliary correlation blocks")
  encode<-function(theta) {
    stopifnot(length(theta)==m,all(is.finite(theta)))
    z<-theta
    for(b in blocks) {
      f<-pt$free[b$pt_cor_idx]
      C<-diag(b$p);C[b$iLtheta]<-tanh(theta[f])
      C<-C+t(C)-diag(b$p)
      # If the original start is outside the chart, use identity for
      # this block as an initialization only. Never project a fitted law.
      L<-tryCatch(t(chol(chol2inv(chol(C)))),error=function(e)NULL)
      z[f]<-if(is.null(L))rep(0,length(f)) else
        sweep(L,1,b$d0/diag(L),"*")[b$iLtheta]
    }
    z
  }
  decode<-function(z,want_jac=TRUE) {
    stopifnot(length(z)==m,all(is.finite(z)))
    t<-z;J<-vector("list",length(blocks))
    for(i in seq_along(blocks)) {
      b<-blocks[[i]];f<-pt$free[b$pt_cor_idx]
      a<-if(want_jac)gcp_with_jac_dense(z[f],b$p,b$d0) else
        list(C=gcp_to_corr(z[f],b$p,b$iLtheta,b$d0))
      rho<-a$C[b$iLtheta]
      if(any(!is.finite(rho))||any(abs(rho)>=1))stop("Unresolved chart boundary")
      t[f]<-atanh(rho)
      if(want_jac)J[[i]]<-sweep(a$J,1,1-rho*rho,"/")
    }
    list(theta=t,J=J)
  }
  pullback<-function(gradient,decoded) {
    stopifnot(length(gradient)==m)
    g<-gradient
    for(i in seq_along(blocks)) {
      f<-pt$free[blocks[[i]]$pt_cor_idx]
      g[f]<-as.numeric(crossprod(decoded$J[[i]],gradient[f]))
    }
    g
  }
  list(encode=encode,decode=decode,pullback=pullback,blocks=blocks,ids=ids)
}

# Try a small bounded number of auxiliary-chart starts. Re-evaluate
# every candidate on the original target, retain actual raw score and
# distinguish genuine raw-coordinate stationarity from chart convergence.
inlavaan_interior_retry <- function(fn,gr,pt,starts,tol=1e-5,maxit=400L) {
  stopifnot(length(starts)>0L)
  chart<-dense_interior_optimization_chart(pt,length(starts[[1L]]))
  if(is.null(chart))return(list(status="no_supported_dense_chart",attempts=list()))
  attempt<-function(s) {
    fail<-function(msg)list(status="FAIL",message=msg,value=Inf)
    tryCatch({
      z0<-chart$encode(s)
      ev<-function(z,jac=FALSE) {
        a<-tryCatch(chart$decode(z,jac),error=function(e)NULL)
        if(is.null(a))return(list(value=Inf))
        v<-fn(a$theta)
        if(!is.finite(v)||v>=1e40)return(list(value=Inf))
        if(!jac)return(list(value=v,theta=a$theta))
        g<-gr(a$theta)
        if(any(!is.finite(g)))return(list(value=Inf))
        list(value=v,theta=a$theta,gradient=g,
             chart_gradient=chart$pullback(g,a))
      }
      a0<-ev(z0,TRUE)
      if(!is.finite(a0$value))return(fail("No feasible initial state"))
      # optim accepts a finite objective sentinel at rejected trials.
      # Never accept a final sentinel or its artificial zero score.
      o<-stats::optim(z0,function(z) {
        a<-ev(z);if(is.finite(a$value))a$value else 1e40
      },function(z) {
        a<-ev(z,TRUE);if(is.finite(a$value))a$chart_gradient else rep(0,length(z))
      },method="BFGS",control=list(maxit=maxit,reltol=1e-13))
      a<-ev(o$par,TRUE)
      if(!is.finite(a$value)||a$value>a0$value+1e-8)return(fail("Invalid/worse final state"))
      # Raw-coordinate Newton polishing is safe only in the interior.
      polish<-tryCatch(inlavaan_polish_mode(fn,gr,a$theta,tol=tol),
                       error=function(e)NULL)
      if(!is.null(polish)&&is.finite(polish$value)&&polish$value<=a$value+1e-8&&
           all(is.finite(polish$gradient))&&
           max(abs(polish$gradient))<max(abs(a$gradient))) {
        a$theta<-polish$par;a$value<-polish$value;a$gradient<-polish$gradient
      }
      raw_score<-max(abs(a$gradient))
      list(status=if(raw_score<=tol)"STATIONARY" else "NONSTATIONARY",
           par=a$theta,value=a$value,gradient=a$gradient,raw_score=raw_score,
           chart_score=max(abs(a$chart_gradient)),optim_code=o$convergence,
           polish=polish,counts=o$counts)
    },error=function(e)fail(conditionMessage(e)))
  }
  aa<-lapply(starts,attempt)
  valid<-which(vapply(aa,function(a)is.finite(a$value),logical(1)))
  if(!length(valid))return(list(status="no_feasible_retry",attempts=aa))
  stat<-valid[vapply(aa[valid],function(a)a$status=="STATIONARY",logical(1))]
  eligible<-if(length(stat))stat else valid
  best<-aa[[eligible[which.min(vapply(aa[eligible],`[[`,numeric(1),"value"))]]]
  best$attempts<-aa;best
}
