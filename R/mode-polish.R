# Safeguarded Newton polishing for an unconstrained-coordinate objective.
# Do not replace an indefinite Hessian by a clipped one. All rejected
# attempts and final stationarity are explicit diagnostics.
inlavaan_polish_mode <- function(fn, gr, start, tol=1e-5, max_iter=8L) {
  stopifnot(is.function(fn),is.function(gr),length(start)>0L,
    length(tol)==1L,is.finite(tol),tol>0,max_iter>=0L)
  x<-as.numeric(start); value<-fn(x); g<-gr(x)
  norm<-function(v)if(length(v)==length(x)&&all(is.finite(v)))max(abs(v)) else Inf
  initial<-norm(g)
  trace<-data.frame(iteration=0L,value=value,score=initial,step=0)
  status<-"max_iter"
  if(!is.finite(value)||!is.finite(initial))
    return(list(par=x,value=value,gradient=g,converged=FALSE,
                status="invalid_start",trace=trace))
  for(it in seq_len(max_iter)) {
    ng<-norm(g)
    if(ng<=tol){status<-"converged";break}
    H<-tryCatch(fast_jacobian(gr,x),error=function(e)NULL)
    R<-if(is.null(H)||!is.matrix(H)||any(!is.finite(H)))NULL else
      tryCatch(chol((H+t(H))/2),error=function(e)NULL)
    if(is.null(R)){status<-"indefinite_curvature";break}
    direction<- -backsolve(R,forwardsolve(t(R),g))
    slope<-sum(direction*g)
    if(!is.finite(slope)||slope>=0){status<-"non_descent";break}
    accepted<-FALSE
    for(ls in 0:20) {
      step<-2^(-ls);trial<-x+step*direction
      v<-tryCatch(fn(trial),error=function(e)Inf)
      # Allow roundoff in the objective near a stationary point, but
      # require a strictly better finite score in every accepted step.
      slack<-64*.Machine$double.eps*(1+abs(value))
      if(is.finite(v)&&v<=value+1e-4*step*slope+slack) {
        gg<-tryCatch(gr(trial),error=function(e)rep(NA_real_,length(x)))
        if(norm(gg)<ng) {
          x<-trial;value<-v;g<-gg;accepted<-TRUE
          trace<-rbind(trace,data.frame(iteration=it,value=v,score=norm(g),step=step))
          break
        }
      }
    }
    if(!accepted){status<-"line_search_failed";break}
  }
  converged<-norm(g)<=tol
  if(converged)status<-"converged"
  list(par=x,value=value,gradient=g,converged=converged,status=status,trace=trace)
}
