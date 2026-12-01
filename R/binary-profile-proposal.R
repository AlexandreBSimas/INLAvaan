# Deterministic tail exploration in warped coordinates. Conditional modes
# at fixed offsets are proposal centers only, not posterior mode estimates.
# Use pilot contribution concentration, never reference draws, to select
# signed loading coordinates. Retain the original defensive component.
binary_profile_proposal <- function(target,mode,Sigma,base,coords,
                                    offsets=c(-3,3),mass=.3,max_iter=100L) {
  d<-length(mode);coords<-unique(as.integer(coords));stopifnot(length(coords)>0L,
    all(coords>=1L & coords<=d),all(is.finite(offsets)),all(offsets!=0),
    length(offsets)>0L,mass>0,mass<1,identical(dim(Sigma),c(d,d)))
  invisible(chol(Sigma))
  p<-binary_t_mixture(base$centers,base$covs,base$weights,base$df)
  stopifnot(ncol(p$centers)==d,length(p$weights)>=2L)
  # Keep the defensive component's weight exactly, reduce the other weights.
  stopifnot(mass<1-p$weights[1])
  rows<-list();centers<-list();covs<-list()
  for(j in coords) for(k in offsets) {
    fixed<-mode[j]+k*sqrt(Sigma[j,j])
    rest<-setdiff(seq_len(d),j)
    s<-mode+Sigma[,j]/Sigma[j,j]*(fixed-mode[j])
    full<-function(v){x<-s;x[rest]<-v;x[j]<-fixed;x}
    fit<-tryCatch({
      o<-stats::optim(s[rest],function(v)-target$evaluate(full(v))$value,
        function(v)-target$evaluate(full(v))$grad[rest],method="BFGS",
        control=list(maxit=max_iter,reltol=1e-10))
      x<-full(o$par);v<-target$evaluate(x)
      r<-max(abs(v$grad[rest]))
      if(!is.finite(v$value)||!is.finite(r)||r>1e-3)stop("Conditional score gate")
      list(center=x,score=r,value=v$value,status="PASS")
    },error=function(e)list(status="FAIL",message=conditionMessage(e)))
    rows[[length(rows)+1L]]<-list(coordinate=j,offset=k,result=fit)
    if(fit$status=="PASS"){
      centers[[length(centers)+1L]]<-fit$center
      # Same full scale, not a degenerate conditional covariance. No claim
      # of local curvature accuracy; this is a positive defensive proposal.
      covs[[length(covs)+1L]]<-Sigma
    }
  }
  if(!length(centers)){p$profiles<-rows;return(p)}
  prob<-p$weights;prob[-1]<-prob[-1]*(1-prob[1]-mass)/(1-prob[1])
  ans<-binary_t_mixture(rbind(p$centers,do.call(rbind,centers)),c(p$covs,covs),
      c(prob,rep(mass/length(centers),length(centers))),p$df)
  ans$profiles<-rows;ans
}
