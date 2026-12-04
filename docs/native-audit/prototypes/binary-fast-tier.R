# v57 fast approximation tier, NOT production VB or a new posterior
# reference. Reuse archived raw mode/covariance and independent pilot.
# Positive spherical cubature approximates the Gaussian variational
# objective; fixed covariance and finite rule are explicit restrictions.
bin57_rule <- function(S,rotated=FALSE) {
  d<-nrow(S);R<-chol(S);Q<-diag(d)
  if(rotated) {
    # Deterministic orthogonal cosine basis, independent of references.
    Q<-sqrt(2/d)*cos(pi*outer((seq_len(d)-.5)/d,0:(d-1L)))
    Q[,1]<-1/sqrt(d)
    stopifnot(max(abs(crossprod(Q)-diag(d)))<1e-12)
  }
  a<-sqrt(d)*Q%*%R
  rbind(a,-a)
}
bin57_mean <- function(target,high,mode,S,maxit=6L) {
  d<-length(mode);O<-bin57_rule(S);O2<-bin57_rule(S,TRUE)
  stopifnot(max(abs(crossprod(O)/nrow(O)-S))<1e-10,
            max(abs(crossprod(O2)/nrow(O2)-S))<1e-10)
  ne<-0L;nh<-0L
  evaluate<-function(m,offset=O,t=target,check=FALSE) {
    vals<-vapply(seq_len(nrow(offset)),function(i) {
      if(check)nh<<-nh+1L else ne<<-ne+1L
      a<-t$evaluate(m+offset[i,])
      if(!is.finite(a$value)||any(!is.finite(a$grad)))stop("Invalid cubature state")
      c(a$value,a$grad)
    },numeric(d+1L))
    list(value=mean(vals[1,]),score=rowMeans(vals[-1,,drop=FALSE]))
  }
  m<-as.numeric(mode);a<-evaluate(m);hist<-list()
  for(i in 0:maxit) {
    st<-max(abs(a$score)*sqrt(diag(S)))
    hist[[length(hist)+1L]]<-data.frame(iter=i,objective=a$value,
      stationarity=st,evaluations=ne,step_scale=NA_real_)
    if(st<1e-3||i==maxit)break
    step<-as.numeric(S%*%a$score);slope<-sum(a$score*step)
    if(!is.finite(slope)||slope<=0)break
    accepted<-FALSE
    for(k in 0:8) {
      scale<-2^(-k)
      b<-tryCatch(evaluate(m+scale*step),error=function(e)NULL)
      if(!is.null(b)&&b$value>=a$value+1e-4*scale*slope) {
        m<-m+scale*step;a<-b;accepted<-TRUE
        hist[[length(hist)]]$step_scale<-scale
        break
      }
    }
    if(!accepted)break
  }
  # Same rule refined in likelihood order, and independent rotated
  # cubature rule. Small score of fitted rule alone is not validation.
  h<-evaluate(m,O,high,TRUE);r<-evaluate(m,O2,high,TRUE)
  g<-sqrt(diag(S))
  diag<-data.frame(training_calls=ne,audit_calls=nh,
    stationarity=max(abs(a$score)*g),
    high_stationarity=max(abs(h$score)*g),
    rotated_stationarity=max(abs(r$score)*g),
    likelihood_refinement=abs(a$value-h$value),
    score_refinement=max(abs(a$score-h$score)*g),
    rotated_objective_gap=abs(r$value-h$value),
    rotated_score_gap=max(abs(r$score-h$score)*g),
    mean_shift=max(abs(m-mode)/g))
  list(mean=m,history=do.call(rbind,hist),diagnostics=diag)
}
# Fixed weighted empirical marginal quantile map, using pilot only.
# Positive probability measure, no signed cumulant expansion or
# extrapolation beyond pilot support. This is compression, not a
# full-target correction, and can truncate unobserved tails.
bin57_pilot <- function(pilot,target) {
  X<-as.matrix(pilot$x);w<-as.numeric(pilot$w)
  stopifnot(ncol(X)==13L,nrow(X)==length(w),all(is.finite(X)),
    all(is.finite(w)),all(w>=0),sum(w)>0)
  take<-w>0;X<-X[take,,drop=FALSE];w<-w[take]/sum(w[take])
  m<-colSums(X*w);D<-sweep(X,2,m,"-");S<-crossprod(D*sqrt(w))
  invisible(chol(S));s<-sqrt(diag(S))
  # Weighted mid-CDF ranks, aggregate ties exactly before interpolation.
  # Correlation of Gaussian normal scores is pilot-calibrated copula.
  Z<-matrix(0,nrow(X),ncol(X));maps<-vector("list",ncol(X))
  collapsed<-integer(ncol(X))
  for(j in seq_len(ncol(X))) {
    o<-order(X[,j]);v<-X[o,j];group<-cumsum(c(TRUE,diff(v)!=0))
    mass<-as.numeric(rowsum(matrix(w[o],ncol=1),group,reorder=FALSE))
    vals<-v[!duplicated(group)]
    # Compute both tails separately; avoid subtracting a tiny upper tail
    # from one, and retain matrix shape and finite normal scores.
    lo<-pmax(cumsum(mass)-mass/2,.Machine$double.xmin)
    hi<-pmax(rev(cumsum(rev(mass)))-mass/2,.Machine$double.xmin)
    scores<-ifelse(lo<=.5,qnorm(pmin(lo,.5)),qnorm(pmin(hi,.5),lower.tail=FALSE))
    stopifnot(length(vals)>1L,all(is.finite(scores)),all(diff(scores)>=0))
    Z[o,j]<-scores[group]
    # Exact floating-point ties in scores have indistinguishable CDF
    # knots. Keep their weighted average value and record the count.
    gg<-cumsum(c(TRUE,diff(scores)!=0));collapsed[j]<-length(scores)-max(gg)
    kv<-as.numeric(rowsum(matrix(vals*mass,ncol=1),gg,reorder=FALSE))/
      as.numeric(rowsum(matrix(mass,ncol=1),gg,reorder=FALSE))
    maps[[j]]<-list(z=scores[!duplicated(gg)],x=kv)
    stopifnot(length(kv)>1L,all(diff(kv)>=0))
  }
  G<-sweep(Z,2,colSums(Z*w),"-");C<-stats::cov2cor(crossprod(G*sqrt(w)))
  invisible(chol(C))
  list(X=X,w=w,mean=m,Sigma=S,cor=C,maps=maps,ess=1/sum(w^2),
    skew=colSums(sweep(D,2,s,"/")^3*w),collapsed_knots=collapsed)
}
bin57_samples <- function(mode,S,vm,pilot,n=32768L,seed=57001L) {
  d<-length(mode);stopifnot(d==13L,requireNamespace("qrng",quietly=TRUE))
  U<-qrng::sobol(n,d,randomize="digital.shift",seed=seed)
  U[U<=0]<-.Machine$double.eps/2;U[U>=1]<-1-.Machine$double.eps/2
  stopifnot(identical(dim(U),c(as.integer(n),as.integer(d))))
  Z<-qnorm(U)
  raw<-Z%*%chol(S)
  gaussian<-sweep(raw,2,mode,"+")
  variational<-sweep(raw,2,vm,"+")
  moment<-sweep(Z%*%chol(pilot$Sigma),2,pilot$mean,"+")
  C<-Z%*%chol(pilot$cor)
  skew<-vapply(seq_len(d),function(j) {
    a<-pilot$maps[[j]]
    stats::approx(a$z,a$x,xout=C[,j],rule=2,ties="ordered")$y
  },numeric(n))
  w<-rep(1/n,n)
  list(laplace=list(x=gaussian,w=w),
       vb_mean_cubature=list(x=variational,w=w),
       pilot_gaussian=list(x=moment,w=w),
       pilot_quantile_copula=list(x=skew,w=w),
       pilot_positive=list(x=pilot$X,w=pilot$w))
}
