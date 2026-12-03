# v54: train defensive Student proposals from already evaluated v53
# joint nodes. No reference draws or reference errors in training.
# Weighted EM maximizes a pilot cross-entropy objective, not a guarantee
# of finite importance variance or accurate unseen tail moments.
bin54_train <- function(a,b,old,target,warp) {
  A<-bin53_pool(a);B<-bin53_pool(b)
  stopifnot(a$method=="joint",b$method=="joint",a$nodes==8192L,b$nodes==32768L,
    ncol(A$x)==13L,ncol(B$x)==13L)
  # Equal weight per original evaluation in the unnormalized measure;
  # each rule's internally normalized weights carry its evidence mass.
  logmass<-log(c(a$nodes,b$nodes))+c(a$logZ,b$logZ)
  alpha<-exp(logmass-bin50_lse(logmass))
  X<-rbind(A$x,B$x);w<-c(alpha[1]*A$w,alpha[2]*B$w);w<-w/sum(w)
  Z<-t(vapply(seq_len(nrow(X)),function(i)warp$forward(X[i,]),numeric(ncol(X))))
  V<-bin53_science(X,target);mu<-colSums(V*w)
  D<-sweep(V,2,mu,"-");sd<-sqrt(colSums(D^2*w))
  stopifnot(all(is.finite(Z)),all(is.finite(sd)),all(sd>0))
  T<-sweep(D,2,sd,"/")
  # Remove exact duplicate raw/scientific estimands (signed loadings,
  # thresholds), then balance ALL remaining directions, not the most
  # reference-discrepant direction. Include mean and variance influence.
  keep<-!duplicated(as.data.frame(t(V)))
  U<-T[,keep,drop=FALSE]
  envelope<-sqrt(1+rowMeans(U^2)+rowMeans((U^2-1)^2))
  stopifnot(all(is.finite(envelope)),all(envelope>=1))
  wM<-w*envelope;wM<-wM/sum(wM)
  p<-binary_t_mixture(old$centers,old$covs,old$weights,old$df)
  # Same four components and exactly unchanged first defensive component.
  # Floor and shrinkage act only on proposal geometry.
  posterior<-binary_refine_t_proposal(Z,w,p,max_iter=30L,eigen_floor=1e-4)
  moment<-binary_refine_t_proposal(Z,wM,p,max_iter=30L,eigen_floor=1e-4)
  check<-function(q,v) {
    stopifnot(length(q$weights)==length(p$weights),
      isTRUE(all.equal(q$weights[1],p$weights[1],tolerance=1e-14)),
      identical(q$centers[1,],p$centers[1,]),
      identical(q$covs[[1]],p$covs[[1]]),
      all(diff(q$training$objective)>=-1e-10))
    gain<-sum(v*(q$logq_batch(Z)-p$logq_batch(Z)))
    stopifnot(is.finite(gain),gain>=-1e-8)
    gain
  }
  props<-list(posterior=posterior,moment=moment)
  diag<-data.frame(method=names(props),training_ess=c(1/sum(w^2),1/sum(wM^2)),
    training_gain=c(check(posterior,w),check(moment,wM)),
    iterations=c(posterior$training$iterations,moment$training$iterations),
    status=c(posterior$training$status,moment$training$status),
    max_envelope=max(envelope),defensive_mass=p$weights[1],
    unique_estimands=sum(keep),pilot_nodes=nrow(X))
  # Independent shifts are the final evaluation; this is only a training
  # diagnostic. Preserve concentration and training provenance.
  F<-T^2
  coord<-data.frame(coordinate=colnames(V),
    second_ess=1/colSums((F*w)^2))
  # Correct the latter calculation explicitly by column normalization.
  Q<-F*wM;Q<-sweep(Q,2,colSums(Q),"/")
  coord$envelope_second_ess<-1/colSums(Q^2)
  list(proposals=props,diagnostics=diag,coordinates=coord,
    source_nodes=c(a$nodes,b$nodes),source_logZ=c(a$logZ,b$logZ))
}
