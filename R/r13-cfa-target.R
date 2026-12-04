# R13 bounded measurement-target proof and scientific map.
# This is NOT a native fitting implementation. It describes a subset of
# upstream R's model and evaluates an independent observed-subvector check.
r13_cfa_descriptor <- function(pt,lm,ld,ss,opts,cov_as_cor,unsupported,
                               require_normalizer=TRUE) {
  if(!identical(lm@estimator,"ML")||!isTRUE(lm@meanstructure)||
     !identical(opts$fixed.x,FALSE)||isTRUE(lm@conditional.x)||
     ld@ngroups!=1L||ld@nlevels!=1L||has_sampling_weights(ld)||
     length(attr(pt,"centring"))||has_random_slopes(lm)||isTRUE(cov_as_cor)||
     !all(pt$op%in%c("=~","~~","~1"))||isTRUE(opts$std.lv)||
     isTRUE(opts$std.ov)||isTRUE(lm@correlation)||isTRUE(lm@composites)||
     isTRUE(lm@group.w.free)||length(attr(pt,"gcp_blocks")))
    unsupported("requires a marker-identified single-group simple continuous CFA with explicit zero means")
  X<-ld@X[[1L]];vars<-ld@ov.names[[1L]]
  if(!is.matrix(X)||!nrow(X)||ncol(X)!=length(vars)||
     any(is.infinite(X)|is.nan(X))||anyDuplicated(vars)||
     any(colSums(!is.na(X))==0L)||
     (!is.null(colnames(X))&&!identical(colnames(X),vars))||
     (!is.null(ld@ov$type)&&any(ld@ov$type!="numeric")))
    unsupported("requires observed numeric indicator data")
  le<-which(pt$op=="=~");lv<-unique(pt$lhs[le]);q<-length(lv);p<-length(vars)
  vi<-which(pt$op=="~~"&pt$lhs==pt$rhs);co<-which(pt$op=="~~"&pt$lhs!=pt$rhs)
  mi<-which(pt$op=="~1");fr<-which(pt$free>0L);m<-length(fr)
  if(q<1L||q>2L||length(le)!=p||!setequal(pt$rhs[le],vars)||
     any(lv%in%vars)||any(table(pt$lhs[le])<3L)||
     length(vi)!=p+q||!setequal(pt$lhs[vi],c(vars,lv))||
     !all(vars%in%pt$lhs[mi])||anyDuplicated(pt$lhs[mi])||
     !all(pt$lhs[mi]%in%c(vars,lv))||any(pt$free[mi]>0L)||
     anyDuplicated(pt$free[fr])||!identical(as.integer(pt$free[fr]),seq_len(m))||
     anyDuplicated(pt$names[fr])||
     (isTRUE(lm@ceq.simple.only)&&
      !isTRUE(all.equal(unname(lm@ceq.simple.K),diag(m),tolerance=0))))
    unsupported("unsupported measurement identification, equality packing, or parameter IDs")
  fixed<-function(i)vapply(i,function(j)pt$ginv[[j]](pt$parstart[j]),numeric(1))
  markers<-le[!duplicated(pt$lhs[le])]
  if(any(pt$free[markers]>0L)||any(fixed(markers)!=1)||
     any(pt$free[setdiff(le,markers)]<=0L)||any(pt$free[vi]<=0L)||
     any(!is.finite(fixed(mi))|fixed(mi)!=0))
    unsupported("first loading must be fixed one, other loadings and variances free, means fixed zero")
  latent_co<-co[pt$lhs[co]%in%lv&pt$rhs[co]%in%lv]
  other_co<-setdiff(co,latent_co)
  if(length(latent_co)!=q*(q-1L)/2L||any(pt$free[latent_co]<=0L)||
     any(pt$free[other_co]>0L)||any(!is.finite(fixed(other_co))|fixed(other_co)!=0)||
     !setequal(fr,c(setdiff(le,markers),vi,latent_co)))
    unsupported("only independent residuals and a single freely correlated factor pair")
  # Upstream likelihood uses covariance on scientific x, not prior coordinate.
  if(!all(pt$mat[latent_co]=="psi_cov")||
     !all(vapply(pt$ginv[latent_co],identical,logical(1),tanh))||
     !all(vapply(pt$ginv[vi],identical,logical(1),exp))||
     !all(vapply(pt$ginv[setdiff(le,markers)],identical,logical(1),identity)))
    unsupported("unsupported scientific coordinate transforms")
  cache<-prepare_priors_for_optim(pt)
  mass<-0
  if(require_normalizer) {
    if(length(cache$free_id)!=m||!setequal(cache$free_id,seq_len(m))||
       !is.null(cache$tether)||any(!is.finite(cache$p1)|!is.finite(cache$p2)|cache$p2<=0))
      unsupported("complete independent proper priors required")
    rows<-fr[match(cache$free_id,pt$free[fr])]
    isload<-rows%in%le;isvar<-rows%in%vi;isrho<-rows%in%latent_co
    resid<-rows%in%vi[pt$lhs[vi]%in%vars]
    if(any(cache$trans_type[isload]!=0L|cache$prior_type[isload]!=1L)||
       any(cache$trans_type[isvar]!=1L|!cache$prior_type[isvar]%in%c(1L,2L))||
       any(cache$prior_type==2L&cache$p1<=0)||
       any(!cache$power[isvar]%in%c(1,.5,-1))||
       any(cache$prior_type[resid]!=2L|cache$power[resid]!=-1)||
       any(cache$trans_type[isrho]!=2L|cache$prior_type[isrho]!=3L|
           cache$p1[isrho]<=0))
      unsupported("proper normal loadings, gamma precision residual priors, proper latent variance priors and beta factor correlation required")
    # This conservative residual prior gate proves finite likelihood integral:
    # det(Sigma_oo)>=product residual variances, so each observed likelihood
    # bounded by a product of precision^(n_observed/2). All such moments
    # under a proper gamma precision prior exist. No posterior accuracy claim.
    if(any(isrho)) {
      a<-cache$p1[isrho];b<-cache$p2[isrho]
      # Stable mass of transformed Beta on [eps/2,1-eps/2].
      tail<-stats::pbeta(5e-7,a,b)+stats::pbeta(1-5e-7,a,b,lower.tail=FALSE)
      if(!is.finite(tail)||tail>=1)unsupported("unresolved correlation prior mass")
      mass<-log1p(-tail)+log(2)-0.69314718
      if(!is.finite(mass))unsupported("unresolved correlation prior normalizer")
    }
  }
  moments<-function(x) {
    if(length(x)!=length(fr)||any(!is.finite(x)))
      cli_abort("Invalid scientific CFA parameter vector.",class="inlavaan_target_numerical_error")
    val<-pt$parstart
    val[fr]<-x
    # x is already mapped to covariance/variance/identity coordinates.
    val[-fr]<-fixed(setdiff(seq_along(val),fr))
    A<-matrix(0,p,q,dimnames=list(vars,lv))
    A[cbind(match(pt$rhs[le],vars),match(pt$lhs[le],lv))]<-val[le]
    vv<-val[vi[match(vars,pt$lhs[vi])]]
    fv<-val[vi[match(lv,pt$lhs[vi])]]
    P<-diag(fv,q,q)
    if(q==2L)P[1,2]<-P[2,1]<-val[latent_co]
    if(any(!is.finite(c(A,vv,P)))||any(vv<=0)||any(fv<=0)||
       (q==2L&&abs(P[1,2])>=sqrt(fv[1])*sqrt(fv[2])))
      cli_abort("Unresolved scientific CFA covariance.",class="inlavaan_target_numerical_error")
    C<-A%*%P%*%t(A)+diag(vv,p,p)
    if(any(!is.finite(C)))cli_abort("Nonfinite CFA implied covariance.",class="inlavaan_target_numerical_error")
    list(A=A,P=P,v=vv,C=C,val=val)
  }
  observed_ll<-function(x) {
    S<-moments(x)$C
    ans<-0
    for(i in seq_len(nrow(X))) {
      o<-which(!is.na(X[i,]))
      if(!length(o))next
      L<-chol(S[o,o,drop=FALSE])
      z<-forwardsolve(t(L),X[i,o])
      ans<-ans-.5*(length(o)*log(2*pi)+2*sum(log(diag(L)))+sum(z^2))
    }
    ans
  }
  list(cache=cache,names=pt$names[fr],moments=moments,residual_ll=observed_ll,
       scope="simple marker-identified observed-subvector Gaussian CFA",
       likelihood="full joint, fixed zero means, observed-subvector Gaussian",
       prior="proper independent priors; exact upstream epsilon-shrunken beta mass",
       log_prior_mass=mass,free=fr,loadings=le,variances=vi,latent_cov=latent_co,
       vars=vars,lv=lv)
}

# Joint scientific draws -> std.all quantities. Fixed marker loadings vary
# after standardisation; latent variances become point masses and are listed,
# never smoothed as if continuous. This helper deliberately refuses general
# SEM, defined rows, composites, constraints and nonzero means.
r13_cfa_standardized <- function(int,draws) {
  bad<-function(reason)cli_abort("{reason}",class="inlavaan_comparison_unsupported")
  pr<-fit_target_provenance(int)
  if(is.null(pr)||is.null(pr$lavoptions))bad("Standardisation requires recorded model options.")
  pt<-int$partable
  d<-r13_cfa_descriptor(pt,int$lavmodel,int$lavdata,int$lavsamplestats,
    pr$lavoptions,int$cov_as_cor,bad,require_normalizer=FALSE)
  if(!is.matrix(draws)||!setequal(colnames(draws),d$names)||
     anyDuplicated(colnames(draws))||any(!is.finite(draws)))bad("Invalid scientific draw mapping.")
  rows<-c(d$loadings,d$variances[pt$lhs[d$variances]%in%d$vars],d$latent_cov)
  nm<-pt$names[rows]
  if(anyDuplicated(nm))bad("Ambiguous standardised parameter names.")
  out<-matrix(NA_real_,nrow(draws),length(rows),dimnames=list(NULL,nm))
  for(i in seq_len(nrow(draws))) {
    z<-d$moments(draws[i,d$names]);sd<-sqrt(diag(z$C));fsd<-sqrt(diag(z$P))
    load<-z$A[cbind(match(pt$rhs[d$loadings],d$vars),match(pt$lhs[d$loadings],d$lv))]
    load<-load*fsd[match(pt$lhs[d$loadings],d$lv)]/sd[match(pt$rhs[d$loadings],d$vars)]
    v<-z$v/diag(z$C)
    vv<-v[match(pt$lhs[d$variances[pt$lhs[d$variances]%in%d$vars]],d$vars)]
    rho<-if(length(d$latent_cov))z$P[1,2]/prod(fsd) else numeric()
    out[i,]<-c(load,vv,rho)
  }
  if(any(!is.finite(out)))bad("Nonfinite standardised posterior draw.")
  attr(out,"constant_parameters")<-stats::setNames(rep(1,length(d$lv)),
    pt$names[d$variances[pt$lhs[d$variances]%in%d$lv]])
  out
}
