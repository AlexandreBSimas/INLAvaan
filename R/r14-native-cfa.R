# Development-only bounded CFA comparison using a source-pinned public ABI.
# The ordinary upstream optimizer and posterior pipeline are untouched.
# R13 descriptor proves a conservative normalized prior scope. Do not
# substitute physical-rho beta for the literal U epsilon-beta target.
r14_cfa_native_descriptor <- function(int) {
  bad<-function(reason)cli_abort("{reason}",class="inlavaan_cfa_native_unsupported")
  pr<-fit_target_provenance(int)
  if(is.null(pr)||!identical(pr$schema,1L)||!isTRUE(pr$add_priors)||
     !identical(pr$engine_commit,unname(engine_lock()[["commit"]]))||
     !identical(pr$lavaan_version,as.character(utils::packageVersion("lavaan"))))
    bad("requires exact fit-time prior and engine provenance")
  pt<-int$partable
  d<-r13_cfa_descriptor(pt,int$lavmodel,int$lavdata,int$lavsamplestats,
    pr$lavoptions,int$cov_as_cor,bad)
  X<-int$lavdata@X[[1L]]
  p<-length(d$vars);q<-length(d$lv)
  if(p>16L||nrow(X)>100000L)bad("CFA size exceeds public native ABI")
  le<-d$loadings[match(d$vars,pt$rhs[d$loadings])]
  group<-match(pt$lhs[le],d$lv)-1L
  marker<-!duplicated(group)
  if(any(pt$free[le[marker]]!=0L)||any(pt$free[le[!marker]]<=0L))
    bad("native marker must be first observed indicator in each factor; no silent reordering")
  var<-d$variances[match(c(d$vars,d$lv),pt$lhs[d$variances])]
  rows<-c(le[!marker],var,d$latent_cov)
  ids<-as.integer(pt$free[rows])
  if(!setequal(ids,seq_along(d$names))||anyDuplicated(ids))bad("CFA ID mapping mismatch")
  cache<-d$cache;ix<-match(ids,cache$free_id)
  a<-cache$p1[ix];b<-cache$p2[ix];power<-cache$power[ix]
  fam<-integer(length(rows))
  loading<-rows%in%le;variance<-rows%in%var;rho<-rows%in%d$latent_cov
  fam[loading]<-1L;power[loading]<-0
  fam[variance]<-ifelse(cache$prior_type[ix][variance]==2L,2L,3L)
  if(any(rho)){
    if(any(a[rho]!=1|b[rho]!=1))bad("general epsilon-beta prior unavailable in CORE; physical beta not substituted")
    fam[rho]<-5L;power[rho]<-0
  }
  prior<-cbind(as.numeric(fam),a,b,power);storage.mode(prior)<-"double"
  mask<-!is.na(X);storage.mode(mask)<-"integer";X[!mask]<-0;storage.mode(X)<-"double"
  if(length(unique(apply(mask[rowSums(mask)>0L,,drop=FALSE],1,paste0,collapse="")))>256L)bad("too many nonempty missing patterns")
  expected_meta<-cbind(kind=as.integer(c(rep(1L,sum(!marker)),rep(2L,p),rep(3L,q),if(q==2L)4L)),
    index=as.integer(c(which(!marker)-1L,seq_len(p)-1L,seq_len(q)-1L,if(q==2L)0L)),
    transform=as.integer(c(rep(0L,sum(!marker)),rep(1L,p+q),if(q==2L)2L)))
  list(X=X,mask=mask,group=as.integer(group),prior=prior,ids=ids,
       names=d$names[ids],mass=d$log_prior_mass,desc=d,provenance=pr,metadata=expected_meta)
}

# Returns the normalized CORE joint plus explicit literal-U offset.
# Scientific correlation summary is NOT the covariance summary in R;
# scientific covariance must be computed jointly through pars_to_x.
r14_cfa_native_probe <- function(int,theta,fit=FALSE,budget=2000L) {
  d<-r14_cfa_native_descriptor(int)
  if(!is.numeric(theta)||length(theta)!=length(d$ids)||any(!is.finite(theta))||
     !is.logical(fit)||length(fit)!=1L||is.na(fit)||
     !is.numeric(budget)||length(budget)!=1L||!is.finite(budget)||budget!=floor(budget)||budget<1||budget>2000)
    cli_abort("Invalid CFA probe controls.",class="inlavaan_cfa_native_unsupported")
  z<-.Call(ivc_snapshot_cfa,d$X,d$mask,d$group,d$prior,d$ids,
    as.numeric(theta[d$ids]),fit,as.integer(budget))
  if(z$status!=0L)return(list(status=z$status,scope="experimental native CFA",committed=FALSE))
  ans<-list(status=0L,scope="experimental native CFA",committed=TRUE,
    source_commit="aced9f997beeafa6861b45993b60390d6c3e5266",
    normalized_log_joint=z$log_joint,literal_U_log_joint=z$log_joint+d$mass,
    literal_U_offset=d$mass,ids=d$ids,names=d$names)
  back<-order(d$ids)
  if(!fit){ans$score<-setNames(z$score[back],d$desc$names);return(ans)}
  if(!identical(z$ids,d$ids)||!identical(unname(z$metadata),unname(d$metadata))||z$info[1]!=1||z$info[2]!=2||
     abs(z$info[8]-d$mass)>1e-12)
    cli_abort("CFA result identity/normalization mismatch.",class="inlavaan_cfa_native_error")
  ans$mode<-setNames(z$mode[back],d$desc$names)
  ans$H<-z$H[back,back,drop=FALSE];ans$cov<-z$cov[back,back,drop=FALSE]
  dimnames(ans$H)<-dimnames(ans$cov)<-list(d$desc$names,d$desc$names)
  ans$normalized_laplace<-z$info[5];ans$literal_U_laplace<-z$info[5]+d$mass
  ans$info<-setNames(z$info,c("version","algorithm","patterns","evaluations","laplace","raw_score","stationarity","offset"))
  ans$physical_summary<-z$summary[back,,drop=FALSE]
  dimnames(ans$physical_summary)<-list(d$desc$names,c("median","q025","q975"))
  ans$metadata<-z$metadata[back,,drop=FALSE]
  ans$scientific_mode<-setNames(as.numeric(pars_to_x(ans$mode,int$partable,pars_to_x_map(int$partable))),d$desc$names)
  ans$scientific_means_sd_available<-FALSE
  ans$posterior_accuracy_certified<-FALSE
  ans
}

r14_cfa_matched_compare <- function(object,budget=2000L) {
  int<-get_inlavaan_internal(object)
  d<-r14_cfa_native_descriptor(int);pt<-int$partable;lm<-int$lavmodel
  ss<-int$lavsamplestats;ld<-int$lavdata
  map<-pars_to_x_map(pt);cache<-d$desc$cache
  fm<-fiml_setup(lm,ss,ld);ml<-multilevel_setup(lm,ss,ld,int$lavcache)
  evaluate<-function(theta){
    x<-pars_to_x(theta,pt,map)
    ll<-inlav_model_loglik(x,lm,ss,ld,d$provenance$lavoptions,int$lavcache,fiml=fm,multilevel=ml)
    prior<-prior_logdens_vectorized(theta,cache)
    g<-inlav_model_grad(x,lm,ss,ld,int$lavcache,fiml=fm,multilevel=ml)
    score<-pars_chain_rule(g,theta,x,pt,map)+prior_grad_vectorized(theta,cache)
    row_ll<-d$desc$residual_ll(x)
    if(any(!is.finite(c(ll,prior,score,row_ll)))||ll<=-1e39||prior<=-1e39)
      cli_abort("Unresolved R CFA evaluator.",class="inlavaan_cfa_native_error")
    list(joint=ll+prior,score=score,ll=ll,row_ll=row_ll)
  }
  theta<-int$theta_star_novbc
  start<-as.numeric(pt$parstart[d$desc$free])
  points<-list(R_mode=theta,plus=theta+.05*rep(c(1,-1),length.out=length(theta)),
    minus=theta-.05*rep(c(1,-1),length.out=length(theta)),start=start)
  native<-r14_cfa_native_probe(int,start,fit=TRUE,budget=budget)
  if(native$status==0L)points$native_mode<-unname(native$mode)
  rows<-lapply(names(points),function(nm){
    t<-points[[nm]];r<-evaluate(t);z<-r14_cfa_native_probe(int,t)
    if(z$status!=0L)return(data.frame(point=nm,status=z$status,log_joint_gap=NA_real_,score_gap=NA_real_,row_ll_gap=abs(r$ll-r$row_ll)))
    data.frame(point=nm,status=0L,log_joint_gap=abs(z$literal_U_log_joint-r$joint),
      score_gap=max(abs(z$score-r$score)/pmax(1,abs(r$score))),row_ll_gap=abs(r$ll-r$row_ll))
  })
  # Preserve separate raw working-coordinate comparisons. Nonconjugate mode
  # or evidence agreement is descriptive, not an exact posterior gate.
  fit_comparison<-if(native$status==0L)list(
    mode_gap=max(abs(native$mode-theta)),
    covariance_gap=max(abs(native$cov-int$Omega)),
    literal_U_laplace_gap=native$literal_U_laplace-int$engine$logml_laplace,
    R_score_at_R_mode=max(abs(evaluate(theta)$score)),
    R_score_at_native_mode=max(abs(evaluate(unname(native$mode))$score))) else NULL
  # Independent R analytic-score finite differences at the native mode;
  # this checks numerical curvature and local Laplace implementation, not posterior accuracy.
  oracle<-NULL
  if(native$status==0L){
    x<-unname(native$mode);k<-length(x)
    hessian<-function(scale)vapply(seq_len(k),function(j){
      e<-numeric(k);e[j]<-scale*1e-4*max(1,abs(x[j]))
      -(evaluate(x+e)$score-evaluate(x-e)$score)/(2*e[j])
    },numeric(k))
    H1<-hessian(1);H2<-hessian(.5);H<-(4*H2-H1)/3;H<-(H+t(H))/2
    L<-chol(H);r<-evaluate(x)
    ref<-r$joint-d$mass+.5*k*log(2*pi)-sum(log(diag(L)))
    oracle<-list(negative_hessian=H,normalized_laplace=ref,
      scaled_curvature_gap=max(abs(native$H-H)/pmax(1,abs(H))),
      log_evidence_gap=abs(native$normalized_laplace-ref),
      literal_offset_gap=abs(native$literal_U_laplace-native$normalized_laplace-d$mass),
      row_likelihood_gap=abs(r$ll-r$row_ll))
  }
  list(oracle=oracle,fit_comparison=fit_comparison,fixed_points=do.call(rbind,rows),native=native,R_mode=theta,R_cov=int$Omega,
    R_raw_laplace=int$engine$logml_laplace,scope="matched bounded CFA target; fit comparisons descriptive until validated",
    R_optimizer=int$opt,R_engine=int$engine$diagnostics)
}
