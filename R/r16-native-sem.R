# Private development bridge for sem_v1 local Gaussian Laplace.
# No automatic dispatch. One literal U prior per packed owner.
r16_sem_unsupported <- function(reason)
  cli_abort("{reason}",class="inlavaan_sem_native_unsupported")

# A pure translator for explicitly verified resolved model metadata. The
# caller must establish the likelihood scope and exact provenance first.
r16_sem_translate <- function(pt,map,cache,X,ov,meanstructure) {
  bad<-r16_sem_unsupported
  if(!is.matrix(X)||!is.numeric(X)||nrow(X)<1L||nrow(X)>100000L||
     ncol(X)!=length(ov)||length(ov)<1L||length(ov)>16L||
     anyDuplicated(ov)||any(is.infinite(X)|is.nan(X))||
     (!is.null(colnames(X))&&!identical(colnames(X),ov))||
     any(colSums(!is.na(X))==0L)||length(map$other_rows)||length(map$comp)||
     length(map$centring)||!is.null(cache$tether)||
     !is.logical(meanstructure)||length(meanstructure)!=1L||is.na(meanstructure))
    bad("SEM data, transformations, or prior scope not supported")
  fr<-map$free_rows;pk<-map$packed_rows;k<-length(pk)
  if(k<1L||k>64L||length(fr)>64L||!identical(as.integer(pt$free[pk]),seq_len(k))||
     anyDuplicated(pt$names[pk])||anyNA(pt$names[pk])||!all(nzchar(pt$names[pk]))||
     any(!grepl("^[ -~]{1,128}$",pt$names[pk]))||
     !setequal(cache$free_id,seq_len(k))||length(cache$free_id)!=k)
    bad("SEM packed owner identity invalid")
  lv<-unique(pt$lhs[pt$op=="=~"]);q<-length(lv);p<-length(ov)
  if(q>8L||any(lv%in%ov)||anyDuplicated(c(lv,ov)))bad("unsupported latent order")
  # Preserve input order; no silent permutation. Only recursive order supported.
  rows<-vector("list",length(pt$free))
  kinds<-rep(NA_integer_,length(rows))
  fixed<-function(j){
    v<-pt$parstart[j]
    if(j%in%map$exp_rows)exp(v) else if(j%in%map$tanh_rows)tanh(v) else v
  }
  index<-function(x,v){z<-match(x,v)-1L;if(is.na(z))bad("unknown variable in slot");z}
  for(j in seq_along(rows)){
    l<-pt$lhs[j];h<-pt$rhs[j];op<-pt$op[j];id<-as.integer(pt$free[j])-1L
    a<-b<-0L
    if(op=="=~"){
      kind<-0L;a<-index(h,ov);b<-index(l,lv)
    }else if(op=="~"){
      if(l%in%lv&&h%in%lv){kind<-1L;a<-index(l,lv);b<-index(h,lv)}
      else if(q==0L&&l%in%ov&&h%in%ov){kind<-8L;a<-index(l,ov);b<-index(h,ov)}
      else bad("mixed or nonrecursive structural regression unsupported")
      if(b>=a)bad("structural variable order is not recursive")
    }else if(op=="~~"){
      vars<-if(l%in%lv&&h%in%lv)lv else if(l%in%ov&&h%in%ov)ov else bad("cross-space covariance unsupported")
      latent<-identical(vars,lv)
      if(l==h){kind<-if(latent)3L else 2L;a<-index(l,vars)}
      else{
        kind<-if(latent)5L else 4L;ij<-sort(c(index(l,vars),index(h,vars)),decreasing=TRUE);a<-ij[1L];b<-ij[2L]
        # U covariance equality uses the OWNER variance scale; native equality
        # of physical rho would instead use each slot's scale.
        if(id>=0L&&sum(pt$free==id+1L)>1L)bad("shared covariance/rho owner unsupported")
        if(id<0L&&fixed(j)!=0)bad("nonzero fixed covariance representation unsupported")
      }
    }else if(op=="~1"){
      if(!meanstructure){
        if(id>=0L||fixed(j)!=0)bad("nonzero or free intercept with integrated means")
        next
      }
      kind<-if(l%in%lv)7L else 6L;a<-index(l,if(kind==7L)lv else ov)
    }else bad("derived, nonlinear, composite, or other unsupported parameter row")
    kinds[j]<-kind
    if(id>=0L){
      trans<-if(kind%in%c(2L,3L))1L else if(kind%in%c(4L,5L))2L else 0L
      if((trans==1L)!=(j%in%map$exp_rows)||(trans==2L)!=(j%in%map$tanh_rows))
        bad("raw coordinate transform mismatch")
    }
    val<-if(id<0L)fixed(j) else 0
    if(!is.finite(val)||(id<0L&&kind%in%c(2L,3L)&&val<=0))bad("unsupported fixed slot value")
    rows[[j]]<-c(kind,a,b,id,val)
  }
  slots<-do.call(rbind,rows)
  if(nrow(slots)>512L||anyDuplicated(as.data.frame(slots[,1:3,drop=FALSE]))||
     any(is.na(kinds[fr]))||any(kinds[fr]!=kinds[pk][pt$free[fr]]))
    bad("duplicate slots or unequal owner kinds")
  ix<-match(seq_len(k),cache$free_id);type<-cache$prior_type[ix];tr<-cache$trans_type[ix]
  kind<-kinds[pk];power<-cache$power[ix];a<-cache$p1[ix];b<-cache$p2[ix]
  variance<-kind%in%c(2L,3L);rho<-kind%in%c(4L,5L);signed<-!(variance|rho)
  if(any(!is.finite(c(a,b)))||any(b<=0)||any(variance&(tr!=1L|!type%in%c(1L,2L)))||
     any(rho&(tr!=2L|type!=3L|a<=0))||any(signed&(tr!=0L|type!=1L))||
     any(variance&!power%in%c(1,.5,-1))||any(variance&type==2L&a<=0))
    bad("unsupported or invalid SEM prior")
  prior<-ifelse(signed,0L,ifelse(rho,3L,ifelse(type==2L,1L,2L)))
  power[!variance]<-0
  owners<-cbind(kind,prior,a,b,power);storage.mode(owners)<-"double";storage.mode(slots)<-"double"
  mask<-!is.na(X)
  if(!meanstructure&&any(rowSums(mask)!=0L&rowSums(mask)!=p))bad("integrated means with missing pattern unsupported")
  if(length(unique(apply(mask[rowSums(mask)>0L,,drop=FALSE],1,paste0,collapse="")))>256L)
    bad("too many missing patterns")
  storage.mode(mask)<-"integer";X[mask==0L]<-0;storage.mode(X)<-"double"
  list(X=X,mask=mask,owners=owners,slots=slots,names=pt$names[pk],
    ids=seq_len(k),q=as.integer(q),mean_mode=as.integer(!meanstructure),ov=ov,lv=lv,
    owner_rows=pk,expanded_rows=fr,free_ids=as.integer(pt$free[fr]),measure="literal_U",
    source_commit="152d5e398a10c34584bcffdb390b905c2759493c")
}

r16_sem_native_descriptor <- function(int){
  bad<-r16_sem_unsupported
  pr<-fit_target_provenance(int);pt<-int$partable;lm<-int$lavmodel;ld<-int$lavdata
  if(is.null(pr)||!identical(pr$schema,1L)||!isTRUE(pr$add_priors)||
     !identical(pr$engine_commit,unname(engine_lock()[["commit"]]))||
     !identical(pr$lavaan_version,as.character(utils::packageVersion("lavaan"))))
    bad("requires exact fit-time provenance; old U fit requires separate verified source descriptor")
  opts<-pr$lavoptions
  if(!identical(lm@estimator,"ML")||ld@ngroups!=1L||ld@nlevels!=1L||
     !identical(opts$fixed.x,FALSE)||isTRUE(lm@conditional.x)||isTRUE(opts$std.ov)||
     has_sampling_weights(ld)||has_random_slopes(lm)||isTRUE(int$cov_as_cor)||
     isTRUE(lm@correlation)||isTRUE(lm@composites)||isTRUE(lm@group.w.free)||
     length(attr(pt,"gcp_blocks"))||length(attr(pt,"centring"))||
     (!is.null(ld@ov$type)&&any(ld@ov$type!="numeric")))
    bad("only bounded recursive single-level full-joint continuous Gaussian SEM supported; fixed-x and centring refused")
  map<-pars_to_x_map(pt)
  k<-length(map$packed_rows)
  K<-matrix(0,length(map$free_rows),k);K[cbind(seq_len(nrow(K)),pt$free[map$free_rows])]<-1
  if(isTRUE(lm@ceq.simple.only)){
    if(!isTRUE(all.equal(unname(lm@ceq.simple.K),K,tolerance=0)))bad("unsupported equality packing")
  }else if(nrow(K)!=ncol(K)||!identical(K,diag(k)))bad("unsupported equality map")
  d<-r16_sem_translate(pt,map,prepare_priors_for_optim(pt),ld@X[[1L]],ld@ov.names[[1L]],isTRUE(lm@meanstructure))
  d$K<-K;d$provenance<-pr;d
}

r16_sem_probe <- function(d,theta,fit=FALSE,budget=2000L){
  if(!is.numeric(theta)||length(theta)!=length(d$ids)||any(!is.finite(theta))||
     (!is.null(names(theta))&&!identical(names(theta),d$names))||
     !is.logical(fit)||length(fit)!=1L||is.na(fit)||!is.numeric(budget)||
     length(budget)!=1L||!is.finite(budget)||budget!=floor(budget)||budget<1||budget>2000||
     !identical(d$measure,"literal_U"))r16_sem_unsupported("invalid SEM controls or parameter order")
  z<-.Call(ivc_snapshot_sem,d$X,d$mask,d$owners,d$names,d$slots,as.numeric(theta),
    d$q,d$mean_mode,fit,as.integer(budget))
  z$scope<-"experimental local Gaussian Laplace; not complete inference"
  z$source_commit<-d$source_commit;z$measure<-"literal_U"
  z$normalized_evidence_certified<-FALSE;z$posterior_accuracy_certified<-FALSE
  if(z$status!=0L)return(z)
  if(!fit){names(z$score)<-d$names;return(z)}
  names(z$mode)<-d$names;dimnames(z$cov)<-dimnames(z$H)<-list(d$names,d$names)
  dimnames(z$summary)<-list(d$names,c("mean","sd","median","q025","q975"))
  names(z$info)<-c("algorithm","measure","mean_mode","calls","log_joint","laplace_log_integral","stationarity")
  # Individual exp/tanh marginals, NOT scientific covariance/derived summaries.
  z$physical_summary<-z$summary;z$summary<-NULL
  z
}
r16_sem_matched_probe <- function(object,fit=FALSE,budget=2000L){
  int<-get_inlavaan_internal(object);d<-r16_sem_native_descriptor(int);pt<-int$partable
  lm<-int$lavmodel;ss<-int$lavsamplestats;ld<-int$lavdata;map<-pars_to_x_map(pt)
  cache<-prepare_priors_for_optim(pt);fm<-fiml_setup(lm,ss,ld);ml<-multilevel_setup(lm,ss,ld,int$lavcache)
  evaluate<-function(t){
    u<-as.numeric(d$K%*%t);x<-pars_to_x(u,pt,map)
    ll<-inlav_model_loglik(x,lm,ss,ld,d$provenance$lavoptions,int$lavcache,fiml=fm,multilevel=ml)
    lp<-prior_logdens_vectorized(t,cache)
    g<-inlav_model_grad(x,lm,ss,ld,int$lavcache,fiml=fm,multilevel=ml)
    score<-drop(crossprod(d$K,pars_chain_rule(g,u,x,pt,map)))+prior_grad_vectorized(t,cache)
    if(any(!is.finite(c(ll,lp,score)))||ll<=-1e39||lp<=-1e39)r16_sem_unsupported("R fixed-point evaluator failed")
    list(ll=ll,lp=lp,score=score,scientific=as.numeric(x))
  }
  theta<-as.numeric(int$theta_star_novbc);delta<-.025*sqrt(diag(int$Omega))*rep(c(1,-1),length.out=length(theta))
  pts<-list(mode=theta,plus=theta+delta,minus=theta-delta,start=pt$parstart[d$owner_rows])
  native<-NULL
  if(fit){native<-r16_sem_probe(d,pts$start,TRUE,budget);if(native$status==0L)pts$native_mode<-unname(native$mode)}
  comparisons<-lapply(names(pts),function(n){
    t<-pts[[n]];r<-evaluate(t);z<-r16_sem_probe(d,t,FALSE,budget)
    if(z$status!=0L)return(data.frame(point=n,status=z$status,ll_gap=NA_real_,prior_gap=NA_real_,scaled_score_gap=NA_real_))
    data.frame(point=n,status=0L,ll_gap=abs(z$loglik-r$ll),prior_gap=abs(z$logprior-r$lp),
      scaled_score_gap=max(abs(z$score-r$score)/pmax(1,abs(r$score))))
  })
  if(!is.null(native)&&native$status==0L){
    native$scientific_mode<-setNames(as.numeric(pars_to_x(as.numeric(d$K%*%native$mode),pt,map)),d$names)
    native$R_mode_gap<-max(abs(native$mode-theta))
    native$R_laplace_gap<-native$info[["laplace_log_integral"]]-int$engine$logml_laplace
  }
  list(descriptor=d,fixed_points=do.call(rbind,comparisons),native=native,
    scope="fixed points and descriptive nonconjugate local Gaussian fit only")
}
