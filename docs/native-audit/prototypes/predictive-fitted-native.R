# Experimental fitted bridge using the accepted native contraction.
# Group-local scientific indices eliminate unused moment derivative
# coordinates. Shared free indices are retained once per group; pull
# each group into the same global unrestricted coordinates before sum.
# This is NOT a native moment/map-jet provider or public scoring API.
predictive_local_group_spec <- function(group,q) {
  m<-group$matrices
  if(!length(m))stop("No LISREL matrices")
  ids<-sort(unique(as.integer(unlist(lapply(m,function(a)a$free_x_idx)))))
  if(!length(ids))stop("Group without active scientific parameters not yet supported")
  if(anyNA(ids)||!all(ids%in%seq_len(q)))
    stop("Invalid group scientific index")
  group$matrices<-lapply(m,function(a) {
    a$free_x_idx<-match(a$free_x_idx,ids)
    a
  })
  list(group=group,ids=ids)
}

predictive_fitted_native_reference <- function(int,theta,
    plan=predictive_row_plan(int),row_hessian=FALSE,
    max_bytes=128*1024^2,check_tol=1e-8,
    contraction=predictive_native_rows_cpp,
    moment_jet=predictive_lisrel_moment_jet,
    map_provider=NULL,pullback_provider=NULL) {
  lm<-int$lavmodel;ss<-int$lavsamplestats;ld<-int$lavdata
  stopifnot(is.numeric(theta),all(is.finite(theta)),
    length(theta)==length(int$theta_star),
    is.logical(row_hessian),length(row_hessian)==1L,!is.na(row_hessian),
    length(max_bytes)==1L,is.finite(max_bytes),max_bytes>0,
    length(check_tol)==1L,is.finite(check_tol),check_tol>0,
    is.function(contraction),is.function(moment_jet),
    is.null(map_provider)||is.function(map_provider),
    is.null(pullback_provider)||is.function(pullback_provider),
    is.null(map_provider)==is.null(pullback_provider))
  if(!native_lisrel_backend_supported_components(lm,ss,ld)||ld@nlevels!=1L)
    stop("Native reference bridge requires supported single-level LISREL")
  if(isTRUE(ss@missing.flag)&&any(lengths(plan$fixed)>0L))
    stop("Fixed-x FIML derivative target not yet supported")
  q<-length(theta);n<-nrow(plan$units)
  if(8*(3*as.double(n)*q+3*as.double(q)^2+
        if(row_hessian) 3*as.double(n)*q^2 else 0)>max_bytes)
    stop("Fitted native output exceeds memory budget")
  gcp<-length(attr(int$partable,"gcp_blocks"))>0L
  map<-if(!is.null(map_provider))map_provider(theta,int$partable,max_bytes) else
    if(gcp)predictive_gcp_map_jet(theta,int$partable,max_bytes) else
      predictive_ordinary_map_jet(theta,int$partable,max_bytes)
  x<-as.numeric(map$x)
  lx<-lavaan::lav_model_set_parameters(lm,x)
  if(!scientific_lavmodel_support(lx))stop("Invalid scientific covariance support")
  backend<-native_lisrel_backend_extract_components(lx,ss,ld)
  if(length(x)!=length(backend$x_free_start)||
    max(abs(x-backend$x_free_start)/(1+abs(x)))>check_tol)
    stop("Scientific free-index roundtrip mismatch")
  imp<-lavaan::lav_model_implied(lx)
  active<-vector("list",length(plan$Y))
  out<-lapply(seq_along(plan$Y),function(g) {
    loc<-predictive_local_group_spec(backend$groups[[g]],q)
    ids<-loc$ids;active[[g]]<<-ids
    Y<-plan$Y[[g]];p<-ncol(Y)
    jet<-moment_jet(loc$group,x[ids],max_bytes)
    mu<-if(plan$centred||is.null(imp$mean[[g]]))rep(0,p) else as.numeric(imp$mean[[g]])
    gap<-max(abs(jet$Sigma-imp$cov[[g]])/(1+abs(imp$cov[[g]])),
             abs(jet$mu-mu)/(1+abs(mu)))
    if(!is.finite(gap)||gap>check_tol)stop("Local LISREL moments do not match lavaan")
    # Explicitly normalize pattern indices to the native contract.
    pats<-lapply(plan$patterns[[g]],function(a)list(rows=as.integer(a$rows),cols=as.integer(a$cols)))
    a<-do.call(contraction,c(list(Y=Y,patterns=pats,row_hessian=row_hessian,
                                max_bytes=max_bytes),jet))
    k<-plan$fixed[[g]]
    if(length(k)) {
      mx<-if(plan$centred)rep(0,length(k)) else as.numeric(ss@mean.x[[g]])
      a$loglik<-a$loglik-predictive_fixed_x_constant(Y,jet,k,mx,ss@cov.x[[g]])
    }
    a$group_hessian<-if(row_hessian)list(a$hessian) else NULL
    a$hessian<-NULL
    if(!is.null(pullback_provider))pullback_provider(a,map,ids,max_bytes) else
      predictive_pullback_derivatives(a,list(J=map$J[ids,,drop=FALSE],
                                            H=map$H[ids,,,drop=FALSE]))
  })
  ll<-unlist(lapply(out,function(a)a$loglik),use.names=FALSE)
  target<-model_loglik_dispatch(x,lm,ss,ld,int$lavoptions,int$lavcache,
                                native_backend=int$native_backend)
  gap<-abs(sum(ll)-target)
  if(!is.finite(target)||target<=-1e40||!is.finite(gap)||
     gap>check_tol*(1+abs(target)))stop("Native reference likelihood does not match fitted target")
  score<-do.call(rbind,lapply(out,function(a)a$score))
  list(loglik=ll,score=score,score_sum=colSums(score),
       hessian_sum=Reduce("+",lapply(out,function(a)a$hessian_sum)),
       group_hessian=if(row_hessian)lapply(out,function(a)a$group_hessian[[1]]) else NULL,
       units=plan$units,target=target,gap=gap,
       coordinates=if(gcp)"packed legacy GCP unrestricted theta" else
         "packed ordinary unrestricted theta",scope=plan$scope,
       active_by_group=active)
}
