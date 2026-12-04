# Strict descriptor shared by native adapter and target utilities.
r11_path_descriptor <- function(pt,lm,ld,ss,opts,cov_as_cor,unsupported) {
  if (!identical(lm@estimator,"ML") || !isTRUE(lm@meanstructure) ||
      isTRUE(lm@conditional.x) || !identical(opts$fixed.x,FALSE) ||
      ld@ngroups != 1L || ld@nlevels != 1L ||
      isTRUE(ss@missing.flag) || has_sampling_weights(ld) ||
      length(attr(pt,"centring")) || has_random_slopes(lm) ||
      !all(pt$op %in% c("~","~~","~1")) ||
      isTRUE(cov_as_cor))
    unsupported("only complete single-group recursive observed Gaussian paths with explicit means and joint likelihood")
  X <- ld@X[[1L]]
  vars <- ld@ov.names[[1L]]
  if (!is.matrix(X) || ncol(X)!=length(vars) || any(!is.finite(X)) ||
      (!is.null(colnames(X)) && !identical(colnames(X),vars)) ||
      anyDuplicated(vars) || length(vars)<2L ||
      (!is.null(ld@ov$type) && any(ld@ov$type != "numeric")))
    unsupported("complete observed rows required")
  ed <- which(pt$op=="~")
  free <- which(pt$free>0L)
  vi <- which(pt$op=="~~" & pt$lhs==pt$rhs)
  co <- which(pt$op=="~~" & pt$lhs!=pt$rhs)
  mi <- which(pt$op=="~1")
  if (!length(ed) || !setequal(ed,free) || anyDuplicated(pt$free[free]) ||
      !identical(as.integer(pt$free[free]),seq_along(free)) ||
      !all(pt$lhs[ed] %in% vars & pt$rhs[ed] %in% vars) ||
      anyDuplicated(paste(pt$lhs[ed],pt$rhs[ed],sep="\r")) ||
      length(vi)!=length(vars) || !setequal(pt$lhs[vi],vars) ||
      length(mi)!=length(vars) || !setequal(pt$lhs[mi],vars))
    unsupported("only free directed coefficients, one fixed variance and intercept per observed variable")
  fixed <- function(i) vapply(i,function(j) pt$ginv[[j]](pt$parstart[j]),numeric(1))
  variances <- fixed(vi)
  if (any(!is.finite(variances)|variances<=0) ||
      any(!is.finite(fixed(mi))|fixed(mi)!=0) ||
      any(!is.finite(fixed(co))|fixed(co)!=0))
    unsupported("known positive independent disturbances and fixed zero intercepts required")
  # A DAG is necessary for the residual-product likelihood to normalize.
  left <- vars
  while(length(left)) {
    roots <- setdiff(left,pt$lhs[ed][pt$lhs[ed] %in% left & pt$rhs[ed] %in% left])
    if(!length(roots)) unsupported("cycle in directed graph")
    left <- setdiff(left,roots)
  }
  cache <- prepare_priors_for_optim(pt)
  if (isTRUE(lm@ceq.simple.only) &&
      !isTRUE(all.equal(unname(lm@ceq.simple.K),diag(length(free)),tolerance=0)))
    unsupported("nonidentity equality packing")
  if (length(cache$free_id)!=length(free) ||
      !setequal(cache$free_id,pt$free[free]) ||
      any(cache$trans_type!=0L | cache$prior_type!=1L) ||
      any(!is.finite(cache$p1)|!is.finite(cache$p2)|cache$p2<=0) ||
      !is.null(cache$tether) ||
      !all(vapply(pt$ginv[free],identical,logical(1),identity)))
    unsupported("each free coefficient must have an independent normalized Gaussian identity-scale prior")
  order <- match(pt$free[free],cache$free_id)
  list(X=X,vars=vars,variance=variances[match(vars,pt$lhs[vi])],
       parent=match(pt$rhs[free],vars)-1L,child=match(pt$lhs[free],vars)-1L,
       prior_mean=cache$p1[order],prior_sd=cache$p2[order],
       names=pt$names[free],cache=cache)
}


# R11 bounded restoration of historical public utilities.
# This is deliberately a narrow proof of normalized target support, not a
# normalizer for arbitrary SEM covariance priors.
r11_normalized_path <- function(object, fn) {
  int <- if (inherits(object,"inlavaan_internal")) object else get_inlavaan_internal(object)
  int <- check_fit_layout(int, fn)
  pr <- fit_target_provenance(int)
  unsupported <- function(reason) cli_abort(
    "{fn}(): {reason}", class="inlavaan_target_unsupported")
  if (is.null(pr) || !identical(pr$schema, 1L) || !isTRUE(pr$add_priors))
    unsupported("requires recorded fit-time prior and likelihood provenance; refit with priors")
  if (!identical(pr$engine_commit, unname(engine_lock()[["commit"]])) ||
      !identical(pr$lavaan_version, as.character(utils::packageVersion("lavaan"))))
    unsupported("recorded engine or lavaan version differs; refit required")
  pt <- int$partable; lm <- int$lavmodel; ld <- int$lavdata
  opts <- pr$lavoptions
  narrow <- tryCatch(r11_path_descriptor(pt,lm,ld,int$lavsamplestats,opts,
    int$cov_as_cor,unsupported),inlavaan_target_unsupported=function(e)e)
  if(inherits(narrow,"inlavaan_target_unsupported")) {
    desc <- tryCatch(r12_normalized_dag_descriptor(pt,lm,ld,int$lavsamplestats,opts,
      int$cov_as_cor,unsupported),inlavaan_target_unsupported=function(e)e)
    if(inherits(desc,"inlavaan_target_unsupported"))
      desc<-r13_cfa_descriptor(pt,lm,ld,int$lavsamplestats,opts,int$cov_as_cor,unsupported)
  } else {
    desc <- narrow
    desc$scope <- "normalized complete observed Gaussian DAG"
    desc$prior <- "independent normal on coefficients"
  }
  cache <- desc$cache
  # Re-use precisely the fit's R evaluator, including its original ML options.
  # No historical joint_lp closure or NORTA carrier is stored or assumed.
  map <- pars_to_x_map(pt)
  fiml <- fiml_setup(lm,int$lavsamplestats,ld)
  ml <- multilevel_setup(lm,int$lavsamplestats,ld,NULL)
  lp <- function(theta) {
    x <- pars_to_x(theta,pt,map)
    ll <- inlav_model_loglik(x,lm,int$lavsamplestats,ld,opts,NULL,
      fiml=fiml,multilevel=ml)
    if (!is.finite(ll) || ll == -1e40)
      cli_abort("Numerically unresolved normalized path likelihood.",
        class="inlavaan_target_numerical_error")
    pl <- prior_logdens_vectorized(theta,cache)
    if (!is.finite(pl) || pl == -1e40)
      cli_abort("Numerically unresolved prior density.",class="inlavaan_target_numerical_error")
    val <- ll+pl
    if (!is.finite(val)) cli_abort("Nonfinite target log joint.",
      class="inlavaan_target_numerical_error")
    val
  }
  mode <- int$theta_star_novbc
  if (length(mode)!=length(desc$names) || any(!is.finite(mode)) ||
      length(int$engine$lp_max)!=1L || !is.finite(int$engine$lp_max) ||
      abs(lp(mode)-int$engine$lp_max)>1e-8*max(1,abs(int$engine$lp_max)))
    unsupported("reconstructed fit-time target does not agree with saved mode log joint")
  if(!is.null(desc$residual_ll)) {
    step<-0.05*rep(c(1,-1),length.out=length(mode))
    for(q in list(mode,mode+step,mode-step)) {
      expected<-desc$residual_ll(pars_to_x(q,pt,map))+prior_logdens_vectorized(q,cache)
      if(!is.finite(expected)||abs(lp(q)-expected)>1e-8*max(1,abs(expected)))
        unsupported("independent likelihood target check failed")
    }
  }
  list(int=int,lp=lp,map=map,names=desc$names,
    provenance=list(schema=1L,scope=desc$scope,
      likelihood=desc$likelihood %||% if(is.null(desc$residual_ll)) "full joint, fixed zero means" else "full joint, explicit intercepts",prior=desc$prior,
      support_mass=exp(desc$log_prior_mass %||% 0),log_prior_mass=desc$log_prior_mass %||% 0,
      mass_convention="integrated raw prior kernel, including source constants; not necessarily a probability",
      engine=int$engine$commit))
}

#' Diagnose normalization of the scientific evidence
#' @export
scientific_evidence <- function(object, n = 8192L, reps = 8L, seed = 620L,
                                log_tol = 0.02, confidence = 0.99) {
  stopifnot(length(n)==1L,is.finite(n),n>=64,log2(n)==floor(log2(n)),
    length(reps)==1L,is.finite(reps),reps>=4,reps==floor(reps),
    length(seed)==1L,is.finite(seed),seed>=0,seed==floor(seed),
    length(log_tol)==1L,is.finite(log_tol),log_tol>0,
    length(confidence)==1L,is.finite(confidence),confidence>0,confidence<1)
  z <- r11_normalized_path(object,"scientific_evidence")
  raw <- z$int$mloglik
  if (length(raw)!=1L || !is.finite(raw)) cli_abort("Nonfinite evidence approximation.")
  mass<-z$provenance$log_prior_mass
  list(status="PASS_NORMALIZER_EXACT",raw_log_joint_integral_approx=raw,
    log_prior_mass_estimate=mass,log_prior_mass_iid_ci=rep(mass,2L),log_prior_mass_mcse=0,
    log_evidence_approx=raw-mass,candidate_log_evidence_approx=raw-mass,
    normalizer_gates=c(exact=0),log_tol=log_tol,confidence=confidence,
    low=NULL,high=NULL,iid=NULL,scope=z$provenance$scope,
    target_provenance=z$provenance,posterior_integral_accuracy_certified=FALSE)
}

#' Sample the recorded fit target by random-walk Metropolis
#' @export
mcmc_from_inlavaan <- function(fit, n_samples = 2000L, burnin = 1000L,
                               thin = 1L, seed = NULL, verbose = TRUE) {
  whole <- function(x,min) length(x)==1L && is.finite(x) &&
    x>=min && x==floor(x) && x<=.Machine$integer.max
  if (!whole(n_samples,2) || !whole(burnin,0) || !whole(thin,1) ||
      (!is.null(seed) && !whole(seed,0))) cli_abort("Invalid MCMC controls.")
  total <- as.double(burnin)+as.double(n_samples)*thin
  if(total>.Machine$integer.max) cli_abort("MCMC iteration limit exceeded.")
  z <- r11_normalized_path(fit,"mcmc_from_inlavaan")
  m <- length(z$names)
  if(as.double(n_samples)*m>1e7) cli_abort("MCMC draw storage limit exceeded.")
  # Preserve global RNG state for explicitly seeded calls.
  if (!is.null(seed)) {
    had <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    if(had) old <- get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    on.exit(if(had) assign(".Random.seed",old,envir=.GlobalEnv) else
      if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))
        rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
    set.seed(seed)
  }
  theta <- z$int$theta_star_novbc
  L <- t(chol(z$int$Omega))
  lp <- z$lp(theta)
  scale <- 2.38/sqrt(m)
  out <- matrix(NA_real_,n_samples,m,dimnames=list(NULL,z$names))
  nacc <- postacc <- blockacc <- j <- 0L
  for(i in seq_len(total)) {
    prop <- theta+scale*drop(L%*%stats::rnorm(m))
    lprop <- z$lp(prop)
    if(log(stats::runif(1L))<lprop-lp) {
      theta<-prop;lp<-lprop;nacc<-nacc+1L
      if(i<=burnin) blockacc<-blockacc+1L else postacc<-postacc+1L
    }
    if(i<=burnin && i%%100L==0L) {
      scale<-max(1e-8,min(20,scale*exp(.5*(blockacc/100-.234))))
      blockacc<-0L
    }
    if(i>burnin && (i-burnin)%%thin==0L) {
      j<-j+1L;out[j,]<-theta
    }
  }
  stopifnot(j==n_samples,all(is.finite(out)))
  # Map all retained working-coordinate draws through the exact fit map;
  # refuse rather than drop bad draws, including covariance coordinates.
  mapped<-vapply(seq_len(n_samples),function(i)
    as.numeric(pars_to_x(out[i,],z$int$partable,z$map)),numeric(m))
  draws<-t(matrix(mapped,nrow=m,ncol=n_samples))
  colnames(draws)<-z$names
  if(any(!is.finite(draws))) cli_abort("Nonfinite mapped MCMC draw.",class="inlavaan_target_numerical_error")
  # Conservative initial-positive-pair autocorrelation ESS diagnostic.
  ess<-vapply(seq_len(m),function(j) {
    x<-draws[,j]
    if(stats::sd(x)==0) return(NA_real_)
    ac<-as.numeric(stats::acf(x,lag.max=min(length(x)-1L,1000L),plot=FALSE)$acf)
    if(length(ac)<3L) return(NA_real_)
    k<-floor(length(ac)/2);pairs<-ac[seq.int(1L,2L*k,by=2L)]+ac[seq.int(2L,2L*k,by=2L)]
    first<-which(pairs<=0);if(length(first)) pairs<-head(pairs,first[1L]-1L)
    if(!length(pairs)) return(NA_real_)
    min(length(x),length(x)/max(1,2*sum(cummin(pairs))-1))
  },numeric(1))
  names(ess)<-z$names
  mcse<-apply(draws,2L,stats::sd)/sqrt(ess)
  if(isTRUE(verbose)) message(sprintf("Post-burn-in acceptance %.1f%% (one chain; convergence not certified).",
    100*postacc/(total-burnin)))
  structure(list(draws=draws,theta=out,acceptance_rate=nacc/total,
    postburn_acceptance_rate=postacc/(total-burnin),n_samples=n_samples,
    burnin=burnin,thin=thin,seed=seed,ess=ess,mcse=mcse,
    target_provenance=z$provenance,independent_implementation=FALSE,
    convergence_certified=FALSE),class="inlavaan_mcmc")
}

# Complete observed Gaussian DAG with free intercepts and/or disturbance
# variances. Independent positive disturbances ensure PD for every DAG
# coefficient; all supported prior densities normalize on the working scale.
r12_normalized_dag_descriptor <- function(pt,lm,ld,ss,opts,cov_as_cor,unsupported) {
  if(!identical(lm@estimator,"ML")||!isTRUE(lm@meanstructure)||
     isTRUE(lm@conditional.x)||!identical(opts$fixed.x,FALSE)||
     ld@ngroups!=1L||ld@nlevels!=1L||isTRUE(ss@missing.flag)||
     has_sampling_weights(ld)||length(attr(pt,"centring"))||
     has_random_slopes(lm)||!all(pt$op%in%c("~","~~","~1"))||isTRUE(cov_as_cor))
    unsupported("requires complete observed Gaussian DAG and full joint likelihood with explicit means")
  X<-ld@X[[1L]];vars<-ld@ov.names[[1L]]
  if(!is.matrix(X)||ncol(X)!=length(vars)||any(!is.finite(X))||
     (!is.null(colnames(X))&&!identical(colnames(X),vars))||
     anyDuplicated(vars)||length(vars)<2L||
     (!is.null(ld@ov$type)&&any(ld@ov$type!="numeric")))
    unsupported("complete numeric observed data required")
  ed<-which(pt$op=="~");vi<-which(pt$op=="~~"&pt$lhs==pt$rhs)
  co<-which(pt$op=="~~"&pt$lhs!=pt$rhs);mi<-which(pt$op=="~1")
  free<-which(pt$free>0L);m<-length(free)
  if(!length(ed)||!m||!all(ed%in%free)||!all(free%in%c(ed,vi,mi))||
     anyDuplicated(pt$free[free])||!identical(as.integer(pt$free[free]),seq_len(m))||
     !all(pt$lhs[ed]%in%vars&pt$rhs[ed]%in%vars)||
     anyDuplicated(paste(pt$lhs[ed],pt$rhs[ed],sep="\r"))||
     length(vi)!=length(vars)||!setequal(pt$lhs[vi],vars)||
     length(mi)!=length(vars)||!setequal(pt$lhs[mi],vars)||
     !all(pt$lhs[co]%in%vars&pt$rhs[co]%in%vars)||
     (isTRUE(lm@ceq.simple.only)&&
      !isTRUE(all.equal(unname(lm@ceq.simple.K),diag(m),tolerance=0))))
    unsupported("requires independent free IDs, free paths, no covariance parameters or constraints")
  fixed<-function(i)vapply(i,function(j)pt$ginv[[j]](pt$parstart[j]),numeric(1))
  fv<-setdiff(vi,free);fm<-setdiff(mi,free)
  if(any(!is.finite(fixed(fv))|fixed(fv)<=0)||any(!is.finite(fixed(fm)))||
     any(!is.finite(fixed(co))|fixed(co)!=0))
    unsupported("fixed variances positive, fixed covariances zero")
  left<-vars
  while(length(left)){
    roots<-setdiff(left,pt$lhs[ed][pt$lhs[ed]%in%left&pt$rhs[ed]%in%left])
    if(!length(roots))unsupported("cycle in directed graph")
    left<-setdiff(left,roots)
  }
  cache<-prepare_priors_for_optim(pt)
  if(length(cache$free_id)!=m||!setequal(cache$free_id,seq_len(m))||
     !is.null(cache$tether)||any(!is.finite(cache$p1)|!is.finite(cache$p2)|cache$p2<=0))
    unsupported("complete independent proper priors required")
  rows<-free[match(cache$free_id,pt$free[free])];isvar<-rows%in%vi
  if(any(cache$trans_type[!isvar]!=0L|cache$prior_type[!isvar]!=1L)||
     any(cache$trans_type[isvar]!=1L|!cache$prior_type[isvar]%in%c(1L,2L))||
     any(cache$prior_type==2L&cache$p1<=0)||
     any(!cache$power[isvar]%in%c(-1,.5,1))||
     !all(vapply(pt$ginv[rows[!isvar]],identical,logical(1),identity))||
     !all(vapply(pt$ginv[rows[isvar]],identical,logical(1),exp)))
    unsupported("requires normal identity priors and normalized gamma or positive-truncated normal variance-scale priors")
  # With unknown variance, require residual SSE bounded strictly away from
  # zero even under unrestricted intercept and coefficient least squares.
  # This conservative guard proves bounded likelihood and proper posterior
  # for proper priors; nearly exact fits are refused, not regularized.
  for(j in intersect(vi,free)) {
    v<-pt$lhs[j];pa<-pt$rhs[ed[pt$lhs[ed]==v]]
    D<-cbind(1,X[,match(pa,vars),drop=FALSE]);y<-X[,match(v,vars)]
    Q<-qr(D)
    if(Q$rank<ncol(D)||nrow(D)<=ncol(D))
      unsupported("free variance requires a full-rank overdetermined residual design")
    sse<-sum(qr.resid(Q,y)^2)
    if(!is.finite(sse)||sse<=1e-12*max(1,sum(y^2)))
      unsupported("free variance has unresolved positive residual SSE")
  }
  residual_ll<-function(x){
    getrow<-function(i){
      v<-fixed(i);j<-which(pt$free[i]>0L)
      if(length(j))v[j]<-x[pt$free[i[j]]]
      v
    }
    means<-getrow(mi)[match(vars,pt$lhs[mi])]
    variance<-getrow(vi)[match(vars,pt$lhs[vi])]
    E<-sweep(X,2L,means,"-")
    for(j in ed)E[,match(pt$lhs[j],vars)]<-
      E[,match(pt$lhs[j],vars)]-x[pt$free[j]]*X[,match(pt$rhs[j],vars)]
    sum(stats::dnorm(as.numeric(E),0,rep(sqrt(variance),each=nrow(X)),log=TRUE))
  }
  list(cache=cache,names=pt$names[free],residual_ll=residual_ll,
       scope="normalized complete observed Gaussian DAG with independent positive disturbances",
       prior="independent normal paths/intercepts and normalized variance-scale priors")
}
