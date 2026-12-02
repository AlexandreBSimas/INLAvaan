# Diagnostic normalizer for the EXISTING restricted prior kernel.
# No change to the fitted target, reported evidence, or prior sampling API.
#
# On a GCP graph the edge-correlation coordinates uniquely identify the
# max-logdet positive-definite correlation completion (inverse zeros at
# nonedges). The completion's precision has a unique lower Cholesky factor
# after diagonal congruence sets the prescribed positive Cholesky diagonal.
# Consequently the square edge Jacobian converts the GCP prior into a
# product density on completable edge correlations. Any scientifically PD
# installed correlation matrix is itself a feasible completion. Integrate
# over the independent edge coordinates, then apply scientific support.
#
# Scope: LISREL, single level, complete proper prior specification, beta
# correlation priors, ordinary simple equalities only. Other covariance
# constraints or cross-type ties are refused. This integrates the scientific
# covariance support only, not extra inequality constraints, an arbitrary
# generative support restriction, or a data-dependent likelihood condition.
prior_support_plan <- function(pt,lavmodel) {
  if(!identical(lavmodel@representation,"LISREL")||"level"%in%names(pt))
    stop("Prior support diagnostic requires single-level LISREL")
  if(any(pt$op%in%c("<",">"))||
     (any(pt$op=="==")&&!isTRUE(lavmodel@ceq.simple.only)))
    stop("General equality/inequality constraints not supported")
  validate_gcp_equalities(pt)
  rows<-which(pt$free>0L&!duplicated(pt$free));m<-length(rows)
  if(!m||!identical(as.integer(pt$free[rows]),seq_len(m)))
    stop("Noncanonical packed prior coordinates")
  c<-prepare_priors_for_optim(pt)
  if(!identical(as.integer(c$free_id),seq_len(m)))
    stop("Complete proper prior specification required")
  tr<-c$trans_type
  if(any(tr%in%c(2L,3L)&c$prior_type!=3L))
    stop("Only beta correlation priors supported by diagnostic")
  family<-function(v)ifelse(grepl("_var$",v),"variance",
      ifelse(grepl("_(cor|cov)$",v),"offdiag","other"))
  f<-family(pt$mat[rows])
  free<-which(pt$free>0L)
  if(any(family(pt$mat[free])!=f[pt$free[free]]))
    stop("Cross-type ties not supported")
  meta<-native_covariance_meta(pt,rows)
  # If a shared covariance is represented by a correlation row, its
  # scientific coordinate is still that representative value.
  active<-which(tr%in%c(1L,2L,3L))
  ordinary<-which(tr==2L)
  gcp<-which(tr==3L)
  # The implemented ordinary prior evaluates its density at
  # s*tanh(theta) while the scientific map uses tanh(theta).
  # Retain that convention; integrate its actual rectangular mass.
  s<-1-1e-6
  lo<-rep(0,m);hi<-rep(1,m);mass<-rep(1,m)
  if(length(ordinary)) {
    lo[ordinary]<-pbeta((1-s)/2,c$p1[ordinary],c$p2[ordinary])
    hi[ordinary]<-pbeta((1+s)/2,c$p1[ordinary],c$p2[ordinary])
    mass[ordinary]<-hi[ordinary]-lo[ordinary]
  }
  if(any(!is.finite(mass))||any(mass<=0))
    stop("Unresolved rectangular prior mass")
  log_rect_mass<-sum(log(mass))
  # R's existing dbeta_box constant is rounded; native uses log(2).
  # Report both kernels rather than hide the tiny constant difference.
  log_rect_mass_r<-log_rect_mass+sum(c$prior_type==3L)*(log(2)-0.69314718)
  check<-scientific_draw_support_checker(lavmodel)
  transform<-function(U) {
    U<-as.matrix(U);n<-nrow(U)
    stopifnot(ncol(U)==max(1L,length(active)),all(is.finite(U)),
              all(U>0&U<1))
    X<-matrix(0,n,m)
    for(k in seq_along(active)) {
      j<-active[k];u<-U[,k]
      a<-c$p1[j];b<-c$p2[j]
      if(tr[j]==1L) {
        v<-if(c$prior_type[j]==1L)
          qnorm(log1p(-u)+pnorm(a/b,log.p=TRUE),a,b,
                lower.tail=FALSE,log.p=TRUE) else qgamma(u,a,rate=b)
        if(c$is_sd_prior[j])v<-v^2
        if(c$is_prec_prior[j])v<-1/v
        X[,j]<-v
      } else {
        v<-2*qbeta(lo[j]+u*mass[j],a,b)-1
        X[,j]<-if(tr[j]==2L)v/s else v
      }
    }
    # Apply representative scientific SD products after all variances
    # have been generated. Fixed associated variances are in meta$scale.
    for(j in which(f=="offdiag")) {
      a<-meta$a[j];b<-meta$b[j]
      X[,j]<-X[,j]*meta$scale[j]*
              (if(a>0L)sqrt(X[,a]) else 1)*
              (if(b>0L)sqrt(X[,b]) else 1)
    }
    X
  }
  list(d=max(1L,length(active)),active=active,ordinary=ordinary,gcp=gcp,
       log_rect_mass=log_rect_mass,log_rect_mass_r=log_rect_mass_r,
       transform=transform,check=check,
       status="diagnostic scientific covariance prior mass; no evidence correction")
}

prior_support_mass <- function(plan,n=4096L,reps=8L,seed=200L,
                               method=c("rqmc","iid")) {
  method<-match.arg(method)
  stopifnot(n>=32L,n==floor(n),reps>=2L,reps==floor(reps),
    seed>=0L,seed==floor(seed),seed+reps<.Machine$integer.max,
    length(plan$d)==1L,plan$d>=1)
  if(method=="rqmc") {
    if(!requireNamespace("qrng",quietly=TRUE))stop("qrng required")
    if(log2(n)!=floor(log2(n)))stop("RQMC n must be a power of two")
  }
  # Restore the caller's RNG state: this is an explicit diagnostic.
  had<-exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  if(had)old<-get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
  on.exit(if(had)assign(".Random.seed",old,envir=.GlobalEnv) else
      if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE))
        rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
  counts<-integer(reps);elapsed<-numeric(reps)
  for(i in seq_len(reps)) {
    tm<-proc.time()[["elapsed"]]
    U<-if(method=="rqmc")
      qrng::sobol(n,plan$d,randomize="digital.shift",seed=as.integer(seed+i)) else {
        set.seed(seed+i);matrix(runif(n*plan$d),n,plan$d)
      }
    U<-matrix(U,n,plan$d)
    U<-pmin(pmax(U,.Machine$double.eps/2),1-.Machine$double.eps/2)
    X<-plan$transform(U)
    # Numeric underflow or overflow is not evidence of invalid support.
    if(any(!is.finite(X)))stop("Unresolved prior quantile")
    ok<-plan$check(X)
    stopifnot(length(ok)==n,!anyNA(ok))
    counts[i]<-sum(ok)
    elapsed[i]<-proc.time()[["elapsed"]]-tm
  }
  p<-mean(counts/n);se<-stats::sd(counts/n)/sqrt(reps)
  resolved<-p>0&&p<1&&all(counts>0L&counts<n)
  list(probability=p,mcse=se,log_mass=plan$log_rect_mass+log(p),
       log_mass_r=plan$log_rect_mass_r+log(p),
       log_mass_mcse=if(p>0)se/p else Inf,
       counts=counts,n=n,reps=reps,method=method,seed=seed,elapsed=elapsed,
       status=if(resolved)"ESTIMATE_NOT_BOUND" else "BOUNDARY_OR_RARE_EVENT_REVIEW")
}
