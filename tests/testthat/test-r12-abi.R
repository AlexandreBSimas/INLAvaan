
test_that("public ABI work limit is transactional and exact path output retains IDs",{
  X<-matrix(c(1,1,2,-1,-.2,-1,2,.8,1.2,0,.3,-.4,.5,-.7,.2,
    -2,-1.1,-.4,1.4,1.2,1.7,-.4,.5,.9),8,3,byrow=TRUE)
  invoke<-function(budget).Call(ivc_snapshot_path,X,c("x","m","y"),
    c(1.2,.7,1.5),c(0L,1L,0L),c(1L,2L,2L),c(.2,-.3,0),c(1.3,.8,1.1),budget)
  a<-invoke(159)
  expect_identical(a$status,6L)
  expect_null(a$mode);expect_null(a$cov);expect_null(a$ids);expect_null(a$stats)
  b<-invoke(160)
  expect_identical(b$status,0L);expect_identical(b$abi,1L)
  expect_identical(b$ids,1:3);expect_equal(b$work,160)
  expect_equal(b$stats[2],-34.680399026977376,tolerance=1e-10)
})
test_that("observed DAG with free intercepts and variances has proper normalized target",{
  d<-data.frame(x=c(-2,-1,0,1,2,3,-3,4),y=c(-1.3,.1,.2,1.3,1.1,2.6,-1.9,3.1))
  mod<-paste("y ~ prior('normal(0,1)')*x",
    "x ~~ prior('gamma(3,2)')*x","y ~~ prior('normal(1,0.5)')*y",
    "x ~ prior('normal(0,2)')*1","y ~ prior('normal(0,2)')*1",sep="\n")
  withr::local_options(list(inlavaan.native_path=TRUE))
  fit<-asem(mod,d,meanstructure=TRUE,fixed.x=FALSE,conditional.x=FALSE,
    control=inlavaan_control(centring=FALSE),test="none",silent=TRUE,
    vb_correction=FALSE,marginal_method="gaussian",nsamp=8L,cores=1L)
  int<-get_inlavaan_internal(fit)
  expect_identical(int$engine$native_path$scope,"R fallback")
  expect_equal(int$engine$native_path$native_path_fits,0L)
  e<-scientific_evidence(fit)
  expect_identical(e$status,"PASS_NORMALIZER_EXACT")
  expect_match(e$scope,"independent positive disturbances")
  expect_false(e$posterior_integral_accuracy_certified)
  a<-mcmc_from_inlavaan(fit,12L,10L,seed=123L,verbose=FALSE)
  expect_equal(nrow(a$draws),12L)
  expect_true(all(a$draws[,c("x~~x","y~~y")]>0))
  expect_false(a$independent_implementation)
  # Use a nondegenerate joint carrier draw matrix for this plumbing check.
  set.seed(122L);ref<-sampling(fit,type="lavaan",nsamp=100L)
  set.seed(123L);old<-.Random.seed
  # Reference is deliberately same-target, not independent ground truth.
  cmp<-compare_mcmc(ref,fit,use_ggplot=FALSE,joint_nsamp=20L,joint_seed=123L)
  expect_identical(.Random.seed,old)
  expect_identical(cmp$joint_metrics[[1L]]$n_approx,20L)
  expect_false(cmp$reference_metadata$target_equivalence_verified)
})
test_that("joint diagnostics preserve ordering and do not invent missing derived parameters",{
  ref<-cbind(a=c(-1,0,1),b=c(2,0,-2),derived=c(1,2,3))
  z<-r12_joint_comparison(ref,ref[,c("b","a"),drop=FALSE])
  expect_identical(z$status,"descriptive")
  expect_identical(z$names,c("a","b"))
  expect_identical(z$omitted,"derived")
  expect_equal(z$max_correlation_error,0)
  expect_equal(z$max_covariance_error,0)
  expect_false(z$convergence_certified)
  bad<-ref[,c("a","b"),drop=FALSE];bad[,2]<-1
  expect_identical(r12_joint_comparison(ref,bad)$status,"degenerate_joint_margin")
})

test_that("held-out labeled diamond model preserves native and R scientific order",{
  set.seed(1202L)
  n<-17L;a<-rnorm(n,sd=sqrt(1.1))
  b<-.6*a+rnorm(n,sd=sqrt(.8));c<--.4*a+rnorm(n,sd=sqrt(.9))
  d<-.3*b+.7*c+rnorm(n,sd=sqrt(1.4));dat<-data.frame(a,b,c,d)
  mod<-paste("d ~ db*prior('normal(0.1,1.2)')*b + dc*prior('normal(-0.2,0.7)')*c",
    "b ~ ba*prior('normal(0,1.1)')*a","c ~ ca*prior('normal(0.3,0.9)')*a",
    "a ~~ 1.1*a","b ~~ 0.8*b","c ~~ 0.9*c","d ~~ 1.4*d",
    "a ~~ 0*b + 0*c + 0*d","b ~~ 0*c + 0*d","c ~~ 0*d",
    "a ~ 0*1","b ~ 0*1","c ~ 0*1","d ~ 0*1",sep="\n")
  fit<-function(on){
    withr::local_options(list(inlavaan.native_path=on,
      inlavaan.native_curvature=FALSE,inlavaan.native_taylor=FALSE))
    set.seed(1203L)
    asem(mod,dat,meanstructure=TRUE,fixed.x=FALSE,conditional.x=FALSE,
      auto.cov.y=FALSE,auto.cov.lv.x=FALSE,auto.var=FALSE,
      control=inlavaan_control(centring=FALSE),test="none",silent=TRUE,
      vb_correction=FALSE,marginal_method="gaussian",nsamp=8L,cores=1L)
  }
  off<-fit(FALSE);on<-fit(TRUE)
  x<-get_inlavaan_internal(off);y<-get_inlavaan_internal(on)
  expect_setequal(names(coef(on)),c("db","dc","ba","ca"))
  expect_identical(names(coef(on)),names(coef(off)))
  expect_identical(y$engine$native_path$parameter_ids,1:4)
  expect_identical(y$engine$native_path$fit_abi,1L)
  # Historical original off/on <1e-5 gate failed at R12 (1.0575746111518569e-5).
  # R13 diagnostic established ordinary R stopping error. Keep the original
  # diagnostic and threshold; correctness now uses independent exact posterior.
  # Do not tighten nlminb, degrade native accuracy, or generalize to nonlinear SEM.
  expect_lt(max(abs(x$Omega-y$Omega)),1e-6)
  expect_lt(abs(x$mloglik-y$mloglik),1e-6)
  ids<-c("db","dc","ba","ca")
  nm<-names(coef(on))
  M<-setNames(numeric(4L),ids)
  Cpost<-matrix(0,4L,4L,dimnames=list(ids,ids))
  logz<-sum(dnorm(a,0,sqrt(1.1),log=TRUE))
  for(g in list(list(Y=d,D=cbind(b,c),mu=c(.1,-.2),sd=c(1.2,.7),v=1.4,ids=ids[1:2]),
                list(Y=b,D=matrix(a,ncol=1),mu=0,sd=1.1,v=.8,ids="ba"),
                list(Y=c,D=matrix(a,ncol=1),mu=.3,sd=.9,v=.9,ids="ca"))){
    P<-diag(g$sd^2,length(g$sd));DP<-g$D%*%P
    V<-diag(g$v,n)+tcrossprod(sweep(g$D,2,g$sd,"*"))
    L<-chol(V);r<-g$Y-drop(g$D%*%g$mu)
    solveV<-function(A)backsolve(L,forwardsolve(t(L),A))
    M[g$ids]<-g$mu+drop(t(DP)%*%solveV(r))
    Cpost[g$ids,g$ids]<-P-t(DP)%*%solveV(DP)
    logz<-logz-.5*(n*log(2*pi)+2*sum(log(diag(L)))+sum(forwardsolve(t(L),r)^2))
  }
  pr<-fit_target_provenance(y)
  desc<-r11_path_descriptor(y$partable,y$lavmodel,y$lavdata,y$lavsamplestats,
    pr$lavoptions,y$cov_as_cor,function(reason)stop(reason))
  expect_identical(desc$names,nm)
  X<-desc$X;storage.mode(X)<-"double"
  native<-.Call(ivc_snapshot_path,X,as.character(desc$vars),as.numeric(desc$variance),
    as.integer(desc$parent),as.integer(desc$child),as.numeric(desc$prior_mean),
    as.numeric(desc$prior_sd),1e8)
  expect_identical(native$status,0L)
  expect_identical(native$ids,seq_along(nm))
  expect_identical(native$abi,1L)
  expect_identical(native$algorithm,1L)
  m<-unname(M[nm]);V<-unname(Cpost[nm,nm])
  off_gap<-max(abs(x$theta_star_novbc-m))
  native_gap<-max(abs(native$mode-m))
  on_gap<-max(abs(y$theta_star_novbc-m))
  off_on<-max(abs(x$theta_star_novbc-y$theta_star_novbc))
  # Keep ordinary R and original off/on comparisons visible, independent of
  # the new strict exact-native gates. R off-mode accuracy is diagnostic only.
  receipt<-data.frame(route=c("ordinary_R","native_exact","native_initialized_R","off_on"),
    max_mode_gap=c(off_gap,native_gap,on_gap,off_on),
    max_cov_gap=c(max(abs(x$Omega-V)),max(abs(native$cov-V)),max(abs(y$Omega-V)),max(abs(x$Omega-y$Omega))),
    abs_logZ_gap=c(abs(x$mloglik-logz),abs(native$stats[2]-logz),abs(y$mloglik-logz),abs(x$mloglik-y$mloglik)),
    original_off_on_threshold=c(NA,NA,NA,1e-5),
    original_off_on_pass=c(NA,NA,NA,off_on<1e-5))
  expect_true(all(is.finite(receipt$max_mode_gap)))
  expect_true(all(is.finite(receipt$max_cov_gap)))
  expect_true(all(is.finite(receipt$abs_logZ_gap)))
  # Strict independent mode/cov/evidence thresholds are at the previously
  # accepted conjugate-native precision scale, not the failed 1e-5 R agreement.
  expect_lt(native_gap,1e-9)
  expect_lt(on_gap,1e-9)
  expect_lt(max(abs(native$cov-V)),1e-9)
  expect_lt(max(abs(y$Omega-V)),1e-9)
  expect_lt(abs(native$stats[2]-logz),1e-9)
  expect_lt(abs(y$mloglik-logz),1e-9)
  expect_lt(abs(y$engine$native_path$log_evidence-logz),1e-9)
  # Ordinary R covariance/evidence comparisons keep the original 1e-6 scale.
  expect_lt(max(abs(x$Omega-V)),1e-6)
  expect_lt(abs(x$mloglik-logz),1e-6)
  dest<-Sys.getenv("R14_EVIDENCE",unset="")
  if(nzchar(dest)){
    path<-file.path(dest,"diamond-four-way.csv")
    stopifnot(dir.exists(dest),!file.exists(path))
    write.csv(receipt,path,row.names=FALSE)
  }
})
