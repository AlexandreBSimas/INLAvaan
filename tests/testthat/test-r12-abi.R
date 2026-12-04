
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
  ref<-a$draws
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
