# Development only: private target-map checks, outside lightweight CRAN scope.
test_that("bounded CFA normalizer and scientific standardisation preserve the upstream target", {
  skip_on_cran()
  set.seed(1301L)
  n<-80L;f<-rnorm(n);g<-.35*f+sqrt(1-.35^2)*rnorm(n)
  d<-data.frame(y1=f+rnorm(n,sd=.6),y2=.8*f+rnorm(n,sd=.7),
    y3=1.1*f+rnorm(n,sd=.7),y4=g+rnorm(n,sd=.6),
    y5=.9*g+rnorm(n,sd=.7),y6=1.2*g+rnorm(n,sd=.7))
  d[seq(3L,n,by=11L),"y2"]<-NA_real_
  mod<-paste("f =~ 1*y1 + y2 + y3","g =~ 1*y4 + y5 + y6",
    "f ~~ g","f ~ 0*1","g ~ 0*1",
    paste0("y",1:6," ~ 0*1",collapse="\n"),sep="\n")
  fit<-acfa(mod,d,meanstructure=TRUE,fixed.x=FALSE,conditional.x=FALSE,
    std.lv=FALSE,missing="ml",dp=priors_for(lambda="normal(0,2)",
      theta="gamma(2,1)[prec]",psi="gamma(2,1)[var]",rho="beta(1,1)"),
    control=inlavaan_control(centring=FALSE),test="none",silent=TRUE,
    vb_correction=FALSE,marginal_method="gaussian",nsamp=16L,cores=1L)
  e<-scientific_evidence(fit)
  expect_equal(e$log_prior_mass_estimate,log1p(-1e-6)+log(2)-.69314718,tolerance=1e-12)
  expect_equal(e$log_evidence_approx,e$raw_log_joint_integral_approx-e$log_prior_mass_estimate)
  expect_false(e$posterior_integral_accuracy_certified)
  int<-get_inlavaan_internal(fit)
  z<-r11_normalized_path(fit,"test")
  expect_equal(length(z$names),13L)
  ref<-r13_cfa_standardized(int,sampling(fit,type="lavaan",nsamp=100L))
  expect_equal(ncol(ref),13L)
  expect_equal(unname(attr(ref,"constant_parameters")),c(1,1))
  expect_equal(ref[,"f=~y1"]^2+ref[,"y1~~y1"],rep(1,100),tolerance=1e-12)
  expect_true(all(abs(ref[,"f~~g"])<1))
  old<-.Random.seed
  cmp<-compare_mcmc(ref,fit,parameterization="standardized",
    reference_scale="std.all",joint_nsamp=80L,joint_seed=1302L,
    use_ggplot=FALSE,show_error=FALSE)
  expect_identical(.Random.seed,old)
  expect_identical(cmp$joint_metrics[[1L]]$n_approx,80L)
  expect_false(cmp$reference_metadata$target_equivalence_verified)
  expect_error(compare_mcmc(ref,fit,parameterization="standardized"),
    class="inlavaan_comparison_unsupported")
})
test_that("joint derived draws retain original row alignment",{
  skip_on_cran()
  # Use a small synthetic definition map; no MCMC reference or fitted-object
  # snapshot. Existing sample_defpars() owns defined-expression evaluation.
  m<-methods::new("lavModel")
  m@def.function<-function(x)c(sum=x[1]+x[2],ratio=1/x[1])
  int<-list(partable=list(op=c("~","~",":=",":="),free=c(1L,2L,0L,0L),
    names=c("a","b","sum","ratio"),lhs=c("y","y","sum","ratio")),lavmodel=m)
  a<-cbind(a=c(0,1,2),b=c(4,5,6))
  expect_warning(z<-r13_append_defined(int,a),class="inlavaan_joint_undefined")
  expect_equal(z[,"sum"],c(4,6,8))
  expect_false("ratio"%in%colnames(z))
  expect_equal(unname(attr(z,"undefined_joint_parameters")),1/3)
})
