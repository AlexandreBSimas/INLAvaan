
# CORE R10 frozen eight-row fixture, in native edge order. This exercises the
# ordinary public fit, not merely a private probe. New R gates are proposed,
# distinct from the already accepted 1e-10 CORE arithmetic gate.
r11_path_fixture <- function() {
  data.frame(x=c(1,-1,2,0,.5,-2,1.4,-.4),
             m=c(1,-.2,.8,.3,-.7,-1.1,1.2,.5),
             y=c(2,-1,1.2,-.4,.2,-.4,1.7,.9))
}
r11_path_syntax <- paste(
  "m ~ prior('normal(0.2,1.3)')*x",
  "y ~ prior('normal(-0.3,0.8)')*m + prior('normal(0,1.1)')*x",
  "x ~~ 1.2*x", "m ~~ 0.7*m", "y ~~ 1.5*y",
  "x ~~ 0*m + 0*y", "m ~~ 0*y",
  "x ~ 0*1", "m ~ 0*1", "y ~ 0*1",sep="\n")
r11_fit_path <- function(dat=r11_path_fixture(), ...) {
  asem(r11_path_syntax,dat,meanstructure=TRUE,fixed.x=FALSE,
    conditional.x=FALSE,auto.cov.y=FALSE,auto.cov.lv.x=FALSE,
    auto.var=FALSE,control=inlavaan_control(centring=FALSE),
    test="none",vb_correction=FALSE,marginal_method="gaussian",
    nsamp=8L,silent=TRUE,cores=1L,...)
}
r11_ref_mode <- c("m~x"=.48597797762586031,"y~m"=.29085122004265385,
                  "y~x"=.48032628998449228)
r11_ref_cov <- matrix(c(.054755083243463405,0,0,0,.31627515824813252,
  -.14245509277396801,0,-.14245509277396801,.17437967412767735),3,3)
dimnames(r11_ref_cov)<-rep(list(names(r11_ref_mode)),2L)
r11_ref_lp <- function(b) {
  d <- r11_path_fixture()
  sum(stats::dnorm(d$x,0,sqrt(1.2),log=TRUE))+
  sum(stats::dnorm(d$m,b["m~x"]*d$x,sqrt(.7),log=TRUE))+
  sum(stats::dnorm(d$y,b["y~m"]*d$m+b["y~x"]*d$x,sqrt(1.5),log=TRUE))+
  sum(stats::dnorm(b[names(r11_ref_mode)],c(.2,-.3,0),c(1.3,.8,1.1),log=TRUE))
}

test_that("ordinary R path target matches the CORE fixture and opt-in native initialization", {
  withr::local_options(list(inlavaan.native_path=FALSE,
    inlavaan.native_curvature=FALSE,inlavaan.native_taylor=FALSE))
  set.seed(1101L)
  off <- r11_fit_path()
  z <- r11_normalized_path(off,"test")
  expect_setequal(z$names,names(r11_ref_mode))
  for (b in list(r11_ref_mode,r11_ref_mode*0,
                 r11_ref_mode+c(.2,-.15,.1))) {
    expect_lt(abs(z$lp(b[z$names])-r11_ref_lp(b)),1e-10)
  }
  expect_lt(max(abs(z$int$theta_star_novbc-r11_ref_mode[z$names])),1e-5)
  expect_lt(max(abs(unname(z$int$Omega)-r11_ref_cov[z$names,z$names])),1e-6)
  expect_lt(abs(z$int$mloglik-(-34.680399026977376)),1e-6)
  expect_null(z$int$engine$native_path)
  withr::local_options(list(inlavaan.native_path=TRUE))
  set.seed(1101L)
  on <- r11_fit_path()
  o <- get_inlavaan_internal(on)
  expect_identical(o$engine$native_path$native_path_fits,1L)
  expect_true(o$engine$native_path$native_curvature)
  expect_identical(o$engine$native_path$fit_abi,1L)
  expect_identical(o$engine$native_path$parameter_ids,1:3)
  expect_true(o$engine$native_path$R_precision_reconstruction)
  expect_false(o$engine$native_path$native_optimizer_replaced)
  expect_true(o$engine$native_path$R_objective_gradient)
  expect_lt(abs(o$engine$native_path$log_joint-(-34.306543037004353)),1e-10)
  expect_lt(abs(o$engine$native_path$log_evidence-(-34.680399026977376)),1e-10)
  expect_lt(max(abs(o$theta_star_novbc-z$int$theta_star_novbc)),1e-5)
  expect_lt(max(abs(o$Omega-z$int$Omega)),1e-6)
  expect_lt(abs(o$mloglik-z$int$mloglik),1e-6)
  expect_identical(names(coef(on)),names(coef(off)))
  expect_s4_class(on,"INLAvaan")
  # Direct same-model return preserves scientific result fields on reload.
  fn<-tempfile(fileext=".rds");on.exit(unlink(fn),add=TRUE)
  saveRDS(on,fn)
  expect_identical(get_inlavaan_internal(readRDS(fn))$engine$native_path,
                   o$engine$native_path)
})

test_that("historical utilities refuse unknown normalization and retain scientific IDs", {
  withr::local_options(list(inlavaan.native_path=FALSE))
  fit<-r11_fit_path()
  z<-r11_normalized_path(fit,"test")
  e<-scientific_evidence(fit)
  expect_identical(e$status,"PASS_NORMALIZER_EXACT")
  expect_identical(e$log_prior_mass_estimate,0)
  expect_identical(e$log_evidence_approx,z$int$mloglik)
  expect_false(e$posterior_integral_accuracy_certified)
  bad<-z$int;bad$engine$target_provenance<-NULL;bad$target_provenance<-NULL
  expect_error(scientific_evidence(bad),class="inlavaan_target_unsupported")
  bad<-z$int;bad$engine$target_provenance$add_priors<-FALSE
  expect_error(mcmc_from_inlavaan(bad,10L,0L),class="inlavaan_target_unsupported")
  set.seed(123L);rng<-.Random.seed
  a<-mcmc_from_inlavaan(fit,32L,20L,seed=1102L,verbose=FALSE)
  expect_identical(.Random.seed,rng)
  b<-mcmc_from_inlavaan(fit,32L,20L,seed=1102L,verbose=FALSE)
  expect_identical(a,b)
  expect_identical(dim(a$draws),c(32L,3L))
  expect_identical(colnames(a$draws),z$names)
  expect_false(a$convergence_certified)
  expect_false(a$independent_implementation)
  # Independent deterministic Gaussian quantile reference; no new MCMC.
  u<-(seq_len(256L)-.5)/256
  r<-vapply(seq_along(r11_ref_mode),function(j)
      stats::qnorm(u,r11_ref_mode[j],sqrt(r11_ref_cov[j,j])),numeric(256L))
  colnames(r)<-names(r11_ref_mode)
  # Exercise base plotting without requiring optional blavaan or ggplot2.
  dev<-grDevices::dev.cur()
  cmp<-compare_mcmc(r,fit,use_ggplot=FALSE,show_error=FALSE)
  expect_identical(grDevices::dev.cur(),dev)
  expect_false(cmp$reference_metadata$target_equivalence_verified)
  expect_equal(nrow(cmp$marginal_metrics),3L)
  expect_true(all(is.finite(cmp$marginal_metrics$CDF)))
  expect_true(all(cmp$marginal_metrics$CDF>=0 & cmp$marginal_metrics$CDF<=1+1e-12))
  expect_equal(cmp$metrics_df$JS_agreement_percent,100*(1-cmp$metrics_df$JS_percent))
  expect_error(compare_mcmc(r,fit,parameterization="standardized"),
               class="inlavaan_comparison_unsupported")
  colnames(r)[2]<-colnames(r)[1]
  expect_error(compare_mcmc(r,fit),"unique scientific names")
})

test_that("native path refusal is explicit and unsupported CFA retains R route", {
  withr::local_options(list(inlavaan.native_path=TRUE))
  fit<-acfa("visual =~ x1 + x2 + x3",lavaan::HolzingerSwineford1939,
    meanstructure=TRUE,nsamp=3L,test="none",silent=TRUE,
    vb_correction=FALSE,marginal_method="gaussian")
  int<-get_inlavaan_internal(fit)
  expect_identical(int$engine$native_path$scope,"R fallback")
  expect_identical(int$engine$native_path$native_path_fits,0L)
  expect_error(scientific_evidence(fit),class="inlavaan_target_unsupported")
  # A malformed/cyclic descriptor cannot publish scientific arrays.
  X<-as.matrix(r11_path_fixture())
  a<-.Call(ivc_snapshot_path,X,colnames(X),c(1.2,.7,1.5),
           c(0L,1L,2L),c(1L,2L,0L),rep(0,3),rep(1,3),1e8)
  expect_true(a$status!=0L)
  expect_null(a$mode);expect_null(a$cov);expect_null(a$ids)
})

test_that("finite-grid metrics integrate a normalized uniform density and record external draws", {
  a<-data.frame(name="p",method="q",x=c(0,.5,1),y=c(1,1,1))
  b<-r11_comparison_metrics(a,c(-1,.25,.75,2))
  expect_equal(b$grid_mass,1)
  expect_equal(b$approx_mean,.5)
  expect_equal(b$approx_variance,1/12)
  expect_equal(b$reference_outside_grid,.5)
  expect_true(b$CDF>=0 && b$CDF<=1)
})
