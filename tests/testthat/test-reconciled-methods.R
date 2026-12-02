test_that("reconciled evidence methods distinguish joint integral and plug-in likelihood",{
  mod<-"visual =~ x1+x2+x3\ntextual =~ x4+x5+x6"
  f<-acfa(mod,lavaan::HolzingerSwineford1939,verbose=FALSE,nsamp=64,
    vb_correction=FALSE,test="standard",marginal_method="marggaus")
  a<-get_inlavaan_internal(f)
  raw<-stats::logLik(f)
  expect_s3_class(raw,"inlavaan_logLik")
  expect_equal(as.numeric(raw),a$mloglik)
  expect_match(paste(capture.output(print(raw)),collapse=" "),"normalization not applied")
  ll<-stats::logLik(f,type="plugin")
  expect_s3_class(ll,"logLik")
  expect_equal(as.numeric(ll),-a$DIC$Dhat/2)
  expect_equal(stats::AIC(ll),a$DIC$Dhat+2*length(a$theta_star))
  expect_true(is.finite(stats::BIC(ll)))
  expect_equal(as.numeric(stats::deviance(f)),a$DIC$Dbar)
  expect_equal(as.numeric(stats::deviance(f,type="plugin")),-2*as.numeric(ll))
  expect_error(stats::AIC(f),"plugin")
  expect_error(stats::BIC(f),"plugin")
  g<-lavaan::cfa(mod,lavaan::HolzingerSwineford1939)
  expect_s3_class(stats::logLik(g),"logLik")
  expect_true(is.finite(stats::AIC(g)))
})
test_that("multigroup simulation preserves packed equality and group counts",{
  f<-acfa("visual =~ x1+x2+x3\ntextual =~ x4+x5+x6",
    lavaan::HolzingerSwineford1939,group="school",group.equal="loadings",
    verbose=FALSE,nsamp=64,vb_correction=FALSE,test="none",marginal_method="marggaus")
  expect_error(stats::logLik(f,type="plugin"),"DIC")
  expect_error(stats::deviance(f),"DIC")
  a<-simulate(f,nsim=1,seed=310,sample.nobs=c(21,31))
  expect_length(a,1)
  expect_equal(nrow(a[[1]]),52L)
  expect_equal(sort(as.integer(table(a[[1]]$group))),c(21L,31L))
  int<-get_inlavaan_internal(f)
  expect_equal(length(attr(a[[1]],"truth")),length(int$theta_star))
  expect_equal(as.numeric(pars_to_x(attr(a[[1]],"truth_theta"),int$partable,
               compute_jac=FALSE)),as.numeric(attr(a[[1]],"truth")),tolerance=1e-9)
})
