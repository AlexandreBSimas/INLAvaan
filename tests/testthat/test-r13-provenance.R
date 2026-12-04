test_that("nested fit-time provenance preserves the upstream outer layout and old fits", {
  skip_on_cran()
  set.seed(1320L)
  d<-data.frame(a=c(-2,-1,0,1,2,3,-3,4),b=c(-1.3,.1,.2,1.3,1.1,2.6,-1.9,3.1))
  mod<-paste("b ~ prior('normal(0,1)')*a","a ~~ 1*a","b ~~ 1*b",
    "a ~~ 0*b","a ~ 0*1","b ~ 0*1",sep="\n")
  fit<-asem(mod,d,meanstructure=TRUE,fixed.x=FALSE,conditional.x=FALSE,
    auto.cov.y=FALSE,auto.cov.lv.x=FALSE,auto.var=FALSE,
    control=inlavaan_control(centring=FALSE),test="none",silent=TRUE,
    vb_correction=FALSE,marginal_method="gaussian",nsamp=8L,cores=1L)
  i<-get_inlavaan_internal(fit)
  expect_false("target_provenance"%in%names(i))
  pr<-fit_target_provenance(i)
  expect_identical(pr,i$engine$target_provenance)
  expect_identical(get_inlavaan_internal(fit,"engine")$target_provenance,pr)
  e<-scientific_evidence(fit)
  f<-tempfile(fileext=".rds");on.exit(unlink(f),add=TRUE)
  saveRDS(fit,f);reload<-readRDS(f)
  expect_identical(fit_target_provenance(get_inlavaan_internal(reload)),pr)
  expect_identical(scientific_evidence(reload),e)
  expect_identical(coef(reload),coef(fit))
  expect_identical(vcov(reload),vcov(fit))
  # Emulate the exact placement of previous R11/R12 development fits.
  legacy<-i;legacy$engine$target_provenance<-NULL;legacy$target_provenance<-pr
  expect_identical(scientific_evidence(legacy),e)
  both<-i;both$target_provenance<-pr
  expect_identical(fit_target_provenance(both),pr)
  both$target_provenance$add_priors<-FALSE
  expect_error(scientific_evidence(both),class="inlavaan_target_unsupported")
  absent<-i;absent$engine$target_provenance<-NULL
  expect_error(scientific_evidence(absent),class="inlavaan_target_unsupported")
  # Prior-less fits cannot masquerade as normalized targets.
  absent$engine$target_provenance<-pr
  absent$engine$target_provenance$add_priors<-FALSE
  expect_error(mcmc_from_inlavaan(absent,2L,0L),class="inlavaan_target_unsupported")
})
