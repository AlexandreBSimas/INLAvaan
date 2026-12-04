test_that("serialized Gaussian fit preserves class, scientific fields and post-fit behavior", {
  dat <- lavaan::HolzingerSwineford1939
  mod <- "visual =~ x1 + x2 + x3"
  set.seed(10301L)
  fit <- acfa(mod, dat, meanstructure = TRUE, silent = TRUE,
              nsamp = 3L, test = "none", vb_correction = FALSE,
              marginal_method = "gaussian")
  fn <- tempfile(fileext = ".rds")
  on.exit(unlink(fn), add = TRUE)
  saveRDS(fit, fn)
  restored <- readRDS(fn)
  expect_s4_class(restored, "INLAvaan")
  expect_identical(class(restored), class(fit))
  expect_identical(coef(restored), coef(fit))
  expect_equal(fitted(restored), fitted(fit))
  expect_equal(vcov(restored), vcov(fit))
  expect_identical(lavaan::lavNames(restored, "ov"), lavaan::lavNames(fit, "ov"))
  for (field in c("theta_star_novbc", "mloglik", "Omega")) {
    x <- get_inlavaan_internal(fit, field)
    expect_false(is.null(x))
    expect_identical(get_inlavaan_internal(restored, field), x)
  }
  expect_identical(update(restored, evaluate = FALSE), update(fit, evaluate = FALSE))
})
