mod <- "
  # intercept with coefficients fixed to 1
  i =~  1*Day0 + 1*Day1 + 1*Day2 + 1*Day3 + 1*Day4 +
        1*Day5 + 1*Day6 + 1*Day7 + 1*Day8 + 1*Day9

  # slope with coefficients fixed to 0:9 (number of days)
  s =~  0*Day0 + 1*Day1 + 2*Day2 + 3*Day3 + 4*Day4 +
        5*Day5 + 6*Day6 + 7*Day7 + 8*Day8 + 9*Day9

  i ~~ i
  i ~ 1

  s ~~ s
  s ~ 1

  i ~~ s

  # fix intercepts
  Day0 ~ 0*1
  Day1 ~ 0*1
  Day2 ~ 0*1
  Day3 ~ 0*1
  Day4 ~ 0*1
  Day5 ~ 0*1
  Day6 ~ 0*1
  Day7 ~ 0*1
  Day8 ~ 0*1
  Day9 ~ 0*1

  # apply equality constraints
  Day0 ~~ v*Day0
  Day1 ~~ v*Day1
  Day2 ~~ v*Day2
  Day3 ~~ v*Day3
  Day4 ~~ v*Day4
  Day5 ~~ v*Day5
  Day6 ~~ v*Day6
  Day7 ~~ v*Day7
  Day8 ~~ v*Day8
  Day9 ~~ v*Day9
  "
dat <- reshape(
  lme4::sleepstudy,
  timevar = "Days",
  idvar = "Subject",
  direction = "wide"
)
names(dat) <- sub("^Reaction\\.(.*)$", "Day\\1", names(dat))
fit_lav <- lavaan::growth(mod, dat)
NSAMP <- 3

test_that("Method: skewnorm", {
  expect_no_error({
    fit <- agrowth(
      mod,
      dat,
      marginal_method = "skewnorm",
      verbose = FALSE,
      nsamp = NSAMP
    )
  })
  expect_no_error(out <- capture.output(summary(fit)))

  expect_s4_class(fit, "INLAvaan")
  gr_at_opt <- fit@optim$dx
  gt_at_opt <- as.numeric(fit@Model@ceq.simple.K %*% gr_at_opt)
  # The reported coefficient vector is packed in recent lavaan; K maps
  # to the unpacked free rows. Test stationarity in both coordinate systems.
  expect_true(all(is.finite(gr_at_opt)))
  expect_lt(max(abs(gr_at_opt)),1e-3)
  expect_equal(gt_at_opt, rep(0, length(gt_at_opt)), tolerance = 1e-3)
})

test_that("Equality-constraint models use the native optimizer by default", {

  # FIXME: No equality constraints in Rcpp?

  expect_no_error({
    fit <- agrowth(
      mod,
      dat,
      marginal_method = "skewnorm",
      verbose = FALSE,
      nsamp = NSAMP,
      test = "none",
      vb_correction = FALSE
    )
  })
  int <- get_inlavaan_internal(fit)

  expect_false(is.null(int$native_backend))
  expect_true(isTRUE(int$opt$converged))
  expect_true(is.null(int$opt$convergence))
})

test_that("Method: asymgaus", {
  expect_no_error({
    fit <- agrowth(
      mod,
      dat,
      marginal_method = "asymgaus",
      verbose = FALSE,
      nsamp = NSAMP
    )
  })
  expect_no_error(out <- capture.output(summary(fit)))

  expect_s4_class(fit, "INLAvaan")
})

test_that("Method: marggaus", {
  expect_no_error({
    fit <- agrowth(
      mod,
      dat,
      marginal_method = "marggaus",
      verbose = FALSE,
      nsamp = NSAMP
    )
  })
  expect_no_error(out <- capture.output(summary(fit)))

  expect_s4_class(fit, "INLAvaan")
})

# FIXME: Sampling method?
# test_that("Method: sampling", {
#   expect_no_error({
#     fit <- agrowth(
#       mod,
#       dat,
#       marginal_method = "sampling",
#       verbose = FALSE,
#       nsamp = NSAMP
#     )
#   })
#   expect_no_error(out <- capture.output(summary(fit)))
#
#   expect_s4_class(fit, "INLAvaan")
# })

test_that("Gradients are correct (Finite Difference Check)", {
  suppressMessages(
    tmp <- capture.output(fit <- agrowth(mod, dat, test = "none", debug = TRUE))
  )
  expect_true(all(is.finite(fit$opt$dx_fd)))
  expect_equal(as.numeric(fit$opt$dx_fd),as.numeric(fit$opt$dx_analytic),
               tolerance=1e-4)
  expect_lt(max(abs(fit$opt$dx_fd)),1e-3)
})
