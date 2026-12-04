test_that("unknown CPU detection selects safe serial lavaan options", {
  args <- list(model = "f =~ x1 + x2 + x3", data = lavaan::HolzingerSwineford1939,
               do.fit = FALSE, test = "none")
  before <- parallel::detectCores
  locked <- bindingIsLocked("detectCores", asNamespace("parallel"))
  expect_identical(safe_lavaan_args(args, 4L), args)
  serial <- safe_lavaan_args(args, NA_integer_, "0.7-2")
  expect_identical(serial$parallel, "no")
  expect_identical(serial$ncpus, 1L)
  expect_error(safe_lavaan_args(args, NA_integer_, "0.6-21"),
               class = "inlavaan_unsafe_old_lavaan")
  skip_if(utils::packageVersion("lavaan") < "0.7-2")
  light <- native_lisrel_build_options(args, detected = NA_integer_)
  expect_identical(light$parallel, "no")
  expect_identical(light$ncpus, 1L)
  fit <- do.call(lavaan::cfa, serial)
  expect_s4_class(fit, "lavaan")
  expect_identical(parallel::detectCores, before)
  expect_identical(bindingIsLocked("detectCores", asNamespace("parallel")), locked)
  expect_equal(resolve_inlavaan_cores(NULL, 50L, NA_integer_), 1L)
  expect_equal(resolve_inlavaan_cores(NULL, 50L, 4L, "unix"), 4L)
  expect_equal(resolve_inlavaan_cores(3L, 50L, NA_integer_, "unix"), 3L)
  expect_equal(resolve_inlavaan_cores(3L, 50L, 4L, "windows"), 1L)
})

test_that("continuous fit-time Gaussian sampling and explicit grid consumer work", {
  dat <- lavaan::HolzingerSwineford1939
  mod <- "f =~ x1 + x2 + x3"
  set.seed(801)
  fit <- acfa(mod, dat, verbose = FALSE, nsamp = 30, vb_correction = FALSE,
              test = "none", marginal_method = "sampling", cores = 1L)
  expect_s4_class(fit, "INLAvaan")
  expect_true(all(is.finite(coef(fit))))
  set.seed(802)
  fit2 <- acfa(mod, dat, verbose = FALSE, nsamp = 30, vb_correction = FALSE,
               test = "none", marginal_method = "marggaus", samp_copula = FALSE, cores = 1L)
  expect_true(all(is.finite(coef(fit2))))
  int <- get_inlavaan_internal(fit)
  g <- matrix(int$theta_star, nrow = 1L)
  r <- sample_params_posterior(within(int, {
    marginal_method <- "sampling"
    inla_integration <- list(theta_grid = g, full_grid_norm_weights = 1)
  }), nsamp = 5L, samp_copula = TRUE)
  expect_equal(nrow(r$theta_samp), 5L)
  expect_equal(unname(r$theta_samp), matrix(rep(as.numeric(g), each = 5L), nrow = 5L),
               tolerance = 1e-10)
  expect_equal(nrow(sampling(fit2, nsamp = 5L, type = "theta", samp_copula = FALSE)), 5L)
})
