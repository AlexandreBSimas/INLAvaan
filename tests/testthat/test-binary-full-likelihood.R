test_that("full binary factor likelihood equals independent one-dimensional integral", {
  patterns <- as.matrix(expand.grid(rep(list(0:1), 3L)))
  storage.mode(patterns) <- "integer"
  counts <- c(5, 2, 1, 4, 3, 2, 9, 1)
  B <- matrix(c(.5, -.8, 1.1), 3L, 1L)
  c0 <- c(-.3, .7, -.5)
  lv <- log(c(.7, 1.2, 1.4))
  rule <- binary_normal_rule(1L, 61L)
  eval <- function(B, c0, lv)
    cpp_binary_factor_likelihood(B, c0, lv, patterns, counts, rule$nodes, rule$weights)
  fit <- eval(B, c0, lv)
  ref <- apply(patterns, 1L, function(b) {
    integrate(function(z) vapply(z, function(zz)
      dnorm(zz) * prod(pnorm((2*b-1)*(B[,1]*zz-c0)/exp(lv/2))),
      numeric(1)), -Inf, Inf, rel.tol = 1e-11, abs.tol = 1e-13)$value
  })
  expect_equal(exp(fit$log_probability), ref, tolerance = 1e-9)
  expect_equal(sum(exp(fit$log_probability)), 1, tolerance = 1e-12)
  expect_equal(fit$loglik, sum(counts * log(ref)), tolerance = 1e-9)
  x <- c(B, c0, lv)
  fd <- cpp_fast_grad(function(x) eval(matrix(x[1:3],3,1), x[4:6], x[7:9])$loglik, x)
  expect_equal(c(fit$grad_B, fit$grad_threshold, fit$grad_log_psi), fd, tolerance = 1e-6)
})

test_that("binary likelihood compresses patterns and retains shared factor dependence", {
  y <- rbind(c(0, 1), c(0, 1), c(1, 0), c(1, 1))
  compressed <- binary_response_patterns(y)
  expect_equal(compressed$counts, c(2L, 1L, 1L))
  res <- binary_cfa_full_likelihood(matrix(c(.8,.9),2,1),
    matrix(1,1,1), diag(2), c(0,0), compressed)
  rho <- .8*.9 / sqrt((1+.8^2)*(1+.9^2))
  expected <- c(1/4-asin(rho)/(2*pi), 1/4-asin(rho)/(2*pi),
                1/4+asin(rho)/(2*pi))
  expect_equal(exp(res$log_probability), expected, tolerance = 1e-9)
  expect_error(binary_cfa_full_likelihood(matrix(c(.8,.9),2,1),
    matrix(1,1,1), matrix(c(1,.2,.2,1),2,2), c(0,0), compressed),
    "rectangle")
})

test_that("fixed quadrature score is stable for a rare complete pattern", {
  rule <- binary_normal_rule(2L, 25L)
  B <- matrix(c(.6,.8,-.5,.4),2,2)
  p <- matrix(c(1L,0L),1L,2L)
  res <- cpp_binary_factor_likelihood(B,c(12,-10),c(0,0),p,1,
                                     rule$nodes,rule$weights)
  expect_true(is.finite(res$loglik))
  expect_true(all(is.finite(c(res$grad_B,res$grad_threshold,res$grad_log_psi))))
})
