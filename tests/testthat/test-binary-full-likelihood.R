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
    matrix(1,1,1), matrix(c(1,.2,.2,1),2,2), c(0,0), compressed,
    method = "factor"),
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

test_that("general Gaussian rectangle kernel matches bivariate orthants and its own score", {
  p <- as.matrix(expand.grid(0:1,0:1))
  storage.mode(p) <- "integer"
  counts <- c(3,1,2,4)
  rule <- binary_rectangle_rule(2L,16384L)
  L <- matrix(c(1,.55,0,.9),2,2)
  ev <- function(L,th) cpp_binary_rectangle_likelihood(
    L,th,p,counts,rule$nodes,rule$weights)
  ans <- ev(L,c(0,0))
  rho <- .55/sqrt(.55^2+.9^2)
  ref <- 1/4 + c(1,-1,-1,1)*asin(rho)/(2*pi)
  expect_equal(exp(ans$log_probability),ref,tolerance=2e-4)
  idx <- lower.tri(L,diag=TRUE)
  x <- c(L[idx],.15,-.4)
  obj <- function(x) {
    L[idx] <- x[1:3]
    ev(L,x[4:5])$loglik
  }
  ans <- ev(L,x[4:5])
  fd <- cpp_fast_grad(obj,x)
  expect_equal(c(ans$grad_L[idx],ans$grad_threshold),fd,tolerance=1e-6)
})

test_that("rectangle covariance pullback matches symmetric parameter differences", {
  y <- rbind(c(0,0),c(0,1),c(1,0),c(1,1),c(1,1))
  cp <- binary_response_patterns(y)
  rule <- binary_rectangle_rule(2L,4096L)
  lambda <- matrix(c(.7,.4),2,1)
  Phi <- matrix(1,1,1)
  psi <- function(x) matrix(c(1,x,x,1.4),2,2)
  ev <- function(x) binary_cfa_full_likelihood(lambda,Phi,psi(x),
    c(.2,-.1),cp,rule,method="rectangle")
  ans <- ev(.25)
  fd <- (ev(.25001)$loglik-ev(.24999)$loglik)/.00002
  expect_equal(sum(ans$grad_Psi[cbind(c(1,2),c(2,1))]),fd,tolerance=1e-6)
})

test_that("inner Laplace score differentiates the mode and log determinant", {
  B <- matrix(c(.7,-.4,.8,.3,.2,.9,-.7,.4,-.2,.5,.1,-.5),4,3)
  th <- c(.4,-.8,.3,.1)
  lv <- log(c(1,1.4,.8,.7))
  pat <- rbind(c(1L,0L,1L,0L),c(0L,1L,0L,1L),c(1L,1L,0L,1L))
  counts <- c(2,5,3)
  ev <- function(x) cpp_binary_factor_laplace(
    matrix(x[1:12],4,3),x[13:16],x[17:20],pat,counts,tol=1e-11)
  x <- c(B,th,lv)
  ans <- ev(x)
  fd <- cpp_fast_grad(function(x) ev(x)$loglik,x,1e-5)
  expect_lt(max(ans$mode_residual),1e-9)
  expect_equal(c(ans$grad_B,ans$grad_threshold,ans$grad_log_psi),fd,tolerance=1e-6)
})
