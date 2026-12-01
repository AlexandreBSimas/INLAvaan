test_that("positive conditional quadrature preserves non-Gaussian marginal", {
  lp <- function(x) 2*x[1]-exp(x[1]) +
      dnorm(x[2],0.4*x[1]+0.3*tanh(x[1]),0.8,log=TRUE)
  S <- matrix(c(0.5,0.2,0.2,0.72),2,2)
  out <- binary_positive_marginal(lp,c(log(2),0.4*log(2)),
      S,1L,seq(-14,4,length.out=801),order=31L)
  expect_equal(out$mean,digamma(2),tolerance=1e-6)
  expect_equal(out$sd,sqrt(trigamma(2)),tolerance=1e-6)
  expect_lt(out$skewness,0)
  expect_true(all(out$density>=0))
  expect_equal(tail(out$cdf,1),1)
})
