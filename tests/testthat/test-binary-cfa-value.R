test_that("simple CFA contracted value agrees with the original fixed-rule objective", {
  set.seed(718)
  for(q in 1:2) {
    p <- 3L*q; factor <- rep(seq_len(q),each=3L)
    y <- matrix(rbinom(180*p,1,.37),180,p)
    for(n in c(9L,31L,61L)) {
      fast <- binary_cfa_target(y,factor,n)
      slow <- binary_cfa_target(y,factor,n,value_only=FALSE)
      for(i in seq_len(10L)) {
        x <- fast$start+rnorm(length(fast$start),0,.8)
        expect_equal(fast$log_posterior(x),slow$log_posterior(x),tolerance=1e-11)
      }
      expect_equal(fast$value_diagnostics()$calls,10L)
      expect_equal(fast$value_diagnostics()$fallbacks,0L)
    }
  }
})
test_that("extreme patterns fall back to the log-domain rule", {
  y <- matrix(1L,2,3); a <- binary_cfa_target(y,rep(1L,3),21L)
  x <- a$start; x[1:3] <- c(log(.1),.1,.1);x[4:6] <- 80
  v <- a$log_posterior(x)
  expect_true(is.finite(v))
  expect_equal(v,a$evaluate(x)$value,tolerance=1e-12)
  expect_equal(a$value_diagnostics()$fallbacks,1L)
})
