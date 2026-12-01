test_that("reported moments agree with integration at severe skewness", {
  for (a in c(-30,-10,0,10,30)) {
    for (g in list(identity,exp,tanh)) {
      xi <- .3; om <- .8
      ans <- sn_moments_ginv(xi,om,a,native_marginal_transform(g),g)
      f <- function(z) 2*dnorm(z)*pnorm(a*z)
      e <- integrate(function(z) g(xi+om*z)*f(z),-12,12,rel.tol=1e-10)$value
      v <- integrate(function(z) (g(xi+om*z)-e)^2*f(z),-12,12,rel.tol=1e-10)$value
      expect_equal(ans$mean,e,tolerance=1e-8)
      expect_equal(ans$sd,sqrt(v),tolerance=1e-8)
    }
  }
})
test_that("sparse prior gradient is assembled in unrestricted coordinates", {
  cache <- list(free_id=c(1L,3L),trans_type=c(0L,0L),prior_type=c(1L,1L),
    p1=c(0,1),p2=c(2,3),is_sd_prior=c(FALSE,FALSE),is_prec_prior=c(FALSE,FALSE),
    prior_names=c("a","b"))
  x <- c(.5,2,-1)
  fd <- cpp_fast_grad(function(z) prior_logdens_vectorized(z,cache),x)
  expect_equal(prior_grad_full(x,cache),as.numeric(fd),tolerance=1e-7)
  expect_equal(as.numeric(prior_grad_vectorized(x,cache)),as.numeric(fd[c(1,3)]),tolerance=1e-7)
})
