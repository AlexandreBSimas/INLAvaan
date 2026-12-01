test_that("normalized variance priors match native scan and independent calculus", {
  for (family in c("normal","gamma")) for (scale in c("var","sd","prec")) {
    prior <- paste0(family,"(1.2,0.7)[",scale,"]")
    pt <- list(prior=prior,free=1L,mat="psi_var",names="v")
    cache <- prepare_priors_for_optim(pt)
    power <- switch(scale,var=1,sd=.5,prec=-1)
    reference <- function(th) {
      u <- exp(power*th)
      d <- if(family=="normal") dnorm(u,1.2,.7,log=TRUE)-pnorm(1.2/.7,log.p=TRUE) else dgamma(u,1.2,.7,log=TRUE)
      d+power*th+log(abs(power))
    }
    x <- seq(-3,3,length.out=21)
    val <- vapply(x,prior_logdens_vectorized,numeric(1),cache=cache)
    expect_equal(val,reference(x),tolerance=1e-10)
    native <- cpp_prior_logdens_vec(matrix(x,ncol=1),0L,cache$trans_type,
      cache$prior_type,cache$p1,cache$p2,cache$is_sd_prior,cache$is_prec_prior,1L)
    expect_equal(as.numeric(native),reference(x),tolerance=1e-10)
    for (z in x) {
      fd <- (reference(z+1e-5)-reference(z-1e-5))/2e-5
      expect_equal(as.numeric(prior_grad_full(z,cache)),fd,tolerance=1e-6)
    }
    expect_equal(integrate(function(z) exp(reference(z)),-30,30)$value,1,tolerance=1e-5)
  }
})
test_that("variance prior parser rejects ambiguous and invalid scales", {
  pt <- list(prior="beta(2,2)[var]",free=1L,mat="psi_var",names="v")
  expect_error(prepare_priors_for_optim(pt),"variance-prior")
  pt$prior <- "normal(0,1)[sd]";pt$mat <- "lambda"
  expect_error(prepare_priors_for_optim(pt),"variance-prior")
  pt$prior <- "normal(0,-1)"
  expect_error(prepare_priors_for_optim(pt),"hyperparameters")
})
