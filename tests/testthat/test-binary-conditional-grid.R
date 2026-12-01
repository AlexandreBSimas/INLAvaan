test_that("conditional rules have normalized positive weights and correct proposal density", {
  r <- binary_conditional_qmc_rule(3,128,c(.17,.36,.49),scale=2)
  expect_equal(sum(r$weights),1,tolerance=1e-12)
  expect_true(all(r$weights>0))
  expect_equal(exp(r$logq),.5*apply(dnorm(r$z),1,prod)+
    .5*apply(dnorm(r$z,sd=2),1,prod),tolerance=1e-12)
  expect_equal(nrow(r$z),256L)
})
test_that("shared conditional carrier integrates a curved Gaussian conditional", {
  lp <- function(x) dnorm(x[1],log=TRUE)+dnorm(x[2],.3*x[1]^2,.8,log=TRUE)
  gr <- function(x) {
    e <- x[2]-.3*x[1]^2
    c(-x[1]+.6*x[1]*e/.64,-e/.64)
  }
  grid <- seq(-6,6,length.out=121)
  rules <- list(gh1=binary_conditional_gh_rule(1,1),
    gh5=binary_conditional_gh_rule(1,5),
    qmc=binary_conditional_qmc_rule(1,1024,.27))
  a <- binary_conditional_grid(lp,c(0,0),diag(c(1,.64)),1,grid,rules,gr)
  expect_lt(max(a$mode_residual),1e-4)
  expect_equal(a$results$gh1$density,a$results$gh5$density,tolerance=1e-7)
  expect_equal(a$results$gh5$sd,1,tolerance=1e-6)
  expect_equal(a$results$gh5$log_normalizer,0,tolerance=1e-6)
  expect_lt(max(abs(a$results$qmc$cdf-pnorm(grid))),.005)
})
