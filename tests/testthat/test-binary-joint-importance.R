test_that("binary CFA integration warp has correct Jacobian", {
  w <- binary_cfa_warp(rep(1:2,each=3))
  z <- seq(-.7,.6,length.out=13)
  expect_equal(w$forward(w$inverse(z)),z,tolerance=1e-12)
  J <- vapply(seq_along(z),function(i) {
    a<-b<-z;a[i]<-a[i]+1e-5;b[i]<-b[i]-1e-5
    (w$inverse(a)-w$inverse(b))/2e-5
  },numeric(length(z)))
  expect_equal(w$log_jac_inverse(z),as.numeric(determinant(J,logarithm=TRUE)$modulus),tolerance=1e-8)
})
test_that("Student mixture evaluates normalized densities in batches", {
  p <- binary_t_mixture(matrix(c(0,0),1),list(diag(2)),1,df=7)
  z <- rbind(c(0,0),c(1,2),c(-1,.3))
  ref <- lgamma(4.5)-lgamma(3.5)-log(7*pi)-4.5*log1p(rowSums(z*z)/7)
  expect_equal(p$logq_batch(z),ref,tolerance=1e-12)
  expect_equal(p$logq(z[2,]),ref[2],tolerance=1e-12)
})
test_that("joint positive integration estimates Gaussian moments and evidence", {
  lp <- function(x) sum(dnorm(x,log=TRUE))
  a <- binary_joint_importance(lp,c(0,0),diag(2),pilot_n=2048L,
              final_n=4096L,reps=4L,components=3L,seed=818L)
  expect_lt(max(abs(a$mean)),.06)
  expect_lt(max(abs(a$sd-1)),.06)
  expect_lt(abs(a$log_evidence),.06)
  expect_equal(sum(a$weights),1,tolerance=1e-12)
  expect_true(all(a$weights>0))
  expect_gt(a$ess,1000)
})
