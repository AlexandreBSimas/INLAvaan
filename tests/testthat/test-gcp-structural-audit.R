test_that("zero-valued free Cholesky coordinates are not fill-in positions", {
  p <- 3L; ids <- which(lower.tri(matrix(0,p,p)))
  th <- c(.9,.8,0)
  L <- diag(3:1,p); L[ids] <- th
  expect_equal(gcp_to_corr(th,p,ids),cov2cor(solve(tcrossprod(L))),tolerance=1e-12)
  expect_equal(gcp_with_jac_dense(th,p)$J,gcp_jac_corr(th,p,ids),tolerance=1e-7)
})
test_that("precision graph does not guarantee SEM covariance graph", {
  ids <- c(2L,6L)
  C <- gcp_to_corr(c(2,2),3L,ids)
  C[1,3] <- C[3,1] <- 0
  expect_lt(min(eigen(C,symmetric=TRUE,only.values=TRUE)$values),-.27)
  D <- gcp_covcorr(c(2,2),3L,ids)$C
  expect_equal(D[1,3],0,tolerance=1e-12)
  expect_gt(min(eigen(D,symmetric=TRUE,only.values=TRUE)$values),0)
})
test_that("covariance-graph prototype is positive definite with accurate pullback", {
  set.seed(731)
  for (p in 3:6) {
    ids <- which(lower.tri(matrix(0,p,p)))
    ids <- sort(sample(ids,ceiling(length(ids)/2)))
    th <- rnorm(length(ids),sd=2)
    res <- gcp_covcorr(th,p,ids)
    fixed <- setdiff(which(lower.tri(matrix(0,p,p))),ids)
    expect_true(all(abs(res$C[fixed])<1e-12))
    expect_gt(min(eigen(res$C,symmetric=TRUE,only.values=TRUE)$values),0)
    J <- vapply(seq_along(th),function(k) {
      a <- b <- th; a[k]<-a[k]+1e-5; b[k]<-b[k]-1e-5
      (gcp_covcorr(a,p,ids,want_J=FALSE)$C[ids]-
        gcp_covcorr(b,p,ids,want_J=FALSE)$C[ids])/2e-5
    },numeric(length(ids)))
    expect_equal(res$J,J,tolerance=1e-7)
  }
})
test_that("adaptive positive marginal integrates a curved conditional ridge", {
  lp <- function(x) 2*x[1]-exp(x[1])+dnorm(x[2],.4*x[1]+.3*tanh(x[1]),.8,log=TRUE)
  S <- matrix(c(.5,.2,.2,.72),2,2)
  out <- binary_adaptive_marginal(lp,c(log(2),.4*log(2)),S,1L,
         seq(-12,4,length.out=401),order=9L)
  expect_equal(out$mean,digamma(2),tolerance=1e-6)
  expect_equal(out$sd,sqrt(trigamma(2)),tolerance=1e-6)
  expect_lt(max(out$mode_residual),1e-4)
})


test_that("sparse precision GCP Jacobian differentiates structural fill-in", {
  set.seed(791)
  for (p in 3:7) {
    ids <- sort(sample(which(lower.tri(matrix(0,p,p))),p-1L))
    for (s in c(0,.3,1,2)) {
      th <- s*rnorm(length(ids))
      th[1L] <- 0
      a <- gcp_with_jac_dense(th,p,iLtheta=ids)
      fd <- gcp_jac_corr(th,p,ids,h=1e-5)
      expect_equal(a$C,gcp_to_corr(th,p,ids),tolerance=1e-12)
      expect_lt(max(abs(a$J-fd)),1e-7)
    }
  }
})
