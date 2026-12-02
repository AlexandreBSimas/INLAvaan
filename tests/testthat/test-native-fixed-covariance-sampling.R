test_that("Newton polishing improves actual stationarity", {
  H<-matrix(c(4,1,1,2),2);m<-c(2,-1)
  fn<-function(x)sum((x-m)*(H%*%(x-m)))/2
  gr<-function(x)as.numeric(H%*%(x-m))
  a<-inlavaan_polish_mode(fn,gr,c(2.001,-1.003))
  expect_true(a$converged)
  expect_equal(a$par,m,tolerance=1e-10)
  expect_true(all(diff(a$trace$score)<0))
  expect_true(all(diff(a$trace$value)<=0))
  b<-inlavaan_polish_mode(function(x)-sum(x^2),function(x)-2*x,c(1,1))
  expect_false(b$converged)
  expect_equal(b$status,"indefinite_curvature")
  expect_equal(b$par,c(1,1))
})
test_that("native sampling maps all fixed/free covariance scales exactly", {
  set.seed(718)
  z<-matrix(rnorm(128*5),128,5)
  # Two log variances and three correlations: two free, mixed,
  # and both fixed. Deliberately non-unit fixed variances.
  a<-cpp_sample_batch(z,diag(5),rep(0,5),rep(.5,5),rep(0,5),
        c(1,1,2,2,2),c(0L,0L,1L,0L,0L),c(0L,0L,2L,2L,0L),
        nthreads=1L,cov_fixed_scale=c(1,1,1,2,6))
  x<-a$theta
  v1<-exp(x[,1]);v2<-exp(x[,2])
  expected<-cbind(v1,v2,tanh(x[,3])*sqrt(v1*v2),
    2*tanh(x[,4])*sqrt(v2),6*tanh(x[,5]))
  expect_equal(unname(a$x),unname(expected),tolerance=1e-13)
  expect_error(cpp_sample_batch(z,diag(5),rep(0,5),rep(.5,5),rep(0,5),
      c(1,1,2,2,2),rep(0L,5),rep(0L,5),cov_fixed_scale=c(1,1,1,1,-1)),
      "Invalid fixed covariance scale")
  expect_error(cpp_sample_batch(z,diag(5),rep(0,5),rep(.5,5),rep(0,5),
      c(1,1,2,2,2),c(0L,0L,9L,0L,0L),rep(0L,5)),
      "Invalid covariance variance index")
})
