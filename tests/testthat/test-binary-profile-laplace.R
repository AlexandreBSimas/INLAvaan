test_that("profile Laplace integrates a correlated Gaussian joint law",{
  skip_if_not_installed("qrng")
  S<-matrix(c(1,.6,.6,2),2);H<-solve(S);m<-c(.5,-1)
  target<-list(evaluate=function(x) {
    d<-x-m;list(value=-sum(d*(H%*%d))/2,grad=-as.numeric(H%*%d))
  })
  a<-binary_profile_laplace(target,m,S,1L,seq(-6,6,length.out=49)+m[1])
  b<-binary_profile_laplace_draw(a,32768L,19L)
  expect_equal(b$logZ,log(2*pi)+as.numeric(determinant(S,logarithm=TRUE)$modulus)/2,tolerance=1e-7)
  expect_lt(max(abs(colMeans(b$x)-m)),.01)
  expect_lt(max(abs(cov(b$x)-S)),.03)
  expect_equal(sum(b$w),1,tolerance=1e-14)
  expect_lt(b$boundary_ratio,1e-7)
  expect_lt(max(a$residual),1e-5)
})
test_that("profile Laplace tracks a curved conditional mean and high-order offset",{
  skip_if_not_installed("qrng")
  t<-list(evaluate=function(x) {
    r<-x[2]-x[1]^2;list(value=-x[1]^2/2-r^2/2,
                          grad=c(-x[1]+2*x[1]*r,-r))
  })
  a<-binary_profile_laplace(t,c(0,0),diag(2),1L,seq(-6,6,length.out=49),
                             log_high=function(x)t$evaluate(x)$value+.3)
  expect_equal(a$mu[,1],a$grid^2,tolerance=1e-5)
  expect_equal(a$loggap,rep(.3,49),tolerance=1e-12)
  b<-binary_profile_laplace_draw(a,32768L,22L)
  expect_lt(abs(mean(b$x[,2])-1),.03)
  expect_lt(abs(var(b$x[,2])-3),.12)
  expect_equal(b$logZ,log(2*pi)+.3,tolerance=1e-7)
})
