test_that("profile proposal density matches interpolated conditional law",{
  S<-matrix(c(1,.6,.6,2),2);H<-solve(S);m<-c(.5,-1)
  target<-list(evaluate=function(x) {
    d<-x-m;list(value=-sum(d*(H%*%d))/2,grad=-as.numeric(H%*%d))
  })
  a<-binary_profile_laplace(target,m,S,1L,seq(-6,6,length.out=49)+m[1])
  z<-rbind(m,c(m[1]+.25,m[2]+.15),c(m[1]+10,m[2]))
  ref<-apply(z[1:2,,drop=FALSE],1,function(x)
    target$evaluate(x)$value-log(2*pi)-log(det(S))/2)
  expect_equal(binary_profile_logq(a,z)[1:2],unname(ref),tolerance=1e-7)
  expect_equal(binary_profile_logq(a,z)[3],-Inf)
})
test_that("positive profile mixture corrects the full joint target",{
  skip_if_not_installed("qrng")
  t<-list(evaluate=function(x) {
    r<-x[2]-x[1]^2;list(value=-x[1]^2/2-r^2/2,
                          grad=c(-x[1]+2*x[1]*r,-r))
  })
  a<-binary_profile_laplace(t,c(0,0),diag(2),1L,seq(-5,5,length.out=21))
  # Add a bounded non-Gaussian conditional perturbation, which cannot
  # be accounted for by the carrier alone. Compare independent quadrature.
  lp<-function(x)t$evaluate(x)$value+.4*cos(x[2]-x[1]^2)
  b<-binary_profile_importance(lp,binary_identity_warp(2),list(a),
       c(0,0),diag(2),n=2048L,reps=4L,seed=30L)
  logZ<-log(2*pi)+log(integrate(function(x)dnorm(x)*exp(.4*cos(x)),
         -Inf,Inf,rel.tol=1e-10)$value)
  expect_lt(abs(b$logZ-logZ),.04)
  expect_equal(sum(b$w),1,tolerance=1e-12)
  expect_true(all(b$w>0))
  expect_equal(b$nodes,16384L)
  expect_true(all(is.finite(b$mcse)))
  expect_true(all(is.finite(b$sd_mcse)))
})
