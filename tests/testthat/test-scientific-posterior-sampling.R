test_that("fixed carrier rejection returns exact count and matching rows", {
  set.seed(8)
  draw<-function(n) {
    z<-matrix(rnorm(n*2),n,2)
    list(x_samp=z,theta_samp=2*z)
  }
  a<-support_conditioned_draws(draw,function(x)x[,1]>0,2000L)
  expect_equal(nrow(a$x_samp),2000L)
  expect_true(all(a$x_samp[,1]>0))
  expect_equal(a$theta_samp,2*a$x_samp)
  expect_lt(abs(mean(a$x_samp[,1])-sqrt(2/pi)),.05)
  expect_true(a$support$rejection_fraction>.4 && a$support$rejection_fraction<.6)
  expect_false(a$support$evidence_corrected)
  expect_error(support_conditioned_draws(draw,function(x)rep(FALSE,nrow(x)),8L,2L),
    "exhausted budget")
})
test_that("scientific draw checker agrees with installed lavaan covariance blocks",{
  f<-lavaan::cfa("f =~ x1+x2+x3+x4+x5\nx1 ~~ x2\nx2 ~~ x3",
    lavaan::HolzingerSwineford1939,do.fit=FALSE)
  x<-coef(f);p<-lavaan::parTable(f)
  a<-p$free[p$lhs=="x1"&p$rhs=="x2"&p$op=="~~"]
  b<-p$free[p$lhs=="x2"&p$rhs=="x3"&p$op=="~~"]
  v<-p$free[p$lhs%in%c("x1","x2","x3")&p$lhs==p$rhs&p$op=="~~"]
  X<-matrix(rep(x,each=3),3);X[,v]<-1
  X[,a]<-c(0,.9,.3);X[,b]<-c(0,.9,.3)
  check<-scientific_draw_support_checker(f@Model)
  oracle<-apply(X,1,function(x)scientific_lavmodel_support(
    lavaan::lav_model_set_parameters(f@Model,x)))
  expect_identical(check(X),oracle)
  expect_identical(check(X),c(TRUE,FALSE,TRUE))
})
test_that("deterministic Gaussian components are not jittered",{
  expect_equal(scientific_gaussian_noise(diag(c(0,0))),c(0,0))
  A<-matrix(1,2,2);z<-scientific_gaussian_noise(A)
  expect_equal(z[1],z[2],tolerance=1e-12)
  expect_error(scientific_gaussian_noise(matrix(c(1,2,2,1),2)),"Invalid scientific covariance")
})
