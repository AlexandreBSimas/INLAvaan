test_that("fixed covariance scaling metadata retains both fixed and free factors", {
  p<-list(lhs=c("a","b","a"),rhs=c("a","b","b"),op=rep("~~",3),
    group=rep(1L,3),mat=c("theta_var","theta_var","theta_cov"),
    free=c(0L,1L,2L),parstart=c(log(4),log(9),atanh(.5)),
    ginv=list(exp,exp,tanh))
  a<-native_covariance_meta(p,2:3)
  expect_equal(a$a,c(0L,0L));expect_equal(a$b,c(0L,1L))
  expect_equal(a$scale,c(1,2));expect_true(a$mixed)
  p$free<-c(0L,0L,1L)
  b<-native_covariance_meta(p,3L)
  expect_equal(b$a,0L);expect_equal(b$b,0L);expect_equal(b$scale,6)
  p$free<-1:3
  c<-native_covariance_meta(p,1:3)
  expect_equal(c$a,c(0L,0L,1L));expect_equal(c$b,c(0L,0L,2L))
  expect_equal(c$scale,rep(1,3));expect_false(c$mixed)
})
