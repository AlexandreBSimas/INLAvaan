test_that("masked value kernel agrees with grouped log-domain likelihood", {
  set.seed(191)
  M<-rbind(cbind(rep(TRUE,3),rep(FALSE,3)),
    cbind(rep(FALSE,3),rep(TRUE,3)),c(TRUE,TRUE))
  P<-matrix(c(FALSE,TRUE,FALSE,FALSE),2,2)
  y<-matrix(rbinom(210,1,.4),30,7);y[sample.int(length(y),25)]<-NA
  y[1,]<-NA
  for(n in c(21L,61L)) {
    fast<-binary_recursive_sem_target(y,M,P,order=n)
    slow<-binary_recursive_sem_target(y,M,P,order=n,value_only=FALSE)
    for(i in 1:6) {
      x<-fast$start+rnorm(length(fast$start),0,.5)
      expect_equal(fast$log_posterior(x),slow$log_posterior(x),tolerance=1e-11)
    }
    expect_equal(fast$value_diagnostics()$calls,6L)
    expect_equal(fast$value_diagnostics()$fallbacks,0L)
  }
  r<-binary_normal_rule(1L,21L)
  expect_equal(cpp_binary_masked_factor_value(matrix(0,2,1),c(0,0),
    matrix(-1L,1,2),3,r$nodes,r$weights),0)
  expect_true(is.na(cpp_binary_masked_factor_value(matrix(0,2,1),c(80,80),
    matrix(1L,1,2),1,r$nodes,r$weights)))
})
test_that("conditional profile mixture preserves defense and conditional mode", {
  S<-matrix(c(1,.6,.6,1),2);H<-solve(S)
  t<-list(evaluate=function(x)list(value=-sum(x*(H%*%x))/2,grad=-as.numeric(H%*%x)))
  p<-binary_t_mixture(rbind(c(0,0),c(0,0)),list(4*S,S),c(.25,.75))
  a<-binary_profile_proposal(t,c(0,0),S,p,1L,offsets=c(-3,3))
  expect_equal(a$weights[1],p$weights[1],tolerance=1e-14)
  expect_equal(sum(a$weights),1,tolerance=1e-14)
  expect_equal(a$centers[3:4,],rbind(c(-3,-1.8),c(3,1.8)),tolerance=1e-6)
  expect_true(all(vapply(a$profiles,function(x)x$result$status=="PASS",logical(1))))
})
