test_that("masked reverse score matches grouped log-domain objective and score", {
  set.seed(621)
  M<-rbind(cbind(rep(TRUE,3),rep(FALSE,3)),
           cbind(rep(FALSE,3),rep(TRUE,3)),c(TRUE,TRUE))
  P<-matrix(c(FALSE,TRUE,FALSE,FALSE),2,2)
  y<-matrix(rbinom(350,1,.4),50,7);y[sample.int(length(y),60)]<-NA
  y[1,]<-NA
  for(n in c(21L,61L)) {
    a<-binary_recursive_sem_target(y,M,P,order=n,fast_score=TRUE)
    b<-binary_recursive_sem_target(y,M,P,order=n,fast_score=FALSE,value_only=FALSE)
    for(i in 1:8) {
      x<-a$start+rnorm(length(a$start),0,.6)
      u<-a$evaluate(x);v<-b$evaluate(x)
      expect_equal(u$value,v$value,tolerance=1e-11)
      expect_equal(u$grad,v$grad,tolerance=1e-9)
    }
    expect_equal(a$score_diagnostics()$calls,8L)
    expect_equal(a$score_diagnostics()$fallbacks,0L)
  }
  rule<-binary_normal_rule(1L,21L)
  a<-cpp_binary_masked_factor_score(matrix(0,2,1),c(80,80),
      matrix(1L,1,2),1,rule$nodes,rule$weights)
  expect_false(a$ok)
  b<-cpp_binary_masked_factor_score(matrix(0,2,1),c(0,0),
      matrix(-1L,1,2),1,rule$nodes,rule$weights)
  expect_true(b$ok)
  expect_equal(b$loglik,0)
  expect_equal(sum(abs(b$grad_B))+sum(abs(b$grad_threshold)),0)
})
test_that("profile sampling handles effectively zero probability intervals", {
  skip_if_not_installed("qrng")
  g<-seq(-6,6,length.out=25)
  a<-list(grid=g,j=1L,k=2L,d=2L,mu=matrix(0,25,1),
     cholcov=rep(list(matrix(1,1,1)),25),
     logm=c(rep(-1000,3),-g[4:19]^2/2,rep(-1000,6)),
     loggap=rep(0,25),residual=rep(0,25))
  b<-binary_profile_laplace_draw(a,4096L,19L)
  expect_true(all(is.finite(b$x)))
  expect_equal(sum(b$w),1,tolerance=1e-14)
})
