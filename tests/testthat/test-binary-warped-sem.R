test_that("warped CFA score includes the exact change of measure", {
  set.seed(963)
  y<-matrix(rbinom(720,1,.4),120,6)
  t<-binary_cfa_target(y,rep(1:2,each=3),21L)
  w<-binary_cfa_warped_target(t)
  for(i in 1:5) {
    z<-w$start+rnorm(length(w$start),0,.4)
    a<-w$evaluate(z)
    expect_equal(a$value,t$log_posterior(w$warp$inverse(z))+
                 w$warp$log_jac_inverse(z),tolerance=1e-11)
    expect_equal(a$grad,cpp_fast_grad(w$log_posterior,z,1e-5),tolerance=1e-5)
  }
})
test_that("checked mode and curvature match a known Gaussian target", {
  t<-list(evaluate=function(x)list(value=-sum((x-c(1,2))^2)/2,
                                    grad=-(x-c(1,2))))
  a<-binary_checked_mode(t,list(c(0,0),c(4,2)))
  expect_equal(a$mode,c(1,2),tolerance=1e-6)
  expect_equal(a$Sigma,diag(2),tolerance=1e-8)
  expect_equal(a$log_evidence,log(2*pi),tolerance=1e-8)
})
test_that("recursive SEM factor and missing-mask scores match finite differences", {
  set.seed(811)
  M<-rbind(cbind(rep(TRUE,3),rep(FALSE,3)),
    cbind(rep(FALSE,3),rep(TRUE,3)),c(TRUE,TRUE))
  P<-matrix(c(FALSE,TRUE,FALSE,FALSE),2,2)
  y<-matrix(rbinom(140,1,.4),20,7);y[1:3,2]<-NA
  t<-binary_recursive_sem_target(y,M,P,order=31L)
  x<-t$start+.1*sin(seq_along(t$start))
  a<-t$evaluate(x);u<-t$unpack(x)
  expect_true(is.finite(a$value))
  expect_equal(a$grad,cpp_fast_grad(t$log_posterior,x,1e-5),tolerance=1e-5)
  v<-binary_missing_likelihood(u$lambda,u$Phi,u$Psi,u$threshold,t$prepared)
  expect_equal(a$loglik,v$loglik,tolerance=1e-10)
  # Independent tensor quadrature, direct standard-normal factor transform.
  r<-binary_normal_rule(2L,41L)
  B<-u$lambda%*%u$T
  ll<-sum(apply(y,1,function(b) {
    j<-which(!is.na(b));if(!length(j))return(0)
    pr<-pnorm(sweep(r$nodes%*%t(B[j,,drop=FALSE]),2,u$threshold[j],"-")*
                 matrix(2*b[j]-1,nrow(r$nodes),length(j),byrow=TRUE))
    log(sum(r$weights*apply(pr,1,prod)))
  }))
  expect_equal(a$loglik,ll,tolerance=1e-7)
  expect_error(binary_recursive_sem_target(y,M,t(P)),"!any")
})
test_that("recursive SEM rectangle residual and structural scores match differences", {
  set.seed(812)
  M<-rbind(cbind(rep(TRUE,3),rep(FALSE,3)),
    cbind(rep(FALSE,3),rep(TRUE,3)))
  P<-matrix(c(FALSE,TRUE,FALSE,FALSE),2,2)
  y<-matrix(rbinom(48,1,.4),8,6);y[1,1]<-NA
  t<-binary_recursive_sem_target(y,M,P,matrix(c(1,4),1,2),rectangle_n=512L)
  x<-t$start+.15*sin(seq_along(t$start));a<-t$evaluate(x)
  expect_true(is.finite(a$value))
  expect_equal(a$grad,cpp_fast_grad(t$log_posterior,x,1e-5),tolerance=1e-5)
  expect_error(binary_recursive_sem_target(y,M,P,rbind(c(1,2),c(2,4))),"anyDuplicated")
})
