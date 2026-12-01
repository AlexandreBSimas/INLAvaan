test_that("observed binary likelihood equals independent marginal integrals", {
  y<-rbind(c(1,0,NA),c(1,0,NA),c(NA,1,1),c(1,NA,NA),c(NA,NA,NA),c(0,1,0))
  B<-matrix(c(.6,-.7,.9),3,1);th<-c(.2,-.1,.4);Phi<-matrix(1,1,1)
  prep<-binary_prepare_missing(y,1L,method="factor",order=61L)
  ev<-function(x)binary_missing_likelihood(matrix(x[1:3],3,1),Phi,diag(3),x[4:6],prep)
  ans<-ev(c(B,th))
  ref<-sum(apply(y,1,function(b) {
    j<-which(!is.na(b));if(!length(j))return(0)
    log(integrate(function(z)vapply(z,function(zz)dnorm(zz)*
        prod(pnorm((2*b[j]-1)*(B[j,1]*zz-th[j]))),numeric(1)),
        -Inf,Inf,rel.tol=1e-11)$value)
  }))
  expect_equal(ans$loglik,ref,tolerance=1e-9)
  expect_equal(ans$all_missing,1L)
  expect_equal(c(ans$grad_lambda,ans$grad_threshold),
               cpp_fast_grad(function(x)ev(x)$loglik,c(B,th)),tolerance=1e-6)
})
test_that("missing rectangle gradients embed in full covariance coordinates", {
  y<-rbind(c(1,0,NA),c(NA,1,1),c(0,NA,1),c(NA,NA,NA))
  B<-matrix(c(.6,-.7,.9),3,1);th<-c(.2,-.1,.4);Phi<-matrix(1,1,1)
  prep<-binary_prepare_missing(y,1L,method="rectangle",rectangle_n=4096L)
  ev<-function(v) {
    S<-diag(3);S[1,2]<-S[2,1]<-v
    binary_missing_likelihood(B,Phi,S,th,prep)
  }
  ans<-ev(.2)
  expect_equal(2*ans$grad_Psi[1,2],(ev(.20001)$loglik-ev(.19999)$loglik)/.00002,tolerance=1e-6)
  expect_equal(ans$residual_score,"symmetric")
  prep0<-binary_prepare_missing(matrix(NA_real_,2,3),1L,method="factor")
  zero<-binary_missing_likelihood(B,Phi,diag(3),th,prep0)
  expect_equal(zero$loglik,0)
  expect_equal(sum(abs(zero$grad_lambda))+sum(abs(zero$grad_Phi))+sum(abs(zero$grad_Psi))+sum(abs(zero$grad_threshold)),0)
})
