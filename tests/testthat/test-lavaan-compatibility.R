test_that("lavaan compatibility resolves the installed gradient API", {
  d <- lavaan::HolzingerSwineford1939
  fit <- lavaan::cfa("f =~ x1+x2+x3",d,test="none")
  x <- lavaan___lav_model_get_parameters(fit@Model,type="free")
  expect_equal(as.numeric(x),as.numeric(coef(fit)))
  expect_true(length(lavaan___lav_partable_vnames(fit@ParTable,type="ov"))>=3)
  ll <- function(z) inlav_model_loglik(z,fit@Model,fit@SampleStats,
                                     fit@Data,fit@Options,fit@Cache)
  z <- x + .001*sin(seq_along(x))
  grad <- inlav_model_grad(z,fit@Model,fit@SampleStats,fit@Data,fit@Cache)
  fd <- vapply(seq_along(z),function(i) {
    a <- b <- z; a[i]<-a[i]+1e-5; b[i]<-b[i]-1e-5
    (ll(a)-ll(b))/2e-5
  },numeric(1))
  expect_true(is.finite(ll(z)))
  expect_equal(as.numeric(grad),fd,tolerance=1e-4)
})
test_that("saturated likelihood adapter agrees with a direct normal density", {
  S <- matrix(c(1,.2,.2,1.4),2,2); N <- 30L
  a <- lavaan___lav_mvnorm_loglik_samplestats(sample.mean=c(0,0),
       sample.cov=S,sample.nobs=N,Mu=c(0,0),Sigma=S)
  ref <- -N/2*(2*log(2*pi)+as.numeric(determinant(S,logarithm=TRUE)$modulus)+2)
  expect_equal(as.numeric(a),ref,tolerance=1e-9)
})
