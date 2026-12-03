test_that("identified binary CFA target has normalized-coordinate prior and correct score", {
  set.seed(173)
  y <- matrix(sample(0:1,240,TRUE),40,6)
  t <- binary_cfa_target(y,rep(1:2,each=3),order=17L)
  z <- t$start; z[length(z)] <- .4
  z[2] <- -.7; z[5] <- .9
  e <- t$evaluate(z); u <- t$unpack(z)
  expect_equal(diag(u$Phi),c(1,1),tolerance=1e-12)
  expect_gt(min(eigen(u$Phi,symmetric=TRUE)$values),0)
  expect_true(all(u$loadings[t$marker]>0))
  fd <- cpp_fast_grad(t$log_posterior,z)
  expect_lt(max(abs(fd-e$grad)/(1+abs(fd))),1e-6)
  lp <- sum(dnorm(u$loadings,0,1.5,log=TRUE))+2*log(2)+
    sum(z[t$marker])+sum(dnorm(u$threshold,0,2,log=TRUE))+
    dnorm(z[length(z)],0,1,log=TRUE)
  expect_equal(e$logprior,unname(lp),tolerance=1e-12)
  expect_error(binary_cfa_target(y,c(1,1,2,2,2,2)), "three indicators")
})

test_that("full-likelihood binary CFA fit agrees with independent integral and score", {
  set.seed(2917)
  n <- 240; a <- c(.65,.85,.9); th <- c(-.4,.15,.5)
  y <- 1L*(tcrossprod(rnorm(n),a)+matrix(rnorm(n*3),n,3)>
             matrix(th,n,3,byrow=TRUE))
  f <- binary_cfa_fit(y,rep(1L,3),order=31L,refine_order=61L)
  expect_lt(f$diagnostics$stationarity,1e-4+1e-12)
  expect_gt(min(eigen(f$Hessian,symmetric=TRUE)$values),0)
  expect_true(is.finite(f$laplace_log_evidence))
  cp <- f$target$compressed; u <- f$scientific
  ref <- vapply(seq_len(nrow(cp$patterns)),function(i) {
    b <- cp$patterns[i,]
    integrate(function(z) vapply(z,function(x)
      dnorm(x)*prod(pnorm((2*b-1)*(u$loadings*x-u$threshold))),
      numeric(1)), -Inf,Inf,rel.tol=1e-10,abs.tol=1e-12)$value
  },numeric(1))
  expect_equal(f$target$evaluate(f$mode)$loglik,
               sum(cp$counts*log(ref)),tolerance=1e-6)
  expect_lt(max(abs(cpp_fast_grad(f$target$log_posterior,f$mode))),2e-4)
  expect_lt(f$diagnostics$scaled_mode_change,.02)
})

test_that("opt-in CFA score-only path preserves complete evaluator and tail fallback", {
  set.seed(59002L)
  y<-matrix(sample(0:1,160L,replace=TRUE),40L,4L)
  y[1,]<-1L
  a<-binary_cfa_target(y,rep(1L,4L),order=17L)
  b<-binary_cfa_target(y,rep(1L,4L),order=17L,fast_score=TRUE)
  x<-a$start+.1*sin(seq_along(a$start))
  aa<-a$evaluate(x);bb<-b$evaluate_score(x)
  expect_lt(abs(aa$value-bb$value),1e-8)
  expect_lt(max(abs(aa$grad-bb$grad)/(1+abs(aa$grad))),1e-8)
  expect_null(bb$log_probability)
  expect_identical(b$evaluate(x)$log_probability,aa$log_probability)
  before<-b$score_diagnostics()
  expect_identical(b$evaluate_score(x),bb)
  expect_identical(b$score_diagnostics(),before)
  x[5:8]<-60
  aa<-a$evaluate(x);bb<-b$evaluate_score(x)
  expect_equal(b$score_diagnostics()$fallbacks,before$fallbacks+1L)
  expect_true(is.finite(bb$value))
  expect_equal(bb$value,aa$value,tolerance=1e-10)
  expect_equal(bb$grad,aa$grad,tolerance=1e-10)
})
