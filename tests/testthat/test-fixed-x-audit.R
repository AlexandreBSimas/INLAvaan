test_that("complete fixed-x mediation native objective is conditional", {
  set.seed(73109)
  x <- rnorm(250); m <- .5*x+rnorm(250); y <- .2*x+.7*m+rnorm(250)
  dat <- data.frame(x=x,m=m,y=y)
  mod <- "m ~ a*x\ny ~ b*m+c*x\nab := a*b"
  fit <- lavaan::sem(mod,dat,fixed.x=TRUE,test="none")
  b <- native_lisrel_backend_extract(fit)
  expect_true(is.finite(b$groups[[1]]$loglik_x))
  expect_lt(b$groups[[1]]$loglik_x,0)
  z <- lavaan___lav_model_get_parameters(fit@Model,type="free")
  for (h in c(0,1e-4,1e-3)) {
    zz <- z+h*sin(seq_along(z))
    a <- cpp_lisrel_loglik_and_grad(b,zz)
    r <- inlav_model_loglik(zz,fit@Model,fit@SampleStats,fit@Data,fit@Options,fit@Cache)
    expect_equal(a$loglik,r,tolerance=1e-9)
    expect_equal(cpp_lisrel_loglik(b,zz),r,tolerance=1e-9)
    fd <- cpp_fast_grad(function(v) inlav_model_loglik(v,fit@Model,
      fit@SampleStats,fit@Data,fit@Options,fit@Cache),zz)
    expect_lt(max(abs(a$grad-fd)/(1+abs(fd))),1e-4)
  }
})
