# Exact known curved ridge: the conditional mode of y is b*x^2.
# The joint mode is (0,0), H=I, and the exact x marginal is N(0,1).
test_that("selective marginal fallback uses the original bend threshold and retains unflagged scans", {
  skip_on_cran()
  b<-0.5
  lp<-function(t){x<-t[1];y<-t[2]-b*x*x;-.5*(x*x+y*y)}
  gr<-function(t){x<-t[1];y<-t[2]-b*x*x;c(-x+2*b*x*y,-y)}
  fit<-function(fallback,method="skewnorm",scan="linear"){
    vanilla_core(lp=lp,gr=gr,init=c(x=0,y=0),control=vanilla_control(),
      vb_correction="none",marginals=method,marginal_scan=scan,
      tk_fallback=fallback,cores=1L,silent=TRUE)
  }
  off<-fit(FALSE);on<-fit(TRUE)
  dg<-off$diagnostics$marginals
  expect_identical(unname(dg$marginal_scan),c("linear","linear"))
  expect_gt(dg$ridge_bend[1],0.25)
  expect_lt(dg$ridge_bend[2],0.25)
  expect_identical(unname(on$diagnostics$marginals$marginal_scan),c("laplace","linear"))
  expect_equal(on$mode,off$mode,tolerance=1e-12)
  expect_equal(on$cov,off$cov,tolerance=1e-12)
  expect_equal(on$sn[2,],off$sn[2,],tolerance=1e-12)
  expect_equal(on$scan$logpost[,2],off$scan$logpost[,2],tolerance=1e-12)
  # Exact conditional x marginal height; this is not a general TK error proof.
  expect_lt(max(abs(on$scan$logpost[,1]-on$lp_max+.5*on$scan$z^2)),1e-7)
  expect_lt(max(abs(on$scan$width[,1])),1e-7)
  gauss<-fit(TRUE,method="gaussian")
  expect_null(gauss$scan)
  expect_true(all(is.na(gauss$diagnostics$marginals$marginal_scan)))
  tk0<-fit(FALSE,scan="laplace");tk1<-fit(TRUE,scan="laplace")
  expect_identical(unname(tk1$diagnostics$marginals$marginal_scan),rep("laplace",2L))
  expect_equal(tk1$sn,tk0$sn,tolerance=1e-12)
})
