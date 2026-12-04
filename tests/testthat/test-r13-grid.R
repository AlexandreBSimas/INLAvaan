test_that("finite-grid quantiles invert the piecewise-linear density", {
  skip_on_cran()
  # density f(x)=2*x on [0,1], F(x)=x^2
  z<-data.frame(name="x",method="triangular",x=c(0,1),y=c(0,2))
  r<-seq(.01,.99,length.out=99L)
  m<-r11_comparison_metrics(z,r)
  expect_equal(m$median_error+as.numeric(quantile(r,.5)),sqrt(.5),tolerance=1e-12)
  expect_equal(m$q025_error+as.numeric(quantile(r,.025)),sqrt(.025),tolerance=1e-12)
  expect_equal(m$approx_mean,2/3,tolerance=1e-12)
})
