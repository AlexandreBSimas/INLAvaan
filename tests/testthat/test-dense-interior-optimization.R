test_that("auxiliary dense correlation chart preserves original coordinates and score",{
  p<-list(lhs=c("a","b","c","a","a","b"),rhs=c("a","b","c","b","c","c"),
    op=rep("~~",6),group=rep(1L,6),free=1:6,
    mat=c(rep("psi_var",3),rep("psi_cov",3)))
  ch<-dense_interior_optimization_chart(p,6L)
  th<-c(log(c(2,3,4)),atanh(c(.2,-.3,.4)))
  z<-ch$encode(th);a<-ch$decode(z)
  expect_equal(a$theta,th,tolerance=1e-12)
  g<-c(.2,-.1,.4,1.1,-.7,.9)
  expect_equal(ch$pullback(g,a),cpp_fast_grad(function(v)sum(g*ch$decode(v,FALSE)$theta),
    z,1e-5),tolerance=1e-7)
  for(s in c(-4,-1,0,1,4)) {
    b<-ch$decode(z+s*c(0,0,0,1,-2,3))
    C<-diag(3);C[lower.tri(C)]<-tanh(b$theta[4:6]);C<-C+t(C)-diag(3)
    expect_true(scientific_covariance_ok(C))
  }
  fn<-function(v)sum((v-th)^2)/2
  gr<-function(v)v-th
  a<-inlavaan_interior_retry(fn,gr,p,list(rep(0,6)),tol=1e-6)
  expect_equal(a$status,"STATIONARY")
  expect_equal(a$par,th,tolerance=1e-6)
  p$free[6]<-5L
  expect_null(dense_interior_optimization_chart(p,5L))
})
