test_that("maximum determinant inverse preserves legacy sparse edge coordinates",{
  C<-matrix(c(1,.3,0,.3,1,-.4,0,-.4,1),3)
  a<-gcp_complete_inverse(C,c(2L,6L))
  expect_equal(a$C[1,3],-.12,tolerance=1e-12)
  expect_lt(abs(solve(a$C)[1,3]),1e-10)
  expect_equal(gcp_to_corr(a$theta,3,c(2L,6L))[c(2L,6L)],c(.3,-.4),
    tolerance=1e-10)
  # Nonchordal 4-cycle, two nonedge completions.
  ix<-c(2L,4L,7L,12L);D<-diag(4);D[ix]<-c(.3,-.25,.2,.4)
  D<-D+t(D)-diag(4)
  b<-gcp_complete_inverse(D,ix)
  expect_lt(b$residual,1e-10)
  expect_equal(gcp_to_corr(b$theta,4,ix)[ix],D[ix],tolerance=1e-9)
  expect_true(all(eigen(b$C,symmetric=TRUE,only.values=TRUE)$values>0))
})
test_that("scientific prior draws match prior support and correct GCP roundtrip",{
  mod<-"f =~ x1+x2+x3+x4+x5\nx1 ~~ x2\nx2 ~~ x3\nx1 ~~ 1*x1\nx2 ~~ 1*x2\nx3 ~~ 1*x3"
  f<-lavaan::cfa(mod,lavaan::HolzingerSwineford1939,do.fit=FALSE)
  for(g in c(FALSE,TRUE)){
    pt<-inlavaanify_partable(f@ParTable,lavdata=f@Data,lavoptions=f@Options,use_gcp=g)
    plan<-prior_support_plan(pt,f@Model)
    set.seed(201)
    a<-scientific_prior_draws(pt,f@Model,1024L,plan)
    ix<-c(plan$ordinary,plan$gcp)
    expect_true(all(plan$check(a$x_samp)))
    expect_equal(nrow(a$x_samp),1024L)
    expect_lt(a$support$roundtrip_gap,1e-9)
    expect_lt(abs(mean(rowSums(a$x_samp[,ix,drop=FALSE]^2))-.5),.035)
    expect_lt(abs(mean(a$x_samp[,ix]^2)-.25),.025)
    expect_lt(abs(a$support$rejection_fraction-(1-pi/4)),.04)
  }
})
