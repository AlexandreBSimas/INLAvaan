test_that("prior support mass integrates the existing ordinary and GCP chain kernels",{
  skip_if_not_installed("qrng")
  mod<-"f =~ x1+x2+x3+x4+x5\nx1 ~~ x2\nx2 ~~ x3\nx1 ~~ 1*x1\nx2 ~~ 1*x2\nx3 ~~ 1*x3"
  f<-lavaan::cfa(mod,lavaan::HolzingerSwineford1939,do.fit=FALSE)
  for(g in c(FALSE,TRUE)) {
    p<-inlavaanify_partable(f@ParTable,lavdata=f@Data,lavoptions=f@Options,use_gcp=g)
    plan<-prior_support_plan(p,f@Model)
    expect_equal(length(plan$ordinary)+length(plan$gcp),2L)
    a<-prior_support_mass(plan,2048L,4L,seed=80L)
    expect_lt(abs(a$probability-pi/4),.02)
    expected<-(if(g)1 else (1-1e-6)^2)*pi/4
    expect_lt(abs(exp(a$log_mass)-expected),.02)
    expect_true(all(a$counts>0&a$counts<a$n))
    p$prior[which(p$free>0L)[1]]<-NA_character_
    expect_error(prior_support_plan(p,f@Model),"Complete proper prior")
  }
})
test_that("prior support mass flags a zero or all-valid sample rather than claiming a bound",{
  p<-list(d=1L,log_rect_mass=0,log_rect_mass_r=0,
    transform=identity,check=function(x)rep(TRUE,nrow(x)))
  a<-prior_support_mass(p,n=32L,reps=2L,method="iid")
  expect_equal(a$probability,1)
  expect_equal(a$status,"BOUNDARY_OR_RARE_EVENT_REVIEW")
  p$check<-function(x)rep(FALSE,nrow(x))
  a<-prior_support_mass(p,n=32L,reps=2L,method="iid")
  expect_equal(a$log_mass,-Inf)
  expect_equal(a$status,"BOUNDARY_OR_RARE_EVENT_REVIEW")
})
