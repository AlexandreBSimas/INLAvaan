# Separate experimental SEM candidate. No automatic ordinary native dispatch.
test_that("general SEM ABI accepts a one-owner full-joint Gaussian target",{
  skip_on_cran()
  X<-matrix(c(-1,0,1,2),ncol=1)
  d<-list(X=X,mask=matrix(1L,4,1),owners=matrix(c(2,1,2,1,1),1),
    slots=matrix(c(2,0,0,0,0),1),names="v",ids=1L,q=0L,mean_mode=0L,
    measure="literal_U",source_commit="152d5e398a10c34584bcffdb390b905c2759493c")
  z<-r16_sem_probe(d,0)
  expect_identical(z$status,0L)
  expect_equal(z$loglik,sum(dnorm(X,log=TRUE)),tolerance=1e-12)
  expect_equal(z$logprior,dgamma(1,2,1,log=TRUE),tolerance=1e-12)
  expect_equal(unname(z$score),.5*(sum(X^2)-length(X))+1,tolerance=1e-12)
  expect_false(z$normalized_evidence_certified)
  f<-r16_sem_probe(d,0,TRUE)
  expect_identical(f$status,0L)
  if(f$status==0L){
    expect_lt(f$info[["stationarity"]],3e-7)
    expect_lt(max(abs(f$H%*%f$cov-1)),1e-8)
    expect_identical(names(f$mode),"v")
  }
})
test_that("general SEM translator keeps fixed factor variance and exact scientific owner order",{
  skip_on_cran()
  set.seed(1601)
  n<-80L;g<-rnorm(n)
  data<-data.frame(y1=g+rnorm(n),y2=.8*g+rnorm(n),y3=1.2*g+rnorm(n))
  fit<-acfa("f =~ y1+y2+y3",data,std.lv=TRUE,meanstructure=FALSE,
    fixed.x=FALSE,conditional.x=FALSE,control=inlavaan_control(centring=FALSE),
    dp=priors_for(lambda="normal(0,2)",theta="gamma(2,1)[prec]"),
    test="none",silent=TRUE,vb_correction=FALSE,marginal_method="gaussian",nsamp=8L,cores=1L)
  z<-r16_sem_matched_probe(fit,fit=TRUE)
  expect_identical(z$descriptor$mean_mode,1L)
  expect_identical(z$descriptor$names,names(coef(fit)))
  expect_true(all(z$fixed_points$status==0L))
  expect_lt(max(z$fixed_points$ll_gap),1e-8)
  expect_lt(max(z$fixed_points$prior_gap),1e-8)
  expect_lt(max(z$fixed_points$scaled_score_gap),1e-8)
  expect_identical(z$native$status,0L)
  if(z$native$status==0L){
    expect_false(z$native$normalized_evidence_certified)
    expect_lt(max(abs(z$native$H%*%z$native$cov-diag(length(z$native$mode)))),1e-8)
  }
})
