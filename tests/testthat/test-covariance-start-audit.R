test_that("covariance starts are mapped to correlation before atanh", {
  p <- list(lhs=c("a","b","a","a","b","a"),rhs=c("a","b","b","a","b","b"),
            op=rep("~~",6),group=rep(1:2,each=3),
            free=c(1L,2L,3L,0L,4L,5L),
            mat=rep(c("theta_var","theta_var","theta_cov"),2),
            start=c(4,9,3,16,4,-4))
  v <- partable_covariance_starts(p)
  expect_equal(v,c(4,9,.5,16,4,-.5),tolerance=1e-14)
  p$start[3]<-8
  expect_warning(v<-partable_covariance_starts(p),"Infeasible covariance start")
  expect_equal(v[3],0)
  p$start[1]<-0
  expect_error(partable_covariance_starts(p),"positive variance starts")
})
test_that("correlation second derivative matches the actual inverse map",{
  for(m in c("theta_cov","theta_cor","psi_cov","psi_cor")){
    a<-partable_transform_funcs(m);x<-c(-2,-.5,.3,1.5)
    expect_equal(a$ginv_prime2(x),(a$ginv_prime(x+1e-5)-a$ginv_prime(x-1e-5))/2e-5,
                 tolerance=1e-9)
  }
})
test_that("fixed covariance is not transformed and free start round-trips",{
  skip_if_not_installed("lavaan")
  # Use a lavaan-generated parameter table, replace starts with a
  # well-defined non-unit covariance example. No fitted target altered.
  fit<-lavaan::cfa("f =~ x1+x2+x3+x4+x5\nx1 ~~ x2",lavaan::HolzingerSwineford1939)
  p<-lavaan::parTable(fit)
  a<-which(p$lhs=="x1"&p$rhs=="x1"&p$op=="~~")
  b<-which(p$lhs=="x2"&p$rhs=="x2"&p$op=="~~")
  j<-which(p$lhs=="x1"&p$rhs=="x2"&p$op=="~~")
  stopifnot(length(a)==1,length(b)==1,length(j)==1)
  p$start[c(a,b,j)]<-c(4,9,3)
  q<-inlavaanify_partable(p,lavdata=fit@Data,lavoptions=fit@Options)
  expect_equal(q$parstart[j],atanh(.5),tolerance=1e-14)
  i<-which(q$free>0L)
  x<-pars_to_x(q$parstart[i],q)
  expect_equal(as.numeric(x)[match(j,i)],3,tolerance=1e-14)
  p$free[j]<-0L
  q<-inlavaanify_partable(p,lavdata=fit@Data,lavoptions=fit@Options)
  expect_equal(q$parstart[j],3)
  expect_equal(q$ginv[[j]](3),3)
})
