test_that("covariance classification uses actual group-specific variances",{
  pt<-list(lhs=rep(c("a","b","a"),3),rhs=rep(c("a","b","b"),3),
    op=rep("~~",9),group=rep(1:3,each=3),
    free=c(0L,0L,1L,2L,3L,4L,0L,5L,6L),
    start=c(1,1,.2,4,9,3,2,1,.4),
    mat=rep(c("psi_var","psi_var","psi_cor"),3))
  expect_equal(partable_resolve_covariance_types(pt)[c(3,6,9)],
    c("psi_cor","psi_cov","psi_cov"))
  pt$mat<-sub("psi","theta",pt$mat)
  expect_equal(partable_resolve_covariance_types(pt)[c(3,6,9)],
    c("theta_cor","theta_cov","theta_cov"))
})
test_that("std.lv loading invariance scales later-group latent covariances",{
  fit<-lavaan::cfa("visual =~ x1+x2+x3\ntextual =~ x4+x5+x6\nspeed =~ x7+x8+x9",
    lavaan::HolzingerSwineford1939, group="school",group.equal="loadings",std.lv=TRUE,
    do.fit=FALSE,ceq.simple=TRUE)
  pt<-inlavaanify_partable(fit@ParTable,lavdata=fit@Data,lavoptions=fit@Options)
  a<-which(pt$mat=="psi_cor"&pt$group==1L&pt$free>0)
  b<-which(pt$mat=="psi_cov"&pt$group==2L&pt$free>0)
  expect_length(a,3L);expect_length(b,3L)
  expect_length(which(pt$mat=="psi_cor"&pt$group==2L&pt$free>0),0L)
  r<-which(pt$free>0L&!duplicated(pt$free))
  meta<-native_covariance_meta(pt,r)
  k<-match(b,r)
  expect_true(all(meta$a[k]>0L&meta$b[k]>0L))
  th<-pt$parstart[r]
  th[unique(c(meta$a[k],meta$b[k]))]<-log(4)
  th[k]<-atanh(.25)
  x<-as.numeric(pars_to_x(th,pt))
  expect_equal(x[k],rep(1,3),tolerance=1e-13)
})
