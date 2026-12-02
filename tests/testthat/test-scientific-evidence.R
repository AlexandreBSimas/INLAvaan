test_that("native scientific support matches R and independently installed blocks",{
  f<-lavaan::cfa("f =~ x1+x2+x3+x4+x5\nx1 ~~ x2\nx2 ~~ x3",
    lavaan::HolzingerSwineford1939,do.fit=FALSE)
  x<-coef(f);p<-lavaan::parTable(f);set.seed(122)
  X<-matrix(rep(x,each=128),128)
  ii<-p$free[p$op=="~~"&p$lhs!=p$rhs&p$free>0]
  X[,ii]<-matrix(runif(128*length(ii),-2,2),128)
  X[1,1]<-Inf;X[2,1]<-NA_real_
  a<-scientific_draw_support_checker(f@Model,TRUE)(X)
  b<-scientific_draw_support_checker(f@Model,FALSE)(X)
  expect_identical(a,b)
  expect_false(any(a[1:2]))
  expect_identical(a[-(1:2)],apply(X[-(1:2),,drop=FALSE],1,function(v)
    scientific_lavmodel_support(lavaan::lav_model_set_parameters(f@Model,v))))
})
test_that("opt-in evidence preserves raw approximation and rejects unknown prior provenance",{
  skip_if_not_installed("qrng")
  f<-lavaan::cfa("f =~ x1+x2+x3+x4+x5\nx1 ~~ x2\nx2 ~~ x3\nx1 ~~ 1*x1\nx2 ~~ 1*x2\nx3 ~~ 1*x3",
    lavaan::HolzingerSwineford1939,do.fit=FALSE)
  pt<-inlavaanify_partable(f@ParTable,lavdata=f@Data,lavoptions=f@Options,use_gcp=TRUE)
  a<-structure(list(partable=pt,lavmodel=f@Model,mloglik=-10,
    evidence_prior_included=TRUE,evidence_kernel="R prior_logdens_vectorized; scientific covariance support"),
    class="inlavaan_internal")
  b<-scientific_evidence(a,2048L,4L,log_tol=.06)
  expect_equal(b$status,"PASS_NORMALIZER_ESTIMATE")
  expect_lt(abs(b$log_evidence_approx-(-10-log(pi/4))),.03)
  expect_equal(a$mloglik,-10)
  expect_false(b$posterior_integral_accuracy_certified)
  a$evidence_prior_included<-FALSE
  expect_error(scientific_evidence(a),"provenance")
})
