test_that("quadratic predictive integrals agree with independent quadrature",{
  l0<--2;s<-.7;H<-matrix(-.4,1);O<-matrix(.6,1)
  a<-predictive_quadratic_unit(l0,s,H,O)
  ll<-function(x)l0+s*x+.5*H[1]*x^2
  # v32: separate exponentiation overflowed for the inverse likelihood
  # while the Gaussian density underflowed. Keep the same integrand,
  # infinite domain and tolerances; combine log factors before exp().
  z<-function(sign)log(integrate(function(x)
       exp(sign*ll(x)+dnorm(x,sd=sqrt(O[1]),log=TRUE)),
       -Inf,Inf,rel.tol=1e-11)$value)
  expect_equal(a$lpd,z(1),tolerance=1e-10)
  expect_equal(a$log_cpo,-z(-1),tolerance=1e-10)
  expect_equal(a$p_waic,s^2*O[1]+.5*(H[1]*O[1])^2,tolerance=1e-12)
  a<-predictive_quadratic_unit(l0,s,matrix(2,1),O)
  expect_false(a$lpd_exists);expect_true(a$cpo_exists)
  a<-predictive_quadratic_unit(l0,s,matrix(-2,1),O)
  expect_true(a$lpd_exists);expect_false(a$cpo_exists)
  expect_true(is.finite(a$p_waic))
})
test_that("pointwise continuous ML factorization agrees with fitted objective",{
  dat<-lavaan::HolzingerSwineford1939
  mod<-"visual =~ x1+x2+x3\ntextual =~ x4+x5+x6"
  for(gcp in c(FALSE,TRUE)) {
    f<-acfa(mod,dat,meanstructure=TRUE,use_gcp=gcp,verbose=FALSE,nsamp=32,
      vb_correction=FALSE,test="none",marginal_method="marggaus")
    int<-get_inlavaan_internal(f);p<-predictive_row_plan(int)
    a<-predictive_row_loglik(int,int$theta_star,p)
    expect_equal(length(a$loglik),nrow(dat))
    expect_lt(a$gap,1e-8)
    expect_equal(sort(a$units$case),seq_len(nrow(dat)))
  }
})
