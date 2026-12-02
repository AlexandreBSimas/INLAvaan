test_that("scientific covariance support detects projected sparse GCP failure",{
  C<-gcp_to_corr(c(2,2),3,c(2L,6L))
  P<-C;P[1,3]<-P[3,1]<-0
  expect_true(sem_covariance_support(list(C))$ok)
  expect_false(sem_covariance_support(list(P))$ok)
  expect_true(sem_covariance_support(list(P+diag(2,3)))$ok)
  expect_true(sem_covariance_support(list(diag(c(0,1,2))))$ok)
  S<-diag(c(0,1));S[1,2]<-S[2,1]<-.1
  expect_false(sem_covariance_support(list(S))$ok)
  expect_false(sem_covariance_support(list(diag(c(-1,2))))$ok)
})
test_that("shared scientific covariance interval is independent of block order",{
  E<-matrix(c(0,1,1,0),2)
  A<-list(diag(c(4,9)),diag(c(16,25)))
  b<-shared_covariance_interval(A,list(E,E))
  expect_equal(c(b$lower,b$upper),c(-6,6),tolerance=1e-13)
  a<-shared_covariance_interval(rev(A),list(E,E))
  expect_equal(c(a$lower,a$upper),c(b$lower,b$upper),tolerance=1e-13)
  # Fixed nonzero neighboring covariances make the interval asymmetric.
  S<-matrix(c(4,1,.8,1,3,.9,.8,.9,2),3)
  D<-matrix(0,3,3);D[1,2]<-D[2,1]<-1
  v<-shared_covariance_interval(list(S),list(D),anchor=1)
  for(c0 in c(v$lower+.01,v$upper-.01))
    expect_true(sem_covariance_support(list(S+(c0-1)*D))$ok)
  for(c0 in c(v$lower-.01,v$upper+.01))
    expect_false(sem_covariance_support(list(S+(c0-1)*D))$ok)
  w<-shared_covariance_interval(list(S+.2*D),list(D),anchor=1.2)
  expect_equal(c(w$lower,w$upper),c(v$lower,v$upper),tolerance=1e-12)
})
test_that("conditional beta prior on shared covariance is normalized",{
  b<-list(lower=-2,upper=5)
  for(s in list(c(1,1),c(.7,2),c(3,.8))){
    fun<-function(z)shared_covariance_chart(z,b,s[1],s[2])$log_prior_z
    expect_equal(integrate(function(z)exp(fun(z)),-Inf,Inf,rel.tol=1e-10)$value,1,tolerance=1e-9)
    z<-c(-2,-.3,.8,2)
    a<-shared_covariance_chart(z,b,s[1],s[2])
    expect_equal(a$score_z,(fun(z+1e-5)-fun(z-1e-5))/2e-5,tolerance=1e-8)
    expect_true(all(a$covariance>b$lower & a$covariance<b$upper))
  }
})
