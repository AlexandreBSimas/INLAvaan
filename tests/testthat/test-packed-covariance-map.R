test_that("packed covariance pullback differentiates the representative scientific map", {
  # Two groups share a covariance but have different free variance pairs.
  # The likelihood takes one common scientific covariance. The old
  # row-averaged pullback would incorrectly use the second variance pair.
  pt<-list(lhs=rep(c("a","b","a"),2),rhs=rep(c("a","b","b"),2),
    op=rep("~~",6),group=rep(1:2,each=3),
    free=c(1L,2L,3L,4L,5L,3L),
    mat=rep(c("theta_var","theta_var","theta_cov"),2),
    parstart=rep(0,6),ginv=rep(list(exp,exp,tanh),2),
    ginv_prime=rep(list(exp,exp,function(x)1-tanh(x)^2),2))
  K<-diag(5)[pt$free,,drop=FALSE]
  map<-packed_parameter_map(pt,K)
  th<-c(log(4),log(9),atanh(.25),log(16),log(25))
  x<-pars_to_x(as.numeric(K%*%th),pt)
  expect_equal(as.numeric(x),c(4,9,1.5,16,25),tolerance=1e-13)
  g<-c(.2,-.4,3,.7,-.1)
  ref<-function(v)sum(g*as.numeric(pars_to_x(as.numeric(K%*%v),pt)))
  a<-packed_likelihood_pullback(th,pt,x,g,map)
  expect_equal(a,cpp_fast_grad(ref,th,1e-5),tolerance=1e-7)
  expect_equal(a,c(.8+2.25,-3.6+2.25,3*6*(1-.25^2),11.2,-2.5),
               tolerance=1e-13)
  expect_equal(as.numeric(pars_to_x(th,pt)),as.numeric(x))
  expect_error(pars_to_x(th[-1],pt),"Parameter vector length")
})
test_that("packed covariance pullback accumulates both variance derivatives for shared variance",{
  p<-list(lhs=c("a","b","a"),rhs=c("a","b","b"),op=rep("~~",3),
    group=rep(1L,3),free=c(1L,1L,2L),mat=c("theta_var","theta_var","theta_cov"),
    parstart=rep(0,3),ginv=list(exp,exp,tanh),
    ginv_prime=list(exp,exp,function(x)1-tanh(x)^2))
  K<-diag(2)[p$free,,drop=FALSE]
  m<-packed_parameter_map(p,K);t<-c(log(4),atanh(.5))
  x<-pars_to_x(as.numeric(K%*%t),p)
  expect_equal(packed_likelihood_pullback(t,p,x,c(0,1),m),c(2,3),tolerance=1e-13)
})
test_that("tied GCP coordinates fail explicitly before inconsistent mapping",{
  pt<-list(free=c(1L,2L,3L,3L))
  attr(pt,"gcp_blocks")<-list(list(pt_cor_idx=3L),list(pt_cor_idx=4L))
  expect_error(validate_gcp_equalities(pt),"constrained GCP parameterization")
  pt$free[4]<-4L
  expect_true(validate_gcp_equalities(pt))
})
