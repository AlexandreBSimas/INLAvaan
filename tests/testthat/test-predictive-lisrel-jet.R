# Deterministic structural model with repeated scientific free indices.
# Independent oracle reconstructs the six matrices directly from x.
lisrel_jet_fixture <- function(x) {
  M<-function(v,nr,nc,idx=integer(),pos=integer())
    list(nrow=nr,ncol=nc,values=v,free_x_idx=idx,free_pos_idx=pos)
  list(has_beta=TRUE,has_mean=TRUE,matrices=list(
    lambda=M(c(1,0,.6,0,1,.2),3L,2L,c(1L,1L),c(3L,6L)),
    theta=M(as.numeric(diag(3)*.8),3L,3L,2L,1L),
    psi=M(c(1,.1,.1,1.2),2L,2L,c(3L,3L),c(2L,3L)),
    beta=M(c(0,.2,0,0),2L,2L,4L,2L),
    nu=M(c(.1,.2,.3),3L,1L,5L,2L),
    alpha=M(c(.2,.4),2L,1L,5L,1L)))
}
lisrel_jet_oracle <- function(x) {
  L<-matrix(c(1,0,x[1],0,1,x[1]),3,2)
  B<-matrix(c(0,x[4],0,0),2,2)
  P<-matrix(c(1,x[3],x[3],1.2),2,2)
  T<-solve(diag(2)-B)
  A<-L%*%T
  S<-A%*%P%*%t(A)+diag(c(x[2],.8,.8))
  mu<-c(.1,x[5],.3)+as.numeric(A%*%c(x[5],.4))
  c(mu,as.numeric(S))
}
test_that("structural LISREL moment jets match independent finite differences",{
  for(x in list(c(.6,.8,.1,.2,.3),c(-.4,1.1,-.2,-.3,.1))) {
    j<-predictive_lisrel_moment_jet(lisrel_jet_fixture(x),x)
    f<-lisrel_jet_oracle;v<-f(x);q<-length(x)
    expect_equal(c(j$mu,as.numeric(j$Sigma)),v,tolerance=1e-12)
    G<-rbind(j$dmu,matrix(j$dSigma,9,q))
    H<-array(0,c(12,q,q))
    for(i in seq_len(q))for(k in seq_len(q))
      H[,i,k]<-c(j$ddmu[,i,k],as.numeric(j$ddSigma[,,i,k]))
    for(h in c(1e-3,2e-4)) {
      E<-diag(q)*h
      g<-sapply(seq_len(q),function(i)(f(x+E[,i])-f(x-E[,i]))/(2*h))
      expect_lt(max(abs(G-g)),3e-6)
      for(i in seq_len(q))for(k in seq_len(i)) {
        a<-E[,i];b<-E[,k]
        fd<-if(i==k)(f(x+a)-2*v+f(x-a))/h^2 else
          (f(x+a+b)-f(x+a-b)-f(x-a+b)+f(x-a-b))/(4*h^2)
        expect_lt(max(abs(H[,i,k]-fd)),3e-6)
        expect_equal(H[,i,k],H[,k,i],tolerance=1e-12)
      }
    }
  }
})
test_that("LISREL jet validates scalar, absent mean and memory/map guards",{
  m<-function(v,idx=integer())list(nrow=1L,ncol=1L,values=v,
    free_x_idx=idx,free_pos_idx=if(length(idx))1L else integer())
  g<-list(has_beta=FALSE,has_mean=FALSE,
    matrices=list(lambda=m(0,1L),theta=m(.5),psi=m(2)))
  a<-predictive_lisrel_moment_jet(g,.3)
  expect_equal(a$mu,0)
  expect_equal(a$Sigma,matrix(.68,1))
  expect_equal(as.numeric(a$dSigma),1.2)
  expect_equal(as.numeric(a$ddSigma),4)
  expect_equal(as.numeric(a$ddmu),0)
  expect_error(predictive_lisrel_moment_jet(g,.3,max_bytes=1),"budget")
  g$matrices$lambda$free_x_idx<-2L
  expect_error(predictive_lisrel_moment_jet(g,.3),"free-index")
})
test_that("fitted CFA scientific-coordinate row derivative bridge agrees with row oracle",{
  dat<-lavaan::HolzingerSwineford1939
  mod<-"visual =~ x1+x2+x3\ntextual =~ x4+x5+x6"
  f<-acfa(mod,dat,meanstructure=TRUE,use_gcp=FALSE,verbose=FALSE,nsamp=32,
    vb_correction=FALSE,test="none",marginal_method="marggaus")
  int<-get_inlavaan_internal(f);plan<-predictive_row_plan(int)
  x<-as.numeric(pars_to_x(int$theta_star,int$partable,compute_jac=FALSE))
  a<-predictive_lisrel_x_derivatives(int,x,plan,row_hessian=TRUE)
  v<-seq_along(x);v<-sin(v)/sqrt(sum(sin(v)^2))
  oracle<-function(z) {
    lx<-lavaan::lav_model_set_parameters(int$lavmodel,z)
    imp<-lavaan::lav_model_implied(lx)
    predictive_mvn_rows(plan$Y[[1]],as.numeric(imp$mean[[1]]),
                        imp$cov[[1]],plan$patterns[[1]])
  }
  expect_equal(a$loglik,oracle(x),tolerance=1e-10)
  expect_equal(a$units,plan$units)
  expect_lt(a$gap,1e-8)
  expect_equal(a$score_sum,colSums(a$score))
  H<-a$group_hessian[[1]]
  expect_equal(a$hessian_sum,apply(H,c(2,3),sum),tolerance=1e-10)
  for(h in c(1e-4,5e-5)) {
    plus<-oracle(x+h*v);minus<-oracle(x-h*v);base<-oracle(x)
    expect_lt(max(abs(as.numeric(a$score%*%v)-(plus-minus)/(2*h))),2e-5)
    hv<-vapply(seq_len(nrow(H)),function(i)as.numeric(crossprod(v,H[i,,]%*%v)),numeric(1))
    expect_lt(max(abs(hv-(plus-2*base+minus)/h^2)),2e-4)
  }
})
