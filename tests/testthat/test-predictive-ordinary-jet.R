ordinary_jet_fixture <- function() {
  # Shared covariance has different associated variances across groups.
  # Group 1 has two free variances; group 2 has a fixed non-unit variance.
  pt<-list(lhs=rep(c("a","b","a"),2),rhs=rep(c("a","b","b"),2),
    op=rep("~~",6),group=rep(1:2,each=3),free=c(1L,2L,3L,4L,0L,3L),
    mat=rep(c("theta_var","theta_var","theta_cov"),2),
    parstart=c(0,0,0,0,log(25),0))
  fun<-lapply(pt$mat,partable_transform_funcs)
  for(k in c("ginv","ginv_prime","ginv_prime2"))pt[[k]]<-lapply(fun,`[[`,k)
  pt
}
test_that("ordinary map jet matches packed representative and fixed-scale coordinates",{
  pt<-ordinary_jet_fixture()
  for(t in list(c(log(4),log(9),atanh(.25),log(16)),c(.1,-.2,-.4,.3))) {
    a<-predictive_ordinary_map_jet(t,pt)
    f<-function(z)as.numeric(pars_to_x(z,pt,compute_jac=FALSE))
    expect_equal(a$x,f(t),tolerance=1e-12)
    for(h in c(1e-4,5e-5)) {
      E<-diag(length(t))*h
      G<-sapply(seq_along(t),function(i)(f(t+E[,i])-f(t-E[,i]))/(2*h))
      expect_lt(max(abs(a$J-G)),2e-6)
      for(i in seq_along(t))for(j in seq_len(i)) {
        u<-E[,i];v<-E[,j]
        fd<-if(i==j)(f(t+u)-2*f(t)+f(t-u))/h^2 else
          (f(t+u+v)-f(t+u-v)-f(t-u+v)+f(t-u-v))/(4*h^2)
        expect_lt(max(abs(a$H[,i,j]-fd)),2e-5)
      }
    }
    # Make the fixed-variance group representative; then exercise its
    # mixed fixed/free covariance scaling rather than discard that row.
    pt2<-pt;pt2$free<-c(1L,2L,3L,4L,0L,5L)
    b<-predictive_ordinary_map_jet(c(t,.2),pt2)
    expect_equal(b$x[5],sqrt(exp(t[4])*25)*tanh(.2),tolerance=1e-12)
    expect_equal(b$J[5,4],b$x[5]/2,tolerance=1e-12)
    expect_equal(b$H[5,4,4],b$x[5]/4,tolerance=1e-12)
  }
  pt<-ordinary_jet_fixture()
  attr(pt,"gcp_blocks")<-list(list(pt_cor_idx=3L))
  expect_error(predictive_ordinary_map_jet(rep(0,4),pt),"GCP")
})
test_that("shared variance derivatives accumulate both covariance factors",{
  pt<-ordinary_jet_fixture()
  pt<-lapply(pt,function(z)z[1:3]);pt$free<-c(1L,1L,2L)
  a<-predictive_ordinary_map_jet(c(log(4),atanh(.5)),pt)
  expect_equal(a$x,c(4,2),tolerance=1e-12)
  expect_equal(a$J[2,],c(2,3),tolerance=1e-12)
  expect_equal(a$H[2,,],matrix(c(2,3,3,-3),2),tolerance=1e-12)
  expect_error(predictive_ordinary_map_jet(c(0,0),pt,max_bytes=1),"budget")
})
test_that("full ordinary fitted CFA likelihood pullback matches directional differences",{
  dat<-lavaan::HolzingerSwineford1939
  mod<-"visual =~ x1+x2+x3\ntextual =~ x4+x5+x6"
  f<-acfa(mod,dat,meanstructure=TRUE,use_gcp=FALSE,verbose=FALSE,nsamp=32,
    vb_correction=FALSE,test="none",marginal_method="marggaus")
  int<-get_inlavaan_internal(f);plan<-predictive_row_plan(int)
  th<-as.numeric(int$theta_star)
  v<-sin(seq_along(th));v<-v/sqrt(sum(v^2))
  for(t in list(th,th+.01*v)) {
    a<-predictive_lisrel_ordinary_derivatives(int,t,plan,TRUE)
    b<-predictive_lisrel_ordinary_derivatives(int,t,plan,FALSE)
    frow<-function(z)predictive_row_loglik(int,z,plan)$loglik
    expect_equal(a$loglik,frow(t),tolerance=1e-10)
    expect_equal(a$score,b$score)
    expect_equal(a$hessian_sum,b$hessian_sum,tolerance=1e-10)
    H<-a$group_hessian[[1]]
    expect_equal(a$hessian_sum,apply(H,c(2,3),sum),tolerance=1e-9)
    expect_equal(a$score_sum,colSums(a$score),tolerance=1e-10)
    hv<-vapply(seq_len(nrow(H)),function(i)as.numeric(crossprod(v,H[i,,]%*%v)),numeric(1))
    for(h in c(1e-4,5e-5)) {
      p<-frow(t+h*v);m<-frow(t-h*v);z<-frow(t)
      expect_lt(max(abs(as.numeric(a$score%*%v)-(p-m)/(2*h))),2e-5)
      expect_lt(max(abs(hv-(p-2*z+m)/h^2)),2e-4)
    }
  }
})
