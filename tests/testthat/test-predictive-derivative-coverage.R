# Independently evaluate Gaussian observed-data/conditional density
# with determinant and solve, without the derivative kernel or the
# empirical-marginal subtraction used by predictive_row_loglik.
coverage_row_oracle <- function(int,t,plan) {
  x<-as.numeric(pars_to_x(t,int$partable,compute_jac=FALSE))
  lx<-lavaan::lav_model_set_parameters(int$lavmodel,x)
  imp<-lavaan::lav_model_implied(lx)
  unlist(lapply(seq_along(plan$Y),function(g) {
    Y<-plan$Y[[g]];S<-imp$cov[[g]]
    mu<-if(plan$centred||is.null(imp$mean[[g]]))rep(0,ncol(Y)) else as.numeric(imp$mean[[g]])
    k<-plan$fixed[[g]]
    vapply(seq_len(nrow(Y)),function(i) {
      j<-which(!is.na(Y[i,]))
      if(length(k)) {
        j<-setdiff(j,k)
        if(!length(j))return(0)
        A<-S[j,k,drop=FALSE]%*%solve(S[k,k,drop=FALSE])
        r<-Y[i,j]-mu[j]-as.numeric(A%*%(Y[i,k]-mu[k]))
        C<-S[j,j,drop=FALSE]-A%*%S[k,j,drop=FALSE]
      } else {
        if(!length(j))return(0)
        r<-Y[i,j]-mu[j];C<-S[j,j,drop=FALSE]
      }
      -.5*(length(j)*log(2*pi)+as.numeric(determinant(C,logarithm=TRUE)$modulus)+
             sum(r*solve(C,r)))
    },numeric(1))
  }),use.names=FALSE)
}
coverage_check <- function(f,gcp,label) {
  int<-get_inlavaan_internal(f);plan<-predictive_row_plan(int)
  th<-as.numeric(int$theta_star);q<-length(th)
  dirs<-cbind(sin(seq_len(q)),cos(seq_len(q)*.7))
  dirs<-sweep(dirs,2,sqrt(colSums(dirs^2)),"/")
  fun<-if(gcp)predictive_lisrel_gcp_derivatives else predictive_lisrel_ordinary_derivatives
  frow<-function(t)coverage_row_oracle(int,t,plan)
  for(state in 1:2) {
    t<-th+if(state==1)0 else .005*dirs[,1]
    a<-fun(int,t,plan,TRUE);b<-fun(int,t,plan,FALSE)
    H<-do.call(abind_rows,lapply(a$group_hessian,identity))
    expect_equal(a$units,plan$units)
    expect_equal(a$loglik,frow(t),tolerance=1e-9)
    expect_equal(a$loglik,predictive_row_loglik(int,t,plan)$loglik,tolerance=1e-9)
    expect_lt(a$gap,1e-8*(1+abs(a$target)))
    expect_equal(a$score,b$score,tolerance=1e-12)
    expect_equal(a$score_sum,colSums(a$score),tolerance=1e-10)
    expect_equal(a$hessian_sum,b$hessian_sum,tolerance=1e-10)
    expect_equal(a$hessian_sum,apply(H,c(2,3),sum),tolerance=1e-8)
    expect_null(b$group_hessian)
    for(h in c(2e-4,1e-4)) {
      for(j in 1:2) {
        v<-dirs[,j];plus<-frow(t+h*v);minus<-frow(t-h*v);base<-frow(t)
        s<-as.numeric(a$score%*%v)
        hv<-vapply(seq_len(nrow(H)),function(i)as.numeric(crossprod(v,H[i,,]%*%v)),numeric(1))
        sg<-max(abs(s-(plus-minus)/(2*h)))
        hg<-max(abs(hv-(plus-2*base+minus)/h^2))
        cat(sprintf("COVERAGE\t%s\t%d\t%d\t%.9g\t%.17g\t%.17g\n",label,state,j,h,sg,hg))
        expect_lt(sg,2e-5);expect_lt(hg,2e-4)
      }
      u<-dirs[,1];v<-dirs[,2]
      fd<-(frow(t+h*(u+v))-frow(t+h*(u-v))-frow(t+h*(-u+v))+frow(t-h*(u+v)))/(4*h^2)
      hv<-vapply(seq_len(nrow(H)),function(i)as.numeric(crossprod(u,H[i,,]%*%v)),numeric(1))
      gap<-max(abs(fd-hv))
      cat(sprintf("COVERAGE_MIXED\t%s\t%d\t%.9g\t%.17g\n",label,state,h,gap))
      expect_lt(gap,2e-4)
    }
  }
  invisible(plan)
}
# Bind group arrays along the row dimension without an external dependency.
abind_rows <- function(...) {
  a<-list(...);q<-dim(a[[1]])[2];n<-vapply(a,function(z)dim(z)[1],integer(1))
  out<-array(0,c(sum(n),q,q));off<-cumsum(c(0L,n))
  for(g in seq_along(a))out[seq_len(n[g])+off[g],,]<-a[[g]]
  out
}
test_that("packed multigroup loading equalities ordinary and GCP derivative coverage",{
  mod<-"visual =~ x1+x2+x3\ntextual =~ x4+x5+x6"
  dat<-lavaan::HolzingerSwineford1939
  for(gcp in c(FALSE,TRUE)) {
    f<-acfa(mod,dat,group="school",group.equal="loadings",std.lv=TRUE,
      meanstructure=TRUE,use_gcp=gcp,verbose=FALSE,nsamp=32,
      vb_correction=FALSE,test="none",marginal_method="marggaus")
    int<-get_inlavaan_internal(f)
    expect_true(anyDuplicated(int$partable$free[int$partable$free>0L])>0L)
    p<-coverage_check(f,gcp,paste0("multigroup_",gcp))
    expect_equal(length(p$Y),2L)
    expect_equal(sort(p$units$case),seq_len(nrow(dat)))
  }
})
test_that("observed-pattern FIML derivative coverage ordinary and GCP",{
  dat<-lavaan::HolzingerSwineford1939
  dat$x2[seq(2,nrow(dat),19)]<-NA
  dat$x5[seq(3,nrow(dat),17)]<-NA
  mod<-"visual =~ x1+x2+x3\ntextual =~ x4+x5+x6"
  for(gcp in c(FALSE,TRUE)) {
    f<-acfa(mod,dat,missing="ML",meanstructure=TRUE,use_gcp=gcp,
      verbose=FALSE,nsamp=32,vb_correction=FALSE,test="none",marginal_method="marggaus")
    p<-coverage_check(f,gcp,paste0("FIML_",gcp))
    expect_true(anyNA(p$Y[[1]]))
    expect_true(length(p$patterns[[1]])>1L)
  }
})
test_that("complete fixed and random x mediation derivative targets",{
  set.seed(73109)
  x<-rnorm(250);m<-.5*x+rnorm(250);y<-.2*x+.7*m+rnorm(250)
  dat<-data.frame(x=x,m=m,y=y)
  mod<-"m ~ a*x\ny ~ b*m+c*x\nab := a*b"
  for(fixed in c(TRUE,FALSE)) {
    f<-asem(mod,dat,fixed.x=fixed,meanstructure=TRUE,use_gcp=FALSE,
      verbose=FALSE,nsamp=32,vb_correction=FALSE,test="none",marginal_method="marggaus")
    p<-coverage_check(f,FALSE,paste0("fixed_x_",fixed))
    expect_identical(length(p$fixed[[1]])>0L,fixed)
  }
})
test_that("centered likelihood derivatives are not advertised as deletion target",{
  mod<-"visual =~ x1+x2+x3\ntextual =~ x4+x5+x6"
  f<-acfa(mod,lavaan::HolzingerSwineford1939,meanstructure=FALSE,use_gcp=FALSE,
    verbose=FALSE,nsamp=32,vb_correction=FALSE,test="none",marginal_method="marggaus")
  p<-coverage_check(f,FALSE,"centered")
  expect_true(p$centred)
  expect_match(p$scope,"not deletion target")
})
test_that("fixed-x marginal derivative guard refuses changing covariate moments",{
  Y<-matrix(c(-1,0,1,1,2,3),3,2);q<-2L
  jet<-list(mu=c(0,2),Sigma=diag(2),dmu=matrix(0,2,q),
    dSigma=array(0,c(2,2,q)),ddmu=array(0,c(2,q,q)),ddSigma=array(0,c(2,2,q,q)))
  expect_equal(predictive_fixed_x_constant(Y,jet,1L,0,matrix(1,1)),
    dnorm(Y[,1],log=TRUE),tolerance=1e-12)
  jet$dmu[1,1]<-.1
  expect_error(predictive_fixed_x_constant(Y,jet,1L,0,matrix(1,1)),"nonzero scientific")
  jet$dmu[1,1]<-0;jet$ddSigma[1,1,1,2]<-.1
  expect_error(predictive_fixed_x_constant(Y,jet,1L,0,matrix(1,1)),"nonzero scientific")
  jet$ddSigma[]<-0
  expect_error(predictive_fixed_x_constant(Y,jet,1L,.1,matrix(1,1)),"differs")
  Y[1,1]<-NA
  expect_error(predictive_fixed_x_constant(Y,jet,1L,0,matrix(1,1)),"Invalid complete")
})
