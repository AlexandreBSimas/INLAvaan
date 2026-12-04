native_moment_fixture <- function(structural=TRUE,mean=TRUE) {
  spec<-function(a,ids=integer(),pos=integer())list(nrow=nrow(a),ncol=ncol(a),
    values=as.numeric(a),free_x_idx=as.integer(ids),free_pos_idx=as.integer(pos))
  m<-list(lambda=spec(matrix(c(1,0,.6,0,1,.2),3,2),c(1,1),c(3,6)),
    theta=spec(diag(3)*.8,2,1),psi=spec(matrix(c(1,.1,.1,1.2),2,2),c(3,3),c(2,3)))
  if(structural)m$beta<-spec(matrix(c(0,.2,0,0),2,2),4,2)
  if(mean) {
    m$nu<-spec(matrix(c(.1,.2,.3),3,1),5,2)
    m$alpha<-spec(matrix(c(.2,.4),2,1),5,1)
  }
  list(has_beta=structural,has_mean=mean,matrices=m)
}
test_that("native pairwise LISREL moment jets agree with accepted R jets",{
  for(b in c(FALSE,TRUE))for(m in c(FALSE,TRUE))
    for(x in list(c(.6,.8,.1,.2,.3),c(-.4,1.1,-.2,-.3,.1))) {
      g<-native_moment_fixture(b,m)
      a<-predictive_lisrel_moment_jet(g,x)
      z<-predictive_native_lisrel_jet_cpp(g,x)
      for(k in names(a)) {
        expect_identical(dim(a[[k]]),dim(z[[k]]))
        gap<-max(abs(a[[k]]-z[[k]])/(1+abs(a[[k]])))
        cat(sprintf("MOMENT_GAP\t%s\t%s\t%s\t%.17g\n",b,m,k,gap))
        expect_lt(gap,1e-10)
      }
    }
  g<-native_moment_fixture()
  expect_error(predictive_native_lisrel_jet_cpp(g,rep(.2,5),1),"budget")
  g$matrices$lambda$free_x_idx[1]<-9L
  expect_error(predictive_native_lisrel_jet_cpp(g,rep(.2,5)),"free-index")
  g<-native_moment_fixture()
  g$matrices$beta$values[1]<-1
  expect_error(predictive_native_lisrel_jet_cpp(g,rep(.2,5)),"Singular")
  s<-function(v,id=integer())list(nrow=1L,ncol=1L,values=v,
    free_x_idx=id,free_pos_idx=if(length(id))1L else integer())
  g<-list(has_beta=FALSE,has_mean=FALSE,
    matrices=list(lambda=s(0,1L),theta=s(.5),psi=s(2)))
  a<-predictive_native_lisrel_jet_cpp(g,.3)
  expect_equal(a$Sigma,matrix(.68,1))
  expect_equal(as.numeric(a$dSigma),1.2)
  expect_equal(as.numeric(a$ddSigma),4)
})

native_fitted_compare <- function(f,gcp,label,require_compression=FALSE) {
  int<-get_inlavaan_internal(f);plan<-predictive_row_plan(int)
  th<-as.numeric(int$theta_star);q<-length(th)
  v<-sin(seq_len(q));v<-v/sqrt(sum(v^2))
  ref<-predictive_fitted_native_reference
  fast<-function(...)predictive_fitted_native_reference(...,moment_jet=predictive_native_lisrel_jet_cpp)
  for(state in 1:2) {
    t<-th+if(state==1)0 else .005*v
    a<-ref(int,t,plan,TRUE)
    b<-fast(int,t,plan,TRUE)
    c<-fast(int,t,plan,FALSE)
    compare<-function(x,y,key) {
      expect_identical(dim(x),dim(y))
      gap<-max(abs(x-y)/(1+abs(x)))
      cat(sprintf("V41_FITTED_GAP\t%s\t%d\t%s\t%.17g\n",label,state,key,gap))
      expect_lt(gap,1e-9)
    }
    for(k in c("loglik","score","score_sum","hessian_sum")) {
      compare(a[[k]],b[[k]],k)
      compare(a[[k]],c[[k]],paste0(k,"_aggregate"))
    }
    expect_identical(a$units,b$units)
    expect_identical(a$scope,b$scope)
    expect_identical(a$coordinates,b$coordinates)
    expect_null(c$group_hessian)
    expect_equal(length(a$group_hessian),length(b$group_hessian))
    for(g in seq_along(a$group_hessian))
      compare(a$group_hessian[[g]],b$group_hessian[[g]],paste0("row_H_",g))
    expect_equal(b$hessian_sum,Reduce("+",lapply(b$group_hessian,function(H)apply(H,c(2,3),sum))),tolerance=1e-8)
    act<-lengths(b$active_by_group)
    expect_true(all(act>0L & act<=q))
    if(require_compression)expect_true(all(act<q))
    cat(sprintf("V41_FITTED_ACTIVE\t%s\t%d\t%d\t%s\n",label,state,q,paste(act,collapse=",")))
  }
  # Timing is exploratory: three alternating batches of three complete
  # derivative bridge calls on a frozen fit, excluding fitting/compile.
  for(rep in 1:3)for(method in if(rep%%2)c("v40","v41") else c("v41","v40")) {
    fn<-if(method=="v40")ref else fast
    elapsed<-system.time(for(j in 1:3) ans<-fn(int,th,plan,FALSE))[["elapsed"]]/3
    cat(sprintf("V41_FITTED_TIMING\t%s\t%d\t%s\t%.17g\n",label,rep,method,elapsed))
    expect_true(all(is.finite(ans$hessian_sum)))
  }
}
test_that("native fitted bridge preserves multigroup equality derivatives",{
  mod<-"visual =~ x1+x2+x3\ntextual =~ x4+x5+x6"
  dat<-lavaan::HolzingerSwineford1939
  for(gcp in c(FALSE,TRUE)) {
    f<-acfa(mod,dat,group="school",group.equal="loadings",std.lv=TRUE,
      meanstructure=TRUE,use_gcp=gcp,verbose=FALSE,nsamp=32,
      vb_correction=FALSE,test="none",marginal_method="marggaus")
    native_fitted_compare(f,gcp,paste0("multigroup_",gcp),TRUE)
  }
})
test_that("native fitted bridge preserves FIML pattern derivatives",{
  dat<-lavaan::HolzingerSwineford1939
  dat$x2[seq(2,nrow(dat),19)]<-NA
  dat$x5[seq(3,nrow(dat),17)]<-NA
  mod<-"visual =~ x1+x2+x3\ntextual =~ x4+x5+x6"
  for(gcp in c(FALSE,TRUE)) {
    f<-acfa(mod,dat,missing="ML",meanstructure=TRUE,use_gcp=gcp,
      verbose=FALSE,nsamp=32,vb_correction=FALSE,test="none",marginal_method="marggaus")
    native_fitted_compare(f,gcp,paste0("FIML_",gcp))
  }
})
test_that("native fitted bridge preserves fixed and random x targets",{
  set.seed(73109)
  x<-rnorm(250);m<-.5*x+rnorm(250);y<-.2*x+.7*m+rnorm(250)
  dat<-data.frame(x=x,m=m,y=y)
  mod<-"m ~ a*x\ny ~ b*m+c*x\nab := a*b"
  for(fixed in c(TRUE,FALSE)) {
    f<-asem(mod,dat,fixed.x=fixed,meanstructure=TRUE,use_gcp=FALSE,
      verbose=FALSE,nsamp=32,vb_correction=FALSE,test="none",marginal_method="marggaus")
    native_fitted_compare(f,FALSE,paste0("fixed_x_",fixed))
  }
})
test_that("native fitted bridge retains centered scope and budget guards",{
  mod<-"visual =~ x1+x2+x3\ntextual =~ x4+x5+x6"
  f<-acfa(mod,lavaan::HolzingerSwineford1939,meanstructure=FALSE,use_gcp=FALSE,
    verbose=FALSE,nsamp=32,vb_correction=FALSE,test="none",marginal_method="marggaus")
  native_fitted_compare(f,FALSE,"centered")
  int<-get_inlavaan_internal(f);th<-as.numeric(int$theta_star)
  expect_error(predictive_fitted_native_reference(int,th,max_bytes=1),"budget")
  expect_match(predictive_fitted_native_reference(int,th)$scope,"not deletion target")
  expect_error(predictive_local_group_spec(list(matrices=list(a=list(free_x_idx=9L))),2L),"index")
  expect_error(predictive_local_group_spec(list(matrices=list(a=list(free_x_idx=integer()))),2L),"without active")
})
