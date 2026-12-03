native_fitted_compare <- function(f,gcp,label,require_compression=FALSE) {
  int<-get_inlavaan_internal(f);plan<-predictive_row_plan(int)
  th<-as.numeric(int$theta_star);q<-length(th)
  v<-sin(seq_len(q));v<-v/sqrt(sum(v^2))
  ref<-if(gcp)predictive_lisrel_gcp_derivatives else predictive_lisrel_ordinary_derivatives
  for(state in 1:2) {
    t<-th+if(state==1)0 else .005*v
    a<-ref(int,t,plan,TRUE)
    b<-predictive_fitted_native_reference(int,t,plan,TRUE)
    c<-predictive_fitted_native_reference(int,t,plan,FALSE)
    compare<-function(x,y,key) {
      expect_identical(dim(x),dim(y))
      gap<-max(abs(x-y)/(1+abs(x)))
      cat(sprintf("FITTED_NATIVE_GAP\t%s\t%d\t%s\t%.17g\n",label,state,key,gap))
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
    cat(sprintf("FITTED_NATIVE_ACTIVE\t%s\t%d\t%d\t%s\n",label,state,q,paste(act,collapse=",")))
  }
  # Timing is exploratory: three alternating batches of three complete
  # derivative bridge calls on a frozen fit, excluding fitting/compile.
  for(rep in 1:3)for(method in if(rep%%2)c("R","hybrid") else c("hybrid","R")) {
    fn<-if(method=="R")ref else predictive_fitted_native_reference
    elapsed<-system.time(for(j in 1:3) ans<-fn(int,th,plan,FALSE))[["elapsed"]]/3
    cat(sprintf("FITTED_NATIVE_TIMING\t%s\t%d\t%s\t%.17g\n",label,rep,method,elapsed))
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
