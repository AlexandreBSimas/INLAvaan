structured_expand <- function(z) {
  q<-z$q;J<-matrix(0,q,q);H<-array(0,c(q,q,q))
  for(k in seq_len(q)) {
    a<-z$rows[[k]];i<-a$ids
    if(length(i)){J[k,i]<-a$g;H[k,i,i]<-a$H}
  }
  list(x=z$x,J=J,H=H)
}
structured_fixture <- function(gcp=FALSE,sparse=FALSE,tied=FALSE) {
  v<-letters[1:4]
  edges<-if(sparse)matrix(c(2,1,3,1,4,2,4,3),ncol=2,byrow=TRUE) else
    which(lower.tri(matrix(0,4,4)),arr.ind=TRUE)
  idx<-edges[,1]+4L*(edges[,2]-1L)
  lhs<-c(v,v[edges[,1]]);rhs<-c(v,v[edges[,2]])
  free<-c(1L,0L,if(tied)1L else 2L,if(tied)2L else 3L,
          (if(tied)2L else 3L)+seq_len(nrow(edges)))
  pt<-list(lhs=lhs,rhs=rhs,op=rep("~~",length(lhs)),group=rep(1L,length(lhs)),
    free=as.integer(free),mat=c(rep("psi_var",4),rep("psi_cov",nrow(edges))),
    parstart=c(0,log(2),0,0,rep(0,nrow(edges))))
  fun<-lapply(pt$mat,partable_transform_funcs)
  for(k in c("ginv","ginv_prime","ginv_prime2"))pt[[k]]<-lapply(fun, function(z)z[[k]])
  if(gcp)attr(pt,"gcp_blocks")<-list(list(p=4L,iLtheta=as.integer(idx),
    d0=4:1,pt_cor_idx=4L+seq_len(nrow(edges)),var_names=v,is_dense=!sparse))
  pt
}
test_that("structured coordinate map and pullback match dense oracle",{
  for(gcp in c(FALSE,TRUE))for(sparse in c(FALSE,TRUE))for(tied in c(FALSE,TRUE)) {
    pt<-structured_fixture(gcp,sparse,tied);q<-max(pt$free)
    for(t in list(seq_len(q)*.08,rep(0,q),-seq_len(q)*.07)) {
      a<-if(gcp)predictive_gcp_map_jet(t,pt) else predictive_ordinary_map_jet(t,pt)
      b<-predictive_structured_map_jet(t,pt);z<-structured_expand(b)
      for(k in names(a)) {
        gap<-max(abs(a[[k]]-z[[k]])/(1+abs(a[[k]])))
        cat(sprintf("STRUCTURED_MAP_GAP\t%s\t%s\t%s\t%s\t%.17g\n",gcp,sparse,tied,k,gap))
        expect_lt(gap,1e-10)
      }
      # Noncontiguous scientific subset, including mixed variance/edge
      # dependence on unrestricted coordinates outside that subset.
      ids<-unique(c(1L,q,3L));m<-length(ids);n<-5L
      set.seed(42001)
      score<-matrix(rnorm(n*m),n,m);H<-array(0,c(n,m,m))
      for(i in seq_len(n)){U<-matrix(rnorm(m*m),m,m);H[i,,]<-(U+t(U))/2}
      input<-list(score=score,score_sum=colSums(score),hessian_sum=apply(H,c(2,3),sum),
                  group_hessian=list(H))
      r<-predictive_pullback_derivatives(input,list(J=a$J[ids,,drop=FALSE],H=a$H[ids,,,drop=FALSE]))
      s<-predictive_structured_pullback(input,b,ids)
      for(k in c("score","score_sum","hessian_sum","group_hessian")) {
        d<-max(abs(unlist(r[[k]])-unlist(s[[k]]))/(1+abs(unlist(r[[k]]))))
        expect_lt(d,1e-10)
      }
    }
  }
  # Defined parameter has no scientific free coordinate and may have
  # an unused NA start. Its value must not enter the derivative map.
  pt<-structured_fixture(FALSE)
  for(k in names(pt))pt[[k]]<-c(pt[[k]],pt[[k]][1L])
  r<-length(pt$free);pt$free[r]<-0L;pt$op[r]<-":=";pt$mat[r]<-"defined"
  pt$parstart[r]<-NA_real_;pt$ginv[[r]]<-identity
  t<-rep(.1,max(pt$free))
  expect_equal(structured_expand(predictive_structured_map_jet(t,pt)),
               predictive_ordinary_map_jet(t,pt),tolerance=1e-12)
  pt<-structured_fixture(TRUE);pt$free[length(pt$free)]<-pt$free[length(pt$free)-1L]
  expect_error(predictive_structured_map_jet(rep(0,max(pt$free)),pt),"constrained GCP")
})
test_that("large ordinary structured map avoids cubic derivative tensor",{
  q<-400L
  pt<-list(lhs=paste0("v",seq_len(q)),rhs=rep("",q),op=rep("~1",q),
    group=rep(1L,q),free=seq_len(q),mat=rep("nu",q),parstart=rep(0,q),
    ginv=rep(list(identity),q),ginv_prime=rep(list(function(x)1),q),
    ginv_prime2=rep(list(function(x)0),q))
  t<-sin(seq_len(q))
  z<-predictive_structured_map_jet(t,pt,max_bytes=1024^2)
  expect_equal(z$x,t)
  expect_equal(z$derivative_entries,2*q)
  expect_equal(z$dense_entries,as.double(q)^2+as.double(q)^3)
  expect_true(all(vapply(z$rows,function(a)length(a$ids)==1L&&a$g==1&&a$H[1,1]==0,logical(1))))
  expect_error(predictive_ordinary_map_jet(t,pt,max_bytes=1024^2),"budget")
  expect_error(predictive_structured_map_jet(t,pt,max_bytes=1),"budget")
  cat(sprintf("STRUCTURED_STORAGE\t%d\t%.0f\t%.0f\t%.0f\n",q,z$derivative_entries,z$dense_entries,as.numeric(object.size(z))))
})

native_fitted_compare <- function(f,gcp,label,require_compression=FALSE) {
  int<-get_inlavaan_internal(f);plan<-predictive_row_plan(int)
  th<-as.numeric(int$theta_star);q<-length(th)
  v<-sin(seq_len(q));v<-v/sqrt(sum(v^2))
  ref<-function(...)predictive_fitted_native_reference(...,moment_jet=predictive_native_lisrel_jet_cpp)
  fast<-predictive_fitted_structured
  for(state in 1:2) {
    t<-th+if(state==1)0 else .005*v
    a<-ref(int,t,plan,TRUE)
    b<-fast(int,t,plan,TRUE)
    c<-fast(int,t,plan,FALSE)
    compare<-function(x,y,key) {
      expect_identical(dim(x),dim(y))
      gap<-max(abs(x-y)/(1+abs(x)))
      cat(sprintf("V42_FITTED_GAP\t%s\t%d\t%s\t%.17g\n",label,state,key,gap))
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
    cat(sprintf("V42_FITTED_ACTIVE\t%s\t%d\t%d\t%s\n",label,state,q,paste(act,collapse=",")))
  }
  # Timing is exploratory: three alternating batches of thirty complete
  # derivative bridge calls on a frozen fit, excluding fitting/compile.
  for(rep in 1:3)for(method in if(rep%%2)c("v41","v42") else c("v42","v41")) {
    fn<-if(method=="v41")ref else fast
    elapsed<-system.time(for(j in 1:30) ans<-fn(int,th,plan,FALSE))[["elapsed"]]/30
    cat(sprintf("V42_FITTED_TIMING\t%s\t%d\t%s\t%.17g\n",label,rep,method,elapsed))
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
