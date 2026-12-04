test_that("local Gaussian marginal and factored quadratic agree with full oracle",{
  set.seed(43001)
  q<-5L;u<-c(1L,4L)
  R<-matrix(rnorm(q*q),q,q);O<-tcrossprod(R)/20+diag(q)/10
  s<-c(.3,-.7);H<-matrix(c(-.4,.2,.2,.1),2)
  sg<-numeric(q);sg[u]<-s
  Hg<-matrix(0,q,q);Hg[u,u]<-H
  a<-predictive_quadratic_unit(-2,sg,Hg,O)
  b<-predictive_quadratic_factored(-2,s,H,t(chol(O[u,u])))
  # Full whitening has extra zero eigenvalues; extrema need only
  # agree after adding those zeros to the local spectrum.
  for(k in setdiff(names(a),c("min_whitened_eigen","max_whitened_eigen")))
    expect_equal(as.numeric(a[[k]]),unname(b[k]),tolerance=1e-12)
  expect_equal(a$min_whitened_eigen,min(0,b["min_whitened_eigen"]),tolerance=1e-12)
  expect_equal(a$max_whitened_eigen,max(0,b["max_whitened_eigen"]),tolerance=1e-12)
  for(h in c(-2,2)) {
    a<-predictive_quadratic_unit(-1,.1,matrix(h,1),matrix(1,1))
    b<-predictive_quadratic_factored(-1,.1,matrix(h,1),matrix(1,1))
    expect_equal(unname(b["lpd_exists"]),as.numeric(a$lpd_exists))
    expect_equal(unname(b["cpo_exists"]),as.numeric(a$cpo_exists))
    expect_equal(unname(b["lpd"]),a$lpd)
    expect_equal(unname(b["log_cpo"]),a$log_cpo)
    expect_equal(unname(b["p_waic"]),a$p_waic)
  }
})
quadratic_fitted_check <- function(f,label) {
  int<-get_inlavaan_internal(f);plan<-predictive_row_plan(int)
  th<-as.numeric(int$theta_star);q<-length(th)
  set.seed(43002)
  R<-matrix(rnorm(q*q),q,q)/sqrt(q)
  # Explicit deterministic Gaussian carrier, not a fitted posterior.
  O<-.0005*(tcrossprod(R)+diag(q))
  a<-predictive_fitted_structured(int,th,plan,TRUE)
  n<-length(a$loglik);expected<-vector("list",n);off<-0L
  for(H in a$group_hessian) {
    for(i in seq_len(dim(H)[1])) {
      k<-off+i
      expected[[k]]<-predictive_quadratic_unit(a$loglik[k],a$score[k,],
        matrix(H[i,,],q,q),O)
    }
    off<-off+dim(H)[1]
  }
  expected<-as.data.frame(do.call(rbind,lapply(expected,unlist)))
  fields<-setdiff(names(expected),c("min_whitened_eigen","max_whitened_eigen"))
  for(batch in c(7L,64L,1000L)) {
    b<-predictive_fitted_quadratic_batched(int,th,O,plan,batch)
    expect_identical(b$units,a$units)
    expect_equal(b$loglik,a$loglik,tolerance=1e-10)
    expect_true(all(b$diagnostics$actual_max_batch<=batch))
    expect_equal(sum(b$diagnostics$rows),n)
    for(k in fields) {
      r<-as.numeric(expected[[k]]);z<-as.numeric(b$quadratic[[k]])
      expect_identical(is.na(z),is.na(r))
      good<-is.finite(r)
      expect_identical(is.finite(z),good)
      gap<-if(any(good))max(abs(r[good]-z[good])/(1+abs(r[good]))) else 0
      cat(sprintf("BATCH_GAP\t%s\t%d\t%s\t%.17g\n",label,batch,k,gap))
      expect_lt(gap,1e-9)
    }
    # The local spectrum is the nontrivial part of the full spectrum;
    # add omitted zero eigenvalues for global extrema.
    for(g in seq_len(nrow(b$diagnostics))) {
      idx<-which(b$units$group==g)
      lo<-b$quadratic$min_whitened_eigen[idx]
      hi<-b$quadratic$max_whitened_eigen[idx]
      if(b$diagnostics$unrestricted[g]<q){lo<-pmin(0,lo);hi<-pmax(0,hi)}
      expect_equal(lo,expected$min_whitened_eigen[idx],tolerance=1e-8)
      expect_equal(hi,expected$max_whitened_eigen[idx],tolerance=1e-8)
    }
    for(g in seq_len(nrow(b$diagnostics))) {
      d<-b$diagnostics[g,]
      cat(sprintf("BATCH_SIZE\t%s\t%d\t%d\t%d\t%d\t%d\t%d\n",label,batch,
        d$group,d$scientific,d$unrestricted,d$actual_max_batch,d$chunks))
    }
  }
  expect_error(predictive_fitted_quadratic_batched(int,th,O,plan,max_bytes=1),"budget")
  expect_error(predictive_fitted_quadratic_batched(int,th,-O,plan))
}
test_that("batched quadratic integration preserves multigroup and GCP scores",{
  dat<-lavaan::HolzingerSwineford1939
  mod<-"visual =~ x1+x2+x3\ntextual =~ x4+x5+x6"
  for(gcp in c(FALSE,TRUE)) {
    f<-acfa(mod,dat,group="school",group.equal="loadings",std.lv=TRUE,
      meanstructure=TRUE,use_gcp=gcp,verbose=FALSE,nsamp=32,
      vb_correction=FALSE,test="none",marginal_method="marggaus")
    quadratic_fitted_check(f,paste0("multigroup_",gcp))
  }
})
test_that("batched quadratic integration preserves missing patterns",{
  dat<-lavaan::HolzingerSwineford1939
  dat$x2[seq(2,nrow(dat),19)]<-NA;dat$x5[seq(3,nrow(dat),17)]<-NA
  mod<-"visual =~ x1+x2+x3\ntextual =~ x4+x5+x6"
  for(gcp in c(FALSE,TRUE)) {
    f<-acfa(mod,dat,missing="ML",meanstructure=TRUE,use_gcp=gcp,
      verbose=FALSE,nsamp=32,vb_correction=FALSE,test="none",marginal_method="marggaus")
    quadratic_fitted_check(f,paste0("FIML_",gcp))
  }
})
test_that("batched quadratic integration preserves complete fixed and random x",{
  set.seed(73109)
  x<-rnorm(250);m<-.5*x+rnorm(250);y<-.2*x+.7*m+rnorm(250)
  dat<-data.frame(x=x,m=m,y=y)
  mod<-"m ~ a*x\ny ~ b*m+c*x\nab := a*b"
  for(fixed in c(TRUE,FALSE)) {
    f<-asem(mod,dat,fixed.x=fixed,meanstructure=TRUE,use_gcp=FALSE,
      verbose=FALSE,nsamp=32,vb_correction=FALSE,test="none",marginal_method="marggaus")
    quadratic_fitted_check(f,paste0("fixed_x_",fixed))
  }
})
test_that("centered fitted factorization cannot silently become deletion scoring",{
  f<-acfa("visual =~ x1+x2+x3",lavaan::HolzingerSwineford1939,
    meanstructure=FALSE,use_gcp=FALSE,verbose=FALSE,nsamp=32,
    vb_correction=FALSE,test="none",marginal_method="marggaus")
  int<-get_inlavaan_internal(f);th<-as.numeric(int$theta_star)
  expect_error(predictive_fitted_quadratic_batched(int,th,diag(length(th))),
    "not a deletion target")
})
