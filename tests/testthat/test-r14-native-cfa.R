test_that("experimental native CFA compares exact U prior and row likelihood without replacing R", {
  skip_on_cran()
  for(q in 1:2){
    set.seed(1401L+q)
    n<-100L;f<-rnorm(n);g<-.3*f+sqrt(1-.3^2)*rnorm(n)
    data<-data.frame(y1=f+rnorm(n,sd=.7),y2=.9*f+rnorm(n,sd=.6),y3=1.1*f+rnorm(n,sd=.8),
      y4=g+rnorm(n,sd=.6),y5=.8*g+rnorm(n,sd=.7),y6=1.2*g+rnorm(n,sd=.8))
    data<-data[,seq_len(3L*q),drop=FALSE]
    if(q==2L)data[seq(3,n,by=13),"y2"]<-NA_real_
    model<-paste(c("f =~ 1*y1+y2+y3",if(q==2L)c("g =~ 1*y4+y5+y6","f ~~ g"),
      "f ~ 0*1",if(q==2L)"g ~ 0*1",paste0(names(data)," ~ 0*1")),collapse="\n")
    fit<-acfa(model,data,meanstructure=TRUE,fixed.x=FALSE,conditional.x=FALSE,std.lv=FALSE,
      missing=if(q==2L)"ml" else "listwise",
      dp=priors_for(lambda="normal(0,2)",theta="gamma(2,1)[prec]",psi="gamma(2,1)[var]",rho="beta(1,1)"),
      control=inlavaan_control(centring=FALSE),test="none",silent=TRUE,
      vb_correction=FALSE,marginal_method="gaussian",nsamp=8L,cores=1L)
    z<-r14_cfa_matched_compare(fit)
    expect_true(all(z$fixed_points$status==0L))
    expect_lt(max(z$fixed_points$log_joint_gap),1e-8)
    expect_lt(max(z$fixed_points$score_gap),1e-8)
    expect_lt(max(z$fixed_points$row_ll_gap),1e-8)
    expect_identical(z$native$status,0L)
    if(z$native$status==0L){
      expect_lt(z$native$info[["raw_score"]],3e-7)
      expect_lt(max(abs(z$native$H%*%z$native$cov-diag(length(z$native$mode)))),1e-8)
      expect_identical(names(z$native$mode),names(coef(fit)))
      expect_lt(z$oracle$scaled_curvature_gap,3e-5)
      expect_lt(z$oracle$log_evidence_gap,3e-5)
      expect_lt(z$oracle$literal_offset_gap,1e-12)
      expect_lt(z$oracle$row_likelihood_gap,1e-8)
      expect_false(z$native$posterior_accuracy_certified)
      expect_false(z$native$scientific_means_sd_available)
      # Nonconjugate fit agreement is diagnostic, not a replacement for exact
      # independent target validation or a silently relaxed mode gate.
      expect_true(all(is.finite(c(z$R_mode,z$R_cov,z$R_raw_laplace,z$native$mode,z$native$normalized_laplace))))
    }
    dest<-Sys.getenv("R14_CFA_EVIDENCE",unset="")
    if(nzchar(dest))saveRDS(z,file.path(dest,paste0("cfa-q",q,".rds")))
  }
})
