test_that("independent regression posterior and deletion oracle refines",{
  for(label in names(reg44_fixtures())) {
    d<-reg44_fixtures()[[label]]
    a<-reg44_reference(d$x,d$y)
    b<-reg44_reference(d$x,d$y,16,.01)
    gap<-max(abs(a$scores-b$scores),abs(a$logZ-b$logZ),
      abs(a$mean-b$mean),abs(a$cov-b$cov))
    identity_gap<-max(abs(b$scores[,"log_cpo"]-b$scores[,"deleted_lpd"]))
    cat(sprintf("REF44\t%s\t%.17g\t%.17g\t%.17g\n",
      label,gap,identity_gap,max(b$scores[,"edge"])))
    expect_lt(gap,1e-8)
    expect_lt(identity_gap,1e-8)
    expect_lt(max(b$scores[,"edge"]),1e-12)
  }
})
test_that("fitted Gaussian carrier and actual posterior predictive accuracy pilot",{
  for(label in names(reg44_fixtures())) {
    d<-reg44_fixtures()[[label]]
    f<-asem("y ~ x\ny ~ 0*1\ny ~~ y",d,fixed.x=TRUE,
      meanstructure=TRUE,use_gcp=FALSE,verbose=FALSE,nsamp=32,
      vb_correction=FALSE,test="none",marginal_method="marggaus",
      dp=priors_for(beta="normal(0,2)",theta="gamma(2,1)[prec]",
                    psi="gamma(2,1)[prec]"))
    int<-get_inlavaan_internal(f);pt<-int$partable
    ib<-unique(pt$free[pt$lhs=="y"&pt$op=="~"&pt$rhs=="x"&pt$free>0L])
    it<-unique(pt$free[pt$lhs=="y"&pt$op=="~~"&pt$rhs=="y"&pt$free>0L])
    th<-as.numeric(int$theta_star);O<-unname(int$Sigma_theta)
    expect_equal(length(th),2L)
    expect_equal(sort(c(ib,it)),1:2)
    ord<-c(ib,it);mu<-th[ord];C<-O[ord,ord,drop=FALSE]
    plan<-predictive_row_plan(int)
    expect_equal(sort(plan$units$case),seq_len(nrow(d)))
    expect_true(isTRUE(int$evidence_prior_included))
    # Exact target comparison, including normalizing constants and
    # log-precision Jacobian, at mode and dispersed states.
    for(delta in list(c(0,0),c(.13,-.17),c(-.21,.3))) {
      t<-th;t[ord]<-mu+delta
      target<-reg44_joint(t[ib],t[it],d$x,d$y)
      expect_lt(abs(int$joint_lp(t)-target),1e-7)
      rr<-predictive_row_loglik(int,t,plan)
      idx<-rr$units$case
      expect_equal(rr$loglik,dnorm(d$y[idx],t[ib]*d$x[idx],exp(t[it]/2),log=TRUE),
        tolerance=1e-9)
    }
    dr<-reg44_derivatives(mu[1],mu[2],d$x,d$y)
    raw<-dr$precision
    expect_true(min(eigen(raw,symmetric=TRUE,only.values=TRUE)$values)>0)
    expected<-solve(raw)
    station<-max(abs(dr$score)/sqrt(diag(raw)))
    covgap<-max(abs(C-expected)/(1+abs(expected)))
    cat(sprintf("CARRIER44\t%s\t%.17g\t%.17g\t%.17g\n",
      label,station,covgap,min(eigen(raw,symmetric=TRUE,only.values=TRUE)$values)))
    expect_lt(station,1e-4)
    expect_lt(covgap,1e-6)
    b<-predictive_fitted_quadratic_batched(int,th,O,plan,7L)
    idx<-b$units$case
    r<-reg44_reference(d$x,d$y,16,.01)
    g<-reg44_gaussian_reference(mu,C,d$x,d$y)
    g2<-reg44_gaussian_reference(mu,C,d$x,d$y,16,.01)
    expect_lt(max(abs(g-g2)),1e-8)
    # Statistical errors are outcomes, not assertions. Preserve each
    # case, nonexistence flag, and signed error; do not tune thresholds.
    zz<-b$quadratic
    for(i in seq_along(idx)) {
      k<-idx[i]
      vals<-c(r$scores[k,"lpd"],r$scores[k,"p_waic"],r$scores[k,"log_cpo"],
        g2[k,"lpd"],g2[k,"p_waic"],zz$lpd[i],zz$p_waic[i],zz$log_cpo[i],
        zz$lpd_first[i],zz$log_cpo_first[i],as.numeric(zz$lpd_exists[i]),
        as.numeric(zz$cpo_exists[i]),zz$min_whitened_eigen[i],zz$max_whitened_eigen[i])
      cat(paste(c("SCORE44",label,k,format(vals,digits=17,scientific=TRUE,trim=TRUE)),
        collapse="\t"),"\n",sep="")
    }
    # Predeclared descriptive review thresholds, not release gates.
    # Both posterior approximation and quadratic surrogate errors.
    for(method in c("quadratic","first")) {
      lp<-if(method=="quadratic")zz$lpd else zz$lpd_first
      cp<-if(method=="quadratic")zz$log_cpo else zz$log_cpo_first
      lerr<-if(all(is.finite(lp)))max(abs(lp-r$scores[idx,"lpd"])) else Inf
      cerr<-if(all(is.finite(cp)))max(abs(cp-r$scores[idx,"log_cpo"])) else Inf
      cat(sprintf("REVIEW44\t%s\t%s\t%.17g\t%.17g\t%s\n",label,method,lerr,cerr,
        if(lerr<=.05&&cerr<=.10)"PASS_PILOT" else "REVIEW"))
    }
    expect_equal(nrow(zz),nrow(d))
    expect_true(all(is.finite(zz$p_waic)))
    expect_identical(zz$cpo_exists,is.finite(zz$log_cpo))
    expect_identical(zz$lpd_exists,is.finite(zz$lpd))
  }
})
