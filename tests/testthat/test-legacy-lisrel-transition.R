# Direct tests of the recovered R-only transition kernel. No private data.
legacy_fixture <- function(missing=FALSE) {
  spec <- function(a,idx=integer(),pos=integer())
    list(nrow=nrow(a),ncol=ncol(a),values=as.numeric(a),
         free_x_idx=as.integer(idx),free_pos_idx=as.integer(pos))
  m <- list(lambda=spec(matrix(c(1,.8),2,1),1,2),
            theta=spec(diag(c(.5,.7)),c(2,3),c(1,4)),
            psi=spec(matrix(.9,1,1),4,1),
            nu=spec(matrix(c(.1,-.2),2,1),c(5,6),c(1,2)),
            alpha=spec(matrix(0,1,1)))
  S <- matrix(c(1.5,.55,.55,1.4),2,2)
  g <- list(loglik_x=0,has_beta=FALSE,has_mean=TRUE,has_missing=missing,
            matrices=m,sample_cov=S,sample_mean=matrix(c(.2,-.1),2,1),
            nobs=100L,missing=NULL)
  if(missing) {
    g$missing <- list(
      list(SY_values=as.numeric(S),SY_nrow=2L,SY_ncol=2L,MY=c(.2,-.1),
           var_idx=c(TRUE,TRUE),p_obs=2L,freq=60L),
      list(SY_values=1.1,SY_nrow=1L,SY_ncol=1L,MY=.3,
           var_idx=c(TRUE,FALSE),p_obs=1L,freq=40L))
    g$sample_cov <- g$sample_mean <- g$nobs <- NULL
  }
  x <- c(.8,.5,.7,.9,.1,-.2)
  list(type="lisrel_ml_single_group",groups=list(g,g),x_free_start=x)
}
legacy_ref_ll <- function(d,x) {
  B <- matrix(c(1,x[1]),2,1)
  C <- x[4]*tcrossprod(B)+diag(x[2:3])
  mu <- x[5:6]
  score <- function(S,M,n,idx) {
    A <- C[idx,idx,drop=FALSE];z <- M-mu[idx]
    -n/2*(length(idx)*log(2*pi)+as.numeric(determinant(A,logarithm=TRUE)$modulus)+
      sum(solve(A)*S)+as.numeric(crossprod(z,solve(A,z))))
  }
  sum(vapply(d$groups,function(g) {
    if(!g$has_missing) return(score(g$sample_cov,as.numeric(g$sample_mean),
                                    g$nobs,1:2))
    sum(vapply(g$missing,function(p) score(matrix(p$SY_values,p$SY_nrow,p$SY_ncol),
                                           p$MY,p$freq,which(p$var_idx)),numeric(1)))
  },numeric(1)))
}
test_that("repaired LISREL transition reuses joint moments and scores", {
  ptr <- get("ivc_legacy_lisrel_score",asNamespace("INLAvaan"))
  for(missing in c(FALSE,TRUE)) {
    d <- legacy_fixture(missing); x <- d$x_free_start
    z <- .Call(ptr,d,x)
    expect_equal(z$loglik,legacy_ref_ll(d,x),tolerance=1e-11)
    fd <- vapply(seq_along(x),function(j) {
      a <- b <- x; a[j] <- a[j]+1e-5; b[j] <- b[j]-1e-5
      (legacy_ref_ll(d,a)-legacy_ref_ll(d,b))/2e-5
    },numeric(1))
    expect_lt(max(abs(z$grad-fd)/pmax(1,abs(fd))),1e-7)
    bad <- x;bad[2:3] <- -100
    z <- .Call(ptr,d,bad)
    expect_equal(z$loglik,-1e40)
    expect_true(all(is.na(z$grad)))
  }
})
test_that("opt-in public fit retains current scientific target and provenance", {
  skip_if(Sys.getenv("INLAVAAN_RUN_LEGACY_TRANSITION_TESTS")!="true")
  model <- "visual =~ x1+x2+x3
textual =~ x4+x5+x6
speed =~ x7+x8+x9"
  for(means in c(FALSE,TRUE)) {
    args <- list(model=model,data=lavaan::HolzingerSwineford1939,
                 std.lv=TRUE,meanstructure=means,cores=1L,test="none",
                 nsamp=1000L,vb_correction="none",marginal_method="gaussian",
                 control=list(centring=FALSE),silent=TRUE)
    ref <- withr::with_options(list(inlavaan.legacy_lisrel=FALSE),{
      set.seed(601);do.call(acfa,args)
    })
    got <- withr::with_options(list(inlavaan.legacy_lisrel=TRUE,
       inlavaan.native_path=FALSE,inlavaan.native_curvature=FALSE),{
      set.seed(601);do.call(acfa,args)
    })
    a <- got@external$inlavaan_internal
    b <- ref@external$inlavaan_internal
    p <- a$engine$legacy_lisrel
    expect_true(p$native_calls>0L)
    expect_equal(p$fallback_calls,0L)
    expect_gte(p$reference_checks,4L)
    expect_false(p$shared_core_fit)
    expect_identical(p$integrated_saturated_means,!means)
    expect_lt(max(abs(a$theta_star_novbc-b$theta_star_novbc)/
                    sqrt(diag(b$Omega))),1e-2)
    expect_lt(abs(a$mloglik-b$mloglik),1e-2)
    expect_true(is.null(b$engine$legacy_lisrel))
    args$cores <- 2L
    expect_error(withr::with_options(list(inlavaan.legacy_lisrel=TRUE),
                                     do.call(acfa,args)),
                 "explicit cores = 1")
  }
})

test_that("singleton FIML scalar sentinel is expanded only for one observation", {
  p <- list(var.idx=c(TRUE,FALSE,TRUE),MY=c(1,2),SY=0,freq=1L)
  a <- legacy_lisrel_pattern(p,3L)
  expect_identical(a$SY_values,rep(0,4))
  expect_identical(a$SY_nrow,2L)
  bad <- p;bad$freq <- 2L
  expect_error(legacy_lisrel_pattern(bad,3L),"invalid FIML pattern")
  bad <- p;bad$SY <- 1
  expect_error(legacy_lisrel_pattern(bad,3L),"invalid FIML pattern")
  bad <- p;bad$var.idx <- c(TRUE,NA,TRUE)
  expect_error(legacy_lisrel_pattern(bad,3L),"invalid FIML pattern")
  bad <- p;bad$freq <- 1.5
  expect_error(legacy_lisrel_pattern(bad,3L),"invalid FIML pattern")
  bad <- p;bad$SY <- matrix(c(0,1,1,0),2)
  expect_error(legacy_lisrel_pattern(bad,3L),"invalid FIML pattern")
})
