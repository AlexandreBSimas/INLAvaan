#' Diagnose scientific covariance prior normalization of approximate evidence
#'
#' Apply the scientific covariance prior normalizing constant to the
#' existing approximate log joint integral, without modifying the fit.
#' This does not certify the accuracy of the Laplace/VB integral.
#' Only complete proper priors and the scope of the scientific prior
#' support plan are supported. PML and fits without priors are excluded.
#' @param object INLAvaan fit or its internal representation from a build
#'   recording evidence provenance.
#' @param n Power-of-two number of nodes per randomized replicate.
#' @param reps Number of independent replicates (at least four).
#' @param seed Nonnegative integer seed.
#' @param log_tol Maximum allowed discrepancy and IID confidence
#'   interval radius on the log prior mass scale.
#' @param confidence Confidence level for the independent IID binomial interval.
#' @return List of raw approximation, normalization estimates,
#'   diagnostics and adjusted approximation (NA when the gate fails).
#' @export
scientific_evidence <- function(object,n=8192L,reps=8L,seed=620L,
                                log_tol=.02,confidence=.99) {
  int<-if(inherits(object,"inlavaan_internal"))object else get_inlavaan_internal(object)
  if(!isTRUE(int$evidence_prior_included)||
     !identical(int$evidence_kernel,"R prior_logdens_vectorized; scientific covariance support"))
    stop("Evidence requires a fit with complete recorded prior-kernel provenance")
  if(!identical(int$lavmodel@estimator,"ML"))
    stop("Scientific evidence diagnostic requires ML, not composite likelihood")
  if(!is.finite(int$mloglik))stop("Nonfinite raw evidence approximation")
  stopifnot(length(n)==1L,is.finite(n),n>=64L,log2(n)==floor(log2(n)),
    length(reps)==1L,is.finite(reps),reps>=4L,reps==floor(reps),
    length(seed)==1L,is.finite(seed),seed>=0L,seed==floor(seed),
    seed+3*reps+10<.Machine$integer.max,
    length(log_tol)==1L,is.finite(log_tol),log_tol>0,
    length(confidence)==1L,is.finite(confidence),confidence>0,confidence<1)
  plan<-prior_support_plan(int$partable,int$lavmodel)
  low<-prior_support_mass(plan,n/2,reps,seed)
  high<-prior_support_mass(plan,n,reps,seed+reps+1L)
  iid<-prior_support_mass(plan,n,reps,seed+2*reps+2L,method="iid")
  # Exact binomial interval for independent IID support indicators.
  # This is a confidence interval, not a deterministic error bound.
  N<-n*reps;K<-sum(iid$counts);alpha<-1-confidence
  bounds<-c(if(K==0)0 else stats::qbeta(alpha/2,K,N-K+1),
            if(K==N)1 else stats::qbeta(1-alpha/2,K+1,N-K))
  log_ci<-plan$log_rect_mass_r+log(bounds)
  lm<-high$log_mass_r
  diffs<-c(refinement=abs(lm-low$log_mass_r),
    iid_agreement=abs(lm-iid$log_mass_r),
    iid_interval_radius=max(abs(lm-log_ci)),
    rqmc_mcse=high$log_mass_mcse)
  pass<-is.finite(lm)&&all(is.finite(diffs))&&all(diffs<=log_tol)
  list(status=if(pass)"PASS_NORMALIZER_ESTIMATE" else "REVIEW_NORMALIZER",
       raw_log_joint_integral_approx=int$mloglik,
       log_prior_mass_estimate=lm,log_prior_mass_iid_ci=log_ci,
       log_prior_mass_mcse=high$log_mass_mcse,
       log_evidence_approx=if(pass)int$mloglik-lm else NA_real_,
       candidate_log_evidence_approx=if(is.finite(lm))int$mloglik-lm else NA_real_,
       normalizer_gates=diffs,log_tol=log_tol,confidence=confidence,
       low=low,high=high,iid=iid,
       scope="Scientific covariance support only; existing prior and approximate joint integral retained",
       posterior_integral_accuracy_certified=FALSE)
}
