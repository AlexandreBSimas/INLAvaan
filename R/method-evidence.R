# Adapted from upstream R/method-loglik.R and R/method-deviance.R,
# haziqj/INLAvaan at 416ec811bb3891708f667558fd21ca0b5246e907. Keep the native branch's
# DIC centre and distinguish raw joint integral from normalized evidence.
# The inherited lavaan logLik must not be mistaken for Bayesian evidence.
# Register both stats S3 and package S4 entry points for INLAvaan.
# Leave ordinary lavaan's own S4 API untouched.
logLik.INLAvaan <- function(object,type=c("marginal","plugin"),...) {
  type<-match.arg(type)
  int<-get_inlavaan_internal(object)
  if(type=="marginal")
    return(structure(int$mloglik,class="inlavaan_logLik",
      interpretation="raw approximate log joint integral; prior normalization not applied"))
  v<-int$DIC$Dhat
  if(length(v)!=1L||!is.finite(v)||v>=1e40)
    stop("type = 'plugin' requires finite DIC components; refit with test = 'standard'.")
  if(!identical(int$lavmodel@estimator,"ML"))
    stop("Classical plug-in AIC/BIC requires ML, not composite likelihood.")
  # Use the fitted sample count without ambiguous S3/S4 nobs dispatch.
  n<-as.numeric(int$lavsamplestats@ntotal)
  if(length(n)!=1L||!is.finite(n)||n<=0)stop("Invalid fitted sample size")
  structure(-v/2,df=length(int$theta_star),nobs=n,class="logLik")
}
setMethod("logLik","INLAvaan",logLik.INLAvaan)

print.inlavaan_logLik <- function(x,digits=3L,...) {
  cat("'log Lik.' ",format(round(as.numeric(x),digits))," (raw approximate joint integral)\n",sep="")
  cat("Scientific prior normalization not applied. See scientific_evidence().\n")
  invisible(x)
}

AIC.INLAvaan <- function(object,...,k=2) {
  stop("AIC of a Bayesian joint integral is not defined; use AIC(logLik(object, type = 'plugin')) for a classical point-estimate comparison.",call.=FALSE)
}
setMethod("AIC","INLAvaan",AIC.INLAvaan)
BIC.INLAvaan <- function(object,...) {
  stop("BIC of a Bayesian joint integral is not defined; use BIC(logLik(object, type = 'plugin')) for a classical point-estimate comparison.",call.=FALSE)
}
setMethod("BIC","INLAvaan",BIC.INLAvaan)

deviance.INLAvaan <- function(object,type=c("mean","plugin"),...) {
  type<-match.arg(type)
  int<-get_inlavaan_internal(object)
  D<-int$DIC
  v<-if(type=="mean")D$Dbar else D$Dhat
  if(length(v)!=1L||!is.finite(v)||v>=1e40)
    stop("deviance requires finite DIC components; refit with test = 'standard'.")
  structure(v,pD=D$pD,DIC=D$dic,class="inlavaan_deviance")
}
setMethod("deviance","INLAvaan",deviance.INLAvaan)
print.inlavaan_deviance <- function(x,digits=3L,...) {
  cat("Deviance:",format(round(as.numeric(x),digits)),"\n")
  cat("pD =",format(round(attr(x,"pD"),digits)),
      ", DIC =",format(round(attr(x,"DIC"),digits)),"\n")
  invisible(x)
}
