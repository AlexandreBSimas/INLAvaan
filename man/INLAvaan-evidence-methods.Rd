\name{INLAvaan-evidence-methods}
\alias{logLik,INLAvaan-method}
\alias{AIC,INLAvaan-method}
\alias{BIC,INLAvaan-method}
\alias{deviance,INLAvaan-method}
\title{Log joint integral and deviance for INLAvaan models}
\usage{
\S4method{logLik}{INLAvaan}(object, type = c("marginal", "plugin"), ...)
\S4method{AIC}{INLAvaan}(object, ..., k = 2)
\S4method{BIC}{INLAvaan}(object, ...)
\S4method{deviance}{INLAvaan}(object, type = c("mean", "plugin"), ...)
}
\arguments{
\item{object}{An INLAvaan fit.}
\item{type}{For logLik, raw approximate joint integral or classical likelihood at the DIC centre. For deviance, posterior mean or DIC centre.}
\item{...}{Other arguments.}
\item{k}{Classical AIC penalty.}
}
\description{Distinguishes the approximate log joint integral, which has not been corrected for restricted prior mass, from the classical plug-in likelihood. Deviance is extracted from the stored DIC components.}
\details{The default marginal result is not certified normalized evidence. Use \code{scientific_evidence()} for an opt-in prior mass diagnostic. Direct AIC and BIC on a fit are disabled; for ML fits with DIC components use \code{AIC(logLik(object, type = "plugin"))} or the corresponding BIC call. The plug-in point is the centre used by this native branch's DIC implementation. Both stats S3 and package S4 entry points are registered for INLAvaan objects. Plain lavaan objects retain their own lavaan S4 methods.}
\value{A numeric log joint integral or deviance with appropriate class; a classical logLik object for the plug-in ML variant.}
