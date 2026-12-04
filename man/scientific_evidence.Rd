\name{scientific_evidence}
\alias{scientific_evidence}
\title{Diagnose scientific evidence normalization}
\usage{scientific_evidence(object, n = 8192L, reps = 8L, seed = 620L,
 log_tol = 0.02, confidence = 0.99)}
\arguments{
\item{object}{A fit or current internal object with recorded target provenance.}
\item{n,reps,seed,log_tol,confidence}{Historical integration controls, validated but not used for the exact unit-support-mass scope.}
}
\description{Return evidence normalization information for the initial proved normalized Gaussian path scope. For those path targets the prior support mass is exactly one. General covariance-support correction is not yet reconciled; unsupported fits are refused.}
\details{The extended scope also admits complete observed recursive Gaussian models with explicit intercepts, independent positive disturbances and supported proper variance-scale priors after a separate residual likelihood check. A bounded one/two-factor marker-identified CFA with zero means and independent residuals is also supported when residual priors are proper gamma precision priors, and factor priors satisfy the explicit proof. Its exact upstream correlation prior mass includes the epsilon-shrunken transformation and the literal beta-density constant; adjusted log evidence subtracts the log mass.}
\value{A list with raw evidence approximation, exact log prior support mass, adjusted approximation, scope and provenance. This is not a posterior-integral accuracy certificate.}
