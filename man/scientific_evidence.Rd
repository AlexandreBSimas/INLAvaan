\name{scientific_evidence}
\alias{scientific_evidence}
\title{Diagnose scientific covariance prior normalization of approximate evidence}
\usage{
scientific_evidence(object, n = 8192L, reps = 8L, seed = 620L,
  log_tol = 0.02, confidence = 0.99)
}
\arguments{
\item{object}{INLAvaan fit or internal fit with recorded prior-kernel provenance.}
\item{n}{Power-of-two nodes per replicate.}
\item{reps}{Number of independent replicates, at least four.}
\item{seed}{Nonnegative integer seed.}
\item{log_tol}{Tolerance for log prior mass refinement, agreement and uncertainty diagnostics.}
\item{confidence}{Confidence level of the independent IID binomial interval.}
}
\description{Opt-in normalization diagnostic for the existing approximate log joint integral, conditional on scientific covariance support. No fit or default fit measure is modified.}
\details{The method is restricted to complete proper priors within the scientific support plan scope, and excludes composite likelihood and fits without priors. The normalization estimate is checked against an independent IID confidence interval and two randomized Sobol budgets. A passing normalizer estimate is not a certificate of posterior integral accuracy or Bayes factor accuracy.}
\value{A list of approximate raw integral, estimated prior mass, uncertainty diagnostics and adjusted approximate log evidence (NA if the normalizer gate fails).}
