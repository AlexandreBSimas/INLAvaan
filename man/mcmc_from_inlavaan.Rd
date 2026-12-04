\name{mcmc_from_inlavaan}
\alias{mcmc_from_inlavaan}
\title{Sample a recorded normalized Gaussian path target}
\usage{mcmc_from_inlavaan(fit, n_samples = 2000L, burnin = 1000L,
 thin = 1L, seed = NULL, verbose = TRUE)}
\arguments{
\item{fit}{A fit with recorded target provenance.}
\item{n_samples,burnin,thin}{Number of kept draws, burn-in iterations and thinning interval.}
\item{seed}{Optional nonnegative integer seed.}
\item{verbose}{Report acceptance information.}
}
\description{Random-walk Metropolis with burn-in-only scale adaptation, evaluating the current R target. The initial supported scope is fully observed recursive Gaussian paths with zero fixed means, known independent disturbance variances and proper independent normal coefficient priors. Other targets are refused.}
\value{An inlavaan_mcmc object with named scientific and working-coordinate draws, acceptance counts as rates, autocorrelation-based ESS and MCSE diagnostics, and provenance.}
\details{The extended scope also admits complete observed recursive Gaussian models with explicit intercepts, independent positive disturbances and proper supported variance-scale priors after a separate residual likelihood check. One chain does not certify convergence. This is a same-implementation comparison, not an independent reference.}
