\name{compare_mcmc}
\alias{compare_mcmc}
\title{Compare scientific posterior marginal densities with reference draws}
\usage{compare_mcmc(fit_blavaan, ..., params = NULL, show_error = TRUE,
 truth = NULL, use_ggplot = TRUE,
 parameterization = c("auto", "raw", "standardized"), nrow = NULL, ncol = NULL)}
\arguments{
\item{fit_blavaan}{A blavaan fit, inlavaan_mcmc result, or named numeric draws matrix.}
\item{...}{Named fitted INLAvaan objects or current internal representations.}
\item{params}{Common scientific parameter names, or NULL.}
\item{show_error}{Show discrepancy annotations.}
\item{truth}{Optional named true values.}
\item{use_ggplot}{Use ggplot2 when available.}
\item{parameterization}{Raw comparison is currently implemented; standardized comparison is explicitly unsupported.}
\item{nrow,ncol}{Optional facet layout.}
}
\description{Compare stored finite-grid marginal densities against raw reference draws. Reference origin and target equivalence are not independently certified.}
\value{Plots, legacy discrepancy metrics, descriptive mean, variance, CDF, quantile and tail metrics, aligned densities and reference metadata.}
\details{The normalized Jensen-Shannon agreement is 100 times one minus the divergence divided by log(2). Finite-grid and kernel-smoothed comparisons are descriptive, not a joint-posterior or tail certificate. Same-implementation MCMC is not an independent oracle.}
