\name{compare_mcmc}
\alias{compare_mcmc}
\title{Compare scientific posterior marginal densities with reference draws}
\usage{compare_mcmc(fit_blavaan, ..., params = NULL, show_error = TRUE,
 truth = NULL, use_ggplot = TRUE,
 parameterization = c("auto", "raw", "standardized"), nrow = NULL, ncol = NULL,
 joint_nsamp = 0L, joint_seed = NULL, reference_scale = NULL)}
\arguments{
\item{reference_scale}{For bounded standardised CFA comparison, explicitly specify \code{"std.all"} with a named matrix of already standardised reference draws and positive joint_nsamp. Reference identity remains unverified.}
\item{fit_blavaan}{A blavaan fit, inlavaan_mcmc result, or named numeric draws matrix.}
\item{...}{Named fitted INLAvaan objects or current internal representations.}
\item{params}{Common scientific parameter names, or NULL.}
\item{show_error}{Show discrepancy annotations.}
\item{truth}{Optional named true values.}
\item{use_ggplot}{Use ggplot2 when available.}
\item{parameterization}{Raw comparison or explicitly declared std.all draws for a supported simple CFA; other standardised comparisons are refused.}
\item{nrow,ncol}{Optional facet layout.}
\item{joint_nsamp}{Zero (default) omits dependence diagnostics; otherwise generate this many approximate scientific-scale joint draws per fit.}
\item{joint_seed}{Optional seed; explicitly seeded calls restore prior RNG state.}
}
\description{Compare stored finite-grid marginal densities against raw reference draws. Reference origin and target equivalence are not independently certified.}
\value{Plots, legacy discrepancy metrics, descriptive mean, variance, CDF, quantile and tail metrics, aligned densities, reference metadata and optional descriptive joint covariance/correlation metrics with omitted parameter identities.}
\details{The normalized Jensen-Shannon agreement is 100 times one minus the divergence divided by log(2). Finite-grid and kernel-smoothed comparisons are descriptive, not a joint-posterior or tail certificate. Same-implementation MCMC is not an independent oracle. Standardised CFA densities are kernel-smoothed from actual joint draws; unit latent variances are listed as point masses, not smoothed. Defined raw-scale quantities are evaluated on the same draws; a derived column with undefined values is omitted from joint covariance with its undefined share, without dropping joint rows.}
