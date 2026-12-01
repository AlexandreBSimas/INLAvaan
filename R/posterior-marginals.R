# All functions here compute summaries and also table of (x, f(x)) values for
# plotting of the jth component parameter's posterior marginal

finite_support_interval <- function(x, fallback = c(-1, 1)) {
  xf <- x[is.finite(x)]
  if (length(xf) < 2L) {
    return(fallback)
  }
  rng <- range(xf)
  if (!all(is.finite(rng)) || rng[1] >= rng[2]) {
    return(fallback)
  }
  rng
}

safe_sd_from_var <- function(vx) {
  if (!is.finite(vx)) {
    return(NA_real_)
  }
  sqrt(max(vx, 0))
}

# Selectively reconciled from upstream main 8daf2da: panelled
# skew-normal quadrature and stable lognormal moments; no API migration.
.gauss_legendre <- function(n) {
  i <- seq_len(n - 1)
  b <- i / sqrt(4 * i^2 - 1)
  cm <- diag(0, n)
  cm[cbind(i, i + 1)] <- b
  cm[cbind(i + 1, i)] <- b
  ev <- eigen(cm, symmetric = TRUE)
  ord <- order(ev$values)
  list(nodes = ev$values[ord], weights = 2 * ev$vectors[1, ord]^2)
}

# log(2 * pnorm(t)). For |t| < 1 it is log1p() of the error function, whose
# absolute error shrinks with |t|. A difference of these values that cancels to
# the order t^2 then keeps its accuracy, which pnorm(log.p = TRUE) loses.
log_2pnorm <- function(t) {
  out <- log(2) + pnorm(t, log.p = TRUE)
  small <- which(abs(t) < 1)
  out[small] <- log1p(sign(t[small]) * stats::pchisq(t[small]^2, df = 1))
  out
}

# Nodes z and weights w with E[f(Z)] = sum(w * f(z)) for Z ~ SN(0, 1, alpha): a
# Gauss-Legendre rule in panels on |z| <= 10. pnorm(alpha * z) is close to a
# step at zero when |alpha| is large, and one rule over the whole line converges
# slowly there. The panels follow that layer instead. With a = 8.5 / |alpha|,
# they cover [-a, 0], [0, a] and the rest of the heavy side. The light side
# beyond a is left out, where pnorm(alpha * z) is below 1e-17. A panel is at
# most 2.5 wide and holds 24 nodes, which gives 144 to 216 nodes.
sn_quadrature <- function(alpha, n = 24L, zmax = 10, layer = 8.5, width = 2.5) {
  a <- min(zmax, layer / abs(alpha))
  k_layer <- max(2, ceiling(a / width))
  k_outer <- ceiling((zmax - a) / width)
  breaks <- unique(c(
    seq(-a, a, length.out = 2 * k_layer + 1),
    seq(a, zmax, length.out = k_outer + 1)[-1]
  ))
  gl <- .gauss_legendre(n)
  half <- diff(breaks) / 2
  mid <- breaks[-length(breaks)] + half
  z <- rep(mid, each = n) + rep(half, each = n) * gl$nodes
  w <- rep(half, each = n) * gl$weights * 2 * dnorm(z) * pnorm(abs(alpha) * z)
  list(z = if (alpha < 0) -z else z, w = w)
}

# Mean and SD of x = ginv(theta) for theta ~ SN(xi, omega, alpha). `transform`
# names the map from x to theta. "identity" and "log" (where ginv is exp) have
# closed forms, and any other map is integrated by sn_quadrature().
sn_moments_ginv <- function(
  xi,
  omega,
  alpha,
  transform = "other",
  ginv = identity
) {
  if (!all(is.finite(c(xi, omega, alpha)))) {
    return(list(mean = NA_real_, sd = NA_real_))
  }
  if (transform == "identity") {
    return(sn_moments(xi, omega, alpha))
  }
  if (transform == "log") {
    # The moment generating function of theta gives the moments of exp(theta):
    # E[exp(t * theta)] = 2 * exp(xi * t + omega^2 * t^2 / 2) * pnorm(delta *
    # omega * t). The SD is the mean times sqrt(E[x^2] / E[x]^2 - 1), with the
    # ratio on the log scale, since E[x^2] - E[x]^2 cancels for a small omega.
    # delta is alpha / sqrt(1 + alpha^2), in a form where alpha^2 cannot
    # overflow.
    delta <- sign(alpha) / sqrt(1 + 1 / alpha^2)
    s <- delta * omega
    x_mean <- exp(xi + omega^2 / 2 + log_2pnorm(s))
    log_ratio <- omega^2 + log_2pnorm(2 * s) - 2 * log_2pnorm(s)
    return(list(mean = x_mean, sd = x_mean * sqrt(expm1(max(log_ratio, 0)))))
  }

  # The moments are taken about ginv() at the mean of theta, so that the
  # variance does not cancel for a small omega.
  quad <- sn_quadrature(alpha)
  centre <- ginv(sn_moments(xi, omega, alpha)$mean)
  dev <- ginv(xi + omega * quad$z) - centre
  dev_mean <- sum(quad$w * dev)
  list(
    mean = centre + dev_mean,
    sd = sqrt(max(sum(quad$w * dev^2) - dev_mean^2, 0))
  )
}
# The older branch does not supply the newer engine's sn_moments helper.
sn_moments <- function(xi, omega, alpha) {
  delta <- if (alpha == 0) 0 else sign(alpha)/sqrt(1+1/alpha^2)
  list(mean=xi+omega*delta*sqrt(2/pi),
       sd=omega*sqrt(1-2*delta^2/pi))
}
native_marginal_transform <- function(ginv) {
  if (identical(ginv,identity)) "identity" else if (identical(ginv,exp)) "log" else "other"
}

## ----- Two-piece asymmetric Gaussian -----------------------------------------
# Product factor log-pdf
prodfac_lp <- function(z, sigma_asym) {
  res <- 0
  for (j in seq_len(nrow(sigma_asym))) {
    if (z[j] > 0) {
      res <- res + -0.5 * (z[j] / sqrt(sigma_asym[j, "sigma_plus"]))^2
    } else {
      res <- res + -0.5 * (z[j] / sqrt(sigma_asym[j, "sigma_minus"]))^2
    }
  }
  res
}

# Marginalised distribution
marg_lp <- function(tj, j, theta_star, Sigma_theta, sigma_asym) {
  # Canonical-ordered Cholesky whitening — permutation invariant
  pnames    <- colnames(Sigma_theta)
  cperm     <- if (!is.null(pnames)) order(pnames) else seq_len(nrow(Sigma_theta))
  iperm     <- order(cperm)
  R         <- chol(Sigma_theta[cperm, cperm]) # canonical upper Cholesky
  L_canon   <- t(R)                            # lower Cholesky in canonical order
  # Rows → original order; cols stay canonical z-order
  L         <- L_canon[iperm, ]
  # L^{-1} for whitening: solve L x = b via canonical Cholesky
  # L^{-1} = L_canon^{-1} P, which is forwardsolve(L_canon, P x)

  sapply(tj, function(thetaj) {
    # Conditional expectation
    theta_new <- rep(NA, length(theta_star))
    theta_new[-j] <- theta_star[-j] +
      Sigma_theta[-j, j] / Sigma_theta[j, j] * (thetaj - theta_star[j])
    theta_new[j] <- thetaj

    # Whiten via canonical Cholesky: z = L^{-1}(θ - θ*)
    diff_canon <- (theta_new - theta_star)[cperm]
    z_new <- forwardsolve(L_canon, diff_canon)
    prodfac_lp(z_new, sigma_asym[cperm, , drop = FALSE])
  })
}

post_marg_asymgaus <- function(
  j = 1,
  g = identity,
  g_prime = function(x) 1,
  ginv = identity,
  ginv_prime = function(x) 1,
  theta_star,
  Sigma_theta,
  sigma_asym
) {
  # Build the density by laying out some points and spline interpolation
  tt <- theta_star[j] + seq(-4, 4, length = 100) * sqrt(Sigma_theta[j, j])
  yy <- marg_lp(
    tt,
    j = j,
    theta_star = theta_star,
    Sigma_theta = Sigma_theta,
    sigma_asym = sigma_asym
  )
  yy <- yy - max(yy) # stabilise
  fj_lp <- stats::splinefun(tt, yy)
  fj <- function(par) exp(fj_lp(par)) # unnormalised

  # PDF transform x = ginv(theta)
  transform_density <- function(.fj, hinv, hinv_prime) {
    function(y) .fj(hinv(y)) * abs(hinv_prime(y))
  }
  fj_orig <- transform_density(.fj = fj, hinv = g, hinv_prime = g_prime)

  # Posterior mean and SD
  x <- ginv(tt)
  dx <- diff(x)
  fx <- fj_orig(x)
  fmid <- (utils::head(fx, -1) + utils::tail(fx, -1)) / 2
  ymid <- (utils::head(x, -1) + utils::tail(x, -1)) / 2
  C <- sum(fmid * dx)
  fx <- fx / C
  Ex <- sum(ymid * fmid * dx) / C
  Vx <- sum(ymid^2 * fmid * dx) / C - Ex^2
  SDx <- safe_sd_from_var(Vx)

  # Posterior mode
  xmax <- stats::optimize(
    fj_orig,
    interval = finite_support_interval(x, range(tt)),
    maximum = TRUE
  )$maximum

  # Build CDF
  Fx <- c(0, cumsum(fmid * dx))
  Fx <- Fx / tail(Fx, 1)
  qfj_orig <- stats::splinefun(Fx, x, method = "monoH.FC")

  # Combine results
  res <- c(Ex, SDx, qfj_orig(c(0.025, 0.25, 0.5, 0.75, 0.975)), xmax)
  names(res) <- c("Mean", "SD", "2.5%", "25%", "50%", "75%", "97.5%", "Mode")

  list(
    summary = res,
    pdf_data = data.frame(x = x, y = fx)
  )
}

# Cache GH nodes for reuse across all post_marg_skewnorm calls
.gh61_cache <- local({
  cache <- new.env(parent = emptyenv())
  cache$val <- NULL
  function() {
    if (is.null(cache$val)) {
      cache$val <- .gauss_hermite(61)
    }
    cache$val
  }
})

# Skew normal approximations
post_marg_skewnorm <- function(
  j = 1,
  g = identity,
  g_prime = function(x) 1,
  ginv = identity,
  ginv_prime = function(x) 1,
  theta_star,
  Sigma_theta,
  sn_params
) {
  # Skew normal parameters
  xi <- sn_params[j, "xi"]
  omega <- sn_params[j, "omega"]
  alpha <- sn_params[j, "alpha"]

  # Build the density by pdf transform
  tt <- theta_star[j] + seq(-4, 4, length = 100) * sqrt(Sigma_theta[j, j])
  fj <- function(par) dsnorm(par, xi, omega, alpha, log = FALSE)
  transform_density <- function(.fj, hinv, hinv_prime) {
    function(y) .fj(hinv(y)) * abs(hinv_prime(y))
  }
  fj_orig <- transform_density(.fj = fj, hinv = g, hinv_prime = g_prime)
  x <- ginv(tt)
  dx <- diff(x)
  fx <- fj_orig(x)
  fmid <- (utils::head(fx, -1) + utils::tail(fx, -1)) / 2
  ymid <- (utils::head(x, -1) + utils::tail(x, -1)) / 2
  C <- sum(fmid * dx)
  fx <- fx / C

  mom <- sn_moments_ginv(xi, omega, alpha, native_marginal_transform(ginv), ginv)
  Ex <- mom$mean
  SDx <- mom$sd

  # Compute quantiles
  qq <- ginv(qsnorm_fast(
    c(0.025, 0.25, 0.5, 0.75, 0.975),
    xi = xi,
    omega = omega,
    alpha = alpha
  ))

  # Compute mode
  xmax <- optimize(
    fj_orig,
    interval = finite_support_interval(x, range(tt)),
    maximum = TRUE
  )$maximum

  # Combine results
  res <- c(Ex, SDx, qq, xmax)
  names(res) <- c("Mean", "SD", "2.5%", "25%", "50%", "75%", "97.5%", "Mode")

  list(
    summary = res,
    pdf_data = data.frame(x = x, y = fx)
  )
}

# Marginal Gaussian approximation
post_marg_marggaus <- function(
  j = 1,
  g = identity,
  g_prime = function(x) 1,
  ginv = identity,
  ginv_prime = function(x) 1,
  theta_star,
  Sigma_theta
) {
  # Posterior mean and SD in theta space
  thetaj_mean <- theta_star[j]
  thetaj_sd <- sqrt(Sigma_theta[j, j])

  # Transform to original space
  mom <- sn_moments_ginv(thetaj_mean, thetaj_sd, 0,
                         native_marginal_transform(ginv), ginv)
  x_mean <- mom$mean
  x_sd <- mom$sd

  # Compute quantiles
  qq <- ginv(qnorm(c(0.025, 0.25, 0.5, 0.75, 0.975), mean = thetaj_mean, sd = thetaj_sd))

  # Build PDF data
  tt <- theta_star[j] + seq(-4, 4, length = 100) * sqrt(Sigma_theta[j, j])
  fj <- function(par) dnorm(par, mean = thetaj_mean, sd = thetaj_sd)
  transform_density <- function(.fj, hinv, hinv_prime) {
    function(y) .fj(hinv(y)) * abs(hinv_prime(y))
  }
  fj_orig <- transform_density(.fj = fj, hinv = g, hinv_prime = g_prime)
  x <- ginv(tt)
  dx <- diff(x)
  fx <- fj_orig(x)
  fmid <- (utils::head(fx, -1) + utils::tail(fx, -1)) / 2
  C <- sum(fmid * dx)
  fx <- fx / C

  # Compute mode
  xmax <- optimize(
    fj_orig,
    interval = finite_support_interval(x, range(tt)),
    maximum = TRUE
  )$maximum

  # Combine results
  res <- c(x_mean, x_sd, qq, xmax)
  names(res) <- c("Mean", "SD", "2.5%", "25%", "50%", "75%", "97.5%", "Mode")

  list(
    summary = res,
    pdf_data = data.frame(x = x, y = fx)
  )
}

# Sampling approximation
# Accepts pre-computed x_samp (nsamp x p matrix) and summarises each parameter
post_marg_sampling <- function(x_samp) {
  apply(x_samp, 2, summarise_samples)
}
