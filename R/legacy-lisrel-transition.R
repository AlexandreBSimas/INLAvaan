# GPL (>= 3); extracted/adapted from repaired INLAvaan 0cb709fd1e7afb8fa07e9977718beadd6d87a3ed.
# Transition only: native likelihood/score; modern R preparation, transformations,
# priors, optimizer, Hessian orchestration, VB, marginals and postfit stay intact.
# This file does not implement or claim standalone CORE inference.

# lavaan's singleton pattern stores scalar SY=0, not a covariance matrix.
# Only that exact sentinel (or a valid full zero matrix) is accepted.
legacy_lisrel_pattern <- function(rec, p) {
  refuse <- function() stop("legacy LISREL transition refused: invalid FIML pattern",call.=FALSE)
  mask <- rec$var.idx
  f <- rec$freq
  if (!is.logical(mask) || length(mask)!=p || anyNA(mask) ||
      !any(mask) || length(f)!=1L || !is.numeric(f) || !is.finite(f) ||
      f<1 || f!=floor(f) || f>.Machine$integer.max) refuse()
  k <- sum(mask)
  mu <- rec$MY
  if (!is.numeric(mu) || length(mu)!=k || any(!is.finite(mu))) refuse()
  sy <- rec$SY
  if (!is.numeric(sy) || any(!is.finite(sy))) refuse()
  if (f==1 && is.null(dim(sy)) && length(sy)==1L && sy==0) {
    sy <- matrix(0,k,k)
  } else if (!identical(dim(sy),c(k,k)) ||
             (f==1 && any(sy!=0))) refuse()
  if (max(abs(sy-t(sy))) > 1e-12 * max(1,max(abs(sy)))) refuse()
  list(SY_values=as.numeric(sy),SY_nrow=as.integer(k),SY_ncol=as.integer(k),
       MY=as.numeric(mu),var_idx=mask,p_obs=as.integer(k),freq=as.integer(f))
}

legacy_lisrel_extract_components <- function(
  lavmodel,
  lavsamplestats,
  lavdata,
  x_free
) {
  make_missing_patterns <- function(g) {
    if (!isTRUE(lavsamplestats@missing.flag)) {
      return(NULL)
    }
    block <- seq_len(lavmodel@nmat[g])+sum(lavmodel@nmat[seq_len(g-1L)])
    p <- nrow(lavmodel@GLIST[[block[names(lavmodel@GLIST)[block]=="lambda"]]])
    lapply(lavsamplestats@missing[[g]],legacy_lisrel_pattern,p=p)
  }

  glist <- lavmodel@GLIST
  # Use current frontend's already-resolved scientific x order.
  x_free <- as.numeric(x_free)
  block_offsets <- cumsum(c(0L, lavmodel@nmat))

  make_matrix_spec <- function(idx) {
    mat <- glist[[idx]]
    list(
      nrow = nrow(mat),
      ncol = ncol(mat),
      values = as.numeric(mat),
      free_x_idx = lavmodel@x.free.idx[[idx]],
      free_pos_idx = lavmodel@m.free.idx[[idx]]
    )
  }

  block_mm <- function(b) {
    seq_len(lavmodel@nmat[b]) + block_offsets[b]
  }

  build_block <- function(idx) {
    block_names <- names(glist)[idx]
    mats <- list(
      lambda = make_matrix_spec(idx[block_names == "lambda"]),
      theta = make_matrix_spec(idx[block_names == "theta"]),
      psi = make_matrix_spec(idx[block_names == "psi"])
    )
    has_beta <- any(block_names == "beta")
    has_mean <- lavmodel@meanstructure &&
      all(c("nu", "alpha") %in% block_names)
    if (has_beta) {
      mats$beta <- make_matrix_spec(idx[block_names == "beta"])
    }
    if (has_mean) {
      mats$nu <- make_matrix_spec(idx[block_names == "nu"])
      mats$alpha <- make_matrix_spec(idx[block_names == "alpha"])
    }

    list(
      has_beta = has_beta,
      has_mean = has_mean,
      has_missing = FALSE,
      matrices = mats,
      sample_cov = NULL,
      sample_mean = NULL,
      nobs = NULL,
      missing = NULL
    )
  }

  list(
    type = "lisrel_ml_single_group",
    groups = lapply(seq_len(lavmodel@ngroups), function(g) {
      block <- build_block(block_mm(g))
      xidx <- lavsamplestats@x.idx[[g]]
      loglik_x <- 0
      if (length(xidx)) stop("legacy LISREL: fixed-x not admitted")
      list(
        loglik_x = loglik_x,
        has_beta = block$has_beta,
        has_mean = block$has_mean,
        has_missing = isTRUE(lavsamplestats@missing.flag),
        matrices = block$matrices,
        sample_cov = if (isTRUE(lavsamplestats@missing.flag)) NULL else lavsamplestats@cov[[g]],
        sample_mean = if (isTRUE(lavsamplestats@missing.flag)) {
          NULL
        } else if (block$has_mean) {
          matrix(lavsamplestats@mean[[g]], ncol = 1L)
        } else {
          NULL
        },
        nobs = if (isTRUE(lavsamplestats@missing.flag)) NULL else lavsamplestats@nobs[[g]],
        missing = make_missing_patterns(g)
      )
    }),
    x_free_start = x_free
  )
}

legacy_lisrel_prepare <- function(pt, lm, ss, ld, opts, x_map, cores,
                                  x0, reference_ll, reference_grad,
                                  backend = c("legacy", "shared")) {
  backend <- match.arg(backend)
  refuse <- function(reason) {
    stop("legacy LISREL transition refused: ", reason, call. = FALSE)
  }
  if (!identical(cores, 1L) && !identical(cores, 1))
    refuse("explicit cores = 1 is required")
  if (!identical(lm@representation, "LISREL") || lm@estimator != "ML" ||
      ld@nlevels != 1L || length(ld@ordered) ||
      isTRUE(lm@conditional.x))
    refuse("single-level continuous joint ML only")
  integrate_means <- marginalised_means_active(lm)
  if (integrate_means && isTRUE(ss@missing.flag))
    refuse("FIML without explicit means not reconciled")
  if (any(lengths(ss@x.idx) > 0L))
    refuse("fixed observed covariate density not yet reconciled")
  if (!is.null(opts$sampling.weights) && length(opts$sampling.weights))
    refuse("sampling weights not yet reconciled")
  if ("weights" %in% methods::slotNames(ld) &&
      any(lengths(methods::slot(ld, "weights")) > 0L))
    refuse("sampling weights not yet reconciled")
  if (anyDuplicated(pt$free[pt$free > 0L]) ||
      !identical(as.integer(pt$free[pt$free > 0L]), seq_along(x0)))
    refuse("packed equality or changed free-coordinate order")
  if (length(x_map$comp) || any(pt$op == "<~") || has_random_slopes(lm))
    refuse("composite and random-slope descriptors not yet reconciled")
  if (isTRUE(getOption("inlavaan.native_path", FALSE)) ||
      isTRUE(getOption("inlavaan.native_curvature", FALSE)))
    refuse("disable other native fitting/curvature experiments")
  allowed <- c("lambda", "theta", "psi", "beta", "nu", "alpha")
  if (length(lm@nmat) != lm@ngroups || sum(lm@nmat) != length(lm@GLIST))
    refuse("inconsistent group/block structure")
  offsets <- c(0L, cumsum(lm@nmat))
  for (g in seq_len(lm@ngroups)) {
    nm <- names(lm@GLIST)[seq.int(offsets[g]+1L, offsets[g+1L])]
    if (anyDuplicated(nm) || !all(nm %in% allowed) ||
        !all(c("lambda","theta","psi",
               if (isTRUE(lm@meanstructure)) c("nu","alpha")) %in% nm))
      refuse("unsupported or incomplete LISREL matrices")
  }
  if (!length(x0) || any(!is.finite(x0)))
    refuse("empty or nonfinite starting coordinates")
  # Current upstream analytically integrates flat saturated means when no
  # mean structure is specified. Reuse its exact rescaled sample statistics
  # in the historical Gaussian kernel, and restore the normalizing constant.
  # -.5*(n-1)*[p*log(2*pi)+logdet+n/(n-1)*tr] -.5*p*log(n)
  # is exactly the profiled likelihood plus upstream's integration term.
  integrated_constant <- 0
  kernel_ss <- ss
  if (integrate_means) {
    if (any(unlist(ss@nobs) <= 1)) refuse("saturated means need n > 1")
    kernel_ss <- marginalised_samplestats(ss)
    integrated_constant <- -0.5 * sum(vapply(seq_len(ss@ngroups),
      function(g) ncol(ss@cov[[g]]) * log(ss@nobs[[g]]), numeric(1)))
  }
  descriptor <- legacy_lisrel_extract_components(lm, kernel_ss, ld, x0)
  # Bounds are checked before passing the historical unchecked matrix-index ABI.
  covered <- integer(0)
  for (group in descriptor$groups) {
    for (spec in group$matrices) {
      idx <- spec$free_x_idx
      pos <- spec$free_pos_idx
      if (length(idx) != length(pos) || anyNA(idx) || anyNA(pos) ||
          anyDuplicated(pos) ||
          any(idx < 1L | idx > length(x0)) ||
          any(pos < 1L | pos > length(spec$values)) ||
          length(spec$values) != spec$nrow * spec$ncol ||
          any(!is.finite(spec$values[setdiff(seq_along(spec$values),pos)])))
        refuse("invalid historical matrix index descriptor")
      covered <- c(covered, idx)
    }
    p <- group$matrices$lambda$nrow
    q <- group$matrices$lambda$ncol
    shape <- function(name,nr,nc) {
      a <- group$matrices[[name]]
      !is.null(a) && identical(as.integer(c(a$nrow,a$ncol)),
                               as.integer(c(nr,nc)))
    }
    if (p < 1L || q < 1L || !shape("theta",p,p) || !shape("psi",q,q) ||
        (group$has_beta && !shape("beta",q,q)) ||
        (group$has_mean && (!shape("nu",p,1L) || !shape("alpha",q,1L))))
      refuse("invalid LISREL matrix dimensions")
    if (isTRUE(group$has_missing)) {
      for (pat in group$missing) {
        k <- sum(pat$var_idx)
        if (length(pat$var_idx) != p || anyNA(pat$var_idx) ||
            k < 1L || pat$SY_nrow != k || pat$SY_ncol != k ||
            length(pat$SY_values) != k*k || length(pat$MY) != k ||
            any(!is.finite(c(pat$SY_values,pat$MY,pat$freq))) ||
            pat$freq < 1L) refuse("invalid FIML pattern")
      }
    } else if (!identical(dim(group$sample_cov), c(p,p)) ||
               (group$has_mean && length(group$sample_mean) != p) ||
               any(!is.finite(c(group$sample_cov,group$sample_mean,group$nobs))) ||
               group$nobs <= 0) refuse("invalid sample moments")
  }
  if (!identical(sort(unique(as.integer(covered))), seq_along(x0)))
    refuse("free coordinates not covered by LISREL matrices")
  shared_target <- if (backend == "shared") .Call(ivc_shared_lisrel_create, descriptor) else NULL
  memo <- new.env(parent = emptyenv())
  memo$x <- NULL
  memo$calls <- 0L
  memo$invalid <- 0L
  memo$checks <- 0L
  memo$max_value_gap <- 0
  memo$max_score_gap <- 0
  evaluate <- function(x) {
    x <- as.numeric(x)
    if (length(x) != length(x0)) refuse("changed input dimension")
    if (any(!is.finite(x))) return(list(loglik=-1e40,grad=rep(NA_real_,length(x))))
    if (identical(x, memo$x)) return(memo$result)
    z <- if (backend == "legacy") .Call(ivc_legacy_lisrel_score, descriptor, x) else
      .Call(ivc_shared_lisrel_eval, shared_target, x)
    memo$calls <- memo$calls + 1L
    if (length(z$loglik) != 1L || length(z$grad) != length(x) ||
        !is.finite(z$loglik)) refuse("invalid native score result")
    if (z$loglik <= -1e39) {
      memo$invalid <- memo$invalid + 1L
      z$grad <- rep(NA_real_,length(x))
    } else {
      if (any(!is.finite(z$grad)))
        refuse("nonfinite native score at finite likelihood")
      z$loglik <- z$loglik + integrated_constant
    }
    memo$x <- x
    memo$result <- z
    z
  }
  check <- function(x) {
    z <- evaluate(x)
    v <- reference_ll(x)
    g <- reference_grad(x)
    if (!is.finite(v) || v <= -1e39 || z$loglik <= -1e39 ||
        length(g) != length(x) || any(!is.finite(g)))
      refuse("nonfinite same-point reference check")
    dv <- abs(z$loglik-v)/max(1,abs(v))
    dg <- max(abs(z$grad-g)/pmax(1,abs(g)))
    memo$checks <- memo$checks+1L
    memo$max_value_gap <- max(memo$max_value_gap,dv)
    memo$max_score_gap <- max(memo$max_score_gap,dg)
    if (dv > 1e-9 || dg > 1e-6)
      refuse(sprintf("same-point likelihood/score mismatch %.3g / %.3g",dv,dg))
    invisible(NULL)
  }
  check(x0)
  provenance <- function() list(
    backend = if (backend == "legacy") "repaired_integrated_rcpp_lisrel_transition" else "standalone_CORE_physical_lisrel_S1_R_engine",
    shared_core_physical_evaluator = backend == "shared",
    core_commit = if (backend == "shared") "11a7f5e7f4af780eeabae6c78ed25db489991bac" else NULL,
    foundation_commit = "0cb709fd1e7afb8fa07e9977718beadd6d87a3ed",
    shared_core_fit = FALSE, native_optimizer_replaced = FALSE,
    native_likelihood_score = TRUE, fallback_calls = 0L,
    native_calls = memo$calls, invalid_domain_calls = memo$invalid,
    reference_checks = memo$checks, max_scaled_value_gap = memo$max_value_gap,
    max_scaled_score_gap = memo$max_score_gap,
    groups = length(descriptor$groups), fiml = isTRUE(ss@missing.flag),
    integrated_saturated_means = integrate_means,
    integrated_loglik_constant = integrated_constant,
    optimizer = "current_R_engine", posterior = "current_R_engine_and_postfit")
  list(evaluate=evaluate, check=check, provenance=provenance)
}
