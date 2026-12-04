# Silence R CMD check notes for ggplot2 pipelines
utils::globalVariables(c(
  "name",
  "method",
  "value",
  "x",
  "y",
  "JS_percent",
  "metric"
))

# blavaan names each member of an equality set by the shared label, so its
# draws can have several columns of one name. Under an exact equality they are
# copies of one parameter. Under `wiggle` they are different parameters, which
# would otherwise be pooled into one density. Each later column of a name whose
# draws differ from the first takes the name of its row, as INLAvaan names the
# followers of a wiggle set ("x1~1.g2", "fb=~y2.l2"). `pt` is the parameter
# table of the blavaan fit, and column j of `draws` is its free parameter j.
blavaan_draw_names <- function(pt, draws) {
  draw_names <- colnames(draws)
  dup <- which(duplicated(draw_names))
  free <- pt$free[pt$free > 0L]
  if (
    length(dup) == 0L ||
      !identical(sort(as.integer(free)), seq_along(draw_names))
  ) {
    return(draw_names)
  }
  first <- match(draw_names, draw_names)
  differs <- vapply(
    dup,
    function(j) any(draws[, j] != draws[, first[j]]),
    logical(1)
  )
  dup <- dup[differs]
  rows <- which(pt$free > 0L)[order(free)]
  nm <- paste0(pt$lhs, pt$op, pt$rhs)
  if (!is.null(pt$group)) {
    later <- pt$group > 1L
    nm[later] <- paste0(nm[later], ".g", pt$group[later])
  }
  if (!is.null(pt$level)) {
    later <- match(pt$level, unique(pt$level)) > 1L
    nm[later] <- paste0(nm[later], ".l", pt$level[later])
  }
  draw_names[dup] <- nm[rows[dup]]
  draw_names
}

# nocov start
compare_mcmc <- function(
  fit_blavaan,
  ...,
  params = NULL,
  show_error = TRUE,
  truth = NULL,
  use_ggplot = TRUE,
  parameterization = c("auto", "raw", "standardized"),
  nrow = NULL,
  ncol = NULL,
  joint_nsamp = 0L,
  joint_seed = NULL,
  reference_scale = NULL
) {
  parameterization <- match.arg(parameterization)
  if (!is.numeric(joint_nsamp)||length(joint_nsamp)!=1L||!is.finite(joint_nsamp)||
      joint_nsamp!=floor(joint_nsamp)||joint_nsamp<0||joint_nsamp==1L||joint_nsamp>100000L)
    cli_abort("joint_nsamp must be zero or an integer from 2 to 100000.")
  if (!is.null(joint_seed)&&(!is.numeric(joint_seed)||length(joint_seed)!=1L||
      !is.finite(joint_seed)||joint_seed<0||joint_seed!=floor(joint_seed)||joint_seed>.Machine$integer.max))
    cli_abort("Invalid joint_seed.")
  is_blav <- inherits(fit_blavaan, "blavaan")
  std <- identical(parameterization,"standardized")
  if ((std && (!identical(reference_scale,"std.all") || joint_nsamp<2L ||
               !(is.matrix(fit_blavaan)||is.data.frame(fit_blavaan)))) ||
      (!std && !is.null(reference_scale) && !identical(reference_scale,"raw")) ||
      (is_blav && identical(parameterization, "auto") &&
       length(fit_blavaan@Data@ordered) > 0L)) {
    cli_abort("Standardized posterior comparison is not yet reconciled with the current carrier.",
              class = "inlavaan_comparison_unsupported")
  }
  chain_lengths <- NULL
  if (is_blav) {
    if (!requireNamespace("blavaan", quietly = TRUE)) {
      cli_abort("blavaan is required for a blavaan reference.")
    }
    chains <- blavaan::blavInspect(fit_blavaan, "mcmc")
    chain_lengths <- vapply(chains, nrow, integer(1))
    draws <- do.call("rbind", chains)
    colnames(draws) <- blavaan_draw_names(lavaan::parTable(fit_blavaan), draws)
    # Exact equality copies may have the same name. Never pool differing
    # columns; the upstream wiggle mapping above must resolve them first.
    for (j in which(duplicated(colnames(draws)))) {
      k <- match(colnames(draws)[j], colnames(draws))
      if (!identical(as.numeric(draws[,j]), as.numeric(draws[,k]))) {
        cli_abort("Unresolved duplicate scientific parameter names.")
      }
    }
    draws <- draws[, !duplicated(colnames(draws)), drop = FALSE]
    reference_kind <- "blavaan"
  } else if (inherits(fit_blavaan, "inlavaan_mcmc")) {
    draws <- fit_blavaan$draws
    reference_kind <- "same-target R MCMC (not an independent implementation)"
  } else if (is.matrix(fit_blavaan) || is.data.frame(fit_blavaan)) {
    draws <- as.matrix(fit_blavaan)
    reference_kind <- "user supplied draws; origin and target unverified"
  } else {
    cli_abort("Supply blavaan, inlavaan_mcmc or a named draws matrix.")
  }
  if (!is.matrix(draws) || !is.numeric(draws) || nrow(draws) < 2L ||
      is.null(colnames(draws)) || anyNA(colnames(draws)) ||
      any(!nzchar(colnames(draws))) || anyDuplicated(colnames(draws)) ||
      any(!is.finite(draws))) {
    cli_abort("Reference requires finite numeric draws with unique scientific names.")
  }
  reference_metadata <- list(kind = reference_kind, chain_lengths = chain_lengths,
    n_draws = nrow(draws), parameterization = if(std) "std.all (explicit external draws)" else "raw scientific",
    target_equivalence_verified = FALSE,
    joint_dependence_status = "not evaluated by marginal grids",
    reference_diagnostics = if (inherits(fit_blavaan, "inlavaan_mcmc"))
      fit_blavaan[c("acceptance_rate", "postburn_acceptance_rate", "seed",
                     "target_provenance", "ess", "mcse")] else NULL)
  parnames <- colnames(draws)
  draws_df <- as.data.frame(draws)
  plot_df_blav <- data.frame(
    name = rep(colnames(draws_df), each = nrow(draws_df)),
    value = unlist(draws_df, use.names = FALSE),
    stringsAsFactors = FALSE
  )
  plot_df_blav$name <- factor(plot_df_blav$name, levels = parnames)

  # INLAvaan Densities
  fit_inlavaan_list <- list(...)
  if (!length(fit_inlavaan_list)) cli_abort("Provide at least one fitted model.")
  nm <- names(fit_inlavaan_list)
  if (is.null(nm)) nm <- rep("", length(fit_inlavaan_list))
  nm[!nzchar(nm)] <- paste0("INLAvaan ", which(!nzchar(nm)))
  if (anyDuplicated(nm)) cli_abort("Comparison method names must be unique.")
  names(fit_inlavaan_list) <- nm
  joint_fits <- if(joint_nsamp>0L) fit_inlavaan_list else NULL
  # Reuse one draw matrix for standardised densities and joint dependence.
  if(joint_nsamp>0L && !is.null(joint_seed)) {
    had<-exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    if(had) old<-get(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    on.exit(if(had) assign(".Random.seed",old,envir=.GlobalEnv) else
      if(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
    set.seed(joint_seed)
  }
  joint_draws<-if(joint_nsamp>0L)lapply(joint_fits,function(fit){
    int<-if(inherits(fit,"inlavaan_internal"))fit else get_inlavaan_internal(fit)
    int<-check_fit_layout(int,"compare_mcmc")
    if(isTRUE(int$cov_as_cor))cli_abort("Covariance-as-correlation fit needs explicit scale reconciliation.")
    if(as.double(joint_nsamp)*length(int$theta_star)>1e6)
      cli_abort("Joint diagnostic draw storage limit exceeded.")
    a<-sampling(fit,type="lavaan",nsamp=as.integer(joint_nsamp))
    if(std)r13_cfa_standardized(int,a) else r13_append_defined(int,a)
  }) else NULL
  if(std) {
    reference_metadata$constant_parameters<-lapply(joint_draws,attr,"constant_parameters")
    reference_metadata$approximation_density<-"KDE of same standardised scientific joint draws; descriptive"
    fit_inlavaan_list<-lapply(joint_draws,function(a){
      z<-lapply(seq_len(ncol(a)),function(j){
        x<-a[,j]
        if(is_constant(x))return(NULL)
        s<-stats::density(x)
        data.frame(x=s$x,y=s$y)
      })
      names(z)<-colnames(a)
      z
    })
  } else fit_inlavaan_list <- lapply(fit_inlavaan_list, function(fit) {
    if (inherits(fit, "INLAvaan")) {
      int <- check_fit_layout(get_inlavaan_internal(fit), "compare_mcmc")
      if (isTRUE(int$cov_as_cor)) cli_abort("Covariance-as-correlation fit needs explicit scale reconciliation.")
      return(int$pdf_data)
    } else if (inherits(fit, "inlavaan_internal")) {
      int <- check_fit_layout(fit, "compare_mcmc")
      if (isTRUE(int$cov_as_cor)) cli_abort("Covariance-as-correlation fit needs explicit scale reconciliation.")
      return(int$pdf_data)
    } else {
      cli_abort("Each fit to compare must be a fitted {.cls INLAvaan} object.")
    }
  })
  fit_inlavaan_list <- lapply(fit_inlavaan_list, function(pdfs) {
    keep <- vapply(pdfs, function(z) is.data.frame(z) && nrow(z) >= 2L &&
      all(c("x","y") %in% names(z)) && all(is.finite(z$x)) &&
      all(is.finite(z$y)) && all(z$y >= 0) && any(z$y > 0) &&
      !anyDuplicated(z$x), logical(1))
    pdfs[keep]
  })
  inlav_names <- names(fit_inlavaan_list)

  # INLAvaan may estimate fewer parameters than blavaan. In particular, blavaan
  # fits a meanstructure (intercepts) by default whereas INLAvaan does not
  # (meanstructure = FALSE), so coef(fit_blavaan) carries intercepts that have
  # no INLAvaan counterpart. Restrict the comparison to parameters INLAvaan
  # actually produced, otherwise those blavaan-only parameters render as panels
  # with an MCMC density but no INLAvaan curve.
  inlav_available <- unique(unlist(lapply(fit_inlavaan_list, names)))

  # A composite weight C <~ x, fitted in blavaan as a phantom regression C ~ x,
  # is named "C~x" there and "C<~x" here, so rename those MCMC draws. Labelled
  # weights need no renaming, as both packages name them by their label.
  comp_names <- grep("<~", inlav_available, fixed = TRUE, value = TRUE)
  phantom_names <- sub("<~", "~", comp_names, fixed = TRUE)
  idx <- match(parnames, phantom_names)
  rename <- is_blav & !is.na(idx) & !parnames %in% inlav_available
  phantom_map <- stats::setNames(comp_names[idx[rename]], parnames[rename])
  parnames[rename] <- phantom_map
  blav_chr <- as.character(plot_df_blav$name)
  hit <- blav_chr %in% names(phantom_map)
  blav_chr[hit] <- phantom_map[blav_chr[hit]]
  plot_df_blav$name <- blav_chr

  if (anyDuplicated(parnames)) cli_abort("Ambiguous composite parameter mapping.")
  colnames(draws)<-parnames
  common <- Reduce(intersect, c(list(parnames), lapply(fit_inlavaan_list, names)))
  reference_metadata$unmatched_reference <- setdiff(parnames, common)
  reference_metadata$unmatched_approximation <- lapply(fit_inlavaan_list,
    function(p) setdiff(names(p), common))
  parnames <- common
  if (!length(parnames)) cli_abort("No common valid scientific marginal grids.")
  if (any(vapply(parnames, function(p) {
    z <- plot_df_blav$value[plot_df_blav$name == p]
    !is.finite(stats::sd(z)) || stats::sd(z) == 0
  }, logical(1)))) cli_abort("Degenerate reference margins require an explicit point-mass comparison.")
  inlav_only <- setdiff(inlav_available, parnames)
  if (length(inlav_only) > 0L) {
    inform_msg(c(
      "INLAvaan parameter{?s} {.code {inlav_only}} {?has/have} no MCMC draws
       and {?is/are} left out.",
      "i" = "Give a parameter the same label in both models to compare it."
    ))
  }
  plot_df_blav <- plot_df_blav[
    as.character(plot_df_blav$name) %in% parnames,
    ,
    drop = FALSE
  ]
  plot_df_blav$name <- factor(
    as.character(plot_df_blav$name),
    levels = parnames
  )

  # Subset parameters if requested
  if (!is.null(params)) {
    bad <- setdiff(params, parnames)
    if (length(bad) > 0) {
      cli_abort(c(
        "Unknown parameter(s): {paste(bad, collapse = ', ')}",
        i = "Available: {paste(parnames, collapse = ', ')}"
      ))
    }
    parnames <- params
    plot_df_blav <- plot_df_blav[
      plot_df_blav$name %in% parnames,
      ,
      drop = FALSE
    ]
    plot_df_blav$name <- factor(
      as.character(plot_df_blav$name),
      levels = parnames
    )
    fit_inlavaan_list <- lapply(fit_inlavaan_list, function(pdfs) {
      pdfs[parnames]
    })
    if (!is.null(truth) && !is.null(names(truth))) truth <- truth[parnames]
  }

  if(anyDuplicated(parnames)||!length(parnames)) cli_abort("Select distinct scientific parameters.")
  joint_metrics <- NULL
  if(joint_nsamp>0L) {
    joint_metrics<-lapply(joint_draws,function(a)
      r12_joint_comparison(draws[,parnames,drop=FALSE],a))
    reference_metadata$joint_dependence_status <- "descriptive scientific-scale covariance/correlation; not certified"
    reference_metadata$undefined_joint_parameters<-lapply(joint_draws,attr,"undefined_joint_parameters")
    reference_metadata$aligned_derived_draws<-lapply(joint_draws,attr,"derived_draws")
    reference_metadata$derived_row_index<-lapply(joint_draws,attr,"derived_row_index")
    reference_metadata$joint_nsamp <- joint_nsamp
    reference_metadata$joint_seed <- joint_seed
  }
  fit_inlavaan_list <- lapply(fit_inlavaan_list, function(pdfs) pdfs[parnames])
  mycols <- c("#00A6AA", "#F18F00", "#adbf04", "#9C6FAE")
  if (length(inlav_names)>4L) mycols <- c(mycols,grDevices::hcl.colors(length(inlav_names)-4L,"Dark 3"))
  mycols <- mycols[seq_along(inlav_names)]
  names(mycols) <- inlav_names

  # Create plot
  plot_df_parts <- lapply(names(fit_inlavaan_list), function(meth) {
    pdf_list <- fit_inlavaan_list[[meth]]
    part <- do.call(
      rbind,
      Map(
        function(nm, df) {
          df$name <- nm
          df
        },
        names(pdf_list),
        pdf_list
      )
    )
    part$method <- meth
    part
  })
  plot_df <- do.call(rbind, plot_df_parts)
  rownames(plot_df) <- NULL
  plot_df$name <- factor(plot_df$name, levels = parnames)
  plot_df$method <- factor(plot_df$method, levels = inlav_names)
  plot_df <- plot_df[!is.na(plot_df$name), ]

  # Helper function for Integration
  trapz <- function(x, y) {
    if (length(x) < 2) {
      return(0)
    }
    sum((head(y, -1) + tail(y, -1)) * diff(x) / 2, na.rm = TRUE)
  }

  # Put both densities on a grid that covers both. The grid joins INLAvaan's
  # own density grid and the grid of a KDE of the draws, which reaches 4
  # bandwidths beyond the smallest and the largest draw, with a step of at most
  # a twentieth of the bandwidth. Cut to INLAvaan's grid, the KDE would lose its
  # draws outside that grid, and the distances would come out too good (9.66%
  # of the draws of x2~~x2 on Political Democracy). INLAvaan's density is 0
  # off its own grid. Where the draws and INLAvaan's grid both stay in [0, Inf)
  # or [-1, 1], a finite sample alone cannot establish support; no clipping.
  plot_df_aligned <- do.call(
    rbind,
    lapply(
      split(plot_df, list(plot_df$name, plot_df$method), drop = TRUE),
      function(data) {
        pnm <- as.character(data$name[1])
        mcmc_vals <- plot_df_blav$value[plot_df_blav$name == pnm]
        data <- data[order(data$x), ]
        bw <- stats::bw.nrd0(mcmc_vals)
        lo <- min(mcmc_vals) - 4 * bw
        hi <- max(mcmc_vals) + 4 * bw
        # Do not infer mathematical support from a finite sample range.
        n_kde <- as.integer(min(max(512, ceiling(20 * (hi - lo) / bw)), 2^16))
        d <- stats::density(mcmc_vals, bw = bw, from = lo, to = hi, n = n_kde)
        x_all <- sort(unique(c(d$x, data$x)))
        data.frame(
          name = data$name[1],
          method = data$method[1],
          x = x_all,
          y = stats::approx(
            data$x,
            data$y,
            xout = x_all,
            yleft = 0,
            yright = 0
          )$y,
          f_mcmc = stats::approx(
            d$x,
            d$y,
            xout = x_all,
            yleft = 0,
            yright = 0
          )$y
        )
      }
    )
  )
  rownames(plot_df_aligned) <- NULL
  marginal_metrics <- do.call(rbind, lapply(
    split(plot_df_aligned, list(plot_df_aligned$name, plot_df_aligned$method), drop = TRUE),
    function(z) {
      nm <- as.character(z$name[1L]); method <- as.character(z$method[1L])
      raw <- fit_inlavaan_list[[method]][[nm]]
      raw$name <- nm;raw$method <- method
      r11_comparison_metrics(raw,plot_df_blav$value[plot_df_blav$name == nm])
    }))
  rownames(marginal_metrics) <- NULL

  # Calculate Metrics
  metrics_df <- do.call(
    rbind,
    lapply(
      split(
        plot_df_aligned,
        list(plot_df_aligned$name, plot_df_aligned$method),
        drop = TRUE
      ),
      function(chunk) {
        x_val <- chunk$x
        pa <- chunk$y # Approx
        pm <- chunk$f_mcmc # MCMC
        eps <- 1e-12

        # Normalize
        Za <- trapz(x_val, pa)
        pa <- if (!is.na(Za) && Za > 0) pa / Za else pa
        Zm <- trapz(x_val, pm)
        pm <- if (!is.na(Zm) && Zm > 0) pm / Zm else pm

        # --- KL Divergences ---
        kl_fwd <- trapz(x_val, pm * (log(pmax(pm, eps)) - log(pmax(pa, eps))))
        kl_rev <- trapz(x_val, pa * (log(pmax(pa, eps)) - log(pmax(pm, eps))))

        # --- Interpretability Hacks ---
        # 1. Jensen-Shannon % (0 = Identical, 1 = Disjoint)
        m_mix <- 0.5 * (pm + pa)
        kl_pm <- trapz(x_val, pm * (log(pmax(pm, eps)) - log(pmax(m_mix, eps))))
        kl_qm <- trapz(x_val, pa * (log(pmax(pa, eps)) - log(pmax(m_mix, eps))))
        js_val <- 0.5 * kl_pm + 0.5 * kl_qm
        js_pct <- js_val / log(2)

        # 2. Gaussian Bias Equivalent
        bias_equiv <- sqrt(2 * abs(kl_fwd))

        # --- L1 (Total Variation) ---
        l1 <- trapz(x_val, abs(pm - pa))

        data.frame(
          name = as.character(chunk$name[1]),
          method = as.character(chunk$method[1]),
          L1 = l1,
          L1_percent = l1 / 2,
          js = js_val,
          JS_percent = js_pct,
          KL_fwd = kl_fwd,
          KL_rev = kl_rev,
          Bias_SDs = bias_equiv,
          stringsAsFactors = FALSE
        )
      }
    )
  )
  rownames(metrics_df) <- NULL
  metrics_df <- metrics_df[order(metrics_df$method, -metrics_df$Bias_SDs), ]

  # Add overall by averaging
  overall <- aggregate(
    cbind(L1, L1_percent, js, JS_percent, KL_fwd, KL_rev, Bias_SDs) ~
      method,
    data = metrics_df,
    FUN = mean
  )
  overall$name <- "Overall"
  metrics_df <- rbind(metrics_df, overall)
  metrics_df$name <- factor(metrics_df$name, levels = c("Overall", parnames))
  # Average within name+method (collapses duplicates for Overall)
  metrics_df <- aggregate(
    cbind(L1, L1_percent, js, JS_percent, KL_fwd, KL_rev, Bias_SDs) ~
      name + method,
    data = metrics_df,
    FUN = mean
  )
  metrics_df$name <- factor(metrics_df$name, levels = c("Overall", parnames))

  metrics_df$JS_agreement_percent <- 100 * (1 - metrics_df$JS_percent)
  # --- Plotting ---
  use_ggplot <- isTRUE(use_ggplot) &&
    requireNamespace("ggplot2", quietly = TRUE)

  if (use_ggplot) {
    # --- ggplot2 version ---
    # Plot of L1 and JS errors
    err_long <- reshape(
      metrics_df[, c("name", "method", "L1_percent", "JS_percent")],
      direction = "long",
      varying = list(c("L1_percent", "JS_percent")),
      v.names = "value",
      timevar = "metric",
      times = c("L1 Error", "Jensen-Shannon Error"),
      idvar = c("name", "method")
    )
    rownames(err_long) <- NULL
    err_long$name <- factor(
      err_long$name,
      levels = rev(levels(factor(metrics_df$name)))
    )

    p_errors <-
      ggplot2::ggplot(err_long) +
      ggplot2::geom_bar(
        ggplot2::aes(x = name, y = value, fill = method),
        width = 0.7,
        stat = "identity",
        position = ggplot2::position_dodge()
      ) +
      ggplot2::coord_flip() +
      ggplot2::scale_y_continuous(labels = function(x) {
        paste0(round(x * 100), "%")
      }) +
      ggplot2::scale_fill_manual(values = mycols) +
      ggplot2::facet_grid(. ~ metric, scales = "free_x") +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        plot.margin = ggplot2::margin(t = 4, r = 8, b = 8, l = 8),
        legend.position = "top",
        legend.box.spacing = grid::unit(2, "pt"),
        legend.key.width = grid::unit(1, "cm")
      ) +
      ggplot2::labs(x = NULL, y = NULL, fill = NULL)

    p_compare <-
      ggplot2::ggplot() +
      ggplot2::geom_density(
        data = plot_df_blav,
        ggplot2::aes(value, fill = "MCMC"),
        col = NA,
        alpha = 0.38
      ) +
      ggplot2::geom_line(
        data = plot_df,
        ggplot2::aes(x, y, group = method, col = method),
        linewidth = 0.75
      ) +
      ggplot2::facet_wrap(~name, scales = "free", nrow = nrow, ncol = ncol) +
      ggplot2::scale_colour_manual(values = mycols) +
      ggplot2::scale_fill_manual(values = c("MCMC" = "#131516")) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        plot.margin = ggplot2::margin(t = 4, r = 8, b = 8, l = 8),
        legend.position = "top",
        legend.box.spacing = grid::unit(2, "pt"),
        legend.key.width = grid::unit(1, "cm")
      ) +
      ggplot2::labs(x = NULL, y = NULL, col = NULL, fill = NULL)

    if (!is.null(truth)) {
      if (length(truth) != length(parnames)) {
        cli_abort("Length of 'truth' must match number of parameters.")
      }

      truth_df <- data.frame(
        name = parnames,
        truth = as.numeric(truth)
      )

      p_compare <-
        p_compare +
        ggplot2::geom_vline(
          data = truth_df,
          ggplot2::aes(xintercept = truth),
          linetype = "dashed",
          color = "red",
          linewidth = 0.5
        )
    }

    if (isTRUE(show_error)) {
      # Pre-compute per-parameter effective right edge from MCMC KDE.
      # Use the rightmost x where density > 1% of peak to ignore sparse outliers.
      mcmc_q95 <- sapply(parnames, function(pnm) {
        vals <- plot_df_blav$value[plot_df_blav$name == pnm]
        d <- stats::density(vals)
        threshold <- 0.0025 * max(d$y)
        max(d$x[d$y >= threshold])
      })
      names(mcmc_q95) <- parnames

      # Summarise plot_df by name + method
      label_df <- do.call(
        rbind,
        lapply(
          split(plot_df, list(plot_df$name, plot_df$method), drop = TRUE),
          function(chunk) {
            pnm <- as.character(chunk$name[1])
            x_approx <- quantile(chunk$x, probs = 0.95)
            data.frame(
              name = chunk$name[1],
              method = chunk$method[1],
              x = max(x_approx, mcmc_q95[[pnm]]),
              panel_max_y = max(chunk$y),
              stringsAsFactors = FALSE
            )
          }
        )
      )
      rownames(label_df) <- NULL
      # Use a common reference height per panel (max across all methods),
      # then stagger each method's label vertically so they don't overlap.
      pmax_y <- tapply(label_df$panel_max_y, label_df$name, max)
      label_df$panel_max_y <- pmax_y[as.character(label_df$name)]
      label_df$method_rank <- match(label_df$method, inlav_names)
      label_df$y <- label_df$panel_max_y *
        (0.925 - 0.15 * (label_df$method_rank - 1))
      label_df$panel_max_y <- NULL
      label_df$method_rank <- NULL
      label_df <- merge(label_df, metrics_df, by = c("name", "method"))
      label_df$JS_percent <- {
        vals <- (1 - label_df$JS_percent) * 100
        ifelse(vals >= 99.95, "100%", sprintf("%.1f%%", vals))
      }

      p_compare <-
        p_compare +
        ggplot2::geom_text(
          data = label_df,
          ggplot2::aes(x, y, label = JS_percent, col = method),
          size = 3,
          hjust = 0.7,
          show.legend = FALSE
        )
    }

    return(list(
      p_compare = p_compare,
      p_errors = p_errors,
      metrics_df = metrics_df,
      marginal_metrics = marginal_metrics,
      aligned_densities = plot_df_aligned,
      reference_metadata = reference_metadata,
      joint_metrics = joint_metrics
    ))
  }

  # --- base R fallback ---
  # Isolate graphics state from the user's current device.
  tmp_plot <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp_plot)
  device <- grDevices::dev.cur()
  on.exit({
    if (device %in% grDevices::dev.list()) grDevices::dev.off(device)
    unlink(tmp_plot)
  }, add = TRUE)
  grDevices::dev.control(displaylist = "enable")
  n_params <- length(parnames)
  n_cols <- ceiling(sqrt(n_params))
  n_rows <- ceiling(n_params / n_cols)

  truth_vec <- NULL
  if (!is.null(truth)) {
    if (length(truth) != length(parnames)) {
      cli_abort("Length of 'truth' must match number of parameters.")
    }
    truth_vec <- setNames(as.numeric(truth), parnames)
  }

  # -- p_compare: MCMC density + INLAvaan density lines per parameter --
  # Reserve top row for a horizontal legend
  layout_mat <- matrix(
    seq_len(n_rows * n_cols),
    nrow = n_rows,
    ncol = n_cols,
    byrow = TRUE
  )
  layout_mat <- rbind(rep(n_rows * n_cols + 1, n_cols), layout_mat)
  layout(layout_mat, heights = c(0.8, rep(4, n_rows)))
  op <- par(mar = c(2, 2, 2, 1), oma = c(0, 0, 0, 0))

  for (pnm in parnames) {
    mcmc_vals <- plot_df_blav$value[plot_df_blav$name == pnm]
    d_mcmc <- stats::density(mcmc_vals)

    sub_df <- plot_df[plot_df$name == pnm, ]
    xlim <- range(c(d_mcmc$x, sub_df$x), na.rm = TRUE)
    ylim <- range(c(d_mcmc$y, sub_df$y), na.rm = TRUE)

    plot(
      d_mcmc,
      main = pnm,
      font.main = 1,
      xlab = "",
      ylab = "",
      bty = "n",
      col = NA,
      xlim = xlim,
      ylim = ylim,
      zero.line = FALSE
    )
    # grid(col = "lightgray", lty = "solid")
    polygon(d_mcmc$x, d_mcmc$y, col = adjustcolor("#131516", 0.25), border = NA)

    for (meth in names(mycols)) {
      mdf <- sub_df[sub_df$method == meth, ]
      if (nrow(mdf) > 0) {
        lines(mdf$x, mdf$y, col = mycols[meth], lwd = 1.5)
      }
    }

    if (!is.null(truth_vec)) {
      abline(v = truth_vec[pnm], lty = 2, col = "red", lwd = 0.8)
    }

    if (isTRUE(show_error)) {
      m_sub <- metrics_df[metrics_df$name == pnm, , drop = FALSE]
      for (i in seq_len(nrow(m_sub))) {
        val <- 100 * (1 - m_sub$JS_percent[i])
        lbl <- if (val >= 99.95) "100%" else sprintf("%.1f%%", val)
        mtext(
          lbl,
          side = 3,
          line = -1.2 - (i - 1) * 1,
          col = mycols[as.character(m_sub$method[i])],
          cex = 0.7,
          adj = 0.95
        )
      }
    }
  }

  # Fill any remaining empty panels
  remaining <- n_rows * n_cols - n_params
  for (i in seq_len(remaining)) {
    plot.new()
  }

  # Top legend panel
  par(mar = c(0, 0, 0, 0))
  plot.new()
  n_leg <- 1 + length(mycols)
  leg_labels <- c("MCMC", names(mycols))
  leg_pch <- c(22, rep(NA, length(mycols)))
  leg_pt_bg <- c(adjustcolor("#131516", 0.25), rep(NA, length(mycols)))
  leg_col <- c("gray40", mycols)
  leg_lwd <- c(NA, rep(1.5, length(mycols)))
  leg_lty <- c(NA, rep(1, length(mycols)))
  legend(
    "center",
    legend = leg_labels,
    pch = leg_pch,
    pt.bg = leg_pt_bg,
    pt.cex = 2,
    col = leg_col,
    lwd = leg_lwd,
    lty = leg_lty,
    horiz = TRUE,
    bty = "n",
    cex = 0.9,
    seg.len = 1.5
  )
  p_compare <- recordPlot()

  # -- p_errors: horizontal bar chart of L1 and JS errors --
  par(mfrow = c(1, 2), mar = c(4, 8, 3, 1), oma = c(0, 0, 2, 0))

  err_long <- metrics_df[, c("name", "method", "L1_percent", "JS_percent")]
  err_methods <- levels(factor(err_long$method))
  err_names <- rev(levels(factor(err_long$name)))
  n_methods <- length(err_methods)

  for (metric in c("L1_percent", "JS_percent")) {
    label <- if (metric == "L1_percent") "L1 Error" else "Jensen-Shannon Error"
    mat <- matrix(
      0,
      nrow = length(err_names),
      ncol = n_methods,
      dimnames = list(err_names, err_methods)
    )
    for (i in seq_len(nrow(err_long))) {
      r <- as.character(err_long$name[i])
      m <- as.character(err_long$method[i])
      if (r %in% err_names) mat[r, m] <- err_long[[metric]][i]
    }

    barplot(
      t(mat) * 100,
      beside = TRUE,
      horiz = TRUE,
      las = 1,
      col = mycols[err_methods],
      border = NA,
      main = label,
      xlab = "%",
      names.arg = err_names
    )
  }
  mtext("Error Metrics", outer = TRUE, cex = 1)
  legend(
    "topright",
    legend = err_methods,
    fill = mycols[err_methods],
    border = NA,
    bty = "n",
    cex = 0.8
  )
  p_errors <- recordPlot()

  par(op)

  list(
    p_compare = p_compare,
    p_errors = p_errors,
    metrics_df = metrics_df,
    marginal_metrics = marginal_metrics,
    aligned_densities = plot_df_aligned,
    reference_metadata = reference_metadata,
      joint_metrics = joint_metrics
  )
}
# nocov end

# Descriptive finite-grid metrics. The grid is not a certified tail envelope.
r11_comparison_metrics <- function(z, ref) {
  z <- z[order(z$x), , drop = FALSE]
  x <- z$x
  y <- z$y
  h <- diff(x)
  mass <- sum(h * (head(y, -1L) + tail(y, -1L))/2)
  if (!is.finite(mass) || mass <= 0) cli_abort("Invalid approximation grid mass.")
  y <- y/mass
  # Piecewise-linear density integrated exactly for mass and first two moments.
  a <- head(x, -1L); b <- tail(x, -1L)
  u <- head(y, -1L); v <- tail(y, -1L)
  w <- h*(u+v)/2
  mu <- sum(h*(u*(2*a+b)+v*(a+2*b))/6)
  v2 <- sum(h*(u*(3*a^2+2*a*b+b^2)+v*(a^2+2*a*b+3*b^2))/12)
  va <- max(0, v2-mu^2)
  F <- c(0,cumsum(w)); F[length(F)] <- 1
  prob <- c(.025,.5,.975)
  qa <- vapply(prob,function(p) {
    k<-which(F[-1L]>=p & w>0)[1L]
    if(is.na(k))return(tail(x,1L))
    m<-max(0,p-F[k])
    slope<-(v[k]-u[k])/h[k]
    den<-u[k]+sqrt(max(0,u[k]^2+2*slope*m))
    a[k]+if(m==0)0 else if(den>0)min(h[k],2*m/den) else h[k]
  },numeric(1))
  qr <- as.numeric(stats::quantile(ref,prob))
  F_at <- function(q) {
    idx <- findInterval(q,x)
    ans <- as.numeric(idx >= length(x))
    j <- which(idx > 0L & idx < length(x))
    k <- idx[j]; t <- q[j]-x[k]
    ans[j] <- F[k]+u[k]*t+(v[k]-u[k])*t^2/(2*h[k])
    ans
  }
  rs <- sort(ref); n <- length(rs)
  fa <- F_at(rs)
  ks <- max(abs(fa-seq_len(n)/n),abs(fa-(seq_len(n)-1)/n))
  data.frame(name=as.character(z$name[1]),method=as.character(z$method[1]),
    grid_mass=mass, reference_mean=mean(ref), approx_mean=mu,
    mean_error_SD=(mu-mean(ref))/stats::sd(ref),
    reference_variance=stats::var(ref), approx_variance=va,
    relative_SD=sqrt(va)/stats::sd(ref)-1, CDF=ks,
    q025_error=qa[1]-qr[1],median_error=qa[2]-qr[2],q975_error=qa[3]-qr[3],
    lower_tail_error=F_at(qr[1])-mean(ref<=qr[1]),
    upper_tail_error=1-F_at(qr[3])-mean(ref>qr[3]),
    reference_outside_grid=mean(ref<min(x)|ref>max(x)),
    scope="finite-grid descriptive; joint dependence and MCSE not certified")
}

# Compare actual joint scientific draws, not a reconstruction from marginals.
r12_joint_comparison <- function(ref,approx) {
  valid<-function(x) is.matrix(x)&&is.numeric(x)&&nrow(x)>=2L&&
    !is.null(colnames(x))&&!anyNA(colnames(x))&&!anyDuplicated(colnames(x))&&
    all(is.finite(x))
  if(!valid(ref)||!valid(approx))cli_abort("Joint comparison requires finite named draw matrices.")
  common<-intersect(colnames(ref),colnames(approx));omitted<-setdiff(colnames(ref),common)
  if(length(common)<2L)return(list(status="insufficient_common_parameters",omitted=omitted,
    names=common,n_reference=nrow(ref),n_approx=nrow(approx)))
  a<-approx[,common,drop=FALSE];r<-ref[,common,drop=FALSE]
  R<-stats::cov(r);A<-stats::cov(a)
  if(any(diag(R)<=0)||any(diag(A)<=0))
    return(list(status="degenerate_joint_margin",omitted=omitted,names=common,
      reference_covariance=R,approx_covariance=A,n_reference=nrow(ref),n_approx=nrow(approx)))
  RC<-stats::cov2cor(R);AC<-stats::cov2cor(A)
  list(status="descriptive",names=common,omitted=omitted,n_reference=nrow(ref),
    n_approx=nrow(approx),reference_covariance=R,approx_covariance=A,
    reference_correlation=RC,approx_correlation=AC,
    standardized_covariance_error=(A-R)/sqrt(outer(diag(R),diag(R))),
    max_correlation_error=max(abs(AC-RC)),max_covariance_error=max(abs(A-R)),
    convergence_certified=FALSE)
}

# Evaluate defined quantities on the SAME draws. If a requested derived row
# is undefined anywhere, do not remove rows or produce conditional
# covariance: omit the whole derived column and record its undefined share.
r13_append_defined <- function(int,a) {
  pt<-int$partable
  if(!any(pt$op==":="))return(a)
  bad<-function(reason)cli_abort("{reason}",class="inlavaan_comparison_unsupported")
  f<-pt$names[pt$free>0L & !duplicated(pt$free)]
  if(!is.matrix(a)||!is.numeric(a)||!nrow(a)||any(!is.finite(a))||
     anyDuplicated(f)||is.null(colnames(a))||anyDuplicated(colnames(a))||
     !setequal(colnames(a),f))
    bad("Joint draw parameter map mismatch.")
  # lavaan's definition callback consumes the packed scientific vector
  # positionally. Resolve named columns first, then strip their names as the
  # original sample_params() path does; do not strip or guess output labels.
  d<-sample_defpars(unname(a[,f,drop=FALSE]),pt,int$lavmodel)
  expected<-pt$names[pt$op==":="]
  if(nrow(d)!=nrow(a)||!identical(colnames(d),expected)||
     anyDuplicated(expected)||any(expected%in%colnames(a)))
    bad("Ambiguous defined-parameter draw identities.")
  rownames(d)<-rownames(a)
  share<-colMeans(!is.finite(d))
  keep<-share==0
  a<-cbind(a,d[,keep,drop=FALSE])
  # Preserve complete aligned values (including nonfinite ones) and original
  # row IDs for diagnostics. Only fully defined columns enter joint metrics.
  attr(a,"derived_draws")<-d
  attr(a,"derived_row_index")<-seq_len(nrow(a))
  attr(a,"undefined_joint_parameters")<-share[!keep]
  if(any(!keep)) cli_warn("Undefined derived quantities omitted from joint covariance; no draw rows dropped.",
    class="inlavaan_joint_undefined")
  a
}
