inlav_model_loglik <- function(
  x,
  lavmodel,
  lavsamplestats,
  lavdata,
  lavoptions,
  lavcache = NULL
) {
  lavmodel_x <- lavaan::lav_model_set_parameters(lavmodel, x)
  if(!scientific_lavmodel_support(lavmodel_x))return(-1e40)
  inlav_observation_loglik(lavmodel_x,lavsamplestats,lavdata,lavoptions,lavcache)
}

# Diagnostic observation-only objective. A positive implied covariance
# is insufficient to define a valid generative SEM. This function is
# never dispatched in place of the scientific-support likelihood.
inlav_observation_loglik <- function(lavmodel_x,lavsamplestats,lavdata,
                                     lavoptions,lavcache=NULL) {
  lavmodel<-lavmodel_x
  lavimplied <- lavaan::lav_model_implied(lavmodel_x)
  Sigma <- lavimplied$cov[[1]]

  out <- -1e40
  if (!is_bad_cov(Sigma)) {
    if (lavmodel@estimator == "ML") {
      # Multivariate normal log-likelihood
      out <- lavaan___lav_model_loglik(
        lavdata = lavdata,
        lavsamplestats = lavsamplestats,
        lavh1 = NULL,
        lavimplied = lavimplied,
        lavmodel = lavmodel_x,
        lavoptions = lavoptions,
        lavcache = lavcache
      )$loglik
      if (is.na(out)) out <- -1e40
    } else if (lavmodel@estimator == "PML") {
      # Pairwise log-likelihood
      no_ord <- length(lavdata@ordered)
      kappa <- 1 / sqrt(no_ord) # scaling factor for PML
      fx <- lavaan___lav_model_objective(
        lavmodel = lavmodel_x,
        GLIST = NULL,
        lavsamplestats = lavsamplestats,
        lavdata = lavdata,
        lavcache = lavcache
      )
      logl <- sum(attr(fx, "logl.group"))
      if (is.na(logl)) {
        return(-1e40) # nocov
      }
      out <- kappa * logl
    }
  }

  out
}

inlav_model_grad <- function(
  x,
  lavmodel,
  lavsamplestats,
  lavdata,
  lavcache = NULL,
  ceq_simple = FALSE
) {
  # Group weights must match the likelihood convention. FIML, PML and
  # two-level objectives already aggregate the groups (upstream main).
  group_weight <- !(isTRUE(lavsamplestats@missing.flag) ||
                      lavmodel@estimator == "PML" || lavdata@nlevels > 1L)
  # Gradient of fit function F_ML (not loglik yet)
  lavmodel_x <- lavaan::lav_model_set_parameters(lavmodel,x)
  if(!scientific_lavmodel_support(lavmodel_x)) {
    n<-if(lavmodel@ceq.simple.only&&!ceq_simple)lavmodel@nx.unco else length(x)
    return(rep(NA_real_,n))
  }
  grad_F <- lavaan___lav_model_gradient(
    lavmodel = lavmodel_x,
    GLIST = NULL,
    lavsamplestats = lavsamplestats,
    lavdata = lavdata,
    lavcache = lavcache,
    group.weight = group_weight,
    ceq.simple = ceq_simple
  )

  out <-
    if (lavmodel@estimator == "ML") {
      -1 * lavsamplestats@ntotal * grad_F
    } else if (lavmodel@estimator == "PML") { # nocov start
      no_ord <- length(lavdata@ordered)
      kappa <- 1 / sqrt(no_ord) # scaling factor for PML
      -1 * kappa * grad_F
    } else {
      0 * x
    } # nocov end

  out
}
