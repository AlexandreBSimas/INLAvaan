# Compatibility boundary for lavaan internals. The 0.7 series renamed a
# number of functions and formal arguments. Resolve against the namespace
# loaded in this session, not the namespace at package installation.
# Keep the historical INLAvaan binding names for the native port.
lavaan_internal_function <- function(candidates) {
  ns <- asNamespace("lavaan")
  for (name in candidates) {
    if (exists(name, envir=ns, inherits=FALSE)) {
      f <- get(name, envir=ns, inherits=FALSE)
      if (is.function(f)) return(f)
    }
  }
  stop("INLAvaan requires lavaan internal ", paste(candidates,collapse=" or "),
       " (installed lavaan ", as.character(utils::packageVersion("lavaan")),
       ").", call.=FALSE)
}

lavaan_internal_adapter <- function(candidates, renamed=character(),
                                    result_names=character(),
                                    optional=character()) {
  force(candidates); force(renamed); force(result_names); force(optional)
  cache <- new.env(parent=emptyenv())
  function(...) {
    if (is.null(cache$fun)) cache$fun <- lavaan_internal_function(candidates)
    f <- cache$fun
    a <- list(...)
    formal_names <- names(formals(f))
    n <- names(a)
    if (!is.null(n)) {
      for (old in intersect(n,names(renamed))) {
        new <- unname(renamed[old])
        if (!old %in% formal_names && new %in% formal_names) {
          if (new %in% n) stop("Both lavaan argument spellings supplied: ",old)
          n[n==old] <- new
        }
      }
      names(a) <- n
      # Only explicitly declared optional arguments may be omitted. Unknown
      # scientific arguments must fail rather than silently change a model.
      if (!"..." %in% formal_names) {
        drop <- names(a) %in% optional & !names(a) %in% formal_names
        a <- a[!drop]
      }
    }
    out <- do.call(f,a)
    if (length(result_names) && is.list(out)) {
      for (new in intersect(names(out),names(result_names))) {
        old <- unname(result_names[new])
        if (!old %in% names(out)) names(out)[names(out)==new] <- old
      }
    }
    out
  }
}

lavaan___lav_mvnorm_loglik_samplestats <- lavaan_internal_adapter(
  c("lav_mvn_loglik_samp","lav_mvnorm_loglik_samplestats"),
  c(sample.mean="sample_mean",sample.cov="sample_cov",
    sample.nobs="sample_nobs",Mu="mu",Sigma="sigma_1",
    x.idx="x_idx",x.mean="x_mean",x.cov="x_cov"))
lavaan___lav_mvnorm_missing_loglik_samplestats <- lavaan_internal_adapter(
  c("lav_mvn_mi_loglik_samp","lav_mvnorm_missing_loglik_samplestats"),
  c(Yp="yp",Mu="mu",Sigma="sigma_1",x.idx="x_idx",
    x.mean="x_mean",x.cov="x_cov"))
lavaan___lav_model_gradient <- lavaan_internal_adapter(
  c("lav_model_grad","lav_model_gradient"),
  c(GLIST="glist",group.weight="group_weight",ceq.simple="ceq_simple"))
lavaan___lav_model_objective_pml <- lavaan_internal_adapter("lav_model_objective_pml")
lavaan___lav_model_vcov <- lavaan_internal_adapter("lav_model_vcov")
lavaan___lav_model_loglik <- lavaan_internal_adapter("lav_model_loglik",
  optional="lavcache")
lavaan___lav_model_objective <- lavaan_internal_adapter("lav_model_objective",
  c(GLIST="glist"))
lavaan___lav_model_lambda <- lavaan_internal_adapter("lav_model_lambda",
  c(GLIST="glist",remove.dummy.lv="remove_dummy_lv"))
lavaan___lav_model_veta <- lavaan_internal_adapter("lav_model_veta",c(GLIST="glist"))
lavaan___lav_model_eeta <- lavaan_internal_adapter("lav_model_eeta",c(GLIST="glist"))
lavaan___lav_model_ey <- lavaan_internal_adapter("lav_model_ey",c(GLIST="glist"))
lavaan___lav_mvnorm_cluster_implied22l <- lavaan_internal_adapter(
  c("lav_mvn_cl_implied22l","lav_mvnorm_cluster_implied22l"),c(Lp="lp"),
  c(sigma_w="sigma.w",sigma_b="sigma.b",sigma_zz="sigma.zz",
    sigma_yz="sigma.yz",mu_w="mu.w",mu_b="mu.b",mu_y="mu.y",mu_z="mu.z"))
lavaan___lav_model_get_parameters <- lavaan_internal_adapter(
  "lav_model_get_parameters",c(GLIST="glist"))
lavaan___lav_partable_vnames <- lavaan_internal_adapter(
  c("lav_pt_vnames","lav_partable_vnames"))
lavaan___lav_data_full <- lavaan_internal_adapter("lav_data_full")
lavaan___lav_samplestats_from_data <- lavaan_internal_adapter(
  c("lav_samp_from_data","lav_samplestats_from_data"))
lavaan___lav_model <- lavaan_internal_adapter("lav_model")
lavaan___lav_start <- lavaan_internal_adapter("lav_start")
