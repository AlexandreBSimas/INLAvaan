# Internal numerical building blocks for the full binary likelihood.
# Not yet connected to asem/acfa. The fixed quadrature is deliberately shared
# between objective and score; its order must be checked independently.
binary_normal_rule <- function(q, order = 31L, max_nodes = 100000L) {
  stopifnot(length(q) == 1L, is.finite(q), q >= 1, q == floor(q),
            length(order) == 1L, is.finite(order), order >= 1,
            order == floor(order), length(max_nodes) == 1L,
            is.finite(max_nodes), max_nodes >= 1)
  if (q * log(order) > log(max_nodes))
    stop("Tensor normal rule exceeds node budget; use a separately validated integration method")
  J <- matrix(0, order, order)
  if (order > 1L) {
    i <- seq_len(order - 1L)
    J[cbind(i, i + 1L)] <- J[cbind(i + 1L, i)] <- sqrt(i)
  }
  e <- eigen(J, symmetric = TRUE)
  index <- as.matrix(expand.grid(rep(list(seq_len(order)), q),
                                KEEP.OUT.ATTRS = FALSE))
  w <- e$vectors[1L, ]^2
  nodes <- matrix(e$values[index], nrow(index), q)
  weights <- apply(matrix(w[index], nrow(index), q), 1L, prod)
  list(nodes = nodes, weights = weights / sum(weights))
}

binary_response_patterns <- function(y) {
  y <- as.matrix(y)
  if (!is.numeric(y) && !is.logical(y)) stop("Explicit 0/1 coding required")
  if (!nrow(y) || !ncol(y) || anyNA(y) || any(!y %in% 0:1))
    stop("Expected a nonempty complete 0/1 response matrix")
  key <- apply(y, 1L, paste0, collapse = "")
  first <- !duplicated(key)
  patterns <- y[first, , drop = FALSE]
  storage.mode(patterns) <- "integer"
  counts <- tabulate(match(key, key[first]), nbins = sum(first))
  list(patterns = patterns, counts = counts)
}

binary_cfa_full_likelihood <- function(lambda, Phi, Psi, threshold, compressed,
                                       rule = binary_normal_rule(ncol(lambda))) {
  lambda <- as.matrix(lambda)
  Phi <- as.matrix(Phi)
  Psi <- as.matrix(Psi)
  if (!identical(dim(Phi), rep(ncol(lambda), 2L)) ||
      !identical(dim(Psi), rep(nrow(lambda), 2L)) ||
      any(!is.finite(Phi)) || any(!is.finite(Psi)) ||
      !isSymmetric(Phi) || !isSymmetric(Psi))
    stop("Invalid factor/residual covariance")
  if (any(Psi[row(Psi) != col(Psi)] != 0))
    stop("Non-diagonal residuals require full Gaussian rectangle integration; no diagonal fallback")
  if (any(diag(Psi) <= 0)) stop("Residual variances must be positive")
  L <- t(chol(Phi))
  B <- lambda %*% L
  res <- cpp_binary_factor_likelihood(B, threshold, log(diag(Psi)),
    compressed$patterns, as.numeric(compressed$counts), rule$nodes, rule$weights)
  res$grad_lambda <- res$grad_B %*% t(L)
  res$grad_L <- crossprod(lambda, res$grad_B)
  res$grad_psi_diag <- res$grad_log_psi / diag(Psi)
  res
}
