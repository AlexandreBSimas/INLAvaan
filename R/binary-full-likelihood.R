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

# Deterministic Halton rule with antithetic partners. Intended as a
# reproducible initial rectangle rule, not a claim of certified integration
# accuracy. Callers must compare increasing node counts and orderings.
binary_rectangle_rule <- function(p, n = 2048L) {
  stopifnot(length(p)==1L, is.finite(p), p>=1, p==floor(p),
            length(n)==1L, is.finite(n), n>=2, n==floor(n))
  if (p == 1L) return(list(nodes=matrix(numeric(0),1L,0L),weights=1))
  n0 <- ceiling(n/2)
  primes <- integer(0)
  k <- 2L
  while (length(primes) < p-1L) {
    if (!length(primes) || all(k %% primes[primes <= sqrt(k)] != 0))
      primes <- c(primes,k)
    k <- k+1L
  }
  base_nodes <- matrix(0,n0,p-1L)
  for (j in seq_len(p-1L)) {
    x <- seq_len(n0)
    b <- primes[j]
    inv <- 1/b
    while (any(x>0)) {
      base_nodes[,j] <- base_nodes[,j] + (x %% b)*inv
      x <- x %/% b
      inv <- inv/b
    }
  }
  u <- rbind(base_nodes, 1-base_nodes)
  list(nodes=u, weights=rep(1/nrow(u),nrow(u)))
}

# Matrix Frobenius gradient in symmetric covariance coordinates. For a
# unique off-diagonal parameter the two mirrored entries must be summed.
binary_cholesky_pullback <- function(L, grad_L) {
  A <- crossprod(L, grad_L)
  A[upper.tri(A)] <- 0
  diag(A) <- diag(A)/2
  A <- (A+t(A))/2
  Li <- forwardsolve(L, diag(nrow(L)))
  crossprod(Li, A %*% Li)
}

binary_cfa_full_likelihood <- function(lambda, Phi, Psi, threshold, compressed,
                                       rule = NULL,
                                       method = c("auto","factor","rectangle","laplace")) {
  method <- match.arg(method)
  lambda <- as.matrix(lambda)
  Phi <- as.matrix(Phi)
  Psi <- as.matrix(Psi)
  if (!identical(dim(Phi), rep(ncol(lambda), 2L)) ||
      !identical(dim(Psi), rep(nrow(lambda), 2L)) ||
      any(!is.finite(Phi)) || any(!is.finite(Psi)) ||
      !isSymmetric(Phi) || !isSymmetric(Psi))
    stop("Invalid factor/residual covariance")
  L <- t(chol(Phi))
  invisible(chol(Psi))
  diagonal <- all(Psi[row(Psi) != col(Psi)] == 0)
  if (method == "auto") method <- if (diagonal) "factor" else "rectangle"
  if (method %in% c("factor","laplace")) {
    if (!diagonal) stop("Non-diagonal residuals require full Gaussian rectangle integration")
    B <- lambda %*% L
    if (method == "factor") {
      if (is.null(rule)) rule <- binary_normal_rule(ncol(lambda))
      res <- cpp_binary_factor_likelihood(B, threshold, log(diag(Psi)),
        compressed$patterns, as.numeric(compressed$counts), rule$nodes, rule$weights)
    } else {
      # Explicit opt-in: inner Laplace may be biased for strongly tilted
      # factor integrals; do not silently substitute it for quadrature.
      res <- cpp_binary_factor_laplace(B,threshold,log(diag(Psi)),
        compressed$patterns,as.numeric(compressed$counts))
    }
    res$grad_lambda <- res$grad_B %*% t(L)
    res$grad_L <- crossprod(lambda, res$grad_B)
    res$grad_L[upper.tri(res$grad_L)] <- 0
    res$grad_Phi <- binary_cholesky_pullback(L,res$grad_L)
    res$grad_psi_diag <- res$grad_log_psi / diag(Psi)
    # Only diagonal residual derivatives exist for the factor-reduced rule.
    res$grad_Psi <- diag(res$grad_psi_diag, nrow(Psi))
  } else {
    if (is.null(rule)) rule <- binary_rectangle_rule(nrow(lambda))
    Omega <- lambda %*% Phi %*% t(lambda) + Psi
    LO <- t(chol(Omega))
    res <- cpp_binary_rectangle_likelihood(LO, threshold, compressed$patterns,
      as.numeric(compressed$counts), rule$nodes, rule$weights)
    G <- binary_cholesky_pullback(LO,res$grad_L)
    res$grad_Omega <- G
    res$grad_lambda <- 2 * G %*% lambda %*% Phi
    res$grad_Phi <- crossprod(lambda,G %*% lambda)
    res$grad_Psi <- G
    res$grad_psi_diag <- diag(G)
  }
  res$method <- method
  res
}
