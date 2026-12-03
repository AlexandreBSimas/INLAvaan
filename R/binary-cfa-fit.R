# Experimental, isolated full-likelihood binary CFA fitting carrier.
# Not an asem/acfa dispatch yet. One nonzero loading per item, at least
# three indicators per factor, unit latent and residual variances, zero
# latent means, free thresholds and a positive marker loading per factor.
# Priors are normalized on their declared scientific or raw coordinates.
binary_cfa_target <- function(y, factor, order=31L, max_nodes=100000L,
                              loading_sd=1.5, threshold_sd=2,
                              correlation_sd=1, value_only=TRUE, fast_score=FALSE) {
  compressed <- binary_response_patterns(y)
  p <- ncol(compressed$patterns)
  if (!is.numeric(factor) || length(factor)!=p || anyNA(factor) ||
      any(!is.finite(factor)) || any(factor!=floor(factor)) ||
      any(factor<1) || !identical(sort(unique(as.integer(factor))),
                                  seq_len(max(factor))))
    stop("factor must assign each item to consecutive positive integer factors")
  factor <- as.integer(factor); q <- max(factor)
  if (any(tabulate(factor,nbins=q)<3L))
    stop("At least three indicators per factor are required in this prototype")
  scales <- c(loading_sd,threshold_sd,correlation_sd)
  if (length(scales)!=3L || any(!is.finite(scales)) || any(scales<=0))
    stop("Prior scales must be positive finite scalars")
  marker <- match(seq_len(q),factor)
  other <- setdiff(seq_len(p),marker)
  idx <- cbind(seq_len(p),factor)
  ci <- which(lower.tri(matrix(0,q,q)))
  nc <- length(ci); d <- 2L*p+nc
  rule <- binary_normal_rule(q,order,max_nodes)
  rule1 <- if(q<=2L && isTRUE(value_only)) binary_normal_rule(1L,order,max_nodes) else NULL
  fast_stats <- new.env(parent=emptyenv()); fast_stats$calls <- 0L; fast_stats$fallbacks <- 0L
  score_stats <- new.env(parent=emptyenv())
  score_stats$calls <- 0L; score_stats$fallbacks <- 0L
  use_core_snapshot <- isTRUE(getOption("inlavaan.core.snapshot",FALSE))
  score_stats$snapshot_calls <- 0L; score_stats$snapshot_refusals <- 0L
  score_stats$snapshot_resource <- 0L; score_stats$snapshot_uncertain <- 0L
  score_patterns <- compressed$patterns
  storage.mode(score_patterns) <- "integer"
  names_theta <- c(paste0("loading_raw_",seq_len(p)),
                   paste0("threshold_",seq_len(p)),
                   paste0("factor_chol_raw_",seq_len(nc)))
  # paste0 with a zero-length argument can create an unwanted string.
  if (!nc) names_theta <- names_theta[seq_len(2L*p)]
  unpack <- function(z) {
    if (length(z)!=d || any(!is.finite(z))) stop("Invalid parameter vector")
    a <- as.numeric(z[seq_len(p)]); a[marker] <- exp(a[marker])
    if (any(!is.finite(a)) || any(a[marker]<=0)) stop("Invalid marker loading")
    lam <- matrix(0,p,q); lam[idx] <- a
    T <- diag(q)
    if (nc) T[ci] <- z[2L*p+seq_len(nc)]
    norms <- sqrt(rowSums(T*T))
    L <- T/norms
    list(loadings=a,lambda=lam,threshold=as.numeric(z[p+seq_len(p)]),
         L=L,Phi=tcrossprod(L),norms=norms)
  }
  eval <- function(z,score_only=FALSE) {
    u <- unpack(z)
    B <- u$lambda%*%u$L
    ans <- NULL
    if(isTRUE(score_only)&&isTRUE(fast_score)) {
      score_stats$calls <- score_stats$calls+1L
      if(use_core_snapshot) {
        score_stats$snapshot_calls <- score_stats$snapshot_calls+1L
        ans <- .Call("_INLAvaan_ivc_snapshot_score",B,u$threshold,
          score_patterns,as.numeric(compressed$counts),rule$nodes,rule$weights,
          PACKAGE="INLAvaan")
        if(!isTRUE(ans$ok)) {
          score_stats$snapshot_refusals <- score_stats$snapshot_refusals+1L
          status <- ans$snapshot_status
          if(identical(status,2L))
            score_stats$snapshot_uncertain <- score_stats$snapshot_uncertain+1L
          else if(identical(status,4L))
            score_stats$snapshot_resource <- score_stats$snapshot_resource+1L
          else stop("Unexpected native snapshot status: ",status)
        }
      } else ans <- tryCatch(cpp_binary_masked_factor_score(B,u$threshold,
        score_patterns,as.numeric(compressed$counts),rule$nodes,rule$weights),
        error=function(e)NULL)
      if(is.null(ans)||!isTRUE(ans$ok)) {
        score_stats$fallbacks <- score_stats$fallbacks+1L
        ans <- NULL
      }
    }
    if(is.null(ans)) ans <- cpp_binary_factor_likelihood(B,u$threshold,
             rep(0,p),compressed$patterns,as.numeric(compressed$counts),
             rule$nodes,rule$weights)
    a <- u$loadings
    lp <- sum(dnorm(a,0,loading_sd,log=TRUE))+
          length(marker)*log(2)+sum(z[marker])+
          sum(dnorm(u$threshold,0,threshold_sd,log=TRUE))
    g_a <- (ans$grad_B%*%t(u$L))[idx]-a/loading_sd^2
    g_a[marker] <- g_a[marker]*a[marker]+1
    g_t <- ans$grad_threshold-u$threshold/threshold_sd^2
    g_c <- numeric(0)
    if (nc) {
      w <- z[2L*p+seq_len(nc)]
      lp <- lp+sum(dnorm(w,0,correlation_sd,log=TRUE))
      G <- crossprod(u$lambda,ans$grad_B)
      # Row-normalization derivative: (I-l_i l_i') / ||T_i||.
      g_c <- ((G-u$L*rowSums(G*u$L))/u$norms)[ci]-w/correlation_sd^2
    }
    list(value=ans$loglik+lp,grad=as.numeric(c(g_a,g_t,g_c)),
         loglik=ans$loglik,logprior=lp,log_probability=ans$log_probability)
  }
  # Cache exact coordinates only; never reuse gradients at nearby states.
  cache <- new.env(parent=emptyenv()); cache$x <- NULL
  evaluate <- function(z) {
    z <- as.numeric(z)
    if (!identical(z,cache$x)) {
      v <- tryCatch(eval(z),error=function(e)
        list(value=-Inf,grad=rep(NA_real_,d),error=conditionMessage(e)))
      cache$x <- z; cache$v <- v
    }
    cache$v
  }
  # The score-only interface deliberately omits pattern probabilities.
  # Keep the original full evaluator and its exact-coordinate cache
  # unchanged. The fast path has a separate cache, including fallback.
  score_cache <- new.env(parent=emptyenv()); score_cache$x <- NULL
  evaluate_score <- function(z) {
    if(!isTRUE(fast_score)) {
      a <- evaluate(z); a$log_probability <- NULL; return(a)
    }
    z <- as.numeric(z)
    if(!identical(z,score_cache$x)) {
      a <- tryCatch(eval(z,score_only=TRUE),error=function(e)
        list(value=-Inf,grad=rep(NA_real_,d),error=conditionMessage(e)))
      a$log_probability <- NULL
      score_cache$x <- z; score_cache$v <- a
    }
    score_cache$v
  }
  # Value-only path for posterior integration; optimization uses the
  # original fused log-domain objective and score.
  log_posterior <- function(z) {
    if(is.null(rule1)) return(evaluate(z)$value)
    z <- as.numeric(z)
    if(identical(z,cache$x)) return(cache$v$value)
    fast_stats$calls <- fast_stats$calls+1L
    ans <- tryCatch({
      u <- unpack(z)
      ll <- cpp_binary_cfa_value(u$loadings,u$threshold,u$L,factor,
        compressed$patterns,as.numeric(compressed$counts),
        as.numeric(rule1$nodes),rule1$weights)
      lp <- sum(dnorm(u$loadings,0,loading_sd,log=TRUE))+
        length(marker)*log(2)+sum(z[marker])+
        sum(dnorm(u$threshold,0,threshold_sd,log=TRUE))
      if(nc) lp <- lp+sum(dnorm(z[2L*p+seq_len(nc)],0,correlation_sd,log=TRUE))
      ll+lp
    },error=function(e) NA_real_)
    if(!is.finite(ans)) {
      fast_stats$fallbacks <- fast_stats$fallbacks+1L
      return(evaluate(z)$value)
    }
    ans
  }
  prob <- (colSums(as.matrix(y))+.5)/(nrow(y)+1)
  start <- c(rep(.6,p),-qnorm(prob)*sqrt(1+.6^2),rep(0,nc))
  start[marker] <- log(.6)
  names(start) <- names_theta
  list(evaluate=evaluate,unpack=unpack,start=start,
       log_posterior=log_posterior,
       value_diagnostics=function() list(calls=fast_stats$calls,fallbacks=fast_stats$fallbacks),
       evaluate_score=evaluate_score,
       score_diagnostics=function() {
         s<-list(calls=score_stats$calls,fallbacks=score_stats$fallbacks)
         if(use_core_snapshot) s<-c(s,list(snapshot_calls=score_stats$snapshot_calls,
           snapshot_refusals=score_stats$snapshot_refusals,
           snapshot_resource=score_stats$snapshot_resource,
           snapshot_uncertain=score_stats$snapshot_uncertain))
         s
       },
       log_grad=function(z) evaluate_score(z)$grad,
       names=names_theta,marker=marker,factor=factor,
       order=order,nodes=nrow(rule$nodes),compressed=compressed,
       prior=list(loading_sd=loading_sd,threshold_sd=threshold_sd,
                  correlation_sd=correlation_sd,
                  marker="half-normal on positive loading, log-coordinate Jacobian",
                  correlations="normal on strict lower entries of row-normalized unit-diagonal Cholesky"))
}

binary_cfa_fit <- function(y,factor,order=31L,refine_order=2L*order-1L,
                           max_nodes=100000L,loading_sd=1.5,threshold_sd=2,
                           correlation_sd=1,stationarity_tol=1e-4,
                           max_iter=1000L,fast_score=FALSE) {
  if (refine_order<=order) stop("A strictly finer likelihood rule is required")
  make <- function(n) binary_cfa_target(y,factor,n,max_nodes,
                                 loading_sd,threshold_sd,correlation_sd,fast_score=fast_score)
  t1 <- make(order); t2 <- make(refine_order)
  optimize_target <- function(t,starts) {
    fn <- function(z) -t$evaluate_score(z)$value
    gr <- function(z) -t$log_grad(z)
    candidates <- lapply(starts,function(z)
      tryCatch(stats::optim(z,fn,gr,method="BFGS",
                control=list(maxit=max_iter,reltol=1e-12)),
               error=function(e) list(value=Inf,error=conditionMessage(e))))
    vals <- vapply(candidates,function(x) x$value,numeric(1))
    if (!any(is.finite(vals))) stop("All binary CFA mode searches failed")
    fit <- candidates[[which.min(vals)]]
    z <- fit$par
    # Central score differentiation plus safeguarded Newton polishing.
    hess <- function(z) {
      H <- vapply(seq_along(z),function(j) {
        a <- b <- z; h <- 1e-5*max(1,abs(z[j]))
        a[j] <- a[j]+h; b[j] <- b[j]-h
        (gr(a)-gr(b))/(2*h)
      },numeric(length(z)))
      (H+t(H))/2
    }
    for (it in seq_len(10L)) {
      g <- gr(z)
      if (any(!is.finite(g))) stop("Nonfinite binary CFA score")
      if (max(abs(g))<=stationarity_tol) break
      H <- hess(z)
      R <- tryCatch(chol(H),error=function(e) NULL)
      if(is.null(R)) break
      direction <- -backsolve(R,forwardsolve(t(R),g))
      slope <- sum(g*direction)
      if (!is.finite(slope)||slope>=0) break
      old <- fn(z); accepted <- FALSE
      for (ls in 0:30) {
        step <- 2^(-ls); trial <- z+step*direction
        v <- fn(trial)
        if(is.finite(v)&&v<=old+1e-4*step*slope) {
          z <- trial; accepted <- TRUE; break
        }
      }
      if(!accepted) break
    }
    g <- gr(z); H <- hess(z)
    if(any(!is.finite(g))||max(abs(g))>stationarity_tol)
      stop("Binary CFA mode failed stationarity gate: ",max(abs(g)))
    R <- tryCatch(chol(H),error=function(e) NULL)
    if(is.null(R)) stop("Binary CFA observed Hessian is not positive definite")
    names(z) <- t$names
    list(mode=z,logjoint=-fn(z),gradient=-g,Hessian=H,
         Sigma=chol2inv(R),laplace_log_evidence=-fn(z)+
           length(z)*log(2*pi)/2-sum(log(diag(R))),
         starts=candidates)
  }
  s <- t1$start; s2 <- s
  p <- length(factor)
  s2[seq_len(p)] <- 1.1; s2[t1$marker] <- log(1.1)
  coarse <- optimize_target(t1,list(s,s2))
  fine <- optimize_target(t2,list(coarse$mode,s))
  x <- fine$mode
  v1 <- t1$evaluate(x); v2 <- t2$evaluate(x)
  scaled_score <- max(abs(v1$grad-v2$grad)/(1+abs(v2$grad)))
  # These are numerical refinement diagnostics, not certified integration
  # bounds. A discrepancy is retained rather than silently dropping a rule.
  diagnostics <- list(order=c(order,refine_order),nodes=c(t1$nodes,t2$nodes),
    loglik_change=abs(v1$loglik-v2$loglik),scaled_score_change=scaled_score,
    scaled_mode_change=max(abs(coarse$mode-x)/sqrt(diag(fine$Sigma))),
    evidence_change=abs(coarse$laplace_log_evidence-fine$laplace_log_evidence),
    stationarity=max(abs(fine$gradient)),
    fast_score=isTRUE(fast_score),
    score_coarse=t1$score_diagnostics(),score_refined=t2$score_diagnostics())
  list(mode=x,scientific=t2$unpack(x),Sigma=fine$Sigma,Hessian=fine$Hessian,
       logjoint=fine$logjoint,laplace_log_evidence=fine$laplace_log_evidence,
       diagnostics=diagnostics,coarse=coarse,refined=fine,target=t2,
       status="experimental: finite quadrature, local modes; verify refinement and posterior tails")
}
