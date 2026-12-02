# Differentiate the *actual* packed scientific parameter map. In a
# ceq.simple model, each shared lavaan free index receives the value of
# its first free row, not the average of row-specific transformed values.
# The corresponding scientific likelihood score already sums over all
# occurrences. Thus only the representative output row's derivative is
# used, with every input derivative accumulated in the packed space.
packed_parameter_map <- function(pt,K) {
  rows<-which(pt$free>0L)
  first<-which(!duplicated(pt$free[rows]))
  ids<-pt$free[rows[first]]
  expand<-match(pt$free[rows],ids)
  if(!identical(as.integer(ids),seq_along(ids)))
    stop("Noncanonical lavaan packed free-index ordering")
  if(nrow(K)!=length(rows)||ncol(K)!=length(first)||
      any(K[cbind(seq_along(rows),expand)]!=1)||
      any(rowSums(abs(K))!=1))
    stop("Equality expansion does not match lavaan free-row indexing")
  list(rows=rows,first=first,expand=expand,ids=ids)
}

packed_likelihood_pullback <- function(theta,pt,x,gradient,map) {
  m<-length(map$first)
  stopifnot(length(theta)==m,length(gradient)==m,length(x)==m)
  rr<-map$rows[map$first]
  scales<-attr(x,"sd1sd2")
  stopifnot(length(scales)==length(map$rows))
  scales<-scales[map$first]
  diagonal<-mapply(function(f,v)f(v),pt$ginv_prime[rr],theta)
  blocks<-attr(x,"gcp_blocks")
  ids<-unique(unlist(lapply(blocks,function(b)pt$free[b$pt_cor_idx])))
  diagonal[ids]<-0
  g<-as.numeric(gradient*diagonal*scales)
  J<-attr(x,"jcb_mat")
  if(!is.null(J)&&nrow(J)) {
    # J stores (input free-row index, output free-row index, derivative).
    # Discard nonrepresentative output rows, not their input derivatives.
    out<-match(J[,2L],map$first)
    use<-which(!is.na(out))
    for(h in use) {
      i<-map$expand[J[h,1L]]
      g[i]<-g[i]+J[h,3L]*gradient[out[h]]
    }
  }
  if(length(blocks)) for(b in seq_along(blocks)) {
    f<-pt$free[blocks[[b]]$pt_cor_idx]
    G<-attr(x,"gcp_jacs")[[as.character(b)]]
    g[f]<-g[f]+as.numeric(crossprod(G,scales[f]*gradient[f]))
  }
  g
}

# A GCP parameter shared by two scientific rows cannot be interpreted
# as a simple equality of correlations/covariances by merely duplicating
# its unrestricted coordinate. The block log-Jacobian also changes.
# Fail explicitly until a constrained GCP chart and measure are available.
validate_gcp_equalities <- function(pt) {
  blocks<-attr(pt,"gcp_blocks")
  if(!length(blocks))return(invisible(TRUE))
  ids<-pt$free[unlist(lapply(blocks,function(b)b$pt_cor_idx))]
  tied<-pt$free[pt$free>0L & duplicated(pt$free)]
  if(any(ids %in% tied))
    stop("Equality constraints on GCP correlation/covariance coordinates require a constrained GCP parameterization; use use_gcp = FALSE or remove the constraint.",call.=FALSE)
  invisible(TRUE)
}
