# Exact structured packed map, storing a local support for each output.
# Ordinary covariance outputs depend on their correlation and the two
# associated variance coordinates; GCP edges also depend on their block.
# No global q-by-q-by-q coordinate tensor. The legacy GCP block oracle
# is still dense WITHIN its block. All scientific semantics are unchanged.
predictive_structured_map_jet <- function(theta,pt,max_bytes=128*1024^2) {
  blocks<-attr(pt,"gcp_blocks")
  if(length(blocks))validate_gcp_equalities(pt)
  if("level"%in%names(pt))stop("Multilevel parameter jet not yet supported")
  rows<-which(pt$free>0L);rr<-rows[!duplicated(pt$free[rows])]
  q<-length(rr);n<-length(pt$free)
  stopifnot(q>0L,length(theta)==q,is.numeric(theta),all(is.finite(theta)),
    identical(as.integer(pt$free[rr]),seq_len(q)),length(max_bytes)==1L,
    is.finite(max_bytes),max_bytes>0)
  ix<-integer(n);ix[rows]<-pt$free[rows]
  v<-pt$parstart;v[rows]<-theta[ix[rows]]
  support<-lapply(ix,function(i)if(i>0L)i else integer())
  used<-integer()
  for(blk in blocks) {
    r<-blk$pt_cor_idx;ids<-ix[r]
    if(anyNA(ids)||any(ids<=0L)||anyDuplicated(ids)||any(ids%in%used))
      stop("Invalid GCP block coordinate map")
    used<-c(used,ids)
    lo<-pmax(match(pt$lhs[r],blk$var_names),match(pt$rhs[r],blk$var_names))
    hi<-pmin(match(pt$lhs[r],blk$var_names),match(pt$rhs[r],blk$var_names))
    if(anyNA(c(lo,hi))||!identical(as.integer(lo+(hi-1L)*blk$p),
                                    as.integer(blk$iLtheta)))
      stop("GCP edge ordering mismatch")
    for(k in r)support[[k]]<-ids
  }
  covrows<-rows[grepl("cov",pt$mat[rows])]
  vars<-vector("list",length(covrows))
  for(i in seq_along(covrows)) {
    r<-covrows[i]
    locate<-function(z) {
      j<-which(pt$lhs==z & pt$rhs==z & pt$op=="~~" & pt$group==pt$group[r])
      if(length(j)!=1L)stop("Ambiguous associated variance")
      j
    }
    k<-c(locate(pt$lhs[r]),locate(pt$rhs[r]))
    vars[[i]]<-k
    support[[r]]<-sort(unique(c(support[[r]],unlist(support[k]))))
  }
  # Numerical payload screen, not a total RSS or R object overhead bound.
  # Include local output derivatives, transient local copies, and a
  # separate existing memory guard for the dense GCP block provider.
  size<-as.double(lengths(support))
  bytes<-8*4*sum(1+2*size+size^2)
  if(!is.finite(bytes)||bytes>max_bytes)stop("Structured coordinate jet exceeds memory budget")
  make<-function(v,ids=integer(),g=numeric(),H=matrix(0,0,0)) {
    stopifnot(length(v)==1L,length(g)==length(ids),
      identical(dim(H),rep(length(ids),2L)),all(is.finite(c(v,g,H))))
    list(v=v,ids=as.integer(ids),g=as.numeric(g),H=H)
  }
  # Fixed rows that are not associated variances are not inputs to
  # the packed map (e.g. defined parameters with unused NA starts).
  needed<-sort(unique(c(rows,unlist(vars,use.names=FALSE))))
  a<-vector("list",n)
  for(r in needed) {
    j<-ix[r];y<-pt$ginv[[r]](v[r])
    a[[r]]<-if(j==0L)make(y) else
      make(y,j,pt$ginv_prime[[r]](v[r]),matrix(pt$ginv_prime2[[r]](v[r]),1,1))
  }
  for(blk in blocks) {
    r<-blk$pt_cor_idx;ids<-ix[r]
    z<-predictive_gcp_block_jet(v[r],blk$p,blk$iLtheta,blk$d0,max_bytes)
    for(k in seq_along(r))a[[r[k]]]<-make(z$rho[k],ids,z$J[k,],
      matrix(z$H[k,,],length(ids),length(ids)))
  }
  expand<-function(a,ids) {
    j<-match(a$ids,ids);g<-numeric(length(ids));H<-matrix(0,length(ids),length(ids))
    if(length(j)){g[j]<-a$g;H[j,j]<-a$H}
    list(g=g,H=H)
  }
  prodjet<-function(a,b) {
    ids<-sort(unique(c(a$ids,b$ids)))
    if(!length(ids))return(make(a$v*b$v))
    u<-expand(a,ids);w<-expand(b,ids)
    make(a$v*b$v,ids,u$g*b$v+w$g*a$v,
      u$H*b$v+w$H*a$v+tcrossprod(u$g,w$g)+tcrossprod(w$g,u$g))
  }
  sqrtjet<-function(a) {
    if(!is.finite(a$v)||a$v<=0)stop("Positive associated variance required")
    s<-sqrt(a$v)
    if(!length(a$ids))return(make(s))
    make(s,a$ids,a$g/(2*s),a$H/(2*s)-tcrossprod(a$g)/(4*s^3))
  }
  for(i in seq_along(covrows)) {
    r<-covrows[i];k<-vars[[i]]
    a[[r]]<-prodjet(prodjet(a[[r]],sqrtjet(a[[k[1]]])),sqrtjet(a[[k[2]]]))
  }
  a<-a[rr];x<-vapply(a,function(z)z$v,numeric(1))
  ref<-as.numeric(pars_to_x(theta,pt,compute_jac=FALSE))
  if(length(ref)!=q||any(!is.finite(ref))||max(abs(x-ref)/(1+abs(ref)))>1e-10)
    stop("Structured map does not match pars_to_x")
  s<-as.double(lengths(lapply(a,function(z)z$ids)))
  list(x=x,rows=a,q=q,derivative_entries=sum(s+s^2),dense_entries=as.double(q)^2+as.double(q)^3)
}

# Pull back through the compact per-output supports. J is materialized
# only on the union of the selected supports; H_k is never expanded
# into a global matrix. Scatter the exact result into the existing
# global output contract (optional row Hessians are still dense).
predictive_structured_pullback <- function(a,map,ids,max_bytes=128*1024^2) {
  q<-map$q;m<-length(ids);r<-nrow(a$score)
  stopifnot(m>0L,!anyNA(ids),!anyDuplicated(ids),all(ids%in%seq_len(q)),
    ncol(a$score)==m,length(a$score_sum)==m,identical(dim(a$hessian_sum),c(m,m)))
  local<-map$rows[ids];u<-sort(unique(unlist(lapply(local,function(z)z$ids))))
  w<-length(u)
  if(!w)stop("Empty coordinate support")
  j<-lapply(local,function(z)match(z$ids,u))
  bytes<-8*(as.double(m)*w+3*as.double(w)^2+
     as.double(r)*q+as.double(q)^2+
     if(!is.null(a$group_hessian))as.double(r)*q^2 else 0)
  if(!is.finite(bytes)||bytes>max_bytes)stop("Structured pullback exceeds memory budget")
  J<-matrix(0,m,w)
  for(k in seq_len(m))if(length(j[[k]]))J[k,j[[k]]]<-local[[k]]$g
  pull<-function(H,s) {
    z<-crossprod(J,H%*%J)
    for(k in seq_len(m)) {
      i<-j[[k]]
      if(length(i))z[i,i]<-z[i,i,drop=FALSE]+s[k]*local[[k]]$H
    }
    z
  }
  out<-a
  out$score<-matrix(0,r,q);out$score[,u]<-a$score%*%J
  out$score_sum<-numeric(q);out$score_sum[u]<-as.numeric(crossprod(J,a$score_sum))
  out$hessian_sum<-matrix(0,q,q);out$hessian_sum[u,u]<-pull(a$hessian_sum,a$score_sum)
  if(!is.null(a$group_hessian)) {
    start<-0L
    out$group_hessian<-lapply(a$group_hessian,function(H) {
      n<-dim(H)[1L];stopifnot(identical(dim(H),c(n,m,m)))
      z<-array(0,c(n,q,q))
      for(i in seq_len(n))z[i,u,u]<-pull(matrix(H[i,,],m,m),a$score[start+i,])
      start<<-start+n
      z
    })
    stopifnot(start==r)
  }
  if(any(!is.finite(c(out$score,out$score_sum,out$hessian_sum)))||
     any(vapply(out$group_hessian,function(z)any(!is.finite(z)),logical(1))))
    stop("Nonfinite structured coordinate pullback")
  out$coordinates<-"packed structured unrestricted theta"
  out
}

predictive_fitted_structured <- function(int,theta,
    plan=predictive_row_plan(int),row_hessian=FALSE,max_bytes=128*1024^2) {
  predictive_fitted_native_reference(int,theta,plan,row_hessian,max_bytes,
    moment_jet=predictive_native_lisrel_jet_cpp,
    map_provider=predictive_structured_map_jet,
    pullback_provider=predictive_structured_pullback)
}
