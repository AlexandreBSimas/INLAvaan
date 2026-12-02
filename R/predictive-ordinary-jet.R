# Exact second-order reference for the ordinary packed parameter map.
# Reproduce pars_to_x, including representative-row equality semantics.
# GCP blocks deliberately refused until their second-order map is audited.
predictive_packed_map_jet <- function(theta,pt,max_bytes=128*1024^2,
                                      gcp_jet=NULL) {
  blocks<-attr(pt,"gcp_blocks")
  if(length(blocks)&&is.null(gcp_jet)) stop("GCP derivative jet not yet supported")
  if(length(blocks)) validate_gcp_equalities(pt)
  if("level"%in%names(pt)) stop("Multilevel parameter jet not yet supported")
  rows<-which(pt$free>0L); rr<-rows[!duplicated(pt$free[rows])]
  q<-length(rr);n<-length(pt$free)
  stopifnot(q>0L,length(theta)==q,is.numeric(theta),all(is.finite(theta)),
    identical(as.integer(pt$free[rr]),seq_len(q)),
    length(max_bytes)==1L,is.finite(max_bytes),max_bytes>0)
  if(8*4*as.double(n)*(1+q+as.double(q)^2)>max_bytes)
    stop("Dense ordinary reference jet exceeds memory budget")
  ix<-integer(n);ix[rows]<-pt$free[rows]
  v<-pt$parstart;v[rows]<-theta[ix[rows]]
  a<-lapply(seq_len(n),function(r) {
    j<-ix[r];g<-numeric(q);H<-matrix(0,q,q)
    y<-pt$ginv[[r]](v[r])
    if(j>0L) {
      g[j]<-pt$ginv_prime[[r]](v[r])
      H[j,j]<-pt$ginv_prime2[[r]](v[r])
    }
    list(v=y,g=g,H=H)
  })
  if(length(blocks)) {
    used<-integer()
    for(blk in blocks) {
      r<-blk$pt_cor_idx; ids<-ix[r]
      if(anyNA(ids)||any(ids<=0L)||anyDuplicated(ids)||any(ids%in%used))
        stop("Invalid GCP block coordinate map")
      used<-c(used,ids)
      lo<-pmax(match(pt$lhs[r],blk$var_names),match(pt$rhs[r],blk$var_names))
      hi<-pmin(match(pt$lhs[r],blk$var_names),match(pt$rhs[r],blk$var_names))
      if(anyNA(c(lo,hi))||!identical(as.integer(lo+(hi-1L)*blk$p),
                                     as.integer(blk$iLtheta)))
        stop("GCP edge ordering mismatch")
      z<-gcp_jet(v[r],blk$p,blk$iLtheta,blk$d0,max_bytes)
      for(k in seq_along(r)) {
        g<-numeric(q);H<-matrix(0,q,q)
        g[ids]<-z$J[k,]
        H[ids,ids]<-matrix(z$H[k,,],length(ids),length(ids))
        a[[r[k]]]<-list(v=z$rho[k],g=g,H=H)
      }
    }
  }
  prodjet<-function(a,b)list(v=a$v*b$v,g=a$g*b$v+b$g*a$v,
    H=a$H*b$v+b$H*a$v+tcrossprod(a$g,b$g)+tcrossprod(b$g,a$g))
  sqrtjet<-function(a) {
    if(length(a$v)!=1L||!is.finite(a$v)||a$v<=0)
      stop("Positive associated variance required")
    s<-sqrt(a$v)
    list(v=s,g=a$g/(2*s),H=a$H/(2*s)-tcrossprod(a$g)/(4*s^3))
  }
  # Use the unscaled row values for associated variances. No averaging
  # over tied outputs: the actual map keeps the first scientific row.
  for(r in rows[grepl("cov",pt$mat[rows])]) {
    locate<-function(z) {
      j<-which(pt$lhs==z & pt$rhs==z & pt$op=="~~" & pt$group==pt$group[r])
      if(length(j)!=1L)stop("Ambiguous associated variance")
      j
    }
    a[[r]]<-prodjet(prodjet(a[[r]],sqrtjet(a[[locate(pt$lhs[r])]])),
                    sqrtjet(a[[locate(pt$rhs[r])]]))
  }
  x<-vapply(a[rr],function(z)z$v,numeric(1))
  J<-do.call(rbind,lapply(a[rr],function(z)z$g))
  H<-array(0,c(q,q,q))
  for(k in seq_len(q))H[k,,]<-a[[rr[k]]]$H
  ref<-as.numeric(pars_to_x(theta,pt,compute_jac=FALSE))
  if(any(!is.finite(c(x,J,H,ref)))||length(ref)!=q||
     max(abs(x-ref)/(1+abs(ref)))>1e-10)
    stop("Reference map does not match pars_to_x")
  list(x=x,J=J,H=H)
}

predictive_ordinary_map_jet <- function(theta,pt,max_bytes=128*1024^2) {
  predictive_packed_map_jet(theta,pt,max_bytes)
}

# Given an exact x-coordinate likelihood jet, apply the complete chain
# rule. H is indexed by output coordinate, then two input coordinates.
predictive_pullback_derivatives <- function(a,map) {
  J<-map$J;q<-ncol(J);m<-nrow(J)
  stopifnot(is.matrix(J),q>0L,m>0L,
    identical(dim(map$H),c(m,q,q)),ncol(a$score)==m,
    identical(dim(a$hessian_sum),c(m,m)),
    length(a$score_sum)==m)
  pull<-function(H,s) {
    z<-crossprod(J,H%*%J)
    for(k in seq_len(m))z<-z+s[k]*matrix(map$H[k,,],q,q)
    z
  }
  out<-a
  out$score<-a$score%*%J
  out$score_sum<-as.numeric(crossprod(J,a$score_sum))
  out$hessian_sum<-pull(a$hessian_sum,a$score_sum)
  if(!is.null(a$group_hessian)) {
    start<-0L
    out$group_hessian<-lapply(a$group_hessian,function(H) {
      n<-dim(H)[1L];stopifnot(identical(dim(H),c(n,m,m)))
      z<-array(0,c(n,q,q))
      for(i in seq_len(n)) z[i,,]<-pull(matrix(H[i,,],m,m),a$score[start+i,])
      start<<-start+n
      z
    })
    stopifnot(start==nrow(a$score))
  }
  if(any(!is.finite(c(out$score,out$score_sum,out$hessian_sum)))||
     any(vapply(out$group_hessian,function(z)any(!is.finite(z)),logical(1))))
    stop("Nonfinite coordinate pullback")
  out$coordinates<-"packed ordinary unrestricted theta"
  out
}

predictive_lisrel_ordinary_derivatives <- function(int,theta,
    plan=predictive_row_plan(int),row_hessian=FALSE,max_bytes=128*1024^2) {
  map<-predictive_ordinary_map_jet(theta,int$partable,max_bytes)
  q<-length(theta)
  if(row_hessian&&8*3*nrow(plan$units)*as.double(q)^2>max_bytes)
    stop("Dense row Hessians exceed memory budget")
  a<-predictive_lisrel_x_derivatives(int,map$x,plan,row_hessian,max_bytes)
  predictive_pullback_derivatives(a,map)
}
