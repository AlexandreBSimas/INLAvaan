# Invert the legacy precision GCP on a feasible scientific correlation
# matrix. Free edge entries are held fixed. Only unspecified entries
# are optimized, so the scientific model and its prior do not change.
# A nonconverged inverse is an error, never an extra rejection event.
gcp_complete_inverse <- function(C,iLtheta,d0=nrow(C):1,
                                  tol=1e-10,max_iter=100L) {
  C<-as.matrix(C);p<-nrow(C)
  stopifnot(p>=2L,ncol(C)==p,all(is.finite(C)),
    isSymmetric(C,tol=1e-12),max(abs(diag(C)-1))<1e-12,
    length(d0)==p,all(is.finite(d0)&d0>0),
    !anyDuplicated(iLtheta),all(iLtheta%in%which(lower.tri(C))))
  R<-chol(C)
  edges<-C[iLtheta]
  missing<-setdiff(which(lower.tri(C)),iLtheta)
  a<-((missing-1L)%%p)+1L;b<-((missing-1L)%/%p)+1L
  # The one missing-edge case has a closed-form Schur complement.
  if(length(missing)==1L) {
    k<-setdiff(seq_len(p),c(a,b))
    C[a,b]<-C[b,a]<-if(length(k))
      sum(C[a,k]*solve(C[k,k,drop=FALSE],C[k,b])) else 0
    R<-chol(C)
  }
  niter<-0L
  if(length(missing)>1L) {
    for(it in seq_len(max_iter)) {
      Q<-chol2inv(R)
      resid<-max(abs(Q[missing])/(sqrt(diag(Q)[a])*sqrt(diag(Q)[b])))
      if(resid<=tol)break
      # Negative Hessian of log det in symmetric missing entries.
      H<-2*(Q[a,a,drop=FALSE]*Q[b,b,drop=FALSE]+
              Q[a,b,drop=FALSE]*Q[b,a,drop=FALSE])
      H<-(H+t(H))/2
      gr<-2*Q[missing]
      F<-chol(H)
      step<-as.numeric(backsolve(F,forwardsolve(t(F),gr)))
      gain<-sum(step*gr)
      if(!is.finite(gain)||gain<=0)stop("Unresolved GCP completion Newton direction")
      val<-2*sum(log(diag(R)));ok<-FALSE
      for(j in 0:40) {
        scale<-2^-j;B<-C
        B[missing]<-C[missing]+scale*step
        B[cbind(b,a)]<-B[missing]
        Rnew<-tryCatch(chol(B),error=function(e)NULL)
        if(!is.null(Rnew)) {
          v<-2*sum(log(diag(Rnew)))
          if(v>=val+1e-4*scale*gain-64*.Machine$double.eps*(1+abs(val))) {
            C<-B;R<-Rnew;ok<-TRUE;break
          }
        }
      }
      if(!ok)stop("GCP completion line search failed")
      niter<-it
    }
  }
  Q<-chol2inv(R)
  resid<-if(length(missing))max(abs(Q[missing])/(sqrt(diag(Q)[a])*sqrt(diag(Q)[b]))) else 0
  if(!is.finite(resid)||resid>tol)stop("GCP completion did not converge")
  L<-t(chol(Q));L<-sweep(L,1,d0/diag(L),"*")
  theta<-L[iLtheta]
  forward<-gcp_to_corr(theta,p,iLtheta,d0)
  gap<-max(c(0,abs(forward[iLtheta]-edges)))
  if(!is.finite(gap)||gap>1e-8)stop("GCP edge inverse roundtrip failed")
  list(theta=theta,C=C,residual=resid,edge_gap=gap,iterations=niter)
}

# Compile scientific principal submatrix specifications for GCP blocks.
# The admissible installed covariance provides a feasible completion
# start even when nonedge scientific covariances are fixed to nonzero.
gcp_scientific_specs <- function(pt) {
  lapply(attr(pt,"gcp_blocks"),function(b) {
    ii<-which(pt$group==b$group&pt$op=="~~"&
      startsWith(pt$mat,paste0(b$block,"_"))&
      pt$lhs%in%b$var_names&pt$rhs%in%b$var_names)
    a<-match(pt$lhs[ii],b$var_names);c<-match(pt$rhs[ii],b$var_names)
    if(!setequal(a[a==c],seq_len(b$p)))stop("Missing GCP variance row")
    fixed<-which(pt$free[ii]==0L);A<-matrix(0,b$p,b$p)
    if(length(fixed))for(k in fixed) {
      j<-ii[k]
      A[a[k],c[k]]<-A[c[k],a[k]]<-pt$ginv[[j]](pt$parstart[j])
    }
    free<-which(pt$free[ii]>0L)
    list(block=b,A=A,idx=pt$free[ii[free]],a=a[free],c=c[free],
         edge_id=pt$free[b$pt_cor_idx])
  })
}

# Exact IID rejection for the specified scientific-covariance-restricted
# prior, within the prior_support_plan scope. Numerical inversion is
# checked independently by a forward map. This is not the normalization
# of additional model/data-dependent support restrictions.
scientific_prior_draws <- function(pt,lavmodel,n,plan=prior_support_plan(pt,lavmodel),
                                   max_batches=100L) {
  stopifnot(length(n)==1L,is.finite(n),n>=1L,n==floor(n),
            max_batches>=1L)
  cache<-prepare_priors_for_optim(pt);m<-length(cache$free_id)
  meta<-native_covariance_meta(pt,cache$idx_in_pt)
  tr<-cache$trans_type
  xx<-list();retained<-proposed<-rejected<-0L
  tm<-proc.time()[["elapsed"]]
  for(i in seq_len(max_batches)) {
    # Fixed-size batches. Retain accepted proposals in original order.
    k<-max(32L,n-retained)
    U<-matrix(runif(k*plan$d),k,plan$d)
    X<-plan$transform(U)
    if(any(!is.finite(X)))stop("Unresolved prior quantile")
    ok<-plan$check(X)
    stopifnot(length(ok)==k,!anyNA(ok))
    proposed<-proposed+k;rejected<-rejected+sum(!ok)
    j<-head(which(ok),n-retained)
    if(length(j)){xx[[i]]<-X[j,,drop=FALSE];retained<-retained+length(j)}
    if(retained==n)break
  }
  if(retained<n)stop("Scientific prior rejection budget exhausted: ",retained,"/",n)
  X<-do.call(rbind,xx)
  # Other independent coordinates integrate out of scientific covariance
  # support, so sample only after accepting the relevant coordinates.
  for(j in which(tr==0L)) {
    u<-runif(n);a<-cache$p1[j];b<-cache$p2[j]
    X[,j]<-switch(as.character(cache$prior_type[j]),
      "1"=qnorm(u,a,b),"2"=qgamma(u,a,rate=b),"3"=2*qbeta(u,a,b)-1,
      stop("Unsupported independent prior"))
  }
  theta<-X
  iv<-which(tr==1L)
  if(length(iv)) {
    if(any(X[,iv,drop=FALSE]<=0))stop("Unresolved nonpositive prior variance")
    theta[,iv]<-log(X[,iv,drop=FALSE])
  }
  for(j in which(tr==2L)) {
    a<-meta$a[j];b<-meta$b[j]
    sd<-meta$scale[j]*(if(a>0L)sqrt(X[,a]) else 1)*
                       (if(b>0L)sqrt(X[,b]) else 1)
    rho<-X[,j]/sd
    if(any(!is.finite(rho)|abs(rho)>=1))stop("Unresolved ordinary prior boundary")
    theta[,j]<-atanh(rho)
  }
  specs<-gcp_scientific_specs(pt)
  residual<-edge_gap<-0;iterations<-0L
  for(s in specs)for(i in seq_len(n)) {
    A<-s$A
    A[cbind(s$a,s$c)]<-X[i,s$idx]
    A[cbind(s$c,s$a)]<-X[i,s$idx]
    if(any(diag(A)<=0))stop("GCP prior inversion requires positive incident variances")
    a<-gcp_complete_inverse(cov2cor(A),s$block$iLtheta,s$block$d0)
    theta[i,s$edge_id]<-a$theta
    residual<-max(residual,a$residual);edge_gap<-max(edge_gap,a$edge_gap)
    iterations<-max(iterations,a$iterations)
  }
  if(any(!is.finite(theta))||any(!is.finite(X)))stop("Nonfinite prior draw")
  # Verify every accepted sample, including representative covariance
  # scaling and ties. Never discard a numerical inversion failure.
  mapped<-t(vapply(seq_len(n),function(i)
       as.numeric(pars_to_x(theta[i,],pt,compute_jac=FALSE)),numeric(m)))
  if(m==1L)mapped<-matrix(mapped,ncol=1L)
  gap<-max(abs(mapped-X)/(1+abs(X)))
  if(!is.finite(gap)||gap>1e-8||!all(plan$check(mapped)))
    stop("Scientific prior roundtrip or support check failed")
  list(theta_samp=theta,x_samp=X,
    support=list(law="specified prior conditional on scientific covariance support",
        proposed=proposed,rejected=rejected,rejection_fraction=rejected/proposed,
        retained=n,roundtrip_gap=gap,completion_residual=residual,
        edge_gap=edge_gap,max_completion_iterations=iterations,
        elapsed=proc.time()[["elapsed"]]-tm))
}
