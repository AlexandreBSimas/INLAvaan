# Dense reference second-order jet of the LEGACY precision-graph GCP.
# Edges are in the supplied lower-triangular column-major order. No
# covariance-graph substitution, projection, or prior modification.
predictive_gcp_block_jet <- function(theta,p,iLtheta,d0=p:1,
                                      max_bytes=128*1024^2) {
  m<-length(theta)
  stopifnot(length(p)==1L,is.finite(p),p>=2L,p==as.integer(p),
    m>0L,is.numeric(theta),all(is.finite(theta)),length(iLtheta)==m,
    !anyNA(iLtheta),!anyDuplicated(iLtheta),
    length(d0)==p,all(is.finite(d0)),all(d0>0),
    length(max_bytes)==1L,is.finite(max_bytes),max_bytes>0)
  p<-as.integer(p)
  if(8*20*as.double(p)^2*(1+m+as.double(m)^2)>max_bytes)
    stop("Dense GCP reference jet exceeds memory budget")
  stopifnot(all(iLtheta%in%which(lower.tri(matrix(0,p,p)))))
  L<-diag(d0,p);L[iLtheta]<-theta
  D<-array(0,c(p,p,m));E<-array(0,c(p,p,m,m))
  D[iLtheta+(seq_len(m)-1L)*p*p]<-1
  free<-matrix(FALSE,p,p);free[iLtheta]<-TRUE
  # The diagonal d0 is fixed, so the fill-in denominator is constant.
  if(p>2L)for(j in seq.int(2L,p-1L))for(i in seq.int(j+1L,p)) {
    if(free[i,j])next
    k<-seq_len(j-1L)
    L[i,j]<--sum(L[i,k]*L[j,k])/L[j,j]
    for(a in seq_len(m)) {
      D[i,j,a]<--sum(D[i,k,a]*L[j,k]+L[i,k]*D[j,k,a])/L[j,j]
      for(b in seq_len(a)) {
        v<--sum(E[i,k,a,b]*L[j,k]+D[i,k,a]*D[j,k,b]+
                 D[i,k,b]*D[j,k,a]+L[i,k]*E[j,k,a,b])/L[j,j]
        E[i,j,a,b]<-v;E[i,j,b,a]<-v
      }
    }
  }
  V<-solve(tcrossprod(L))
  Q1<-lapply(seq_len(m),function(a)tcrossprod(D[,,a],L)+tcrossprod(L,D[,,a]))
  V1<-lapply(Q1,function(a)-V%*%a%*%V)
  scale<-1/sqrt(outer(diag(V),diag(V)))
  C<-V*scale;C<-(C+t(C))/2;diag(C)<-1
  dlog<-lapply(V1,function(a)diag(a)/diag(V))
  h1<-lapply(dlog,function(a)outer(a,a,"+")/2)
  J<-matrix(0,m,m);H<-array(0,c(m,m,m))
  for(a in seq_len(m)) {
    J[,a]<-(scale*(V1[[a]]-V*h1[[a]]))[iLtheta]
    for(b in seq_len(a)) {
      Q2<-tcrossprod(E[,,a,b],L)+tcrossprod(L,E[,,a,b])+
        tcrossprod(D[,,a],D[,,b])+tcrossprod(D[,,b],D[,,a])
      V2<--V%*%Q2%*%V-V1[[a]]%*%Q1[[b]]%*%V-V1[[b]]%*%Q1[[a]]%*%V
      d2log<-diag(V2)/diag(V)-dlog[[a]]*dlog[[b]]
      h2<-outer(d2log,d2log,"+")/2
      v<-scale*(V2-V1[[a]]*h1[[b]]-V1[[b]]*h1[[a]]+
                 V*(h1[[a]]*h1[[b]]-h2))
      H[,a,b]<-v[iLtheta];H[,b,a]<-H[,a,b]
    }
  }
  ref<-gcp_to_corr(theta,p,iLtheta,d0)
  if(any(!is.finite(c(C,J,H)))||max(abs(C-ref))>1e-10)
    stop("GCP derivative jet value mismatch")
  list(C=C,rho=C[iLtheta],J=J,H=H)
}

predictive_gcp_map_jet <- function(theta,pt,max_bytes=128*1024^2) {
  if(!length(attr(pt,"gcp_blocks")))stop("GCP block required")
  predictive_packed_map_jet(theta,pt,max_bytes,predictive_gcp_block_jet)
}

predictive_lisrel_gcp_derivatives <- function(int,theta,
    plan=predictive_row_plan(int),row_hessian=FALSE,max_bytes=128*1024^2) {
  map<-predictive_gcp_map_jet(theta,int$partable,max_bytes)
  q<-length(theta)
  if(row_hessian&&8*3*nrow(plan$units)*as.double(q)^2>max_bytes)
    stop("Dense row Hessians exceed memory budget")
  a<-predictive_lisrel_x_derivatives(int,map$x,plan,row_hessian,max_bytes)
  out<-predictive_pullback_derivatives(a,map)
  out$coordinates<-"packed legacy GCP unrestricted theta"
  out
}
