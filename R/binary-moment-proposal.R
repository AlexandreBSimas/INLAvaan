# Experimental moment-oriented positive proposal, trained only on a pilot.
# For a vector of second-moment integrands, p * ||f|| is a useful
# importance-density design criterion, not a certified optimum for all
# self-normalized estimands. Keep a fixed defensive component.
binary_moment_proposal <- function(z,x,w,defensive,scientific=x,
                                   tail_mass=.35,defensive_mass=.25,
                                   n_tail=2L,df=7) {
  z<-as.matrix(z);x<-as.matrix(x);scientific<-as.matrix(scientific)
  n<-nrow(z);d<-ncol(z)
  stopifnot(n>d+2L,d>=1L,nrow(x)==n,nrow(scientific)==n,
    all(is.finite(z)),all(is.finite(x)),all(is.finite(scientific)),
    length(w)==n,all(is.finite(w)),all(w>=0),sum(w)>0,
    n_tail>=1L,n_tail==floor(n_tail),tail_mass>0,defensive_mass>0,
    tail_mass+defensive_mass<1,df>2,
    length(defensive$center)==d,identical(dim(defensive$cov),c(d,d)))
  R<-chol(defensive$cov)
  w<-w/sum(w)
  W<-sweep(z,2,defensive$center,"-")%*%backsolve(R,diag(d))
  # Whitened proposal moments, with explicit regularization in proposal
  # space; Student scale is (nu-2)/nu times covariance.
  moments<-function(v) {
    v<-v/sum(v);m<-colSums(W*v);D<-sweep(W,2,m,"-")
    C<-crossprod(D*sqrt(v))
    e<-eigen((C+t(C))/2,symmetric=TRUE)
    C<-tcrossprod(sweep(e$vectors,2,sqrt(pmax(e$values,1e-5)),"*"))
    S<-crossprod(R,C%*%R)*(df-2)/df
    list(center=defensive$center+as.numeric(m%*%R),cov=(S+t(S))/2)
  }
  H<-cbind(x,scientific)
  D<-sweep(H,2,colSums(H*w),"-")
  v<-colSums(D*D*w);use<-which(is.finite(v)&v>0)
  if(!length(use)) stop("No nondegenerate pilot estimands")
  F<-sweep(D[,use,drop=FALSE]^2,2,v[use],"/")
  # Compare concentration of weighted second-moment contributions. Choose
  # nonduplicate directions (raw/scientific can coincide exactly).
  U<-F*w
  ess2<-1/colSums(U*U)
  ii<-order(ess2);sel<-integer()
  for(j in ii) {
    if(length(sel)&&any(vapply(sel,function(k)
      max(abs(U[,j]-U[,k]))<1e-12,logical(1)))) next
    sel<-c(sel,j);if(length(sel)>=n_tail)break
  }
  base<-moments(w)
  tails<-lapply(sel,function(j) moments(w*(1+F[,j])))
  p<-binary_t_mixture(do.call(rbind,c(list(defensive$center,base$center),
               lapply(tails,`[[`,"center"))),
      c(list(defensive$cov,base$cov),lapply(tails,`[[`,"cov")),
      c(defensive_mass,1-defensive_mass-tail_mass,
        rep(tail_mass/length(tails),length(tails))),df)
  p$training<-list(selected=use[sel],second_moment_ess=ess2,
                   estimand_index=use,pilot_ess=1/sum(w*w))
  p
}

# Fresh mode-based initialization; no archived posterior samples.
binary_cfa_fresh_proposal <- function(y,factor,order=31L,
                                      refine_order=61L,pilot_n=1024L,
                                      pilot_reps=4L,seed=1L) {
  t0<-proc.time()[3]
  fit<-binary_cfa_fit(y,factor,order,refine_order)
  warp<-binary_cfa_warp(factor);d<-length(fit$mode)
  z0<-warp$forward(fit$mode)
  J<-vapply(seq_len(d),function(j) {
    a<-b<-fit$mode;h<-1e-5*max(1,abs(a[j]))
    a[j]<-a[j]+h;b[j]<-b[j]-h
    (warp$forward(a)-warp$forward(b))/(2*h)
  },numeric(d))
  S<-J%*%fit$Sigma%*%t(J);S<-(S+t(S))/2
  initial<-binary_t_mixture(rbind(z0,z0),list(4*S,S),c(.25,.75))
  mode_seconds<-proc.time()[3]-t0;t1<-proc.time()[3]
  pilot<-binary_joint_rqmc(fit$target$log_posterior,initial,warp,
                             n=pilot_n,reps=pilot_reps,seed=seed)
  z<-t(vapply(seq_len(nrow(pilot$x)),function(i)
    warp$forward(pilot$x[i,]),numeric(d)))
  # Scientific estimands include positive marker loadings and correlations.
  science<-t(vapply(seq_len(nrow(pilot$x)),function(i) {
    a<-fit$target$unpack(pilot$x[i,])
    c(a$loadings,a$threshold,a$Phi[lower.tri(a$Phi)])
  },numeric(d)))
  p<-binary_moment_proposal(z,pilot$x,pilot$w,
         list(center=z0,cov=4*S),science)
  list(fit=fit,warp=warp,pilot=pilot,initial=initial,proposal=p,
       mode_seconds=mode_seconds,pilot_seconds=proc.time()[3]-t1,
       total_seconds=proc.time()[3]-t0)
}
