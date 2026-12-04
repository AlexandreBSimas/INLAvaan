# v58: full Gaussian covariance variational research tier in warped
# coordinates. Fixed, positive, moment-balanced antithetic Sobol rules
# approximate the ELBO. Independent audit rule; no reference training.
bin58_rule <- function(d,n,seed) {
  stopifnot(n>=2*d+2,n%%2==0,log2(n)==floor(log2(n)))
  U<-qrng::sobol(n/2L,d,randomize="digital.shift",seed=seed)
  U[U<=0]<-.Machine$double.eps/2;U[U>=1]<-1-.Machine$double.eps/2
  E<-qnorm(U);E<-rbind(E,-E)
  R<-chol(crossprod(E)/n)
  E<-t(forwardsolve(t(R),t(E)))
  stopifnot(max(abs(colMeans(E)))<1e-12,max(abs(crossprod(E)/n-diag(d)))<1e-12)
  E
}
bin58_objective <- function(evaluate,base,B,E) {
  d<-length(base);n<-nrow(E);idx<-lower.tri(matrix(0,d,d),diag=TRUE)
  stopifnot(identical(dim(B),c(d,d)),all(diag(B)>0))
  unpack<-function(p) {
    stopifnot(length(p)==d+sum(idx),all(is.finite(p)))
    m<-p[seq_len(d)];L<-matrix(0,d,d);L[idx]<-p[-seq_len(d)]
    diag(L)<-exp(diag(L))
    if(any(!is.finite(L))||any(diag(L)<=0))stop("Invalid variational factor")
    list(m=m,L=L)
  }
  calls<-0L;batches<-0L
  at<-function(p) {
    a<-unpack(p);batches<<-batches+1L
    U<-sweep(E%*%t(a$L),2,a$m,"+")
    Z<-sweep(U%*%t(B),2,base,"+")
    V<-t(vapply(seq_len(n),function(i) {
      calls<<-calls+1L;r<-evaluate(Z[i,])
      if(!is.finite(r$value)||any(!is.finite(r$grad)))stop("Invalid variational node")
      c(r$value,r$grad)
    },numeric(d+1L)))
    G<-V[,-1,drop=FALSE]%*%B
    dL<-crossprod(G,E)/n
    diag(dL)<-diag(dL)*diag(a$L)+1
    value<-mean(V[,1])+sum(log(diag(a$L)))+sum(log(diag(B)))+
      d*(1+log(2*pi))/2
    score<-c(colMeans(G),dL[idx])
    stopifnot(is.finite(value),all(is.finite(score)))
    list(value=value,grad=score)
  }
  list(at=at,unpack=unpack,counts=function()c(calls=calls,batches=batches),
    start=rep(0,d+sum(idx)))
}
# Explicit budget on objective batches, including failed trials. BFGS
# ascent with Armijo safeguard. Keep best accepted iterate; no claiming
# convergence on budget exhaustion. Coordinates are pilot-whitened.
bin58_opt <- function(obj,max_batches=30L,maxit=20L,tol=1e-3) {
  p<-obj$start;a<-obj$at(p);H<-diag(length(p));history<-list()
  invalid<-0L;status<-"BUDGET";iterations<-0L
  for(it in 0:maxit) {
    st<-max(abs(a$grad))
    history[[length(history)+1L]]<-data.frame(iter=it,elbo=a$value,
      stationarity=st,batches=unname(obj$counts()["batches"]),
      calls=unname(obj$counts()["calls"]))
    if(st<tol){status<-"STATIONARY";break}
    if(it==maxit||obj$counts()["batches"]>=max_batches)break
    s<-as.numeric(H%*%a$grad);slope<-sum(s*a$grad)
    if(!is.finite(slope)||slope<=0){H<-diag(length(p));s<-a$grad;slope<-sum(s*s)}
    ok<-FALSE
    for(k in 0:12) {
      if(obj$counts()["batches"]>=max_batches)break
      pn<-p+2^(-k)*s
      b<-tryCatch(obj$at(pn),error=function(e)NULL)
      if(is.null(b)){invalid<-invalid+1L;next}
      if(b$value>=a$value+1e-4*2^(-k)*slope) {ok<-TRUE;break}
    }
    if(!ok){status<-if(obj$counts()["batches"]>=max_batches)"BUDGET" else "LINE_SEARCH";break}
    dx<-pn-p;dy<-a$grad-b$grad;ys<-sum(dy*dx)
    if(is.finite(ys)&&ys>1e-10*sqrt(sum(dx*dx)*sum(dy*dy))) {
      Hy<-as.numeric(H%*%dy)
      H<-H+(1+sum(dy*Hy)/ys)*tcrossprod(dx)/ys-
        (tcrossprod(dx,Hy)+tcrossprod(Hy,dx))/ys
      H<-(H+t(H))/2
    } else H<-diag(length(p))
    p<-pn;a<-b;iterations<-it+1L
  }
  list(p=p,parameters=obj$unpack(p),value=a$value,grad=a$grad,
    history=do.call(rbind,history),counts=obj$counts(),invalid=invalid,
    status=status,iterations=iterations)
}
bin58_fd <- function(obj,p,ids=seq_along(p),h=1e-5) {
  a<-obj$at(p)$grad
  b<-vapply(ids,function(j) {
    u<-v<-p;u[j]<-u[j]+h;v[j]<-v[j]-h
    (obj$at(u)$value-obj$at(v)$value)/(2*h)
  },numeric(1))
  max(abs(a[ids]-b)/(1+abs(b)))
}
bin58_init <- function(pilot,warp) {
  X<-as.matrix(pilot$x);w<-as.numeric(pilot$w)
  stopifnot(nrow(X)==length(w),all(is.finite(X)),all(is.finite(w)),all(w>=0),sum(w)>0)
  w<-w/sum(w)
  Z<-t(vapply(seq_len(nrow(X)),function(i)warp$forward(X[i,]),numeric(ncol(X))))
  m<-colSums(Z*w);D<-sweep(Z,2,m,"-");S<-crossprod(D*sqrt(w))
  list(base=m,B=t(chol(S)),ess=1/sum(w*w))
}
bin58_draw <- function(init,par,warp,n=32768L,seed=58003L) {
  d<-length(init$base);U<-qrng::sobol(n,d,randomize="digital.shift",seed=seed)
  U[U<=0]<-.Machine$double.eps/2;U[U>=1]<-1-.Machine$double.eps/2
  A<-sweep(qnorm(U)%*%t(par$L),2,par$m,"+")
  Z<-sweep(A%*%t(init$B),2,init$base,"+")
  X<-t(vapply(seq_len(n),function(i)warp$inverse(Z[i,]),numeric(d)))
  stopifnot(all(is.finite(X)))
  list(x=X,w=rep(1/n,n))
}
