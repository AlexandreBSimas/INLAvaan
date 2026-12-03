# v46 extended positive Gaussian-Hermite rule; original v45 rule unchanged.
pred46_rule <- function(order) {
  stopifnot(order>=2L,order==as.integer(order),order<=129L)
  J<-matrix(0,order,order)
  i<-seq_len(order-1L)
  J[cbind(i,i+1L)]<-J[cbind(i+1L,i)]<-sqrt(i)
  x<-sort(eigen(J,symmetric=TRUE,only.values=TRUE)$values)
  # Christoffel weights from orthonormal probabilists' Hermite recurrence:
  # avoid vanishing first eigenvector entries at extreme nodes.
  prev<-rep(0,order);cur<-rep(1,order);ss<-cur^2
  for(k in i) {
    nxt<-(x*cur-sqrt(k-1)*prev)/sqrt(k)
    ss<-ss+nxt^2;prev<-cur;cur<-nxt
  }
  w<-1/ss;w<-w/sum(w)
  stopifnot(all(is.finite(w)),all(w>0))
  Z<-as.matrix(expand.grid(x,x))
  list(z=t(Z),logw=as.numeric(log(outer(w,w))),x=x,w=w)
}
