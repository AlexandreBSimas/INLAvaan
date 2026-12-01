# Observed-data full likelihood under ignorable missingness. Prepare
# masks and positive rules once, then reuse for every parameter evaluation.
# Integration is over observed response coordinates, not imputed outcomes.
binary_prepare_missing <- function(y,q,method=c("auto","factor","rectangle"),
                                   order=31L,rectangle_n=2048L,
                                   max_nodes=100000L) {
  method<-match.arg(method);y<-as.matrix(y)
  if((!is.numeric(y)&&!is.logical(y))||!nrow(y)||!ncol(y)||
     any(!y[!is.na(y)]%in%0:1)) stop("Expected 0/1/NA responses")
  stopifnot(length(q)==1L,is.finite(q),q>=1,q==floor(q))
  mask<-!is.na(y);key<-apply(mask,1L,paste0,collapse="")
  groups<-lapply(split(seq_len(nrow(y)),key),function(i) {
    j<-which(mask[i[1L],])
    if(!length(j))return(NULL)
    list(index=j,compressed=binary_response_patterns(y[i,j,drop=FALSE]),
         rectangle=if(method!="factor")binary_rectangle_rule(length(j),rectangle_n) else NULL)
  })
  groups<-Filter(Negate(is.null),groups)
  list(p=ncol(y),q=as.integer(q),groups=groups,
       factor=if(method!="rectangle"&&length(groups))
         binary_normal_rule(q,order,max_nodes) else NULL,
       method=method,all_missing=sum(rowSums(mask)==0L))
}
binary_missing_likelihood <- function(lambda,Phi,Psi,threshold,prepared) {
  lambda<-as.matrix(lambda);Phi<-as.matrix(Phi);Psi<-as.matrix(Psi)
  p<-prepared$p;q<-prepared$q
  stopifnot(identical(dim(lambda),c(p,q)),identical(dim(Phi),c(q,q)),
    identical(dim(Psi),c(p,p)),length(threshold)==p,
    all(is.finite(lambda)),all(is.finite(Phi)),all(is.finite(Psi)),
    all(is.finite(threshold)),isSymmetric(Phi),isSymmetric(Psi))
  invisible(chol(Phi));invisible(chol(Psi))
  diagonal<-all(Psi[row(Psi)!=col(Psi)]==0)
  method<-prepared$method
  if(method=="auto")method<-if(diagonal)"factor" else "rectangle"
  if(method=="factor"&&!diagonal)stop("Non-diagonal residuals require rectangle integration")
  ll<-0;ga<-matrix(0,p,q);gp<-matrix(0,q,q);gs<-matrix(0,p,p);gt<-numeric(p)
  for(g in prepared$groups) {
    j<-g$index
    a<-binary_cfa_full_likelihood(lambda[j,,drop=FALSE],Phi,Psi[j,j,drop=FALSE],
         threshold[j],g$compressed,
         if(method=="factor")prepared$factor else g$rectangle,method)
    ll<-ll+a$loglik;ga[j,]<-ga[j,,drop=FALSE]+a$grad_lambda
    gp<-gp+a$grad_Phi;gs[j,j]<-gs[j,j,drop=FALSE]+a$grad_Psi
    gt[j]<-gt[j]+a$grad_threshold
  }
  list(loglik=ll,grad_lambda=ga,grad_Phi=gp,grad_Psi=gs,
       grad_threshold=gt,method=method,
       residual_score=if(method=="factor")"diagonal_only" else "symmetric",
       all_missing=prepared$all_missing)
}
