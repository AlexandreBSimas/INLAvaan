# Restricted internal recursive latent binary SEM carrier.
# eta = A eta + e, e ~ N(0,I), A strictly lower triangular.
# y*=Lambda eta+eps, eps~N(0,Psi), diag(Psi)=1, zero means.
# Each factor requires >=3 pure indicators; the first is positive.
# Other loadings (including cross-loadings) and A entries are normal;
# disjoint free residual correlations use tanh(raw), normal prior on raw.
# These are explicit research priors, not a substitution for legacy GCP.
binary_recursive_sem_target <- function(y,loading_mask,path_mask,
     residual_pairs=matrix(integer(),0,2),order=31L,rectangle_n=4096L,
     loading_sd=1.5,threshold_sd=2,path_sd=1,correlation_sd=1,
     max_nodes=100000L,value_only=TRUE,fast_score=TRUE) {
  y<-as.matrix(y);M<-as.matrix(loading_mask);P<-as.matrix(path_mask)
  if(anyNA(M)||anyNA(P)||any(!M%in%c(FALSE,TRUE))||
     any(!P%in%c(FALSE,TRUE)))stop("Masks must be binary")
  M<-M!=0;P<-P!=0;p<-nrow(M);q<-ncol(M)
  stopifnot(p==ncol(y),q>=1L,identical(dim(P),c(q,q)),
    !any(P[!lower.tri(P)]),all(rowSums(M)>=1L))
  pure<-M & (rowSums(M)==1L)
  if(any(colSums(pure)<3L))stop("Require at least three pure indicators per factor")
  marker_items<-apply(pure,2,function(v)which(v)[1L])
  li<-which(M,arr.ind=TRUE);ai<-which(P,arr.ind=TRUE)
  marker<-match(marker_items+p*(seq_len(q)-1L),
                 li[,1]+p*(li[,2]-1L))
  rp<-as.matrix(residual_pairs)
  stopifnot(ncol(rp)==2L,all(is.finite(rp)),all(rp==floor(rp)),
    all(rp>=1L),all(rp<=p),!anyDuplicated(as.integer(rp)))
  nr<-nrow(rp);nl<-nrow(li);na<-nrow(ai);d<-nl+p+na+nr
  il<-seq_len(nl);it<-nl+seq_len(p);ia<-nl+p+seq_len(na)
  ir<-nl+p+na+seq_len(nr)
  scales<-c(loading_sd,threshold_sd,path_sd,correlation_sd)
  stopifnot(length(scales)==4L,all(is.finite(scales)),all(scales>0))
  method<-if(nr)"rectangle" else "factor"
  prepared<-binary_prepare_missing(y,q,method,order,rectangle_n,max_nodes)
  # Prepare complete observed/missing response patterns once. The fast
  # path is only for unit diagonal residuals, as declared by this carrier.
  yp<-y;yp[is.na(yp)]<- -1L;storage.mode(yp)<-"integer"
  key<-apply(yp,1L,paste0,collapse=",");first<-!duplicated(key)
  pat<-yp[first,,drop=FALSE];counts<-as.numeric(tabulate(match(key,key[first]),sum(first)))
  stat<-new.env(parent=emptyenv());stat$calls<-0L;stat$fallbacks<-0L
  stat$score_calls<-0L;stat$score_fallbacks<-0L
  unpack<-function(x) {
    if(length(x)!=d||any(!is.finite(x)))stop("Invalid SEM coordinates")
    a<-x[il];a[marker]<-exp(a[marker])
    if(any(!is.finite(a))||any(a[marker]<=0))stop("Invalid marker")
    L<-matrix(0,p,q);L[li]<-a
    A<-matrix(0,q,q);if(na)A[ai]<-x[ia]
    T<-forwardsolve(diag(q)-A,diag(q));Phi<-tcrossprod(T)
    Psi<-diag(p);rho<-tanh(x[ir])
    if(nr) {
      if(any(abs(rho)>=1))stop("Residual correlation outside numerical support")
      Psi[rp]<-rho;Psi[rp[,2:1,drop=FALSE]]<-rho
    }
    list(lambda=L,loadings=a,A=A,T=T,Phi=Phi,Psi=Psi,
         threshold=x[it],rho=rho)
  }
  prior<-function(x,u) {
    a<-u$loadings
    sum(dnorm(a,0,loading_sd,log=TRUE))+length(marker)*log(2)+
       sum(x[il][marker])+sum(dnorm(x[it],0,threshold_sd,log=TRUE))+
       sum(dnorm(x[ia],0,path_sd,log=TRUE))+sum(dnorm(x[ir],0,correlation_sd,log=TRUE))
  }
  evaluate0<-function(x) {
    u<-unpack(x)
    if(method=="factor") {
      # Direct structural factor representation avoids covariance Cholesky.
      B<-u$lambda%*%u$T
      GB<-matrix(0,p,q);gt<-numeric(p);ll<-0
      vfast<-NULL
      if(isTRUE(fast_score)&&!is.null(prepared$factor)) {
        stat$score_calls<-stat$score_calls+1L
        vfast<-cpp_binary_masked_factor_score(B,u$threshold,pat,counts,
                    prepared$factor$nodes,prepared$factor$weights)
        if(!isTRUE(vfast$ok)) {stat$score_fallbacks<-stat$score_fallbacks+1L;vfast<-NULL}
      }
      if(!is.null(vfast)) {
        ll<-vfast$loglik;GB<-vfast$grad_B;gt<-vfast$grad_threshold
      } else for(g in prepared$groups) {
        j<-g$index
        v<-cpp_binary_factor_likelihood(B[j,,drop=FALSE],u$threshold[j],
          rep(0,length(j)),g$compressed$patterns,as.numeric(g$compressed$counts),
          prepared$factor$nodes,prepared$factor$weights)
        ll<-ll+v$loglik;GB[j,]<-GB[j,,drop=FALSE]+v$grad_B
        gt[j]<-gt[j]+v$grad_threshold
      }
      GL<-GB%*%t(u$T)
      GA<-crossprod(B,GB)%*%t(u$T)
      gr<-numeric()
    } else {
      v<-binary_missing_likelihood(u$lambda,u$Phi,u$Psi,u$threshold,prepared)
      ll<-v$loglik;GL<-v$grad_lambda;gt<-v$grad_threshold
      GA<-2*crossprod(u$T,v$grad_Phi)%*%u$Phi
      gr<-(v$grad_Psi[rp]+v$grad_Psi[rp[,2:1,drop=FALSE]])*(1-u$rho^2)
    }
    a<-u$loadings
    lp<-prior(x,u)
    gl<-GL[li]-a/loading_sd^2;gl[marker]<-gl[marker]*a[marker]+1
    grad<-c(gl,gt-x[it]/threshold_sd^2,GA[ai]-x[ia]/path_sd^2,
            gr-x[ir]/correlation_sd^2)
    list(value=ll+lp,grad=grad,loglik=ll,logprior=lp)
  }
  cache<-new.env(parent=emptyenv());cache$x<-NULL
  evaluate<-function(x) {
    x<-as.numeric(x)
    if(!identical(x,cache$x)) {
      cache$v<-tryCatch(evaluate0(x),error=function(e)
        list(value=-Inf,grad=rep(NA_real_,d),error=conditionMessage(e)))
      cache$x<-x
    }
    cache$v
  }
  log_posterior<-function(x) {
    if(method!="factor"||!isTRUE(value_only))return(evaluate(x)$value)
    x<-as.numeric(x)
    if(identical(x,cache$x))return(cache$v$value)
    stat$calls<-stat$calls+1L
    v<-tryCatch({
      u<-unpack(x)
      if(is.null(prepared$factor)) return(prior(x,u))
      cpp_binary_masked_factor_value(u$lambda%*%u$T,u$threshold,pat,counts,
         prepared$factor$nodes,prepared$factor$weights)+prior(x,u)
    },error=function(e)NA_real_)
    if(!is.finite(v)){stat$fallbacks<-stat$fallbacks+1L;return(evaluate(x)$value)}
    v
  }
  s<-numeric(d);s[il]<-.3;s[il[marker]]<-log(.7)
  prob<-(colSums(y,na.rm=TRUE)+.5)/(colSums(!is.na(y))+1)
  s[it]<- -qnorm(prob)
  names(s)<-c(paste0("loading_",li[,1],"_",li[,2]),
    paste0("threshold_",seq_len(p)),
    if(na)paste0("path_",ai[,1],"_",ai[,2]),
    if(nr)paste0("residual_raw_",rp[,1],"_",rp[,2]))
  list(evaluate=evaluate,unpack=unpack,start=s,
       log_posterior=log_posterior,
       value_diagnostics=function()list(calls=stat$calls,fallbacks=stat$fallbacks),
       score_diagnostics=function()list(calls=stat$score_calls,fallbacks=stat$score_fallbacks),
       log_grad=function(x)evaluate(x)$grad,prepared=prepared,
       names=names(s),marker=marker,method=method,
       status="experimental recursive SEM, pure indicators, unit disturbances")
}
