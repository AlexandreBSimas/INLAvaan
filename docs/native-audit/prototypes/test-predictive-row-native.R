# Run with the accepted R reference and sourceCpp prototype in the same
# environment. Do not replace the independent R reference.
native_fixture <- function(n,p,q,missing=FALSE) {
  set.seed(38001L+n+p+q)
  Y<-matrix(rnorm(n*p),n,p);R<-matrix(rnorm(p*p),p,p)/sqrt(p)
  Sigma<-tcrossprod(R)+diag(p)
  dmu<-matrix(rnorm(p*q)/3,p,q)
  dSigma<-array(0,c(p,p,q));ddmu<-array(0,c(p,q,q))
  ddSigma<-array(0,c(p,p,q,q))
  sym<-function() {a<-matrix(rnorm(p*p)/5,p,p);(a+t(a))/2}
  for(i in seq_len(q)) {
    dSigma[,,i]<-sym()
    for(j in seq_len(i)) {
      ddSigma[,,i,j]<-ddSigma[,,j,i]<-sym()
      ddmu[,i,j]<-ddmu[,j,i]<-rnorm(p)/5
    }
  }
  if(missing) {
    Y[seq(1,n,by=3),1]<-NA_real_
    Y[seq(2,n,by=5),p]<-NA_real_
    Y[n,]<-NA_real_
  }
  obs<-!is.na(Y)
  patterns<-lapply(split(seq_len(n),apply(obs,1,paste0,collapse="")),
    function(i)list(rows=as.integer(i),cols=as.integer(which(obs[i[1L],]))))
  list(Y=Y,mu=rnorm(p)/4,Sigma=Sigma,dmu=dmu,dSigma=dSigma,
       ddmu=ddmu,ddSigma=ddSigma,patterns=patterns)
}
native_compare <- function(f,rows,label) {
  a<-do.call(predictive_mvn_row_derivatives,c(f,list(row_hessian=rows)))
  b<-do.call(predictive_native_rows_cpp,c(f,list(row_hessian=rows)))
  for(k in names(a)) {
    if(is.null(a[[k]]))expect_null(b[[k]]) else {
      delta<-max(abs(a[[k]]-b[[k]])/(1+abs(a[[k]])))
      cat(sprintf("NATIVE_GAP\t%s\t%s\t%s\t%.17g\n",label,rows,k,delta))
      expect_lt(delta,1e-10)
      expect_identical(dim(b[[k]]),dim(a[[k]]))
    }
  }
  if(rows)expect_equal(b$hessian_sum,apply(b$hessian,c(2,3),sum),tolerance=1e-10)
}
test_that("native Gaussian contraction matches accepted reference",{
  for(cfg in list(c(17L,1L,1L,0L),c(31L,1L,3L,1L),
                  c(53L,4L,3L,0L),c(127L,6L,7L,1L),
                  c(211L,9L,15L,1L))) {
    f<-native_fixture(cfg[1],cfg[2],cfg[3],as.logical(cfg[4]))
    for(rows in c(FALSE,TRUE))native_compare(f,rows,paste(cfg,collapse="_"))
  }
})
test_that("native pattern, derivative, covariance and allocation guards",{
  f<-native_fixture(13L,3L,2L)
  expect_error(do.call(predictive_native_rows_cpp,c(f,list(max_bytes=1))),"budget")
  bad<-f;bad$patterns[[1]]$rows[2]<-bad$patterns[[1]]$rows[1]
  expect_error(do.call(predictive_native_rows_cpp,bad),"partition")
  bad<-f;bad$patterns[[1]]$cols<-1L
  expect_error(do.call(predictive_native_rows_cpp,bad),"observed rows")
  bad<-f;bad$Sigma<- -diag(3)
  expect_error(do.call(predictive_native_rows_cpp,bad),"positive-definite")
  bad<-f;bad$ddmu[1,1,2]<-99
  expect_error(do.call(predictive_native_rows_cpp,bad),"mixed mean")
  bad<-f;bad$dSigma[1,2,1]<-99
  expect_error(do.call(predictive_native_rows_cpp,bad),"Nonsymmetric")
})
test_that("native contraction measured on larger fixture, no timing assertion",{
  for(cfg in list(c(2000L,8L,15L),c(5000L,12L,24L))) {
    f<-native_fixture(cfg[1],cfg[2],cfg[3],TRUE)
    native_compare(f,FALSE,paste(cfg,collapse="_"))
    for(rep in 1:5) {
      methods<-if(rep%%2L)c("R","native") else c("native","R")
      for(method in methods) {
        fun<-if(method=="R")predictive_mvn_row_derivatives else predictive_native_rows_cpp
        elapsed<-system.time(ans<-do.call(fun,f))[["elapsed"]]
        cat(sprintf("NATIVE_TIMING\t%d\t%d\t%d\t%d\t%s\t%.9g\n",
            cfg[1],cfg[2],cfg[3],rep,method,elapsed))
        expect_true(all(is.finite(ans$hessian_sum)))
      }
    }
  }
})
