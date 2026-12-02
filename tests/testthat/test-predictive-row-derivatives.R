# Independent normalized Gaussian likelihood using determinant and solve,
# not the whitening formula in the implementation.
row_derivative_fixture <- function(t) {
  a<-t[1];b<-t[2];p<-3L
  M0<-matrix(c(.8,.1,-.2,.3,.6,.1,-.1,.2,.7),p,p)
  U<-matrix(c(.2,.1,0,-.1,.3,.1,0,.1,.2),p,p)
  V<-matrix(c(.1,-.2,.1,0,.1,.1,.2,0,-.1),p,p)
  u<-c(.1,.4,-.2);v<-c(-.3,.2,.1);w<-c(.2,-.1,.3)
  M<-M0+a*U+b*V+a*b*diag(p)
  D<-list(U+b*diag(p),V+a*diag(p))
  mu<-a*u+b*v+a*b*w
  S<-tcrossprod(M)+diag(p)
  dm<-cbind(u+b*w,v+a*w)
  ds<-array(0,c(p,p,2L));ddm<-array(0,c(p,2L,2L))
  dds<-array(0,c(p,p,2L,2L))
  ddm[,1,2]<-ddm[,2,1]<-w
  for(i in 1:2) {
    ds[,,i]<-tcrossprod(D[[i]],M)+tcrossprod(M,D[[i]])
    for(j in 1:2) {
      E<-if(i==j)matrix(0,p,p) else diag(p)
      dds[,,i,j]<-tcrossprod(E,M)+tcrossprod(M,E)+
        tcrossprod(D[[i]],D[[j]])+tcrossprod(D[[j]],D[[i]])
    }
  }
  list(mu=mu,Sigma=S,dmu=dm,dSigma=ds,ddmu=ddm,ddSigma=dds)
}
row_derivative_oracle <- function(Y,t) {
  f<-row_derivative_fixture(t)
  vapply(seq_len(nrow(Y)),function(i) {
    k<-which(!is.na(Y[i,]));if(!length(k))return(0)
    S<-f$Sigma[k,k,drop=FALSE];r<-Y[i,k]-f$mu[k]
    -.5*(length(k)*log(2*pi)+as.numeric(determinant(S,logarithm=TRUE)$modulus)+
           sum(r*solve(S,r)))
  },numeric(1))
}
test_that("Gaussian row derivatives match independent nonlinear moment oracle",{
  Y<-rbind(c(.2,-.5,.1),c(.8,NA,-1),c(NA,.4,NA),c(NA,NA,NA),
           c(-.3,.2,.7),c(.1,NA,.3))
  for(t in list(c(.2,-.3),c(-.5,.4),c(0,0))) {
    a<-do.call(predictive_mvn_row_derivatives,
               c(list(Y=Y,row_hessian=TRUE),row_derivative_fixture(t)))
    f<-function(x)row_derivative_oracle(Y,x)
    expect_equal(a$loglik,f(t),tolerance=1e-12)
    for(h in c(1e-3,2e-4)) {
      e<-diag(2)*h
      g<-sapply(1:2,function(i)(f(t+e[,i])-f(t-e[,i]))/(2*h))
      H<-array(0,c(nrow(Y),2L,2L))
      for(i in 1:2)for(j in 1:2) {
        H[,i,j]<-if(i==j)(f(t+e[,i])-2*f(t)+f(t-e[,i]))/h^2 else
          (f(t+e[,i]+e[,j])-f(t+e[,i]-e[,j])-
           f(t-e[,i]+e[,j])+f(t-e[,i]-e[,j]))/(4*h^2)
      }
      expect_lt(max(abs(a$score-g)),2e-6)
      expect_lt(max(abs(a$hessian-H)),3e-6)
    }
    expect_equal(a$score[4,],c(0,0))
    expect_equal(a$hessian[4,,],matrix(0,2,2))
    expect_equal(a$hessian_sum,apply(a$hessian,c(2,3),sum),tolerance=1e-12)
    expect_equal(a$score_sum,colSums(a$score))
    b<-do.call(predictive_mvn_row_derivatives,c(list(Y=Y),row_derivative_fixture(t)))
    expect_null(b$hessian)
    expect_equal(b$hessian_sum,a$hessian_sum)
    expect_equal(b$score,a$score)
  }
})
test_that("Gaussian row derivative guards and scalar signed curvature",{
  Y<-matrix(c(-1,0,2),ncol=1)
  t<-.3
  # mu=t^2, variance=exp(t): includes both nonlinear second derivatives.
  a<-predictive_mvn_row_derivatives(Y,t^2,matrix(exp(t),1),
    matrix(2*t,1),array(exp(t),c(1,1,1)),
    array(2,c(1,1,1)),array(exp(t),c(1,1,1,1)),row_hessian=TRUE)
  r<-Y[,1]-t^2
  expect_equal(a$score[,1],-.5+exp(-t)*(.5*r^2+2*t*r),tolerance=1e-12)
  expect_equal(a$hessian[,1,1],exp(-t)*(-.5*r^2+(2-4*t)*r-4*t^2),tolerance=1e-12)
  f<-row_derivative_fixture(c(.2,-.3))
  Z<-matrix(c(1,2,NA),1,3)
  expect_error(do.call(predictive_mvn_row_derivatives,c(list(Y=Z,
    patterns=list(list(rows=1L,cols=1L))),f)),"pattern")
  expect_error(do.call(predictive_mvn_row_derivatives,c(list(Y=Z,
    patterns=list(list(rows=c(1L,1L),cols=1:2))),f)),"partition")
  f$ddmu[1,1,2]<-999
  expect_error(do.call(predictive_mvn_row_derivatives,c(list(Y=Z),f)))
})
