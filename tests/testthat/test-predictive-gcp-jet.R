test_that("dense and sparse GCP block jets match the legacy value and independent differences",{
  p<-4L
  dense<-which(lower.tri(matrix(0,p,p)))
  # Edges 2-1, 3-1, 4-2, 4-3 force nonzero fill at (3,2).
  sparse<-c(2L,3L,8L,12L)
  for(idx in list(2L,dense,sparse)) {
    d<-if(length(idx)==1L)2L else p
    for(theta in list(seq_along(idx)*.15,rep(0,length(idx)),
                       seq_along(idx)*(-.12))) {
      a<-predictive_gcp_block_jet(theta,d,idx)
      f<-function(t)gcp_to_corr(t,d,idx)[idx]
      ref<-gcp_with_jac_dense(theta,d,iLtheta=idx)
      expect_equal(a$rho,f(theta),tolerance=1e-12)
      expect_equal(a$J,ref$J,tolerance=1e-10)
      for(h in c(1e-3,2e-4)) {
        m<-length(theta);E<-diag(m)*h
        g<-vapply(seq_len(m),function(i)(f(theta+E[,i])-f(theta-E[,i]))/(2*h),numeric(m))
        expect_lt(max(abs(a$J-matrix(g,m,m))),2e-6)
        for(i in seq_len(m))for(j in seq_len(i)) {
          u<-E[,i];v<-E[,j]
          fd<-if(i==j)(f(theta+u)-2*f(theta)+f(theta-u))/h^2 else
            (f(theta+u+v)-f(theta+u-v)-f(theta-u+v)+f(theta-u-v))/(4*h^2)
          expect_lt(max(abs(a$H[,i,j]-fd)),3e-6)
          expect_equal(a$H[,i,j],a$H[,j,i])
        }
      }
    }
  }
  expect_error(predictive_gcp_block_jet(c(.2,.3),3,c(2L,2L)))
  expect_error(predictive_gcp_block_jet(.2,2,2L,max_bytes=1),"budget")
})

test_that("GCP packed map includes mixed variance derivatives and refuses tied edges",{
  pt<-list(lhs=c("a","b","c","a","a","b"),rhs=c("a","b","c","b","c","c"),
    op=rep("~~",6),group=rep(1L,6),free=c(1L,0L,2L,3L,4L,5L),
    mat=c(rep("psi_var",3),rep("psi_cov",3)),parstart=c(0,log(4),0,0,0,0))
  fun<-lapply(pt$mat,partable_transform_funcs)
  for(k in c("ginv","ginv_prime","ginv_prime2"))pt[[k]]<-lapply(fun,`[[`,k)
  attr(pt,"gcp_blocks")<-list(list(p=3L,iLtheta=c(2L,3L,6L),
    d0=3:1,pt_cor_idx=4:6,var_names=c("a","b","c"),is_dense=TRUE))
  t<-c(log(2),log(3),.2,-.3,.4)
  a<-predictive_gcp_map_jet(t,pt)
  f<-function(z)as.numeric(pars_to_x(z,pt,compute_jac=FALSE))
  expect_equal(a$x,f(t),tolerance=1e-12)
  for(h in c(1e-3,2e-4)) {
    E<-diag(length(t))*h
    G<-sapply(seq_along(t),function(i)(f(t+E[,i])-f(t-E[,i]))/(2*h))
    expect_lt(max(abs(a$J-G)),3e-6)
    for(i in seq_along(t))for(j in seq_len(i)) {
      u<-E[,i];v<-E[,j]
      fd<-if(i==j)(f(t+u)-2*f(t)+f(t-u))/h^2 else
        (f(t+u+v)-f(t+u-v)-f(t-u+v)+f(t-u-v))/(4*h^2)
      expect_lt(max(abs(a$H[,i,j]-fd)),1e-5)
    }
  }
  pt$free[6]<-4L
  expect_error(predictive_gcp_map_jet(t[-5],pt),"constrained GCP")
})

test_that("fitted GCP CFA full predictive pullback matches directional differences",{
  dat<-lavaan::HolzingerSwineford1939
  mod<-"visual =~ x1+x2+x3\ntextual =~ x4+x5+x6"
  f<-acfa(mod,dat,meanstructure=TRUE,use_gcp=TRUE,verbose=FALSE,nsamp=32,
    vb_correction=FALSE,test="none",marginal_method="marggaus")
  int<-get_inlavaan_internal(f);plan<-predictive_row_plan(int)
  th<-as.numeric(int$theta_star)
  v<-sin(seq_along(th));v<-v/sqrt(sum(v^2))
  for(t in list(th,th+.01*v)) {
    a<-predictive_lisrel_gcp_derivatives(int,t,plan,TRUE)
    b<-predictive_lisrel_gcp_derivatives(int,t,plan,FALSE)
    frow<-function(z)predictive_row_loglik(int,z,plan)$loglik
    expect_equal(a$loglik,frow(t),tolerance=1e-10)
    expect_equal(a$score,b$score)
    expect_equal(a$hessian_sum,b$hessian_sum,tolerance=1e-10)
    H<-a$group_hessian[[1]]
    expect_equal(a$hessian_sum,apply(H,c(2,3),sum),tolerance=1e-9)
    expect_equal(a$score_sum,colSums(a$score),tolerance=1e-10)
    hv<-vapply(seq_len(nrow(H)),function(i)as.numeric(crossprod(v,H[i,,]%*%v)),numeric(1))
    for(h in c(1e-4,5e-5)) {
      p<-frow(t+h*v);m<-frow(t-h*v);z<-frow(t)
      expect_lt(max(abs(as.numeric(a$score%*%v)-(p-m)/(2*h))),2e-5)
      expect_lt(max(abs(hv-(p-2*z+m)/h^2)),2e-4)
    }
  }
})
