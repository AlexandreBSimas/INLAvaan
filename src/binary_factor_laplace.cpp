// Mode-based approximation to the full factor integral for diagonal Psi.
// All calculations are in standard-normal factor coordinates.
// The score includes both the log-determinant derivative and the implicit
// derivative of the mode; it is NOT just the envelope derivative of g.
#include <RcppEigen.h>
#include <cmath>
#include <limits>
#include <algorithm>
using namespace Rcpp;
using Eigen::MatrixXd;
using Eigen::VectorXd;

namespace {
struct ProbitTerms {
  double lp, rho, w, wp;
};
ProbitTerms terms(double z) {
  ProbitTerms r;
  r.lp = R::pnorm5(z,0.0,1.0,1,1);
  if (z < -20.0) {
    // Inverse Mills ratio and differentiated asymptotic series.
    // Avoid cancellation in rho*(z+rho) and its derivative in the far tail.
    const double x=-z, v=1.0/x, s=v*v;
    r.rho=x+v*(1+s*(-2+s*(10+s*(-74+s*(706-8162*s)))));
    r.w=1+s*(-1+s*(6+s*(-50+s*(518-6354*s))));
    r.wp=-v*s*(2+s*(-24+s*(300+s*(-4144+63540*s))));
  } else {
    r.rho=std::exp(R::dnorm4(z,0.0,1.0,1)-r.lp);
    r.w=r.rho*(z+r.rho);
    r.wp=r.rho-r.w*(z+2*r.rho);
  }
  return r;
}

bool eval(const MatrixXd& A, const VectorXd& off, const VectorXd& z,
          double& f, VectorXd& grad, MatrixXd& H,
          VectorXd& rho, VectorXd& w, VectorXd& wp) {
  const int p=A.rows(), q=A.cols();
  f=0.5*z.squaredNorm();
  grad=z;
  H.setIdentity(q,q);
  const VectorXd t=A*z+off;
  for(int j=0;j<p;++j) {
    if(!std::isfinite(t[j])) return false;
    const auto r=terms(t[j]);
    if(!std::isfinite(r.lp)||!std::isfinite(r.rho)||
       !std::isfinite(r.w)||!std::isfinite(r.wp)||r.w<0) return false;
    f-=r.lp;
    rho[j]=r.rho; w[j]=r.w; wp[j]=r.wp;
    grad.noalias()-=r.rho*A.row(j).transpose();
    H.noalias()+=r.w*A.row(j).transpose()*A.row(j);
  }
  return std::isfinite(f)&&grad.allFinite()&&H.allFinite();
}
}

// [[Rcpp::export]]
List cpp_binary_factor_laplace(NumericMatrix B, NumericVector threshold,
                              NumericVector log_psi, IntegerMatrix patterns,
                              NumericVector counts, int max_iter=100,
                              double tol=1e-9) {
  const int p=B.nrow(), q=B.ncol(), Rn=patterns.nrow();
  if(p<1||q<1||Rn<1||patterns.ncol()!=p||threshold.size()!=p||
     log_psi.size()!=p||counts.size()!=Rn||max_iter<1||
     !std::isfinite(tol)||tol<=0)
    stop("Invalid factor Laplace input");
  MatrixXd BB=as<MatrixXd>(B);
  if(!BB.allFinite()) stop("Nonfinite loading");
  VectorXd invsd(p);
  for(int j=0;j<p;++j) {
    invsd[j]=std::exp(-0.5*log_psi[j]);
    if(!std::isfinite(threshold[j])||!std::isfinite(log_psi[j])||
       !std::isfinite(invsd[j])||invsd[j]<=0)
      stop("Invalid threshold or residual variance");
  }
  NumericVector lp(Rn), residual(Rn), gc(p), gv(p);
  IntegerVector iterations(Rn);
  NumericMatrix modes(Rn,q), gB(p,q);
  double ll=0;
  for(int r=0;r<Rn;++r) {
    checkUserInterrupt();
    if(!std::isfinite(counts[r])||counts[r]<0||std::floor(counts[r])!=counts[r])
      stop("Invalid pattern count");
    MatrixXd A(p,q);
    VectorXd off(p),scale(p);
    for(int j=0;j<p;++j) {
      if(patterns(r,j)!=0&&patterns(r,j)!=1) stop("Expected complete binary patterns");
      scale[j]=(2.0*patterns(r,j)-1.0)*invsd[j];
      A.row(j)=scale[j]*BB.row(j);
      off[j]=-scale[j]*threshold[j];
    }
    VectorXd z=VectorXd::Zero(q), grad(q), rho(p), w(p), wp(p);
    MatrixXd H(q,q);
    double f=0;
    int it=0;
    for(;it<max_iter;++it) {
      if(!eval(A,off,z,f,grad,H,rho,w,wp)) stop("Nonfinite inner Laplace objective");
      if(grad.cwiseAbs().maxCoeff()<=tol*(1+z.cwiseAbs().maxCoeff())) break;
      Eigen::LLT<MatrixXd> llt(H);
      if(llt.info()!=Eigen::Success) stop("Inner Laplace Hessian factorization failed");
      const VectorXd step=llt.solve(grad);
      const double slope=grad.dot(step);
      if(!step.allFinite()||!std::isfinite(slope)||slope<=0)
        stop("Invalid inner Newton step");
      bool accepted=false;
      double alpha=1;
      for(int ls=0;ls<50;++ls,alpha*=0.5) {
        const VectorXd candidate=z-alpha*step;
        double fn=0;
        VectorXd gn(q),rn(p),wn(p),wpn(p);
        MatrixXd Hn(q,q);
        if(!eval(A,off,candidate,fn,gn,Hn,rn,wn,wpn)) continue;
        // Near a stationary point objective differences can round to zero.
        // Require a reduction in the score as well as a roundoff-sized
        // non-increase before accepting such a step.
        const double rounding=8*std::numeric_limits<double>::epsilon()*(1+std::abs(f));
        if(fn<=f-1e-4*alpha*slope ||
           (alpha*slope<=rounding && fn<=f+rounding &&
            gn.cwiseAbs().maxCoeff()<grad.cwiseAbs().maxCoeff())) {
          z=candidate; accepted=true; break;
        }
      }
      if(!accepted) stop("Inner Laplace line search failed");
    }
    if(!eval(A,off,z,f,grad,H,rho,w,wp)) stop("Invalid inner Laplace mode");
    residual[r]=grad.cwiseAbs().maxCoeff();
    if(residual[r]>tol*(1+z.cwiseAbs().maxCoeff()))
      stop("Inner Laplace mode did not converge");
    iterations[r]=it;
    for(int k=0;k<q;++k) modes(r,k)=z[k];
    Eigen::LLT<MatrixXd> llt(H);
    if(llt.info()!=Eigen::Success) stop("Inner Laplace Hessian factorization failed");
    lp[r]=-f-llt.matrixL().toDenseMatrix().diagonal().array().log().sum();
    ll+=counts[r]*lp[r];
    if(counts[r]==0) continue;
    // For a_j = row(A), h_j = a_j^T H^{-1} a_j.
    // u_j = -w'_j h_j/2; v=H^{-1} A^T u.
    const MatrixXd V=llt.solve(A.transpose()).transpose();
    const VectorXd h=(A.array()*V.array()).rowwise().sum();
    const VectorXd u=(-0.5*wp.array()*h.array()).matrix();
    const VectorXd v=llt.solve(A.transpose()*u);
    const VectorXd gd=(rho+u-w.cwiseProduct(A*v));
    for(int j=0;j<p;++j) {
      const Eigen::RowVectorXd ga=gd[j]*z.transpose()-w[j]*V.row(j)+rho[j]*v.transpose();
      for(int k=0;k<q;++k) gB(j,k)+=counts[r]*scale[j]*ga[k];
      gc[j]-=counts[r]*scale[j]*gd[j];
      gv[j]-=0.5*counts[r]*(ga.dot(A.row(j))+gd[j]*off[j]);
    }
  }
  if(!std::isfinite(ll)) stop("Nonfinite inner Laplace likelihood");
  for(double v:gB) if(!std::isfinite(v)) stop("Nonfinite inner Laplace loading score");
  for(double v:gc) if(!std::isfinite(v)) stop("Nonfinite inner Laplace threshold score");
  for(double v:gv) if(!std::isfinite(v)) stop("Nonfinite inner Laplace variance score");
  return List::create(Named("loglik")=ll,Named("log_probability")=lp,
    Named("grad_B")=gB,Named("grad_threshold")=gc,Named("grad_log_psi")=gv,
    Named("modes")=modes,Named("iterations")=iterations,Named("mode_residual")=residual);
}
