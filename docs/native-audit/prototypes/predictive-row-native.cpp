// Experimental sourceCpp prototype; not registered in the package yet.
// Exact Gaussian row contraction of supplied moment jets, not a SEM jet.
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <cmath>
#include <vector>
using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::Index;
using namespace Rcpp;

namespace {
void check_dims(const NumericVector& x, const std::vector<int>& want) {
  IntegerVector d=x.attr("dim");
  if (d.size()!=static_cast<R_xlen_t>(want.size())) stop("Invalid moment jet dimensions");
  for (size_t i=0;i<want.size();++i) if(d[i]!=want[i]) stop("Invalid moment jet dimensions");
  for(double v:x) if(!std::isfinite(v)) stop("Nonfinite moment jet");
}
void symmetric(const MatrixXd& M) {
  if((M-M.transpose()).cwiseAbs().maxCoeff()>1e-10*(1+M.cwiseAbs().maxCoeff()))
    stop("Nonsymmetric covariance jet");
}
}

// [[Rcpp::export]]
List predictive_native_rows_cpp(NumericMatrix Y, NumericVector mu, NumericMatrix Sigma,
    NumericMatrix dmu, NumericVector dSigma, NumericVector ddmu,
    NumericVector ddSigma, List patterns, bool row_hessian=false,
    double max_bytes=134217728.0) {
  const int n=Y.nrow(),p=Y.ncol(),q=dmu.ncol();
  if(p<1||q<1||mu.size()!=p||!std::isfinite(max_bytes)||max_bytes<=0)
    stop("Invalid dimensions or memory budget");
  check_dims(Sigma,{p,p});check_dims(dmu,{p,q});
  check_dims(dSigma,{p,p,q});check_dims(ddmu,{p,q,q});check_dims(ddSigma,{p,p,q,q});
  for(double v:mu) if(!std::isfinite(v)) stop("Nonfinite mean");
  for(double v:Y) if(std::isinf(v)) stop("Infinite observation");
  // Conservative screen for outputs + pattern workspace, not measured RSS.
  double bytes=8.0*(n+double(n)*q+double(q)*q+
      (row_hessian?double(n)*q*q:0.0)+6.0*p*p*(q+1)+5.0*p*n);
  if(bytes>max_bytes) stop("Native row contraction exceeds memory budget");
  Eigen::Map<const MatrixXd> S(Sigma.begin(),p,p);
  symmetric(S);
  const R_xlen_t pp=R_xlen_t(p)*p;
  for(int a=0;a<q;++a) {
    symmetric(Eigen::Map<const MatrixXd>(dSigma.begin()+pp*a,p,p));
    for(int b=0;b<=a;++b) {
      R_xlen_t ab=a+R_xlen_t(q)*b,ba=b+R_xlen_t(q)*a;
      Eigen::Map<const MatrixXd> D(ddSigma.begin()+pp*ab,p,p);
      Eigen::Map<const MatrixXd> Dt(ddSigma.begin()+pp*ba,p,p);
      symmetric(D);symmetric(Dt);
      if((D-Dt).cwiseAbs().maxCoeff()>1e-10*(1+D.cwiseAbs().maxCoeff()))
        stop("Asymmetric mixed covariance derivative");
      for(int j=0;j<p;++j)
        if(std::abs(ddmu[j+R_xlen_t(p)*ab]-ddmu[j+R_xlen_t(p)*ba])>
           1e-10*(1+std::abs(ddmu[j+R_xlen_t(p)*ab])))
          stop("Asymmetric mixed mean derivative");
    }
  }
  NumericVector ll(n);NumericMatrix score(n,q),Hsum(q,q);
  NumericVector Hrow(row_hessian?R_xlen_t(n)*q*q:0);
  if(row_hessian)Hrow.attr("dim")=IntegerVector::create(n,q,q);
  std::vector<int> seen(n,0);
  for(SEXP pat_sexp:patterns) {
    checkUserInterrupt();
    List pat(pat_sexp);
    IntegerVector ir=pat["rows"],kr=pat["cols"];
    int r=ir.size(),d=kr.size();
    if(r<1)stop("Empty row pattern");
    std::vector<int> ix(r),kx(d),obs(p,0);
    for(int j=0;j<d;++j) {
      int k=kr[j];if(k==NA_INTEGER||k<1||k>p||obs[k-1]++)stop("Invalid observed columns");
      kx[j]=k-1;
    }
    for(int i=0;i<r;++i) {
      int k=ir[i];if(k==NA_INTEGER||k<1||k>n||seen[k-1]++)stop("Invalid row partition");
      ix[i]=k-1;
      for(int j=0;j<p;++j)
        if(bool(obs[j])!=bool(std::isfinite(Y(ix[i],j))))stop("Pattern does not match observed rows");
    }
    if(!d)continue;
    MatrixXd sub(d,d),Z(d,r),A(d,q);
    for(int j=0;j<d;++j) {
      for(int k=0;k<d;++k)sub(j,k)=S(kx[j],kx[k]);
      for(int i=0;i<r;++i)Z(j,i)=Y(ix[i],kx[j])-mu[kx[j]];
      for(int a=0;a<q;++a)A(j,a)=dmu(kx[j],a);
    }
    Eigen::LLT<MatrixXd> chol(sub);
    if(chol.info()!=Eigen::Success)stop("Non-positive-definite observed covariance");
    MatrixXd L=chol.matrixL();
    L.triangularView<Eigen::Lower>().solveInPlace(Z);
    L.triangularView<Eigen::Lower>().solveInPlace(A);
    auto whiten=[&](const double* ptr)->MatrixXd {
      MatrixXd B(d,d);
      for(int j=0;j<d;++j)for(int k=0;k<d;++k)B(j,k)=ptr[kx[j]+R_xlen_t(p)*kx[k]];
      L.triangularView<Eigen::Lower>().solveInPlace(B);
      MatrixXd Bt=B.transpose();
      L.triangularView<Eigen::Lower>().solveInPlace(Bt);
      return Bt.transpose();
    };
    std::vector<MatrixXd> B;
    B.reserve(q);
    double logdet=2*L.diagonal().array().log().sum();
    for(int i=0;i<r;++i)ll[ix[i]]=-.5*(d*std::log(2*3.14159265358979323846)+logdet+Z.col(i).squaredNorm());
    for(int a=0;a<q;++a) {
      B.emplace_back(whiten(dSigma.begin()+pp*a));
      MatrixXd BZ=B.back()*Z;
      VectorXd s=Z.transpose()*A.col(a);
      for(int i=0;i<r;++i)score(ix[i],a)=s[i]+.5*(Z.col(i).dot(BZ.col(i))-B.back().trace());
    }
    VectorXd zsum=Z.rowwise().sum();
    MatrixXd zzsum=Z*Z.transpose();
    for(int a=0;a<q;++a) {
      checkUserInterrupt();
      for(int b=0;b<=a;++b) {
        R_xlen_t ab=a+R_xlen_t(q)*b;
        MatrixXd Bab=whiten(ddSigma.begin()+pp*ab);
        VectorXd v(d);
        for(int j=0;j<d;++j)v[j]=ddmu[kx[j]+R_xlen_t(p)*ab];
        L.triangularView<Eigen::Lower>().solveInPlace(v);
        // H_ab(z) = c + linear'z + z'Mz. The aggregate uses
        // sum(z), sum(zz') instead of N separate Hessian evaluations.
        double c=-A.col(a).dot(A.col(b))+.5*(B[a].cwiseProduct(B[b]).sum()-Bab.trace());
        VectorXd linear=v-B[b]*A.col(a)-B[a]*A.col(b);
        MatrixXd M=.5*(Bab-B[a]*B[b]-B[b]*B[a]);
        double total=r*c+linear.dot(zsum)+M.cwiseProduct(zzsum).sum();
        Hsum(a,b)+=total;
        if(a!=b)Hsum(b,a)+=total;
        if(row_hessian) {
          MatrixXd MZ=M*Z;
          VectorXd lin=Z.transpose()*linear;
          for(int i=0;i<r;++i) {
            double h=c+lin[i]+Z.col(i).dot(MZ.col(i));
            Hrow[ix[i]+R_xlen_t(n)*ab]=h;
            Hrow[ix[i]+R_xlen_t(n)*(b+R_xlen_t(q)*a)]=h;
          }
        }
      }
    }
  }
  for(int s:seen)if(s!=1)stop("Invalid row partition");
  NumericVector ssum(q);
  for(int a=0;a<q;++a)for(int i=0;i<n;++i)ssum[a]+=score(i,a);
  for(const NumericVector& v:std::vector<NumericVector>{ll,score,Hsum,Hrow,ssum})
    for(double x:v)if(!std::isfinite(x))stop("Nonfinite native row derivative");
  RObject hr=R_NilValue;
  if(row_hessian)hr=Hrow;
  return List::create(_["loglik"]=ll,_["score"]=score,_["score_sum"]=ssum,
                      _["hessian_sum"]=Hsum,_["hessian"]=hr);
}
