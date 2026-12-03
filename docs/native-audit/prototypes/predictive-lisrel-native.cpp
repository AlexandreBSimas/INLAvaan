// Standalone exact scientific-coordinate LISREL moment jet.
// Only first derivative matrices are retained for intermediates.
// Mixed second derivatives are computed pairwise into final outputs.
// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <vector>
#include <set>
#include <cmath>
using namespace Rcpp;
using Eigen::MatrixXd;
using Eigen::VectorXd;
namespace {
struct Affine {
  MatrixXd v;
  std::vector<MatrixXd> g;
  Affine(int r,int c,int q):v(MatrixXd::Zero(r,c)),g(q,MatrixXd::Zero(r,c)) {}
};
Affine read_spec(List spec,int r,int c,const NumericVector& x) {
  if(as<int>(spec["nrow"])!=r||as<int>(spec["ncol"])!=c)
    stop("Invalid LISREL matrix dimensions");
  NumericVector val=spec["values"];
  IntegerVector ii=spec["free_x_idx"],jj=spec["free_pos_idx"];
  if(val.size()!=R_xlen_t(r)*c||ii.size()!=jj.size())stop("Invalid LISREL matrix specification");
  Affine out(r,c,x.size());
  for(R_xlen_t j=0;j<val.size();++j) {
    if(!std::isfinite(val[j]))stop("Nonfinite LISREL matrix values");
    out.v.data()[j]=val[j];
  }
  std::set<int> used;
  for(R_xlen_t k=0;k<ii.size();++k) {
    int a=ii[k],b=jj[k];
    if(a<1||a>x.size()||b<1||b>val.size()||!used.insert(b).second)
      stop("Invalid LISREL free-index map");
    out.v.data()[b-1]=x[a-1];
    out.g[a-1].data()[b-1]=1;
  }
  return out;
}
void put(NumericVector& out,R_xlen_t offset,const MatrixXd& M) {
  if(!M.allFinite())stop("Nonfinite native moment jet");
  std::copy(M.data(),M.data()+M.size(),out.begin()+offset);
}
}

// [[Rcpp::export]]
List predictive_native_lisrel_jet_cpp(List group, NumericVector x,
                                      double max_bytes=134217728.0) {
  const int q=x.size();
  if(q<1||!std::isfinite(max_bytes)||max_bytes<=0)stop("Invalid coordinate or budget");
  for(double a:x)if(!std::isfinite(a))stop("Nonfinite scientific coordinate");
  List m=group["matrices"];
  bool beta=as<bool>(group["has_beta"]),mean=as<bool>(group["has_mean"]);
  std::set<std::string> required={"lambda","theta","psi"};
  if(beta)required.insert("beta");
  if(mean){required.insert("nu");required.insert("alpha");}
  CharacterVector names=m.names();
  if(names.size()!=m.size()||m.size()!=static_cast<R_xlen_t>(required.size()))
    stop("Unsupported LISREL matrix specification");
  for(R_xlen_t i=0;i<names.size();++i)
    if(!required.erase(as<std::string>(names[i])))stop("Unsupported LISREL matrix specification");
  List ls=m["lambda"];
  int p=as<int>(ls["nrow"]),d=as<int>(ls["ncol"]);
  if(p<1||d<1)stop("Invalid LISREL dimensions");
  // Includes final dense outputs and a conservative screen for all
  // first derivative matrices and pair workspace; not an RSS bound.
  double w=std::max(p,d);
  double bytes=8.0*((double(p)*p+p)*(1.0+q+double(q)*q)+
                     24.0*w*w*(1.0+q));
  if(!std::isfinite(bytes)||bytes>max_bytes)stop("Native LISREL jet exceeds memory budget");
  Affine L=read_spec(ls,p,d,x),P=read_spec(m["psi"],d,d,x),
         R=read_spec(m["theta"],p,p,x);
  Affine B(d,d,q),nu(p,1,q),alpha(d,1,q);
  if(beta)B=read_spec(m["beta"],d,d,x);
  if(mean){nu=read_spec(m["nu"],p,1,x);alpha=read_spec(m["alpha"],d,1,x);}
  MatrixXd T=MatrixXd::Identity(d,d);
  if(beta) {
    Eigen::FullPivLU<MatrixXd> lu(MatrixXd::Identity(d,d)-B.v);
    if(!lu.isInvertible())stop("Singular structural system");
    T=lu.inverse();
  }
  MatrixXd A=L.v*T,U=A*P.v,S=U*A.transpose()+R.v;
  MatrixXd mu=nu.v+A*alpha.v;
  std::vector<MatrixXd> Ai(q),Ui(q),BT(q);
  NumericMatrix dmu(p,q);
  NumericVector ds(R_xlen_t(p)*p*q),dm2(R_xlen_t(p)*q*q),
                ds2(R_xlen_t(p)*p*q*q);
  ds.attr("dim")=IntegerVector::create(p,p,q);
  dm2.attr("dim")=IntegerVector::create(p,q,q);
  ds2.attr("dim")=IntegerVector::create(p,p,q,q);
  const R_xlen_t pp=R_xlen_t(p)*p;
  for(int i=0;i<q;++i) {
    BT[i]=B.g[i]*T;
    // A(I-B)=Lambda; differentiate this identity.
    Ai[i]=L.g[i]*T+A*BT[i];
    Ui[i]=Ai[i]*P.v+A*P.g[i];
    MatrixXd si=Ui[i]*A.transpose()+U*Ai[i].transpose()+R.g[i];
    MatrixXd mi=nu.g[i]+Ai[i]*alpha.v+A*alpha.g[i];
    put(ds,pp*i,si);
    if(!mi.allFinite())stop("Nonfinite native mean derivative");
    for(int k=0;k<p;++k)dmu(k,i)=mi(k,0);
  }
  for(int i=0;i<q;++i) {
    checkUserInterrupt();
    for(int j=0;j<=i;++j) {
      MatrixXd Aij=Ai[i]*BT[j]+Ai[j]*BT[i];
      MatrixXd Uij=Aij*P.v+Ai[i]*P.g[j]+Ai[j]*P.g[i];
      MatrixXd sij=Uij*A.transpose()+Ui[i]*Ai[j].transpose()+
                  Ui[j]*Ai[i].transpose()+U*Aij.transpose();
      MatrixXd mij=Aij*alpha.v+Ai[i]*alpha.g[j]+Ai[j]*alpha.g[i];
      R_xlen_t ij=i+R_xlen_t(q)*j,ji=j+R_xlen_t(q)*i;
      put(ds2,pp*ij,sij);put(dm2,R_xlen_t(p)*ij,mij);
      if(i!=j){put(ds2,pp*ji,sij);put(dm2,R_xlen_t(p)*ji,mij);}
    }
  }
  if(!mu.allFinite()||!S.allFinite())stop("Nonfinite native moments");
  return List::create(_["mu"]=wrap(VectorXd(mu.col(0))),_["Sigma"]=wrap(S),
     _["dmu"]=dmu,_["dSigma"]=ds,_["ddmu"]=dm2,_["ddSigma"]=ds2);
}
