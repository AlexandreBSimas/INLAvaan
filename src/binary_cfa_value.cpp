// Full likelihood, same positive tensor GH rule as the score kernel.
// For two factors integrate the second conditional factor only once per
// local response pattern. Use log-domain score kernel as tail fallback.
#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <map>
#include <algorithm>
using namespace Rcpp;
namespace {
struct Group {
  std::vector<int> items, id;
  std::vector<std::vector<int> > patterns;
};
Group make_group(const IntegerMatrix& pat,const IntegerVector& fac,int g) {
  Group a;
  for(int j=0;j<fac.size();++j) if(fac[j]==g) a.items.push_back(j);
  std::map<std::vector<int>,int> seen;
  for(int r=0;r<pat.nrow();++r) {
    std::vector<int> key;
    for(int j:a.items) key.push_back(pat(r,j));
    auto it=seen.find(key);
    if(it==seen.end()) {
      int n=a.patterns.size();
      seen.emplace(key,n);a.patterns.push_back(key);a.id.push_back(n);
    } else a.id.push_back(it->second);
  }
  return a;
}
void group_probs(const Group& g,const NumericVector& a,const NumericVector& t,
                 double eta,std::vector<double>& p0,std::vector<double>& p1,
                 std::vector<double>& out) {
  const double invsqrt2=0.707106781186547524400844362104849039;
  for(size_t i=0;i<g.items.size();++i) {
    int j=g.items[i];double u=(a[j]*eta-t[j])*invsqrt2;
    double tail=0.5*std::erfc(std::abs(u));
    if(u>=0) {p0[i]=tail;p1[i]=1-tail;}
    else {p0[i]=1-tail;p1[i]=tail;}
  }
  for(size_t h=0;h<g.patterns.size();++h) {
    double v=1;
    for(size_t j=0;j<g.items.size();++j)
      v*=g.patterns[h][j]?p1[j]:p0[j];
    out[h]=v;
  }
}
}
// [[Rcpp::export]]
double cpp_binary_cfa_value(NumericVector a,NumericVector threshold,
                            NumericMatrix L,IntegerVector factor,
                            IntegerMatrix patterns,NumericVector counts,
                            NumericVector z,NumericVector weights) {
  const int p=a.size(),q=L.nrow(),M=z.size(),nr=patterns.nrow();
  if(p<1||q<1||q>2||L.ncol()!=q||M<1||nr<1||
     threshold.size()!=p||factor.size()!=p||patterns.ncol()!=p||
     counts.size()!=nr||weights.size()!=M) stop("Invalid simple CFA dimensions");
  for(int j=0;j<p;++j) {
    if(!std::isfinite(a[j])||!std::isfinite(threshold[j])||
       factor[j]<1||factor[j]>q) stop("Invalid CFA item");
  }
  if(L(0,0)!=1.0||(q==2 && (L(0,1)!=0.0||!std::isfinite(L(1,0))||
     !std::isfinite(L(1,1))||L(1,1)<=0.0))) stop("Invalid triangular factor map");
  double ws=0;
  for(int m=0;m<M;++m) {
    if(!std::isfinite(z[m])||!std::isfinite(weights[m])||weights[m]<0)
      stop("Invalid positive quadrature");
    ws+=weights[m];
  }
  if(std::abs(ws-1)>1e-10) stop("Invalid quadrature normalization");
  for(int r=0;r<nr;++r) {
    if(!std::isfinite(counts[r])||counts[r]<0||std::floor(counts[r])!=counts[r])
      stop("Invalid count");
    for(int j=0;j<p;++j) if(patterns(r,j)!=0&&patterns(r,j)!=1)
      stop("Expected complete binary patterns");
  }
  const Group g1=make_group(patterns,factor,1);
  const Group g2=q==2?make_group(patterns,factor,2):Group();
  if(g1.items.empty()||(q==2&&g2.items.empty())) stop("Empty factor");
  std::vector<double> p01(g1.items.size()),p11(g1.items.size()),v1(g1.patterns.size());
  std::vector<double> p02(g2.items.size()),p12(g2.items.size()),v2(g2.patterns.size()),
      inner(g2.patterns.size()),prob(nr,0);
  for(int i=0;i<M;++i) {
    if((i&63)==0) checkUserInterrupt();
    if(weights[i]==0) continue;
    group_probs(g1,a,threshold,z[i],p01,p11,v1);
    if(q==2) {
      std::fill(inner.begin(),inner.end(),0);
      for(int j=0;j<M;++j) {
        if(weights[j]==0) continue;
        double eta=L(1,0)*z[i]+L(1,1)*z[j];
        if(!std::isfinite(eta)) return NA_REAL;
        group_probs(g2,a,threshold,eta,p02,p12,v2);
        for(size_t h=0;h<inner.size();++h) inner[h]+=weights[j]*v2[h];
      }
    }
    for(int r=0;r<nr;++r) {
      double v=v1[g1.id[r]];
      if(q==2) v*=inner[g2.id[r]];
      prob[r]+=weights[i]*v;
    }
  }
  double ll=0;
  for(int r=0;r<nr;++r) {
    if(counts[r]==0) continue;
    if(!std::isfinite(prob[r])||prob[r]<1e-250||prob[r]>1+1e-12)
      return NA_REAL;
    ll+=counts[r]*std::log(prob[r]);
  }
  return std::isfinite(ll)?ll:NA_REAL;
}
