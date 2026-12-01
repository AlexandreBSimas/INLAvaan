// Value-only full diagonal-residual binary factor likelihood with missing
// entries encoded as -1. A prefix trie shares pattern products across masks.
// Same positive finite normal rule as the score kernel, no node truncation.
#include <Rcpp.h>
#include <vector>
#include <array>
#include <cmath>
#include <limits>
#include <algorithm>
using namespace Rcpp;
namespace {
struct Node {
  int parent,item,sign;
  std::array<int,3> next;
  Node(int pa,int it,int s):parent(pa),item(it),sign(s),next{{-1,-1,-1}} {}
};
}
// [[Rcpp::export]]
double cpp_binary_masked_factor_value(NumericMatrix B,NumericVector threshold,
   IntegerMatrix patterns,NumericVector counts,NumericMatrix nodes,NumericVector weights) {
  const int p=B.nrow(),q=B.ncol(),n=patterns.nrow(),m=nodes.nrow();
  if(p<1||q<1||n<1||m<1||threshold.size()!=p||patterns.ncol()!=p||
     counts.size()!=n||nodes.ncol()!=q||weights.size()!=m)
    stop("Invalid masked factor dimensions");
  for(double x:B)if(!std::isfinite(x))stop("Nonfinite loading");
  for(double x:threshold)if(!std::isfinite(x))stop("Nonfinite threshold");
  for(double x:nodes)if(!std::isfinite(x))stop("Nonfinite node");
  double ws=0;
  for(double x:weights){if(!std::isfinite(x)||x<0)stop("Invalid weight");ws+=x;}
  if(!std::isfinite(ws)||std::abs(ws-1)>1e-10)stop("Invalid normalized rule");
  std::vector<Node> trie;trie.emplace_back(-1,-1,-1);
  std::vector<int> leaf(n),observed(n,0);
  for(int r=0;r<n;++r){
    if(!std::isfinite(counts[r])||counts[r]<0||std::floor(counts[r])!=counts[r])
      stop("Invalid count");
    int cur=0;
    for(int j=0;j<p;++j){
      int s=patterns(r,j);
      if(s < -1 || s > 1)stop("Expected -1/0/1 patterns");
      observed[r]+=(s!=-1);
      int k=s+1,next=trie[cur].next[k];
      if(next<0){next=trie.size();trie[cur].next[k]=next;trie.emplace_back(cur,j,s);}
      cur=next;
    }
    leaf[r]=cur;
  }
  std::vector<double> p0(p),p1(p),prod(trie.size()),prob(n,0);
  prod[0]=1;
  constexpr double invsqrt2=0.707106781186547524400844362104849039;
  for(int i=0;i<m;++i){
    if((i&1023)==0)checkUserInterrupt();
    if(weights[i]==0)continue;
    for(int j=0;j<p;++j){
      double u=-threshold[j];
      for(int k=0;k<q;++k)u+=B(j,k)*nodes(i,k);
      if(!std::isfinite(u))return NA_REAL;
      double a=.5*std::erfc(std::abs(u)*invsqrt2);
      if(u>=0){p0[j]=a;p1[j]=1-a;}else{p0[j]=1-a;p1[j]=a;}
    }
    for(size_t k=1;k<trie.size();++k){
      const Node& a=trie[k];
      prod[k]=prod[a.parent]*(a.sign<0?1.0:(a.sign?p1[a.item]:p0[a.item]));
    }
    for(int r=0;r<n;++r)if(observed[r]&&counts[r]>0)prob[r]+=weights[i]*prod[leaf[r]];
  }
  double ll=0;
  for(int r=0;r<n;++r){
    if(!observed[r]||counts[r]==0)continue;
    if(!std::isfinite(prob[r])||prob[r]<1e-250||prob[r]>1+1e-12)return NA_REAL;
    ll+=counts[r]*std::log(prob[r]);
  }
  return std::isfinite(ll)?ll:NA_REAL;
}
