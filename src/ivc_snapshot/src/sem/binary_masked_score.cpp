// Value and analytical reverse-mode score for full diagonal-residual binary factor likelihood with missing
// entries encoded as -1. A prefix trie shares pattern products across masks.
// Same positive finite normal rule as the score kernel, no node truncation.
// Extracted from AlexandreBSimas/INLAvaan 3be8e8d560bf872a9cd49370a797e29853176b50
// source blob 7f718ecc9c47e8aa862a7c3258c4ea07973b8e32; GPL-3.0-or-later. Original INLAvaan authors
// and contributors retained in docs/PROVENANCE.md.
#include "inlavaan/core.h"
#include <stdexcept>
#include <climits>
#include <vector>
#include <array>
#include <cmath>
#include <limits>
#include <algorithm>
namespace {
template<class T> struct Matrix {
  const T* data; int nr,nc;
  int nrow() const {return nr;}
  int ncol() const {return nc;}
  const T* begin() const {return data;}
  const T* end() const {return data+static_cast<size_t>(nr)*nc;}
  T operator()(int r,int c) const {return data[static_cast<size_t>(c)*nr+r];}
};
template<class T> struct Vector {
  const T* data; int len;
  int size() const {return len;}
  const T* begin() const {return data;}
  const T* end() const {return data+len;}
  T operator[](int j) const {return data[j];}
};
struct OutputMatrix {
  std::vector<double> v; int nr;
  OutputMatrix(int r,int c):v(static_cast<size_t>(r)*c,0),nr(r){}
  double& operator()(int r,int c){return v[static_cast<size_t>(c)*nr+r];}
  auto begin(){return v.begin();} auto end(){return v.end();}
};
[[noreturn]] void stop(const char* s){throw std::invalid_argument(s);}
}
namespace {
struct Node {
  int parent,item,sign;
  std::array<int,3> next;
  Node(int pa,int it,int s):parent(pa),item(it),sign(s),next{{-1,-1,-1}} {}
};
}
namespace {
int masked_score(Matrix<double> B,Vector<double> threshold,
   Matrix<int32_t> patterns,Vector<double> counts,Matrix<double> nodes,Vector<double> weights,
   double* ll_out,double* gb_out,double* gt_out) {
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
      if(next<0){if(trie.size()>=static_cast<size_t>(INT_MAX))return IVC_INVALID;next=static_cast<int>(trie.size());trie[cur].next[k]=next;trie.emplace_back(cur,j,s);}
      cur=next;
    }
    leaf[r]=cur;
  }
  std::vector<double> p0(p),p1(p),prod(trie.size()),prob(n,0);
  prod[0]=1;
  constexpr double invsqrt2=0.707106781186547524400844362104849039;
  for(int i=0;i<m;++i){
    // Standalone serial path; host cancellation contract not yet implemented.
    if(weights[i]==0)continue;
    for(int j=0;j<p;++j){
      double u=-threshold[j];
      for(int k=0;k<q;++k)u+=B(j,k)*nodes(i,k);
      if(!std::isfinite(u))return IVC_UNRESOLVED;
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
    if(!std::isfinite(prob[r])||prob[r]<1e-250||prob[r]>1+1e-12)return IVC_UNRESOLVED;
    ll+=counts[r]*std::log(prob[r]);
  }
  // Differentiate the same positive finite sum. No division by a
  // conditional item probability. Restrict to well-resolved patterns;
  // the log-domain implementation handles extreme tails.
  if(!std::isfinite(ll))return IVC_UNRESOLVED;
  std::vector<double> coeff(n,0),adj(trie.size()),den(p),du(p);
  for(int r=0;r<n;++r)if(observed[r]&&counts[r]>0){
    if(prob[r]<1e-180)return IVC_UNRESOLVED;
    coeff[r]=counts[r]/prob[r];
    if(!std::isfinite(coeff[r]))return IVC_UNRESOLVED;
  }
  OutputMatrix GB(p,q);std::vector<double> gt(p,0.0);
  constexpr double invsqrt2pi=0.398942280401432677939946059934381868;
  for(int i=0;i<m;++i){
    // Standalone serial path; host cancellation contract not yet implemented.
    if(weights[i]==0)continue;
    for(int j=0;j<p;++j){
      double u=-threshold[j];
      for(int k=0;k<q;++k)u+=B(j,k)*nodes(i,k);
      if(!std::isfinite(u))return IVC_UNRESOLVED;
      double a=.5*std::erfc(std::abs(u)*invsqrt2);
      if(u>=0){p0[j]=a;p1[j]=1-a;}else{p0[j]=1-a;p1[j]=a;}
      den[j]=invsqrt2pi*std::exp(-.5*u*u);
    }
    for(size_t k=1;k<trie.size();++k){
      const Node& a=trie[k];
      prod[k]=prod[a.parent]*(a.sign<0?1.0:(a.sign?p1[a.item]:p0[a.item]));
    }
    std::fill(adj.begin(),adj.end(),0.0);
    std::fill(du.begin(),du.end(),0.0);
    for(int r=0;r<n;++r)if(coeff[r]>0)adj[leaf[r]]+=weights[i]*coeff[r];
    for(size_t k=trie.size()-1;k>0;--k){
      const Node& a=trie[k];
      double ak=adj[k];
      if(a.sign<0){adj[a.parent]+=ak;continue;}
      double v=a.sign?p1[a.item]:p0[a.item];
      adj[a.parent]+=ak*v;
      du[a.item]+=ak*prod[a.parent]*(a.sign?den[a.item]:-den[a.item]);
    }
    for(int j=0;j<p;++j){
      gt[j]-=du[j];
      for(int k=0;k<q;++k)GB(j,k)+=du[j]*nodes(i,k);
    }
  }
  for(double v:GB)if(!std::isfinite(v))return IVC_UNRESOLVED;
  for(double v:gt)if(!std::isfinite(v))return IVC_UNRESOLVED;
  *ll_out=ll;
  std::copy(GB.begin(),GB.end(),gb_out);
  std::copy(gt.begin(),gt.end(),gt_out);
  return IVC_OK;
}
}
extern "C" uint32_t ivc_abi_version(void){return IVC_ABI_VERSION;}
extern "C" int ivc_binary_masked_score_v1(
 int p,int q,int n,int m,
 const double* B,size_t bl,const double* t,size_t tl,
 const int32_t* pat,size_t pl,const double* counts,size_t cl,
 const double* nodes,size_t nl,const double* weights,size_t wl,
 double* ll,double* gb,size_t gl,double* gt,size_t gtl) {
  if(p<1||q<1||n<1||m<1||!B||!t||!pat||!counts||!nodes||!weights||!ll||!gb||!gt)return IVC_INVALID;
  const auto product_ok=[](int a,int b,size_t len){
    return static_cast<size_t>(a)<=std::numeric_limits<size_t>::max()/static_cast<size_t>(b)
       && static_cast<size_t>(a)*static_cast<size_t>(b)==len;
  };
  if(!product_ok(p,q,bl)||!product_ok(n,p,pl)||!product_ok(m,q,nl)||
     gl!=bl||tl!=static_cast<size_t>(p)||gtl!=tl||cl!=static_cast<size_t>(n)||wl!=static_cast<size_t>(m))
    return IVC_INVALID;
  try {return masked_score({B,p,q},{t,p},{pat,n,p},{counts,n},{nodes,m,q},{weights,m},ll,gb,gt);}
  catch(const std::invalid_argument&){return IVC_INVALID;}
  catch(...){return IVC_INTERNAL;}
}
