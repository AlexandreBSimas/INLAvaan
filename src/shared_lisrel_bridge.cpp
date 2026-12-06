// GPL-3.0-or-later. R adapter only. Standalone private licensed closure
// is staged by the exact-source receiving job; ordinary builds fail closed.
#include <Rcpp.h>
#if __has_include("shared_lisrel/include/inlavaan/lisrel_eval_s1.h")
#include "shared_lisrel/include/inlavaan/lisrel_eval_s1.h"
#include "shared_lisrel/include/inlavaan/lisrel_fit_s1.h"
#include <vector>
#include <algorithm>
#include <memory>
#include <cmath>
using namespace Rcpp;
namespace {
struct Mat {
  std::vector<double> val;
  std::vector<uint32_t> pos,par;
  ivc_lisrel_matrix_s1 d{};
  void fill(const List& a) {
    int nr=as<int>(a["nrow"]),nc=as<int>(a["ncol"]);
    if(nr<0||nc<0||nr>256||nc>256) stop("CORE matrix dimensions");
    val=as<std::vector<double>>(a["values"]);
    IntegerVector i=a["free_pos_idx"],j=a["free_x_idx"];
    if(i.size()!=j.size()||val.size()!=size_t(nr)*nc) stop("CORE matrix shape");
    for(R_xlen_t k=0;k<i.size();++k) {
      if(i[k]<1||j[k]<1) stop("CORE matrix index");
      pos.push_back(uint32_t(i[k]-1));par.push_back(uint32_t(j[k]-1));
    }
    d={uint32_t(nr),uint32_t(nc),val.data(),val.size(),pos.data(),par.data(),pos.size()};
  }
};
struct Pat {
  std::vector<uint32_t> obs;
  std::vector<double> cov,mean;
  ivc_lisrel_pattern_s1 d{};
  void fill(const LogicalVector& mask, const NumericVector& S,
            const NumericVector& M,double n,bool means) {
    if(!std::isfinite(n)||n<1||n!=std::floor(n)||n>9007199254740991.0) stop("CORE frequency");
    for(R_xlen_t i=0;i<mask.size();++i) {if(mask[i]==NA_LOGICAL)stop("CORE NA mask");if(mask[i])obs.push_back(uint32_t(i));}
    if(obs.empty()||S.size()!=R_xlen_t(obs.size()*obs.size())||(means&&M.size()!=R_xlen_t(obs.size())))stop("CORE pattern shape");
    cov.assign(S.begin(),S.end());if(means)mean.assign(M.begin(),M.end());
    d={uint64_t(n),uint32_t(obs.size()),obs.data(),cov.data(),means?mean.data():nullptr};
  }
};
struct Group {
  Mat lambda,theta,psi,beta,nu,alpha;
  std::vector<Pat> pats;
  std::vector<ivc_lisrel_pattern_s1> pd;
  ivc_lisrel_group_s1 d{};
  void fill(const List& a) {
    List m=a["matrices"];
    lambda.fill(m["lambda"]);theta.fill(m["theta"]);psi.fill(m["psi"]);
    bool hb=as<bool>(a["has_beta"]),hm=as<bool>(a["has_mean"]);
    if(hb)beta.fill(m["beta"]);if(hm){nu.fill(m["nu"]);alpha.fill(m["alpha"]);}
    auto p=lambda.d.rows,q=lambda.d.cols;
    if(as<bool>(a["has_missing"])) {
      List pp=a["missing"];pats.resize(pp.size());
      for(R_xlen_t k=0;k<pp.size();++k) {
        List pat=pp[k];
        LogicalVector mask=pat["var_idx"];if(mask.size()!=p)stop("CORE mask length");
        pats[k].fill(mask,pat["SY_values"],pat["MY"],as<double>(pat["freq"]),hm);
      }
    } else {
      pats.resize(1);
      NumericVector mean=hm?as<NumericVector>(a["sample_mean"]):NumericVector(0);
      pats[0].fill(LogicalVector(p,true),a["sample_cov"],mean,as<double>(a["nobs"]),hm);
    }
    for(auto& pat:pats)pd.push_back(pat.d);
    d={p,q,uint32_t(hb),uint32_t(hm),lambda.d,theta.d,psi.d,beta.d,nu.d,alpha.d,pd.data(),pd.size(),as<double>(a["loglik_x"])};
  }
};
struct Target {
  ivc_lisrel_target_s1* ptr=nullptr;
  uint64_t size=0,k=0;
  std::vector<uint32_t> p;
  ~Target(){ivc_lisrel_destroy_s1(&ptr);}
};
Target& target(SEXP x) {
  if(TYPEOF(x)!=EXTPTRSXP||R_ExternalPtrTag(x)!=Rf_install("ivc_shared_lisrel_s1")||!R_ExternalPtrAddr(x))stop("invalid shared CORE target");
  return *static_cast<Target*>(R_ExternalPtrAddr(x));
}
void require_ok(int rc,const char* stage){if(rc)stop("CORE %s status %d",stage,rc);}
}
extern "C" SEXP ivc_shared_lisrel_create(SEXP desc) {
 BEGIN_RCPP
 List a(desc),gs=a["groups"]; NumericVector x=a["x_free_start"];
 if(gs.size()<1||gs.size()>128||x.size()<1||x.size()>4096)stop("CORE descriptor bounds");
 std::vector<Group> store(gs.size());std::vector<ivc_lisrel_group_s1> d;
 std::unique_ptr<Target> t(new Target());t->k=x.size();
 for(R_xlen_t g=0;g<gs.size();++g){store[g].fill(gs[g]);d.push_back(store[g].d);t->p.push_back(store[g].d.p);}
 ivc_lisrel_desc_s1 v{1,sizeof(v),uint32_t(x.size()),0,d.data(),d.size()};
 require_ok(ivc_lisrel_create_s1(&v,&t->ptr),"create");
 require_ok(ivc_lisrel_size_s1(t->ptr,&t->size),"size");
 XPtr<Target> xp(t.get(),true,Rf_install("ivc_shared_lisrel_s1"));t.release();return xp;
 END_RCPP
}
extern "C" SEXP ivc_shared_lisrel_eval(SEXP ptr,SEXP x_) {
 BEGIN_RCPP
 Target& t=target(ptr);NumericVector x(x_);
 if(uint64_t(x.size())!=t.k)stop("CORE x length");
 NumericVector buf(t.size);
 int rc=ivc_lisrel_eval_s1(t.ptr,x.begin(),t.k,buf.begin(),t.size);
 if(rc==3)return List::create(Named("loglik")=-1e40,Named("grad")=NumericVector(t.k,NA_REAL),Named("status")=rc);
 require_ok(rc,"eval");
 NumericVector grad(t.k);std::copy_n(buf.begin()+1,t.k,grad.begin());
 List moments(t.p.size());uint64_t off=1+t.k;
 for(size_t g=0;g<t.p.size();++g){uint32_t p=t.p[g];NumericVector mu(p);NumericMatrix S(p,p);
 std::copy_n(buf.begin()+off,p,mu.begin());off+=p;std::copy_n(buf.begin()+off,size_t(p)*p,S.begin());off+=size_t(p)*p;
 moments[g]=List::create(Named("mean")=mu,Named("cov")=S);}
 return List::create(Named("loglik")=buf[0],Named("grad")=grad,Named("moments")=moments,Named("status")=0);
 END_RCPP
}
extern "C" SEXP ivc_shared_lisrel_fit(SEXP ptr,SEXP x_,SEXP active_) {
 BEGIN_RCPP
 Target& t=target(ptr);NumericVector x(x_);IntegerVector idx(active_);
 if(uint64_t(x.size())!=t.k||idx.size()<1||idx.size()>512)stop("CORE ML dimensions");
 std::vector<uint32_t> active;for(int j:idx){if(j<1||uint64_t(j)>t.k)stop("CORE active index");active.push_back(j-1);}
 uint32_t n=active.size();ivc_lisrel_fit_control_s1 ctl{1,sizeof(ctl),200,40,10,0,100000,1e-6,1e-5};
 ivc_lisrel_fit_info_s1 info{1,sizeof(info),0,0,0,0};
 NumericVector out(1+t.k+n+uint64_t(n)*n);Rcpp::checkUserInterrupt();
 int rc=ivc_lisrel_fit_s1(t.ptr,x.begin(),t.k,active.data(),n,&ctl,&info,out.begin(),out.size());Rcpp::checkUserInterrupt();
 require_ok(rc,"physical ML fit");
 return List::create(Named("output")=out,Named("iterations")=info.iterations,Named("calls")=double(info.calls),Named("stationarity")=info.stationarity);
 END_RCPP
}
#else
extern "C" SEXP ivc_shared_lisrel_create(SEXP) {Rf_error("shared CORE source closure is not staged in this build");return R_NilValue;}
extern "C" SEXP ivc_shared_lisrel_eval(SEXP,SEXP) {Rf_error("shared CORE source closure is not staged in this build");return R_NilValue;}
extern "C" SEXP ivc_shared_lisrel_fit(SEXP,SEXP,SEXP) {Rf_error("shared CORE source closure is not staged in this build");return R_NilValue;}
#endif
