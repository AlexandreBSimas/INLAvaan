// SPDX-License-Identifier: GPL-3.0-or-later
// Development opt-in only; accepted v1 guarded score, no experimental stable dispatch.
#include <Rcpp.h>
#include "inlavaan/core.h"
#include <type_traits>
static_assert(std::is_same<int,int32_t>::value,"R integer ABI mismatch");
extern "C" SEXP _INLAvaan_ivc_snapshot_score(SEXP bs,SEXP ts,SEXP ps,SEXP cs,SEXP zs,SEXP ws) {
 BEGIN_RCPP
 Rcpp::NumericMatrix B(bs),z(zs);
 Rcpp::NumericVector t(ts),c(cs),w(ws);
 Rcpp::IntegerMatrix pat(ps);
 const int p=B.nrow(),q=B.ncol(),n=pat.nrow(),m=z.nrow();
 if(p<1||q<1||n<1||m<1||pat.ncol()!=p||z.ncol()!=q||t.size()!=p||c.size()!=n||w.size()!=m)Rcpp::stop("Invalid snapshot dimensions");
 if(double(p)*m*(double(n)+q)>1e8||double(p)*m>262144||double(n)*m>2000000||B.size()>262144||pat.size()>262144||z.size()>262144)
   return Rcpp::List::create(Rcpp::_["ok"]=false,Rcpp::_["snapshot_status"]=4);
 Rcpp::checkUserInterrupt(); // synchronous bounded kernel, no mid-call R API
 Rcpp::NumericMatrix gb(p,q);Rcpp::NumericVector gt(p);double ll=0;
 int status=ivc_binary_masked_score_v1(p,q,n,m,B.begin(),B.size(),t.begin(),t.size(),pat.begin(),pat.size(),c.begin(),c.size(),z.begin(),z.size(),w.begin(),w.size(),&ll,gb.begin(),gb.size(),gt.begin(),gt.size());
 Rcpp::checkUserInterrupt();
 if(status!=IVC_OK)return Rcpp::List::create(Rcpp::_["ok"]=false,Rcpp::_["snapshot_status"]=status);
 return Rcpp::List::create(Rcpp::_["ok"]=true,Rcpp::_["snapshot_status"]=0,Rcpp::_["loglik"]=ll,Rcpp::_["grad_B"]=gb,Rcpp::_["grad_threshold"]=gt);
 END_RCPP
}
