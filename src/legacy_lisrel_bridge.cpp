// GPL (>= 3). Thin R-only transition bridge; not a standalone CORE ABI.
// Historical implementation is kept byte-for-byte in legacy_fit_kernels.cpp.
#include <Rcpp.h>
Rcpp::List cpp_lisrel_loglik_and_grad(Rcpp::List, Rcpp::NumericVector);
extern "C" SEXP ivc_legacy_lisrel_score(SEXP descriptor, SEXP x) {
  BEGIN_RCPP
  return Rcpp::wrap(cpp_lisrel_loglik_and_grad(
    Rcpp::as<Rcpp::List>(descriptor), Rcpp::as<Rcpp::NumericVector>(x)));
  END_RCPP
}
