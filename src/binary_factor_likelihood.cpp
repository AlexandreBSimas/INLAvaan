// Full binary CFA likelihood, diagonal residual covariance.
// Fixed positive normal quadrature; the returned score differentiates the
// SAME finite quadrature objective. B = Lambda * lower_chol(Phi).
#include <Rcpp.h>
#include <cmath>
#include <limits>
#include <vector>
#include <algorithm>
using namespace Rcpp;

// [[Rcpp::export]]
List cpp_binary_factor_likelihood(NumericMatrix B, NumericVector threshold,
                                  NumericVector log_psi, IntegerMatrix patterns,
                                  NumericVector counts, NumericMatrix nodes,
                                  NumericVector weights) {
  const int p = B.nrow(), q = B.ncol(), nr = patterns.nrow(), M = nodes.nrow();
  if (p < 1 || q < 1 || nr < 1 || M < 1 || threshold.size() != p ||
      log_psi.size() != p || patterns.ncol() != p || counts.size() != nr ||
      nodes.ncol() != q || weights.size() != M)
    stop("Incompatible binary factor likelihood dimensions");
  for (double v : B) if (!std::isfinite(v)) stop("Nonfinite loading");
  for (double v : nodes) if (!std::isfinite(v)) stop("Nonfinite quadrature node");
  double wsum = 0.0;
  for (double w : weights) {
    if (!std::isfinite(w) || w < 0.0) stop("Invalid quadrature weight");
    wsum += w;
  }
  if (!std::isfinite(wsum) || std::abs(wsum - 1.0) > 1e-10)
    stop("Quadrature weights must sum to one");
  for (int r = 0; r < nr; ++r) {
    if (!std::isfinite(counts[r]) || counts[r] < 0.0 ||
        std::floor(counts[r]) != counts[r]) stop("Invalid pattern count");
    for (int j = 0; j < p; ++j)
      if (patterns(r,j) != 0 && patterns(r,j) != 1)
        stop("Expected complete binary patterns (0 or 1)");
  }
  std::vector<double> invsd(p);
  for (int j = 0; j < p; ++j) {
    if (!std::isfinite(threshold[j]) || !std::isfinite(log_psi[j]))
      stop("Nonfinite threshold or log variance");
    invsd[j] = std::exp(-0.5 * log_psi[j]);
    if (!std::isfinite(invsd[j]) || invsd[j] <= 0.0)
      stop("Residual scale outside numerical range");
  }
  // Cache both signs for every item/node. No R API calls on worker threads.
  NumericMatrix log0(M,p), log1(M,p), rho0(M,p), rho1(M,p), u(M,p);
  for (int j = 0; j < p; ++j) {
    for (int m = 0; m < M; ++m) {
      double a = -threshold[j];
      for (int k = 0; k < q; ++k) a += B(j,k) * nodes(m,k);
      a *= invsd[j];
      if (!std::isfinite(a)) stop("Nonfinite standardized probit predictor");
      u(m,j) = a;
      log0(m,j) = R::pnorm(-a, 0.0, 1.0, true, true);
      log1(m,j) = R::pnorm( a, 0.0, 1.0, true, true);
      const double ld = R::dnorm(a, 0.0, 1.0, true);
      rho0(m,j) = std::exp(ld - log0(m,j));
      rho1(m,j) = std::exp(ld - log1(m,j));
      if (!std::isfinite(rho0(m,j)) || !std::isfinite(rho1(m,j)))
        stop("Probit score outside numerical range");
    }
  }
  std::vector<double> lw(M), logw(M);
  for (int m = 0; m < M; ++m)
    logw[m] = weights[m] > 0 ? std::log(weights[m]) :
      -std::numeric_limits<double>::infinity();
  NumericVector lp(nr), gc(p), gv(p);
  NumericMatrix gB(p,q);
  double ll = 0.0;
  for (int r = 0; r < nr; ++r) {
    if ((r & 63) == 0) checkUserInterrupt();
    std::copy(logw.begin(), logw.end(), lw.begin());
    for (int j = 0; j < p; ++j) {
      for (int m = 0; m < M; ++m)
        lw[m] += patterns(r,j) == 1 ? log1(m,j) : log0(m,j);
    }
    const double top = *std::max_element(lw.begin(), lw.end());
    if (!std::isfinite(top)) stop("Binary pattern probability not resolved");
    double total = 0.0;
    for (int m = 0; m < M; ++m) {
      lw[m] = std::exp(lw[m] - top);
      total += lw[m];
    }
    lp[r] = top + std::log(total);
    if (counts[r] == 0.0) continue;
    ll += counts[r] * lp[r];
    const double fac = counts[r] / total;
    for (int j = 0; j < p; ++j) {
      const bool positive = patterns(r,j) == 1;
      const double sign = positive ? 1.0 : -1.0;
      double dc = 0.0, dv = 0.0;
      for (int m = 0; m < M; ++m) {
        const double rho = positive ? rho1(m,j) : rho0(m,j);
        const double score = fac * lw[m] * sign * rho;
        dc -= score * invsd[j];
        dv -= 0.5 * score * u(m,j);
        for (int k = 0; k < q; ++k)
          gB(j,k) += score * invsd[j] * nodes(m,k);
      }
      gc[j] += dc;
      gv[j] += dv;
    }
  }
  if (!std::isfinite(ll)) stop("Nonfinite full binary log likelihood");
  for (double v : gB) if (!std::isfinite(v)) stop("Nonfinite loading score");
  for (double v : gc) if (!std::isfinite(v)) stop("Nonfinite threshold score");
  for (double v : gv) if (!std::isfinite(v)) stop("Nonfinite residual score");
  return List::create(Named("loglik") = ll, Named("log_probability") = lp,
                      Named("grad_B") = gB, Named("grad_threshold") = gc,
                      Named("grad_log_psi") = gv);
}
