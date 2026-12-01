// Full Gaussian rectangle probabilities for complete binary patterns.
// Genz sequential conditioning with fixed positive uniform-cube quadrature.
// Pathwise reverse differentiation uses the same finite rule as the value.
// L is the lower Cholesky factor of Omega, with positive diagonal.
#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <limits>
#include <algorithm>
using namespace Rcpp;

// [[Rcpp::export]]
List cpp_binary_rectangle_likelihood(NumericMatrix L, NumericVector threshold,
                                    IntegerMatrix patterns, NumericVector counts,
                                    NumericMatrix nodes, NumericVector weights) {
  const int p = L.nrow(), nr = patterns.nrow(), M = nodes.nrow();
  if (p < 1 || nr < 1 || M < 1 || L.ncol() != p ||
      threshold.size() != p || patterns.ncol() != p ||
      counts.size() != nr || nodes.ncol() != p-1 || weights.size() != M)
    stop("Incompatible Gaussian rectangle dimensions");
  for (int j = 0; j < p; ++j) {
    if (!std::isfinite(threshold[j]) || !std::isfinite(L(j,j)) || L(j,j) <= 0)
      stop("Invalid Gaussian threshold or Cholesky diagonal");
    for (int k = 0; k < p; ++k)
      if (!std::isfinite(L(j,k)) || (k > j && L(j,k) != 0.0))
        stop("Expected finite lower triangular Cholesky factor");
  }
  for (double x : nodes) if (!std::isfinite(x) || x <= 0 || x >= 1)
    stop("Rectangle rule nodes must be in the open unit cube");
  double wsum = 0;
  for (double x : weights) {
    if (!std::isfinite(x) || x < 0) stop("Invalid rectangle quadrature weights");
    wsum += x;
  }
  if (!std::isfinite(wsum) || std::abs(wsum-1.0) > 1e-10)
    stop("Rectangle quadrature weights must sum to one");
  NumericVector lp(nr), gc(p);
  NumericMatrix gL(p,p);
  std::vector<double> d(p), a(p), z(p), rho(p), dzda(p), adj_z(p),
    adj_c(p), adj_L(static_cast<size_t>(p)*p), acc_c(p), acc_L(static_cast<size_t>(p)*p);
  double ll = 0;
  for (int r = 0; r < nr; ++r) {
    if (!std::isfinite(counts[r]) || counts[r] < 0 ||
        std::floor(counts[r]) != counts[r]) stop("Invalid pattern count");
    for (int j = 0; j < p; ++j) {
      if (patterns(r,j) != 0 && patterns(r,j) != 1)
        stop("Expected complete binary patterns");
      // v = D y <= D c, D_jj = 1 - 2 b_j.
      d[j] = 1.0 - 2.0 * patterns(r,j);
    }
    double top = -std::numeric_limits<double>::infinity(), total = 0;
    std::fill(acc_c.begin(), acc_c.end(), 0.0);
    std::fill(acc_L.begin(), acc_L.end(), 0.0);
    for (int m = 0; m < M; ++m) {
      if ((m & 4095) == 0) checkUserInterrupt();
      if (weights[m] == 0) continue;
      double logmass = std::log(weights[m]);
      for (int j = 0; j < p; ++j) {
        double u = d[j] * threshold[j];
        for (int k = 0; k < j; ++k) u -= d[j]*d[k]*L(j,k)*z[k];
        a[j] = u / L(j,j);
        const double lcdf = R::pnorm(a[j], 0.0, 1.0, true, true);
        const double lpdf = R::dnorm(a[j], 0.0, 1.0, true);
        if (!std::isfinite(a[j]) || !std::isfinite(lcdf))
          stop("Unresolved conditional rectangle probability");
        rho[j] = std::exp(lpdf-lcdf);
        logmass += lcdf;
        if (j < p-1) {
          const double lt = std::log(nodes(m,j));
          z[j] = R::qnorm(lt+lcdf, 0.0, 1.0, true, true);
          dzda[j] = std::exp(lt+lpdf-R::dnorm(z[j],0.0,1.0,true));
          if (!std::isfinite(z[j]) || !std::isfinite(dzda[j]))
            stop("Unresolved conditional rectangle quantile/derivative");
        }
      }
      if (!std::isfinite(logmass)) stop("Unresolved rectangle mass");
      // Reverse-mode derivative of log integrand. Transform back to the
      // original threshold and Cholesky coordinates including both signs.
      std::fill(adj_z.begin(), adj_z.end(), 0.0);
      std::fill(adj_L.begin(), adj_L.end(), 0.0);
      for (int j = p-1; j >= 0; --j) {
        const double bar = (rho[j] + (j < p-1 ? adj_z[j]*dzda[j] : 0.0)) / L(j,j);
        adj_c[j] = d[j] * bar;
        adj_L[static_cast<size_t>(j)*p+j] = -bar * a[j];
        for (int k = 0; k < j; ++k) {
          adj_L[static_cast<size_t>(j)*p+k] = -bar*z[k]*d[j]*d[k];
          adj_z[k] -= bar*d[j]*d[k]*L(j,k);
        }
      }
      if (logmass > top) {
        const double scale = std::exp(top-logmass);
        total *= scale;
        for (double& v : acc_c) v *= scale;
        for (double& v : acc_L) v *= scale;
        top = logmass;
      }
      const double v = std::exp(logmass-top);
      total += v;
      for (int j = 0; j < p; ++j) acc_c[j] += v*adj_c[j];
      for (size_t k = 0; k < acc_L.size(); ++k) acc_L[k] += v*adj_L[k];
    }
    if (!std::isfinite(top) || !std::isfinite(total) || total <= 0)
      stop("Rectangle rule failed");
    lp[r] = top + std::log(total);
    ll += counts[r] * lp[r];
    const double fac = counts[r]/total;
    for (int j = 0; j < p; ++j) {
      gc[j] += fac*acc_c[j];
      for (int k = 0; k <= j; ++k)
        gL(j,k) += fac*acc_L[static_cast<size_t>(j)*p+k];
    }
  }
  if (!std::isfinite(ll)) stop("Nonfinite rectangle log likelihood");
  for (double v : gc) if (!std::isfinite(v)) stop("Nonfinite rectangle threshold score");
  for (double v : gL) if (!std::isfinite(v)) stop("Nonfinite rectangle Cholesky score");
  return List::create(Named("loglik")=ll, Named("log_probability")=lp,
                      Named("grad_threshold")=gc, Named("grad_L")=gL);
}
