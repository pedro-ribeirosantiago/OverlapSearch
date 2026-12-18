// C++ loops for GenOrd::contord and GenOrd::ordcont (df = Inf, Spearman = FALSE).
// Each cell probability is the same mvtnorm Fortran call (MVTDST, two bounded
// variables) that pmvt makes, and the moments follow R's order of operations,
// with long double sums as in R's sum().
// [[Rcpp::depends(mvtnorm)]]
#include <Rcpp.h>
#include <mvtnormAPI.h>
#include <cmath>
#include <cfloat>
using namespace Rcpp;

namespace {

// pmvt(lower, upper, delta = 0, corr, df = Inf) for two bounded variables
double cell(double lq, double uq, double lr, double ur, double rho) {
  const double tol = std::sqrt(DBL_EPSILON);
  double lo[2] = {lq, lr}, up[2] = {uq, ur};
  for (int a = 0; a < 2; ++a)
    if (std::fabs(lo[a] - up[a]) < tol * (std::fabs(lo[a]) + std::fabs(up[a])) || lo[a] == up[a])
      return 0.0;
  int infin[2];
  for (int a = 0; a < 2; ++a) {
    bool ninf = std::isinf(lo[a]) && lo[a] < 0, pinf = std::isinf(up[a]) && up[a] > 0;
    infin[a] = ninf && pinf ? -1 : ninf ? 0 : pinf ? 1 : 2;
    if (ninf) lo[a] = 0.0;
    if (pinf) up[a] = 0.0;
  }
  if (infin[0] < 0 && infin[1] < 0) return 1.0;
  int n = 2, nu = 0, maxpts = 25000, inform = 0, rnd = 1;
  double corr = rho, delta[2] = {0.0, 0.0}, abseps = 0.001, releps = 0.0, error = 0.0, value = 0.0;
  mvtnorm_C_mvtdst(&n, &nu, lo, up, infin, &corr, delta, &maxpts, &abseps, &releps,
                   &error, &value, &inform, &rnd);
  return value;
}

// sum() of doubles in R
inline double rsum(const double* x, int n) {
  long double s = 0.0;
  for (int i = 0; i < n; ++i) s += x[i];
  if (s > DBL_MAX) return R_PosInf;
  if (s < -DBL_MAX) return R_NegInf;
  return (double) s;
}

// Ordinal correlation of one pair; Lq, Lr include -Inf and Inf
double pair_correlation(const NumericVector& Lq, const NumericVector& Lr,
                        const NumericVector& sq, const NumericVector& sr, double rho) {
  const int kq = sq.size(), kr = sr.size();
  std::vector<double> p(kq * kr), t(std::max(kq, kr)), m(kq * kr);
  for (int i = 0; i < kq; ++i)
    for (int j = 0; j < kr; ++j)
      p[i + j * kq] = cell(Lq[i], Lq[i + 1], Lr[j], Lr[j + 1], rho);
  // apply(pij, 2, sum) and apply(pij, 1, sum)
  std::vector<double> col(kr), row(kq), tmp(kq > kr ? kq : kr);
  for (int j = 0; j < kr; ++j) col[j] = rsum(&p[j * kq], kq);
  for (int i = 0; i < kq; ++i) {
    for (int j = 0; j < kr; ++j) tmp[j] = p[i + j * kq];
    row[i] = rsum(tmp.data(), kr);
  }
  for (int j = 0; j < kr; ++j) t[j] = col[j] * sr[j];
  double my = rsum(t.data(), kr);
  for (int j = 0; j < kr; ++j) t[j] = col[j] * (sr[j] * sr[j]);
  double sigmay = std::sqrt(rsum(t.data(), kr) - my * my);
  for (int i = 0; i < kq; ++i) t[i] = row[i] * sq[i];
  double mx = rsum(t.data(), kq);
  for (int i = 0; i < kq; ++i) t[i] = row[i] * (sq[i] * sq[i]);
  double sigmax = std::sqrt(rsum(t.data(), kq) - mx * mx);
  for (int i = 0; i < kq; ++i)
    for (int j = 0; j < kr; ++j) m[i + j * kq] = (sq[i] * sr[j]) * p[i + j * kq];
  double muij = rsum(m.data(), kq * kr);
  double covxy = muij - mx * my;
  return covxy / (sigmax * sigmay);
}

NumericMatrix contord_matrix(const List& L, const List& S, const NumericMatrix& Sigma) {
  const int k = L.size();
  NumericMatrix out(k, k);
  for (int i = 0; i < k; ++i) out(i, i) = 1.0;
  for (int q = 0; q < k - 1; ++q)
    for (int r = q + 1; r < k; ++r) {
      // corr[upper.tri] of the transposed 2 x 2 matrix is Sigma[r, q]
      double v = pair_correlation(L[q], L[r], S[q], S[r], Sigma(r, q));
      out(q, r) = v;
      out(r, q) = v;  // forceSymmetric keeps the upper triangle
    }
  return out;
}

}  // namespace

// [[Rcpp::export]]
NumericMatrix contord_cpp(List L, List support, NumericMatrix Sigma) {
  return contord_matrix(L, support, Sigma);
}

// Iterations of ordcont after its checks; returns SigmaC, SigmaO and niter
// [[Rcpp::export]]
List ordcont_cpp(List L, List support, NumericMatrix Sigma0, double epsilon, int maxit) {
  const int k = L.size();
  NumericMatrix Sigma = clone(Sigma0), Sigmaold = clone(Sigma0);
  NumericMatrix Sigmaord = contord_matrix(L, support, Sigma0);
  NumericMatrix Sigmaordold = clone(Sigmaord);
  IntegerMatrix niter(k, k);
  for (int q = 0; q < k - 1; ++q)
    for (int r = q + 1; r < k; ++r) {
      if (Sigma0(q, r) == 0) { Sigma(q, r) = 0; continue; }
      int it = 0;
      while (std::fabs(Sigmaord(q, r) - Sigma0(q, r)) > epsilon && it < maxit) {
        if (Sigma0(q, r) * (Sigma0(q, r) / Sigmaordold(q, r)) >= 1) {
          double d = Sigma0(q, r) - Sigmaord(q, r);
          double sgn = d > 0 ? 1.0 : d < 0 ? -1.0 : 0.0;
          Sigma(q, r) = Sigmaold(q, r) * (1 + 0.1 * (1 - Sigmaold(q, r)) * sgn);
        } else {
          Sigma(q, r) = Sigmaold(q, r) * (Sigma0(q, r) / Sigmaord(q, r));
        }
        Sigma(r, q) = Sigma(q, r);
        if (!(std::fabs(Sigma(q, r)) <= 1)) stop("Correlation matrix not valid!");
        Sigmaord(r, q) = pair_correlation(L[q], L[r], support[q], support[r], Sigma(q, r));
        Sigmaord(q, r) = Sigmaord(r, q);
        Sigmaold(q, r) = Sigma(q, r);
        Sigmaold(r, q) = Sigmaold(q, r);
        ++it;
      }
      niter(q, r) = it;
      niter(r, q) = it;
    }
  return List::create(_["SigmaC"] = Sigma, _["SigmaO"] = Sigmaord, _["niter"] = niter);
}
