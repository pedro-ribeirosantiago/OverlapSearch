// Scores of all alternative assignments of one network in a single call, for
// compare.assignments() in Simulation1.R. Appended to ../02-Algorithms/Qorm.cpp
// by study1_enable_cpp(), so QormScorer is the same scorer prepare_qorm() uses.
// FuzzyMod follows prepare_fuzzy_cover_score() step by step: long double sums as
// in R's colSums, rowSums and sum, R's own round(), and the products of the
// reference BLAS dsyrk that tcrossprod() calls.
#include <R_ext/RS.h>

extern "C" double Rf_fround(double x, double digits);

struct FuzzyScorer {
  int n;
  std::vector<double> A, B;  // column-major n x n
  double total;

  explicit FuzzyScorer(const Rcpp::NumericMatrix& W) : n(W.nrow()), A(n * n), B(n * n) {
    for (int k = 0; k < n * n; ++k) A[k] = std::fabs(W[k]);
    std::vector<double> strength(n);
    for (int i = 0; i < n; ++i) {  // rowSums(A)
      long double s = 0.0;
      for (int j = 0; j < n; ++j) s += A[i + j * n];
      strength[i] = (double) s;
    }
    long double t = 0.0;  // sum(strength)
    for (int i = 0; i < n; ++i) t += strength[i];
    total = (double) t;
    for (int j = 0; j < n; ++j)
      for (int i = 0; i < n; ++i) B[i + j * n] = A[i + j * n] - (strength[i] * strength[j]) / total;
  }

  // cover: n x K 0/1 matrix with no empty column
  double score(const Rcpp::NumericMatrix& cover) const {
    const int K = cover.ncol();
    std::vector<double> w(n * K), r(n * K), T(n * n, 0.0);
    for (int g = 0; g < K; ++g)
      for (int i = 0; i < n; ++i) {
        if (!(cover(i, g) > 0)) { w[i + g * n] = 0.0; continue; }
        long double s = 0.0;  // colSums(A[group, ])[i]
        for (int j = 0; j < n; ++j) if (cover(j, g) > 0) s += A[j + i * n];
        w[i + g * n] = (double) s;
      }
    for (int i = 0; i < n; ++i) {
      long double s = 0.0;  // rowSums(weights)
      for (int g = 0; g < K; ++g) s += w[i + g * n];
      double tot = (double) s;
      if (tot > 0) {
        for (int g = 0; g < K; ++g) w[i + g * n] = w[i + g * n] / tot;
      } else if (i < K) {  // fallback rows, as in Simulation1.R
        for (int g = 0; g < K; ++g) w[i + g * n] = cover(i, g) > 0 ? 1.0 : 0.0;
      }
    }
    for (int k = 0; k < n * K; ++k) r[k] = Rf_fround(w[k], 2.0);
    // tcrossprod: dsyrk (upper triangle), then the lower triangle copied
    for (int j = 0; j < n; ++j)
      for (int l = 0; l < K; ++l) {
        double temp = r[j + l * n];
        if (temp != 0.0) for (int i = 0; i <= j; ++i) T[i + j * n] += temp * r[i + l * n];
      }
    for (int j = 0; j < n; ++j)
      for (int i = 0; i < j; ++i) T[j + i * n] = T[i + j * n];
    long double s = 0.0;  // sum(B * T)
    for (int k = 0; k < n * n; ++k) s += B[k] * T[k];
    return (double) s / total;
  }
};

// Validity as in compare.assignments(): no two identical communities, every item
// in 1 to max_memberships communities, no empty community.
static bool valid_cover(const Rcpp::NumericMatrix& cover, int max_memberships) {
  const int n = cover.nrow(), K = cover.ncol();
  for (int i = 0; i < n; ++i) {
    int m = 0;
    for (int g = 0; g < K; ++g) m += cover(i, g) > 0;
    if (m == 0 || m > max_memberships) return false;
  }
  for (int g = 0; g < K; ++g) {
    bool empty = true;
    for (int i = 0; i < n && empty; ++i) empty = !(cover(i, g) > 0);
    if (empty) return false;
    for (int h = 0; h < g; ++h) {
      bool same = true;
      for (int i = 0; i < n && same; ++i) same = (cover(i, g) > 0) == (cover(i, h) > 0);
      if (same) return false;
    }
  }
  return true;
}

// net: the network with a zero diagonal (as prepare_qorm); W: as given to
// prepare_fuzzy_cover_score; edits: cells (1-based) switched in each alternative.
// [[Rcpp::export]]
Rcpp::List study1_score_alternatives(Rcpp::NumericMatrix net, Rcpp::NumericMatrix W,
                                     Rcpp::LogicalMatrix truth, Rcpp::List edits,
                                     int max_memberships, double c, double beta,
                                     double lambda, double mu) {
  const int n = truth.nrow(), K = truth.ncol();
  if (net.nrow() != n || W.nrow() != n) Rcpp::stop("The network and assignment sizes differ.");
  QormScorer orm(net);
  FuzzyScorer fuzzy(W);
  Rcpp::NumericMatrix cover(n, K);
  for (int k = 0; k < n * K; ++k) cover[k] = truth[k] == TRUE ? 1.0 : 0.0;
  Rcpp::NumericVector planted = Rcpp::NumericVector::create(
    orm.score(cover, c, beta, lambda, mu)[0], fuzzy.score(cover));
  const R_xlen_t m = edits.size();
  Rcpp::LogicalVector valid(m);
  Rcpp::NumericVector orm_scores(m, NA_REAL), fuzzy_scores(m, NA_REAL);
  for (R_xlen_t a = 0; a < m; ++a) {
    Rcpp::IntegerVector cells = edits[a];
    // alternative[edits] <- !alternative[edits]
    for (int idx : cells) cover[idx - 1] = truth[idx - 1] == TRUE ? 0.0 : 1.0;
    valid[a] = valid_cover(cover, max_memberships);
    if (valid[a]) {
      orm_scores[a] = orm.score(cover, c, beta, lambda, mu)[0];
      fuzzy_scores[a] = fuzzy.score(cover);
    }
    for (int idx : cells) cover[idx - 1] = truth[idx - 1] == TRUE ? 1.0 : 0.0;
  }
  return Rcpp::List::create(Rcpp::_["planted"] = planted, Rcpp::_["valid"] = valid,
                            Rcpp::_["ORM"] = orm_scores, Rcpp::_["FuzzyMod"] = fuzzy_scores);
}
