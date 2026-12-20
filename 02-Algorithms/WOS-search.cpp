// C++ version of the WOS search loop in WOS.R (wos_vns and wos_best_bipartition).
// model.R compiles it together with Qorm.cpp (it uses QormScorer). Moves, order, ties, budget and random
// numbers are those of WOS.R, so both return the same cover. A community is a bit mask (item 1 = lowest
// bit), so at most 64 items; model.R uses WOS.R for larger networks.
#include <R_ext/Random.h>
#include <cstdint>
#include <map>

typedef std::vector<uint64_t> WosCover;

// Read membership bits directly, including singletons for any unassigned nodes.
struct WosMembership {
  int n;
  const WosCover& groups;
  int nrow() const { return n; }
  int ncol() const { return static_cast<int>(groups.size()); }
  bool operator()(int i, int g) const { return (groups[g] >> i) & 1; }
};

struct WosSearch {
  int n, budget, used, max_groups;
  uint64_t active;
  double c, beta, lambda, mu, tolerance, not_computed;
  QormScorer& scorer;
  const Rcpp::NumericMatrix& B;
  WosCover best; double best_value;

  WosSearch(QormScorer& s, const Rcpp::NumericMatrix& B_) : n(s.n), used(0), active(0), scorer(s), B(B_), best_value(0) {}

  static WosCover canonical(const WosCover& M) {
    WosCover out;
    out.reserve(M.size());
    for (uint64_t g : M) if (g) out.push_back(g);
    std::sort(out.begin(), out.end());
    return out;
  }
  double value_of(const WosCover& M0) {
    WosCover M = canonical(M0);
    std::string key;
    if (!M.empty()) key.assign(reinterpret_cast<const char*>(M.data()),M.size()*sizeof(uint64_t));
    auto& cache = scorer.cover_scores;
    auto found = cache.find(key);
    if (found != cache.end()) return found->second;
    uint64_t covered = 0;
    for (uint64_t g : M) covered |= g;
    for (int i = 0; i < n; ++i) if (!(covered >> i & 1)) M.push_back(uint64_t(1) << i);
    WosMembership X{n,M};
    double value = 2.0 * n * scorer.score(X, c, beta, lambda, mu)[0];
    if (std::isnan(value)) value = not_computed;
    if (!std::isfinite(value)) Rcpp::stop("Nonfinite Qorm score.");
    if (cache.size() >= 32768) cache.clear();
    cache.emplace(std::move(key),value);
    return value;
  }
  bool valid(const WosCover& M) const {
    uint64_t covered = 0, twice = 0, three = 0;
    for (uint64_t g : M) {
      if (max_groups==3 && (three & g)) return false;
      three |= twice & g;
      twice |= covered & g;
      covered |= g;
    }
    if (covered != active) return false;
    if (max_groups!=3) for (int i = 0; i < n; ++i) {
      int held = 0;
      for (uint64_t g : M) held += g >> i & 1;
      if (held > max_groups) return false;
    }
    for (size_t a = 0; a < M.size(); ++a) if (M[a])
      for (size_t b = a + 1; b < M.size(); ++b) if (M[a] == M[b]) return false;
    return true;
  }
  void consider(const WosCover& M) {
    if (used >= budget || !valid(M)) return;
    ++used;
    double value = value_of(M);
    if (value > best_value + tolerance) { best = M; best_value = value; }
  }
  // Half of community g, as in wos_split(); 0 if it has fewer than two members.
  uint64_t split(uint64_t g) const {
    std::vector<int> m;
    for (int i = 0; i < n; ++i) if (g >> i & 1) m.push_back(i);
    if (m.size() < 2) return 0;
    int s1 = m[0], s2 = m[1];
    double weakest = B(s1, s2);
    for (int i : m) for (int j : m) if (i < j && B(i, j) < weakest) { weakest = B(i, j); s1 = i; s2 = j; }
    std::vector<int> left(1, s1), right(1, s2);
    for (int i : m) {
      if (i == s1 || i == s2) continue;
      long double a = 0, b = 0;  // R's sum() accumulates in long double
      for (int j : left) a += B(i, j);
      for (int j : right) b += B(i, j);
      if ((double) a >= (double) b) left.push_back(i); else right.push_back(i);
    }
    uint64_t half = 0;
    for (int i : left) half |= uint64_t(1) << i;
    return half;
  }
  void descend(WosCover& M, double& value) {
    while (used < budget) {
      Rcpp::checkUserInterrupt();
      best = M; best_value = value;
      int K = M.size();
      for (int k = 0; k < K; ++k) for (int i = 0; i < n; ++i) if (active >> i & 1) {   // (a) one membership
        WosCover P = M; P[k] ^= uint64_t(1) << i; consider(P);
      }
      if (best_value > value + tolerance) { M = canonical(best); value = best_value; continue; }
      for (int from = 0; from < K && used < budget; ++from)                            // (b) move one item
        for (int to = 0; to < K; ++to) {
          uint64_t movable = M[from] & ~M[to];
          for (int i = 0; i < n; ++i) if (movable >> i & 1) {
            WosCover P = M; P[from] ^= uint64_t(1) << i; P[to] |= uint64_t(1) << i; consider(P);
          }
        }
      if (best_value > value + tolerance) { M = canonical(best); value = best_value; continue; }
      for (int k = 0; k < K && used < budget; ++k) {                                   // (c) split or merge
        uint64_t half = split(M[k]);
        if (half) { WosCover P = M; P[k] &= ~half; P.push_back(half); consider(P); }
        for (int j = k + 1; j < K; ++j) { WosCover P = M; P[k] |= P[j]; P[j] = 0; consider(P); }
      }
      if (best_value <= value + tolerance) return;
      M = canonical(best); value = best_value;
    }
  }
  // One random single-membership change, uniformly among the valid ones (sample.int(m, 1)).
  WosCover random_step(const WosCover& M) const {
    std::vector<WosCover> proposals;
    for (size_t k = 0; k < M.size(); ++k) for (int i = 0; i < n; ++i) if (active >> i & 1) {
      WosCover P = M; P[k] ^= uint64_t(1) << i;
      if (valid(P)) proposals.push_back(canonical(P));
    }
    if (proposals.empty()) return M;
    return proposals[(size_t) R_unif_index((double) proposals.size())];
  }
};

// [[Rcpp::export]]
Rcpp::List wos_cpp_vns(SEXP scorer, Rcpp::LogicalMatrix start, Rcpp::NumericMatrix B, Rcpp::LogicalVector active,
                       int max_groups, int budget, int shakes, double c, double beta, double lambda, double mu,
                       double tolerance, double not_computed) {
  Rcpp::XPtr<QormScorer> s(scorer);
  const std::vector<double> settings{c,beta,lambda,mu,not_computed};
  if (s->score_settings != settings) {
    s->cover_scores.clear();
    s->score_settings = settings;
  }
  WosSearch w(*s, B);
  w.max_groups = max_groups; w.budget = budget; w.c = c; w.beta = beta; w.lambda = lambda; w.mu = mu;
  w.tolerance = tolerance; w.not_computed = not_computed;
  for (int i = 0; i < w.n; ++i) if (active[i]) w.active |= uint64_t(1) << i;
  WosCover M(start.ncol(), 0);
  for (int k = 0; k < start.ncol(); ++k) for (int i = 0; i < w.n; ++i) if (start(i, k)) M[k] |= uint64_t(1) << i;
  M = WosSearch::canonical(M);
  double value = w.value_of(M);
  w.descend(M, value);
  int k = 2;
  while (w.used < budget && k <= shakes) {
    WosCover P = M;
    for (int step = 0; step < k; ++step) {
      WosCover next = w.random_step(P);
      if (next == P) break;
      P = next;
    }
    if (P != M) {
      ++w.used;
      double local = w.value_of(P);
      w.descend(P, local);
      if (local > value + tolerance) { M = P; value = local; k = 2; continue; }
    }
    ++k;
  }
  Rcpp::LogicalMatrix out(w.n, M.size());
  for (size_t g = 0; g < M.size(); ++g) for (int i = 0; i < w.n; ++i) out(i, g) = (M[g] >> i & 1) != 0;
  return Rcpp::List::create(Rcpp::Named("M") = out, Rcpp::Named("value") = value, Rcpp::Named("used") = w.used);
}

// Best modularity bipartition (both halves with at least two members), as in wos_best_bipartition():
// positions, within `members`, of one half.
// [[Rcpp::export]]
Rcpp::IntegerVector wos_cpp_bipartition(Rcpp::IntegerVector members, Rcpp::NumericMatrix B) {
  int m = members.size(), pick = 0;
  double best = R_NegInf;
  for (int code = 1; code < (1 << (m - 1)); ++code) {
    std::vector<int> side[2];
    side[0].push_back(members[0] - 1);
    for (int b = 0; b < m - 1; ++b) side[code >> b & 1].push_back(members[b + 1] - 1);
    if (side[0].size() < 2 || side[1].size() < 2) continue;
    double part[2];
    for (int h = 0; h < 2; ++h) {
      long double t = 0;
      for (int j : side[h]) for (int i : side[h]) t += B(i, j);
      part[h] = (double) t;
    }
    if (part[0] + part[1] > best) { best = part[0] + part[1]; pick = code; }
  }
  std::vector<int> half;
  for (int b = 0; b < m - 1; ++b) if (pick >> b & 1) half.push_back(members[b + 1]);
  return Rcpp::wrap(half);
}
