// C++ version of the Qorm in R/Qorm.R (modularity + standardized network
// loadings), used by prepare_qorm() to score community assignments during the
// WOS search.
// The network loadings follow net.loads(loading.method = "revised") of the
// EGAnet package (Golino & Christensen; AGPL (>= 3)), including the signs of
// its obtain_signs(), for the revised network loadings of Christensen et al.
// (2025). The values equal EGAnet's $std and the R version prepare_qorm_r(),
// which calls EGAnet::net.loads() (checked in the package tests).
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <unordered_map>
#include <vector>

struct QormScorer {
  int n;
  std::vector<double> W, B;  // column-major n x n
  double total;
  std::unordered_map<std::string, std::vector<double>> saved;  // loadings by primary community assignment
  std::unordered_map<std::string, std::vector<double>> saved_floor;  // loadings with the floor
  // Floor of 1 in the radicand of the network loading denominator (applied
  // after the loadings): 0 none, 1 all loadings, 2 overlapping-as-member
  // loading only.
  static const int floor_mode = 1;

  QormScorer(const Rcpp::NumericMatrix& net) : n(net.nrow()), W(n * n), B(n * n), total(0) {
    std::vector<double> strength(n, 0.0);
    for (int j = 0; j < n; ++j)
      for (int i = 0; i < n; ++i) {
        double w = (i == j) ? 0.0 : net(i, j);
        W[i + j * n] = w;
        strength[i] += std::fabs(w);
      }
    for (int i = 0; i < n; ++i) total += strength[i];
    if (total <= 0) Rcpp::stop("Qorm requires a network with at least one edge.");
    for (int j = 0; j < n; ++j)
      for (int i = 0; i < n; ++i)
        B[i + j * n] = std::fabs(W[i + j * n]) - strength[i] * strength[j] / total;
  }

  // n x K absolute standardized loadings on the primary community assignment
  // `primary` (0-based).
  const std::vector<double>& loadings(const std::vector<int>& primary, int K) {
    std::string key;
    key.reserve(n * 3);
    for (int i = 0; i < n; ++i) { key += std::to_string(primary[i]); key += ','; }
    key += std::to_string(K);
    auto found = saved.find(key);
    if (found != saved.end()) return found->second;

    std::vector<double> L(n * K, 0.0);
    std::vector<std::vector<int>> members(K);
    for (int i = 0; i < n; ++i) members[primary[i]].push_back(i);
    int present = 0;
    for (int h = 0; h < K; ++h) if (!members[h].empty()) ++present;
    if (present < n) {
      std::vector<double> sign(n, 1.0), sums(K, 0.0);
      // Within-community loadings, with the signs of EGAnet's obtain_signs().
      for (int h = 0; h < K; ++h) {
        const std::vector<int>& m = members[h];
        int p = m.size();
        if (!p) continue;
        std::vector<double> sub(p * p), s(p, 1.0), rows(p);
        for (int b = 0; b < p; ++b)
          for (int a = 0; a < p; ++a) sub[a + b * p] = W[m[a] + m[b] * n];
        auto row_sums = [&]() {
          for (int a = 0; a < p; ++a) {
            double t = 0;
            for (int b = 0; b < p; ++b) t += sub[a + b * p];
            rows[a] = t;
          }
        };
        row_sums();
        for (int guard = 0; guard < 10000; ++guard) {
          int low = 0;
          for (int a = 1; a < p; ++a) if (rows[a] < rows[low]) low = a;
          if (!(rows[low] < 0)) break;
          for (int b = 0; b < p; ++b) { double v = -sub[low + b * p]; sub[low + b * p] = v; sub[b + low * p] = v; }
          s[low] = -s[low];
          row_sums();
        }
        double total_sign = 0;
        for (int a = 0; a < p; ++a) total_sign += s[a];
        if (total_sign < 0) for (int a = 0; a < p; ++a) s[a] = -s[a];
        for (int b = 0; b < p; ++b) {
          double col = 0;
          for (int a = 0; a < p; ++a) col += sub[a + b * p];
          double value = col / (p - 1) * p;  // NaN for a one-item community, as in EGAnet
          L[m[b] + h * n] = value;
          if (!std::isnan(value)) sums[h] += std::fabs(value);
          sign[m[b]] = s[b];
        }
      }
      // Cross-loadings: sums of sign-adjusted edges to the other communities.
      if (present > 1)
        for (int h = 0; h < K; ++h)
          for (int i : members[h])
            for (int c = 0; c < K; ++c) {
              if (c == h || members[c].empty()) continue;
              double t = 0;
              for (int k : members[c]) t += sign[k] * sign[i] * W[k + i * n];
              L[i + c * n] = t;
            }
      for (int h = 0; h < K; ++h) {
        if (members[h].empty()) continue;
        double scale = std::pow(sums[h], 1.0 / std::log(2.0 * members[h].size()));
        for (int i = 0; i < n; ++i) {
          if (members[primary[i]].empty()) continue;
          double v = std::fabs(sign[i] * L[i + h * n] / scale);
          L[i + h * n] = std::isfinite(v) ? v : 0.0;
        }
      }
      // Floor factor per community (outside the loading formula): min(1, T_h)^(1/ln 2m_h).
      std::vector<double> F = L;
      for (int h = 0; h < K; ++h) {
        if (members[h].size() < 2) continue;
        double f = std::pow(std::min(1.0, sums[h]), 1.0 / std::log(2.0 * members[h].size()));
        for (int i = 0; i < n; ++i) F[i + h * n] *= f;
      }
      saved_floor.emplace(key, std::move(F));
    } else {
      saved_floor.emplace(key, L);
    }
    return saved.emplace(key, std::move(L)).first->second;
  }

  const std::vector<double>& floored(const std::vector<int>& primary, int K) {
    loadings(primary, K);
    std::string key;
    for (int i = 0; i < n; ++i) { key += std::to_string(primary[i]); key += ','; }
    key += std::to_string(K);
    return saved_floor.find(key)->second;
  }

  // Returns Qorm, Q_p, summed overlapping-as-member loadings, extra
  // memberships, expected leakage, misplacement penalty (the last four before
  // weighting).
  std::vector<double> score(const Rcpp::NumericMatrix& M, double tau, double lambda) {
    if (M.nrow() != n) Rcpp::stop("The membership matrix needs one row per item.");
    int K = M.ncol();
    std::vector<int> mem(n, 0), primary(n, -1);
    for (int i = 0; i < n; ++i)
      for (int g = 0; g < K; ++g)
        if (M(i, g) > 0) { ++mem[i]; if (primary[i] < 0) primary[i] = g; }
    for (int i = 0; i < n; ++i) if (!mem[i]) Rcpp::stop("Every item needs at least one community.");
    bool overlap = false;
    for (int i = 0; i < n; ++i) if (mem[i] > 1) overlap = true;
    if (overlap) {
      // Primary community assignment: each overlapping node is assigned to the
      // community to which it provides the most node-specific modularity
      // contribution; ties go to the community whose first member comes first
      // (independent of the order of the communities).
      std::vector<int> first(K, n);
      for (int g = 0; g < K; ++g)
        for (int j = 0; j < n; ++j) if (M(j, g) > 0) { first[g] = j; break; }
      std::vector<double> t(K);
      for (int i = 0; i < n; ++i) {
        if (mem[i] < 2) continue;
        double best = R_NegInf;
        for (int g = 0; g < K; ++g) {
          if (!(M(i, g) > 0)) continue;
          t[g] = 0;
          for (int j = 0; j < n; ++j) if (M(j, g) > 0) t[g] += B[i + j * n];
          if (t[g] > best) best = t[g];
        }
        int pick = -1;
        for (int g = 0; g < K; ++g)
          if (M(i, g) > 0 && t[g] >= best - 1e-12 && (pick < 0 || first[g] < first[pick])) pick = g;
        primary[i] = pick;
      }
    }
    double modularity = 0;
    for (int j = 0; j < n; ++j)
      for (int i = 0; i < n; ++i) if (primary[i] == primary[j]) modularity += B[i + j * n];
    modularity /= total;
    // Loadings on a community with fewer than two primary members are set to
    // 0 (its within-community loading is 0/0), so a membership in it adds no
    // overlapping-as-member loading and still adds the overlap penalty tau
    // (as in Qorm.R).
    std::vector<int> size(K, 0);
    for (int i = 0; i < n; ++i) ++size[primary[i]];
    std::vector<char> coreless(K, 0);
    bool any_coreless = false;
    for (int g = 0; g < K; ++g) if (size[g] < 2) { coreless[g] = 1; any_coreless = true; }
    double loading = 0, expected = 0, misplaced = 0, extra = 0;
    for (int i = 0; i < n; ++i) extra += mem[i] - 1;
    if (overlap) {
      std::vector<double> L = floor_mode == 1 ? floored(primary, K) : loadings(primary, K);
      if (any_coreless)
        for (int g = 0; g < K; ++g)
          if (coreless[g]) for (int i = 0; i < n; ++i) L[i + g * n] = 0.0;
      std::vector<double> own(K, 0.0), back(K * K, 0.0);
      for (int g = 0; g < K; ++g) {
        std::vector<int> ref;
        for (int i = 0; i < n; ++i) if (primary[i] == g && mem[i] == 1) ref.push_back(i);
        if (ref.empty()) for (int i = 0; i < n; ++i) if (primary[i] == g) ref.push_back(i);
        if (ref.empty()) continue;
        for (int i : ref) own[g] += L[i + g * n];
        own[g] /= ref.size();
        for (int h = 0; h < K; ++h) {
          if (h == g) continue;
          double t = 0;
          for (int i : ref) t += L[i + h * n];
          back[g + h * K] = t / ref.size();
        }
      }
      // cross[h + g * K]: sum of B between the primary members of h and g
      // (positive when merging them raises modularity).
      std::vector<double> cross(K * K, 0.0);
      for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) cross[primary[i] + primary[j] * K] += B[i + j * n];
      for (int i = 0; i < n; ++i) {
        if (mem[i] < 2) continue;
        for (int h = 0; h < K; ++h) {
          if (!(M(i, h) > 0) || h == primary[i]) continue;
          // Overlapping-as-member loading: i's loading on h when i is
          // temporarily assigned exclusively to h (same revised loadings, i
          // counted in h's total).
          std::vector<int> moved = primary;
          moved[i] = h;
          if (!coreless[h]) {
            double guest = (floor_mode ? floored(moved, K) : loadings(moved, K))[i + h * n];
            // Limited at the loading after any community i does not belong to,
            // and that is more connected to h than expected by chance, is
            // merged into h (so splitting a community cannot inflate it).
            for (int g = 0; g < K; ++g) {
              if (M(i, g) > 0 || size[g] == 0) continue;
              if (2 * cross[h + g * K] <= 1e-12 * total) continue;
              std::vector<int> merged = moved;
              for (int j = 0; j < n; ++j) if (primary[j] == g) merged[j] = h;
              guest = std::min(guest, (floor_mode ? floored(merged, K) : loadings(merged, K))[i + h * n]);
            }
            loading += guest;
          }
          for (int g = 0; g < K; ++g)
            if (g != h && M(i, g) > 0 && own[g] > 0) expected += L[i + g * n] / own[g] * back[g + h * K];
        }
      }
      // Misplacement penalty: non-overlapping nodes with a higher loading on
      // another community than on their own.
      if (K > 1)
        for (int i = 0; i < n; ++i) {
          if (mem[i] != 1) continue;
          double primary_loading = L[i + primary[i] * n], other = R_NegInf;
          for (int g = 0; g < K; ++g) if (g != primary[i] && L[i + g * n] > other) other = L[i + g * n];
          if (other > primary_loading) misplaced += other - primary_loading;
        }
    }
    double value = modularity + lambda * (loading - tau * extra - expected - misplaced) / (2.0 * n);
    return {value, modularity, loading, extra, expected, misplaced};
  }
};

// [[Rcpp::export]]
SEXP qorm_cpp_new(Rcpp::NumericMatrix W) {
  return Rcpp::XPtr<QormScorer>(new QormScorer(W), true);
}

// [[Rcpp::export]]
Rcpp::NumericVector qorm_cpp_score(SEXP scorer, Rcpp::NumericMatrix membership,
                                   double tau, double lambda) {
  Rcpp::XPtr<QormScorer> s(scorer);
  std::vector<double> r = s->score(membership, tau, lambda);
  return Rcpp::NumericVector(r.begin(), r.end());
}
