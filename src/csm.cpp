#include "molsymm/csm.hpp"

#include "internal.hpp"
#include "molsymm/error.hpp"
#include "molsymm/wyckoff.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <limits>
#include <mutex>
#include <numeric>
#include <unordered_map>
#include <utility>
#include <vector>

namespace molsymm {
namespace {

constexpr double kInf = 1e30;

// Exact O(rows * cols^2) Hungarian algorithm for rectangular cost matrix (rows <= cols).
// Returns assignment col[r] in [0, cols) minimizing sum_r cost[r * cols + col[r]].
std::vector<int> hungarian(const std::vector<double>& cost, int rows, int cols) {
  if (rows <= 0 || cols < rows) {
    return {};
  }
  std::vector<double> u(static_cast<std::size_t>(rows) + 1, 0.0);
  std::vector<double> v(static_cast<std::size_t>(cols) + 1, 0.0);
  std::vector<int> p(static_cast<std::size_t>(cols) + 1, 0);
  std::vector<int> way(static_cast<std::size_t>(cols) + 1, 0);
  std::vector<double> minv(static_cast<std::size_t>(cols) + 1);
  std::vector<char> used(static_cast<std::size_t>(cols) + 1);

  for (int i = 1; i <= rows; ++i) {
    p[0] = i;
    int j0 = 0;
    std::fill(minv.begin(), minv.end(), kInf);
    std::fill(used.begin(), used.end(), 0);
    while (true) {
      used[static_cast<std::size_t>(j0)] = 1;
      const int i0 = p[static_cast<std::size_t>(j0)];
      double delta = kInf;
      int j1 = 0;
      const std::size_t row_off = static_cast<std::size_t>(i0 - 1) * static_cast<std::size_t>(cols);
      for (int j = 1; j <= cols; ++j) {
        const auto uj = static_cast<std::size_t>(j);
        if (used[uj]) {
          continue;
        }
        const double cur = cost[row_off + static_cast<std::size_t>(j - 1)] -
                           u[static_cast<std::size_t>(i0)] - v[uj];
        if (cur < minv[uj]) {
          minv[uj] = cur;
          way[uj] = j0;
        }
        if (minv[uj] < delta) {
          delta = minv[uj];
          j1 = j;
        }
      }
      for (int j = 0; j <= cols; ++j) {
        const auto uj = static_cast<std::size_t>(j);
        if (used[uj]) {
          u[static_cast<std::size_t>(p[uj])] += delta;
          v[uj] -= delta;
        } else {
          minv[uj] -= delta;
        }
      }
      j0 = j1;
      if (p[static_cast<std::size_t>(j0)] == 0) {
        break;
      }
    }
    while (j0 != 0) {
      const int j1 = way[static_cast<std::size_t>(j0)];
      p[static_cast<std::size_t>(j0)] = p[static_cast<std::size_t>(j1)];
      j0 = j1;
    }
  }

  std::vector<int> ans(static_cast<std::size_t>(rows), -1);
  for (int j = 1; j <= cols; ++j) {
    const int i = p[static_cast<std::size_t>(j)];
    if (i > 0) {
      ans[static_cast<std::size_t>(i - 1)] = j - 1;
    }
  }
  return ans;
}

// Exact bitmask DP minimum-weight involution for m <= 16.
std::vector<int> solve_involution_dp(const std::vector<double>& c, int m) {
  std::vector<int> pi(static_cast<std::size_t>(m));
  std::iota(pi.begin(), pi.end(), 0);
  const std::size_t states = std::size_t{1} << static_cast<unsigned>(m);
  std::vector<double> dp(states, kInf);
  std::vector<int> choice(states, -1);
  dp[0] = 0.0;
  for (std::size_t mask = 1; mask < states; ++mask) {
    const int i = std::countr_zero(static_cast<unsigned>(mask));
    const std::size_t bit_i = std::size_t{1} << static_cast<unsigned>(i);
    const std::size_t without_i = mask ^ bit_i;
    const auto ui = static_cast<std::size_t>(i);
    double best = c[ui * static_cast<std::size_t>(m) + ui] + dp[without_i];
    int best_partner = i;
    std::size_t rem = without_i;
    while (rem != 0) {
      const int j = std::countr_zero(static_cast<unsigned>(rem));
      const std::size_t bit_j = std::size_t{1} << static_cast<unsigned>(j);
      rem ^= bit_j;
      const double val = 2.0 * c[ui * static_cast<std::size_t>(m) + static_cast<std::size_t>(j)] +
                         dp[without_i ^ bit_j];
      if (val < best) {
        best = val;
        best_partner = j;
      }
    }
    dp[mask] = best;
    choice[mask] = best_partner;
  }
  std::size_t mask = states - 1;
  while (mask != 0) {
    const int i = std::countr_zero(static_cast<unsigned>(mask));
    const int j = choice[mask];
    pi[static_cast<std::size_t>(i)] = j;
    pi[static_cast<std::size_t>(j)] = i;
    mask ^= (std::size_t{1} << static_cast<unsigned>(i));
    if (j != i) {
      mask ^= (std::size_t{1} << static_cast<unsigned>(j));
    }
  }
  return pi;
}

// Minimum-weight involution pi (pi[pi[a]] == a) on m items with symmetric cost c[a * m + b],
// minimizing sum_a c[a * m + pi[a]]. Exact bitmask DP for m <= 16; Hungarian cycle-decomposition
// + cluster local search for larger m.
std::vector<int> solve_involution(const std::vector<double>& c, int m) {
  std::vector<int> pi(static_cast<std::size_t>(m));
  std::iota(pi.begin(), pi.end(), 0);
  if (m <= 1) {
    return pi;
  }
  if (m <= 16) {
    return solve_involution_dp(c, m);
  }

  // m > 16: solve linear assignment relaxation, decompose cycles into valid involutions, refine.
  const std::vector<int> perm = hungarian(c, m, m);
  std::vector<char> vis(static_cast<std::size_t>(m), 0);
  auto cost_of = [&](int a, int b) {
    return c[static_cast<std::size_t>(a) * static_cast<std::size_t>(m) +
             static_cast<std::size_t>(b)];
  };
  for (int start = 0; start < m; ++start) {
    if (vis[static_cast<std::size_t>(start)]) {
      continue;
    }
    std::vector<int> cyc;
    int cur = start;
    while (!vis[static_cast<std::size_t>(cur)]) {
      vis[static_cast<std::size_t>(cur)] = 1;
      cyc.push_back(cur);
      cur = perm[static_cast<std::size_t>(cur)];
    }
    const std::size_t len = cyc.size();
    if (len == 1) {
      pi[static_cast<std::size_t>(cyc[0])] = cyc[0];
    } else if (len == 2) {
      pi[static_cast<std::size_t>(cyc[0])] = cyc[1];
      pi[static_cast<std::size_t>(cyc[1])] = cyc[0];
    } else if (len % 2 == 0) {
      double s0 = 0.0;
      double s1 = 0.0;
      for (std::size_t k = 0; k < len; k += 2) {
        s0 += 2.0 * cost_of(cyc[k], cyc[(k + 1) % len]);
        s1 += 2.0 * cost_of(cyc[(k + 1) % len], cyc[(k + 2) % len]);
      }
      const std::size_t off = (s0 <= s1) ? 0 : 1;
      for (std::size_t k = 0; k < len; k += 2) {
        const int a = cyc[(k + off) % len];
        const int b = cyc[(k + off + 1) % len];
        pi[static_cast<std::size_t>(a)] = b;
        pi[static_cast<std::size_t>(b)] = a;
      }
    } else {
      double best_s = kInf;
      std::size_t best_fix = 0;
      for (std::size_t f = 0; f < len; ++f) {
        double s = cost_of(cyc[f], cyc[f]);
        for (std::size_t k = 1; k < len; k += 2) {
          s += 2.0 * cost_of(cyc[(f + k) % len], cyc[(f + k + 1) % len]);
        }
        if (s < best_s) {
          best_s = s;
          best_fix = f;
        }
      }
      pi[static_cast<std::size_t>(cyc[best_fix])] = cyc[best_fix];
      for (std::size_t k = 1; k < len; k += 2) {
        const int a = cyc[(best_fix + k) % len];
        const int b = cyc[(best_fix + k + 1) % len];
        pi[static_cast<std::size_t>(a)] = b;
        pi[static_cast<std::size_t>(b)] = a;
      }
    }
  }

  // Monotonic local search over pairs of clusters (each cluster is a fixed point or a 2-cycle).
  for (int pass = 0; pass < 32; ++pass) {
    bool improved = false;
    for (int i = 0; i < m; ++i) {
      const int a = i;
      const int b = pi[static_cast<std::size_t>(a)];
      if (b < a) {
        continue;
      }
      if (b > a && cost_of(a, a) + cost_of(b, b) < 2.0 * cost_of(a, b) - 1e-12) {
        pi[static_cast<std::size_t>(a)] = a;
        pi[static_cast<std::size_t>(b)] = b;
        improved = true;
        continue;
      }
      for (int j = i + 1; j < m; ++j) {
        const int c1 = j;
        const int d = pi[static_cast<std::size_t>(c1)];
        if (d < c1 || c1 == b || d == b) {
          continue;
        }
        std::array<int, 4> v{};
        int nv = 0;
        v[static_cast<std::size_t>(nv++)] = a;
        if (b != a) {
          v[static_cast<std::size_t>(nv++)] = b;
        }
        v[static_cast<std::size_t>(nv++)] = c1;
        if (d != c1) {
          v[static_cast<std::size_t>(nv++)] = d;
        }
        double cur = 0.0;
        for (int k = 0; k < nv; ++k) {
          const int vk = v[static_cast<std::size_t>(k)];
          cur += cost_of(vk, pi[static_cast<std::size_t>(vk)]);
        }
        // Small exact involution DP on the 2..4 distinct vertices in v.
        std::vector<double> sub_c(static_cast<std::size_t>(nv) * static_cast<std::size_t>(nv));
        for (int r = 0; r < nv; ++r) {
          for (int col = 0; col < nv; ++col) {
            sub_c[static_cast<std::size_t>(r) * static_cast<std::size_t>(nv) +
                  static_cast<std::size_t>(col)] =
                cost_of(v[static_cast<std::size_t>(r)], v[static_cast<std::size_t>(col)]);
          }
        }
        const std::vector<int> best_local = solve_involution_dp(sub_c, nv);
        double cand = 0.0;
        for (int k = 0; k < nv; ++k) {
          cand += cost_of(v[static_cast<std::size_t>(k)],
                          v[static_cast<std::size_t>(best_local[static_cast<std::size_t>(k)])]);
        }
        if (cand < cur - 1e-12) {
          for (int k = 0; k < nv; ++k) {
            pi[static_cast<std::size_t>(v[static_cast<std::size_t>(k)])] =
                v[static_cast<std::size_t>(best_local[static_cast<std::size_t>(k)])];
          }
          improved = true;
          break;
        }
      }
    }
    if (!improved) {
      break;
    }
  }
  return pi;
}

std::vector<Vec3> fibonacci_hemisphere(int count) {
  std::vector<Vec3> dirs;
  dirs.reserve(static_cast<std::size_t>(count));
  const double golden = 0.5 * (1.0 + std::sqrt(5.0));
  for (int k = 0; k < count; ++k) {
    const double z = (static_cast<double>(k) + 0.5) / static_cast<double>(count);
    const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
    const double phi = 2.0 * detail::kPi * static_cast<double>(k) / golden;
    dirs.emplace_back(r * std::cos(phi), r * std::sin(phi), z);
  }
  return dirs;
}

std::vector<Vec3>
s2_seeds(const std::vector<Vec3>& pos, const std::vector<double>& weights, int n_orientations) {
  std::vector<Vec3> seeds = fibonacci_hemisphere(std::max(n_orientations, 16));
  Mat3 cov = Mat3::Zero();
  for (std::size_t i = 0; i < pos.size(); ++i) {
    cov.noalias() += weights[i] * pos[i] * pos[i].transpose();
  }
  Eigen::SelfAdjointEigenSolver<Mat3> es(cov);
  for (int k = 0; k < 3; ++k) {
    seeds.push_back(es.eigenvectors().col(k).normalized());
  }
  return seeds;
}

// Deterministic Super-Fibonacci covering of SO(3) (Alexa 2022).
Mat3 quaternion_to_mat3(double x, double y, double z, double w) {
  Mat3 R;
  R(0, 0) = 1.0 - 2.0 * (y * y + z * z);
  R(0, 1) = 2.0 * (x * y - z * w);
  R(0, 2) = 2.0 * (x * z + y * w);
  R(1, 0) = 2.0 * (x * y + z * w);
  R(1, 1) = 1.0 - 2.0 * (x * x + z * z);
  R(1, 2) = 2.0 * (y * z - x * w);
  R(2, 0) = 2.0 * (x * z - y * w);
  R(2, 1) = 2.0 * (y * z + x * w);
  R(2, 2) = 1.0 - 2.0 * (x * x + y * y);
  return R;
}

std::vector<Mat3> super_fibonacci_so3(int count) {
  constexpr double kPhi = 1.4142135623730950488;
  constexpr double kPsi = 1.5337511687552042881;
  std::vector<Mat3> out;
  out.reserve(static_cast<std::size_t>(count));
  const auto dn = static_cast<double>(count);
  for (int i = 0; i < count; ++i) {
    const double s = static_cast<double>(i) + 0.5;
    const double t = s / dn;
    const double d = 2.0 * detail::kPi * s;
    const double r = std::sqrt(t);
    const double R = std::sqrt(std::max(0.0, 1.0 - t));
    const double alpha = d / kPhi;
    const double beta = d / kPsi;
    out.push_back(quaternion_to_mat3(
        r * std::sin(alpha), r * std::cos(alpha), R * std::sin(beta), R * std::cos(beta)));
  }
  return out;
}

std::vector<Mat3> inertia_frames(const std::vector<Vec3>& pos, const std::vector<double>& weights) {
  Mat3 cov = Mat3::Zero();
  for (std::size_t i = 0; i < pos.size(); ++i) {
    cov.noalias() += weights[i] * pos[i] * pos[i].transpose();
  }
  Eigen::SelfAdjointEigenSolver<Mat3> es(cov);
  Mat3 B = es.eigenvectors();
  if (B.determinant() < 0.0) {
    B.col(0) *= -1.0;
  }
  static constexpr std::array<std::array<int, 3>, 6> kPerms{{
      {{0, 1, 2}},
      {{0, 2, 1}},
      {{1, 0, 2}},
      {{1, 2, 0}},
      {{2, 0, 1}},
      {{2, 1, 0}},
  }};
  static constexpr std::array<int, 6> kPermSign{{1, -1, -1, 1, 1, -1}};
  std::vector<Mat3> frames;
  frames.reserve(24);
  for (std::size_t p = 0; p < 6; ++p) {
    for (int s0 : {-1, 1}) {
      for (int s1 : {-1, 1}) {
        const int s2 = kPermSign[p] * s0 * s1;
        Mat3 Q;
        Q.col(0) = static_cast<double>(s0) * B.col(kPerms[p][0]);
        Q.col(1) = static_cast<double>(s1) * B.col(kPerms[p][1]);
        Q.col(2) = static_cast<double>(s2) * B.col(kPerms[p][2]);
        frames.push_back(Q);
      }
    }
  }
  return frames;
}

struct SiteCosets {
  int multiplicity = 1;
  int dof = 0;
  Mat3 projector = Mat3::Zero();
  Vec3 fallback_dir = Vec3::Zero();
  std::vector<int> coset_reps;   // length multiplicity
  std::vector<int> coset_action; // [g * multiplicity + c] -> c'
};

struct CsmGroupData {
  std::string name;
  int order = 1;
  int principal_n = 1;
  bool is_axial_2dof = false;
  bool is_axial_3dof = false;
  std::vector<Operation> ops; // ops[0] is Identity
  std::vector<int> mul;       // [a * order + b]
  std::vector<int> inv;       // [a]
  std::vector<int> generators;
  std::vector<Mat3> proper_ops;
  std::vector<SiteCosets> sites;
  int trivial_site_idx = 0; // multiplicity-1 site (always exists)
};

CsmGroupData build_group_data(const std::string& name) {
  CsmGroupData g;
  g.name = name;
  g.ops = detail::realize_point_group(name);
  g.order = static_cast<int>(g.ops.size());

  // Ensure ops[0] is Identity.
  for (int i = 0; i < g.order; ++i) {
    if (g.ops[static_cast<std::size_t>(i)].kind == OperationKind::Identity) {
      if (i != 0) {
        std::swap(g.ops[0], g.ops[static_cast<std::size_t>(i)]);
      }
      break;
    }
  }

  const auto h = static_cast<std::size_t>(g.order);
  g.mul.assign(h * h, 0);
  g.inv.assign(h, 0);
  for (std::size_t i = 0; i < h; ++i) {
    if (g.ops[i].matrix.determinant() > 0.0) {
      g.proper_ops.push_back(g.ops[i].matrix);
    }
    for (std::size_t j = 0; j < h; ++j) {
      const Mat3 prod = g.ops[i].matrix * g.ops[j].matrix;
      int hit = 0;
      double best = kInf;
      for (std::size_t k = 0; k < h; ++k) {
        const double d = (prod - g.ops[k].matrix).norm();
        if (d < best) {
          best = d;
          hit = static_cast<int>(k);
        }
      }
      g.mul[i * h + j] = hit;
      if (hit == 0) {
        g.inv[i] = static_cast<int>(j);
      }
    }
  }

  // Minimal generating set via greedy BFS closure.
  auto close_gens = [&](const std::vector<int>& gens, std::vector<char>& seen) {
    std::fill(seen.begin(), seen.end(), 0);
    std::vector<int> q{0};
    seen[0] = 1;
    for (std::size_t head = 0; head < q.size(); ++head) {
      const int u = q[head];
      for (int s : gens) {
        const int nxt = g.mul[static_cast<std::size_t>(u) * h + static_cast<std::size_t>(s)];
        if (!seen[static_cast<std::size_t>(nxt)]) {
          seen[static_cast<std::size_t>(nxt)] = 1;
          q.push_back(nxt);
        }
      }
    }
    return static_cast<int>(q.size());
  };
  std::vector<char> generated(h, 0);
  std::vector<char> scratch(h, 0);
  generated[0] = 1;
  int gen_count = 1;
  while (gen_count < g.order) {
    int best_elem = 1;
    int best_gain = 0;
    for (int cand = 1; cand < g.order; ++cand) {
      if (generated[static_cast<std::size_t>(cand)]) {
        continue;
      }
      std::vector<int> trial = g.generators;
      trial.push_back(cand);
      const int sz = close_gens(trial, scratch);
      if (sz - gen_count > best_gain) {
        best_gain = sz - gen_count;
        best_elem = cand;
        if (sz == g.order) {
          break;
        }
      }
    }
    g.generators.push_back(best_elem);
    gen_count = close_gens(g.generators, generated);
  }

  g.principal_n = std::max(1, detail::parse_n(name));
  g.is_axial_2dof =
      !name.empty() &&
      ((name[0] == 'C' && name != "C1" && name != "Cs" && name != "Ci" && name.back() != 'v') ||
       name[0] == 'S');
  g.is_axial_3dof = !name.empty() && !g.is_axial_2dof &&
                    ((name[0] == 'C' && name.back() == 'v') || name[0] == 'D');

  const std::vector<WyckoffSite> wsites = wyckoff_positions(name);
  g.sites.reserve(wsites.size());
  for (const WyckoffSite& ws : wsites) {
    SiteCosets sc;
    sc.multiplicity = ws.multiplicity;
    sc.dof = ws.degrees_of_freedom;
    sc.projector = ws.projector;
    if (sc.dof > 0) {
      Eigen::SelfAdjointEigenSolver<Mat3> es(sc.projector);
      sc.fallback_dir = es.eigenvectors().col(2).normalized();
    }

    // Stabilizer H_w = { op : R_op * P_w == P_w }.
    std::vector<int> stab;
    for (int i = 0; i < g.order; ++i) {
      if ((g.ops[static_cast<std::size_t>(i)].matrix * sc.projector - sc.projector).norm() < 1e-6) {
        stab.push_back(i);
      }
    }
    std::vector<int> coset_of(h, -1);
    for (int i = 0; i < g.order; ++i) {
      if (coset_of[static_cast<std::size_t>(i)] >= 0) {
        continue;
      }
      const int cid = static_cast<int>(sc.coset_reps.size());
      sc.coset_reps.push_back(i);
      for (int s : stab) {
        const int elem = g.mul[static_cast<std::size_t>(i) * h + static_cast<std::size_t>(s)];
        coset_of[static_cast<std::size_t>(elem)] = cid;
      }
    }
    const auto m = static_cast<std::size_t>(sc.coset_reps.size());
    sc.multiplicity = static_cast<int>(m);
    sc.coset_action.resize(h * m);
    for (std::size_t op_i = 0; op_i < h; ++op_i) {
      for (std::size_t c = 0; c < m; ++c) {
        const int prod = g.mul[op_i * h + static_cast<std::size_t>(sc.coset_reps[c])];
        sc.coset_action[op_i * m + c] = coset_of[static_cast<std::size_t>(prod)];
      }
    }
    if (sc.multiplicity == 1) {
      g.trivial_site_idx = static_cast<int>(g.sites.size());
    }
    g.sites.push_back(std::move(sc));
  }
  return g;
}

const CsmGroupData& cached_group_data(const std::string& name) {
  static std::mutex mu;
  static std::unordered_map<std::string, CsmGroupData> cache;
  {
    std::scoped_lock lock(mu);
    auto it = cache.find(name);
    if (it != cache.end()) {
      return it->second;
    }
  }
  CsmGroupData built = build_group_data(name);
  std::scoped_lock lock(mu);
  auto [it, _] = cache.emplace(name, std::move(built));
  return it->second;
}

struct OrbitAssign {
  int site_idx = 0;
  std::vector<int> atoms; // local indices into bucket (length == site.multiplicity)
  double sse = 0.0;
};

double orbit_sse(const CsmGroupData& G,
                 const SiteCosets& sc,
                 const std::vector<Vec3>& q,
                 const std::vector<int>& local_atoms) {
  const int mw = sc.multiplicity;
  if (mw == 1) {
    const Vec3& p = q[static_cast<std::size_t>(local_atoms[0])];
    return (p - sc.projector * p).squaredNorm();
  }
  Vec3 sum_y = Vec3::Zero();
  double sum_r2 = 0.0;
  for (int c = 0; c < mw; ++c) {
    const Vec3& p = q[static_cast<std::size_t>(local_atoms[static_cast<std::size_t>(c)])];
    sum_r2 += p.squaredNorm();
    sum_y.noalias() += G.ops[static_cast<std::size_t>(sc.coset_reps[static_cast<std::size_t>(c)])]
                           .matrix.transpose() *
                       p;
  }
  const Vec3 x_star = sc.projector * (sum_y / static_cast<double>(mw));
  return std::max(0.0, sum_r2 - static_cast<double>(mw) * x_star.squaredNorm());
}

// Match an explicit subset of size mw to the mw cosets of sc, returning optimal ordering & SSE.
OrbitAssign fit_orbit_on_subset(const CsmGroupData& G,
                                int site_idx,
                                const std::vector<Vec3>& q,
                                const std::vector<int>& subset) {
  const SiteCosets& sc = G.sites[static_cast<std::size_t>(site_idx)];
  const int mw = sc.multiplicity;
  OrbitAssign best;
  best.site_idx = site_idx;
  best.atoms = subset;
  if (mw == 1) {
    best.sse = orbit_sse(G, sc, q, best.atoms);
    return best;
  }

  best.sse = kInf;
  const Vec3& p0 = q[static_cast<std::size_t>(subset[0])];
  double mean_r = 0.0;
  for (int a : subset) {
    mean_r += q[static_cast<std::size_t>(a)].norm();
  }
  mean_r /= static_cast<double>(mw);

  std::vector<double> cost(static_cast<std::size_t>(mw) * static_cast<std::size_t>(mw));
  std::vector<Vec3> targets(static_cast<std::size_t>(mw));
  std::vector<int> cand(static_cast<std::size_t>(mw));

  // Try placing subset[0] in each coset (or up to 6 cosets when mw is large).
  const int max_c0 = (mw <= 8) ? mw : 4;
  for (int c0 = 0; c0 < max_c0; ++c0) {
    const int rep0 = sc.coset_reps[static_cast<std::size_t>(c0)];
    Vec3 x0 = sc.projector * (G.ops[static_cast<std::size_t>(rep0)].matrix.transpose() * p0);
    if (x0.norm() < 1e-10) {
      x0 = mean_r * sc.fallback_dir;
    }
    for (int iter = 0; iter < 2; ++iter) {
      for (int c = 0; c < mw; ++c) {
        targets[static_cast<std::size_t>(c)] =
            G.ops[static_cast<std::size_t>(sc.coset_reps[static_cast<std::size_t>(c)])].matrix * x0;
      }
      for (int c = 0; c < mw; ++c) {
        for (int k = 0; k < mw; ++k) {
          cost[static_cast<std::size_t>(c) * static_cast<std::size_t>(mw) +
               static_cast<std::size_t>(k)] =
              (targets[static_cast<std::size_t>(c)] -
               q[static_cast<std::size_t>(subset[static_cast<std::size_t>(k)])])
                  .squaredNorm();
        }
      }
      const std::vector<int> assign = hungarian(cost, mw, mw);
      Vec3 sum_y = Vec3::Zero();
      for (int c = 0; c < mw; ++c) {
        const int a = subset[static_cast<std::size_t>(assign[static_cast<std::size_t>(c)])];
        cand[static_cast<std::size_t>(c)] = a;
        sum_y.noalias() +=
            G.ops[static_cast<std::size_t>(sc.coset_reps[static_cast<std::size_t>(c)])]
                .matrix.transpose() *
            q[static_cast<std::size_t>(a)];
      }
      x0 = sc.projector * (sum_y / static_cast<double>(mw));
    }
    double s = orbit_sse(G, sc, q, cand);
    if (s < best.sse) {
      best.sse = s;
      best.atoms = cand;
    }
  }
  return best;
}

// Local 2-opt and split refinement on a bucket's orbit list.
void refine_bucket_orbits(const CsmGroupData& G,
                          const std::vector<Vec3>& q,
                          std::vector<OrbitAssign>& orbits) {
  for (int pass = 0; pass < 16; ++pass) {
    bool improved = false;
    // Intra-orbit 2-opt swaps.
    for (OrbitAssign& orb : orbits) {
      const SiteCosets& sc = G.sites[static_cast<std::size_t>(orb.site_idx)];
      const int mw = sc.multiplicity;
      if (mw < 2) {
        continue;
      }
      for (int a = 0; a < mw; ++a) {
        for (int b = a + 1; b < mw; ++b) {
          std::swap(orb.atoms[static_cast<std::size_t>(a)], orb.atoms[static_cast<std::size_t>(b)]);
          const double s = orbit_sse(G, sc, q, orb.atoms);
          if (s < orb.sse - 1e-12) {
            orb.sse = s;
            improved = true;
          } else {
            std::swap(orb.atoms[static_cast<std::size_t>(a)],
                      orb.atoms[static_cast<std::size_t>(b)]);
          }
        }
      }
    }
    // Inter-orbit 2-opt swaps.
    for (std::size_t oi = 0; oi < orbits.size(); ++oi) {
      const SiteCosets& si = G.sites[static_cast<std::size_t>(orbits[oi].site_idx)];
      for (std::size_t oj = oi + 1; oj < orbits.size(); ++oj) {
        const SiteCosets& sj = G.sites[static_cast<std::size_t>(orbits[oj].site_idx)];
        for (int& ai : orbits[oi].atoms) {
          for (int& aj : orbits[oj].atoms) {
            std::swap(ai, aj);
            const double ni = orbit_sse(G, si, q, orbits[oi].atoms);
            const double nj = orbit_sse(G, sj, q, orbits[oj].atoms);
            if (ni + nj < orbits[oi].sse + orbits[oj].sse - 1e-12) {
              orbits[oi].sse = ni;
              orbits[oj].sse = nj;
              improved = true;
            } else {
              std::swap(ai, aj);
            }
          }
        }
      }
    }
    // Split an orbit into multiplicity-1 sites if strictly cheaper.
    const SiteCosets& triv = G.sites[static_cast<std::size_t>(G.trivial_site_idx)];
    for (std::size_t oi = 0; oi < orbits.size(); ++oi) {
      if (orbits[oi].atoms.size() <= 1) {
        continue;
      }
      double split_cost = 0.0;
      for (int a : orbits[oi].atoms) {
        split_cost += orbit_sse(G, triv, q, {a});
      }
      if (split_cost < orbits[oi].sse - 1e-12) {
        const std::vector<int> atoms = std::move(orbits[oi].atoms);
        orbits.erase(orbits.begin() + static_cast<std::ptrdiff_t>(oi));
        for (int a : atoms) {
          orbits.push_back({G.trivial_site_idx, {a}, orbit_sse(G, triv, q, {a})});
        }
        improved = true;
        break;
      }
    }
    if (!improved) {
      break;
    }
  }
}

// Convert orbit assignments for a bucket into local permutations perm[g * m + a].
std::vector<int>
orbits_to_bucket_perms(const CsmGroupData& G, const std::vector<OrbitAssign>& orbits, int m) {
  const auto h = static_cast<std::size_t>(G.order);
  const auto um = static_cast<std::size_t>(m);
  std::vector<int> perms(h * um, 0);
  for (const OrbitAssign& orb : orbits) {
    const SiteCosets& sc = G.sites[static_cast<std::size_t>(orb.site_idx)];
    const auto mw = static_cast<std::size_t>(sc.multiplicity);
    for (std::size_t g = 0; g < h; ++g) {
      for (std::size_t c = 0; c < mw; ++c) {
        const int src = orb.atoms[c];
        const int dst = orb.atoms[static_cast<std::size_t>(sc.coset_action[g * mw + c])];
        perms[g * um + static_cast<std::size_t>(src)] = dst;
      }
    }
  }
  return perms;
}

double
bucket_perm_sse(const CsmGroupData& G, const std::vector<Vec3>& q, const std::vector<int>& perms) {
  const int m = static_cast<int>(q.size());
  const auto um = static_cast<std::size_t>(m);
  const double inv_h = 1.0 / static_cast<double>(G.order);
  double sse = 0.0;
  for (int i = 0; i < m; ++i) {
    Vec3 avg = Vec3::Zero();
    for (int g = 0; g < G.order; ++g) {
      const int ginv = G.inv[static_cast<std::size_t>(g)];
      const int src = perms[static_cast<std::size_t>(ginv) * um + static_cast<std::size_t>(i)];
      avg.noalias() += G.ops[static_cast<std::size_t>(g)].matrix * q[static_cast<std::size_t>(src)];
    }
    sse += (q[static_cast<std::size_t>(i)] - inv_h * avg).squaredNorm();
  }
  return sse;
}

// Fast path: generator Hungarian permutations that already close into an exact homomorphism.
bool try_generator_hungarian_bucket(const CsmGroupData& G,
                                    const std::vector<Vec3>& q,
                                    std::vector<int>& perms_out,
                                    double& sse_out) {
  const int m = static_cast<int>(q.size());
  const auto um = static_cast<std::size_t>(m);
  const auto h = static_cast<std::size_t>(G.order);
  std::vector<int> perms(h * um, -1);
  std::vector<char> filled(h, 0);
  filled[0] = 1;
  for (int i = 0; i < m; ++i) {
    perms[static_cast<std::size_t>(i)] = i;
  }

  std::vector<double> cost(um * um);
  for (int gen : G.generators) {
    const Mat3& R = G.ops[static_cast<std::size_t>(gen)].matrix;
    for (int i = 0; i < m; ++i) {
      const Vec3 rp = R * q[static_cast<std::size_t>(i)];
      for (int j = 0; j < m; ++j) {
        cost[static_cast<std::size_t>(i) * um + static_cast<std::size_t>(j)] =
            (rp - q[static_cast<std::size_t>(j)]).squaredNorm();
      }
    }
    const std::vector<int> p = hungarian(cost, m, m);
    for (int i = 0; i < m; ++i) {
      perms[static_cast<std::size_t>(gen) * um + static_cast<std::size_t>(i)] =
          p[static_cast<std::size_t>(i)];
    }
    filled[static_cast<std::size_t>(gen)] = 1;
  }

  // BFS along Cayley graph using generators, checking exact consistency.
  std::vector<int> queue{0};
  for (int gen : G.generators) {
    queue.push_back(gen);
  }
  for (std::size_t head = 0; head < queue.size(); ++head) {
    const int u = queue[head];
    for (int gen : G.generators) {
      const int v = G.mul[static_cast<std::size_t>(u) * h + static_cast<std::size_t>(gen)];
      if (!filled[static_cast<std::size_t>(v)]) {
        for (int i = 0; i < m; ++i) {
          const int mid = perms[static_cast<std::size_t>(gen) * um + static_cast<std::size_t>(i)];
          perms[static_cast<std::size_t>(v) * um + static_cast<std::size_t>(i)] =
              perms[static_cast<std::size_t>(u) * um + static_cast<std::size_t>(mid)];
        }
        filled[static_cast<std::size_t>(v)] = 1;
        queue.push_back(v);
      } else {
        for (int i = 0; i < m; ++i) {
          const int mid = perms[static_cast<std::size_t>(gen) * um + static_cast<std::size_t>(i)];
          if (perms[static_cast<std::size_t>(u) * um + static_cast<std::size_t>(mid)] !=
              perms[static_cast<std::size_t>(v) * um + static_cast<std::size_t>(i)]) {
            return false;
          }
        }
      }
    }
  }
  if (static_cast<int>(queue.size()) != G.order) {
    return false;
  }
  // Verify full group homomorphism on all pairs (guarantees exact idempotent projection).
  for (std::size_t a = 0; a < h; ++a) {
    for (std::size_t b = 0; b < h; ++b) {
      const auto ab = static_cast<std::size_t>(G.mul[a * h + b]);
      for (std::size_t i = 0; i < um; ++i) {
        const int mid = perms[b * um + i];
        if (perms[a * um + static_cast<std::size_t>(mid)] != perms[ab * um + i]) {
          return false;
        }
      }
    }
  }
  sse_out = bucket_perm_sse(G, q, perms);
  perms_out = std::move(perms);
  return true;
}

// Greedy Wyckoff-coset packing + local search on a single species bucket.
std::pair<std::vector<int>, double> pack_bucket_wyckoff(const CsmGroupData& G,
                                                        const std::vector<Vec3>& q) {
  const int m = static_cast<int>(q.size());
  std::vector<int> order(static_cast<std::size_t>(m));
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    return q[static_cast<std::size_t>(a)].squaredNorm() >
           q[static_cast<std::size_t>(b)].squaredNorm();
  });

  std::vector<char> used(static_cast<std::size_t>(m), 0);
  int remaining = m;
  std::vector<OrbitAssign> orbits;
  std::vector<int> free_atoms;
  free_atoms.reserve(static_cast<std::size_t>(m));

  while (remaining > 0) {
    int seed = -1;
    for (int idx : order) {
      if (!used[static_cast<std::size_t>(idx)]) {
        seed = idx;
        break;
      }
    }
    free_atoms.clear();
    for (int i = 0; i < m; ++i) {
      if (!used[static_cast<std::size_t>(i)]) {
        free_atoms.push_back(i);
      }
    }

    OrbitAssign best_orb;
    double best_score = kInf;
    const Vec3& p_seed = q[static_cast<std::size_t>(seed)];

    for (std::size_t wi = 0; wi < G.sites.size(); ++wi) {
      const SiteCosets& sc = G.sites[wi];
      const int mw = sc.multiplicity;
      if (mw > remaining) {
        continue;
      }
      OrbitAssign cand;
      cand.site_idx = static_cast<int>(wi);
      if (mw == 1) {
        cand.atoms = {seed};
        cand.sse = orbit_sse(G, sc, q, cand.atoms);
      } else {
        // Choose coset sheet closest to p_seed.
        int best_c = 0;
        double best_proj2 = -1.0;
        for (int c = 0; c < mw; ++c) {
          const Vec3 y = G.ops[static_cast<std::size_t>(sc.coset_reps[static_cast<std::size_t>(c)])]
                             .matrix.transpose() *
                         p_seed;
          const double n2 = (sc.projector * y).squaredNorm();
          if (n2 > best_proj2) {
            best_proj2 = n2;
            best_c = c;
          }
        }
        Vec3 x0 = sc.projector *
                  (G.ops[static_cast<std::size_t>(sc.coset_reps[static_cast<std::size_t>(best_c)])]
                       .matrix.transpose() *
                   p_seed);
        if (x0.norm() < 1e-10) {
          x0 = std::max(p_seed.norm(), 1.0) * sc.fallback_dir;
        }

        std::vector<Vec3> targets(static_cast<std::size_t>(mw));
        for (int c = 0; c < mw; ++c) {
          targets[static_cast<std::size_t>(c)] =
              G.ops[static_cast<std::size_t>(sc.coset_reps[static_cast<std::size_t>(c)])].matrix *
              x0;
        }
        std::vector<double> cost(static_cast<std::size_t>(mw) *
                                 static_cast<std::size_t>(remaining));
        for (int c = 0; c < mw; ++c) {
          for (int k = 0; k < remaining; ++k) {
            cost[static_cast<std::size_t>(c) * static_cast<std::size_t>(remaining) +
                 static_cast<std::size_t>(k)] =
                (targets[static_cast<std::size_t>(c)] -
                 q[static_cast<std::size_t>(free_atoms[static_cast<std::size_t>(k)])])
                    .squaredNorm();
          }
        }
        const std::vector<int> assign = hungarian(cost, mw, remaining);
        cand.atoms.resize(static_cast<std::size_t>(mw));
        for (int c = 0; c < mw; ++c) {
          cand.atoms[static_cast<std::size_t>(c)] =
              free_atoms[static_cast<std::size_t>(assign[static_cast<std::size_t>(c)])];
        }
        cand.sse = orbit_sse(G, sc, q, cand.atoms);
      }

      const double score = cand.sse / static_cast<double>(mw);
      if (score < best_score - 1e-12 ||
          (std::abs(score - best_score) <= 1e-12 && mw > static_cast<int>(best_orb.atoms.size()))) {
        best_score = score;
        best_orb = std::move(cand);
      }
    }

    for (int a : best_orb.atoms) {
      used[static_cast<std::size_t>(a)] = 1;
    }
    remaining -= static_cast<int>(best_orb.atoms.size());
    orbits.push_back(std::move(best_orb));
  }

  refine_bucket_orbits(G, q, orbits);
  double total_sse = 0.0;
  for (const OrbitAssign& orb : orbits) {
    total_sse += orb.sse;
  }
  return {orbits_to_bucket_perms(G, orbits, m), total_sse};
}

// Exact branch-and-bound over Wyckoff orbit partitions for small species buckets.
void exact_bucket_dfs( // NOLINT(misc-no-recursion)
    const CsmGroupData& G,
    const std::vector<Vec3>& q,
    unsigned mask,
    double cur_sse,
    std::vector<OrbitAssign>& cur_orbits,
    double& best_sse,
    std::vector<OrbitAssign>& best_orbits) {
  if (cur_sse >= best_sse - 1e-12) {
    return;
  }
  if (mask == 0U) {
    best_sse = cur_sse;
    best_orbits = cur_orbits;
    return;
  }
  const int first = std::countr_zero(mask);
  const unsigned rem_mask = mask ^ (1U << static_cast<unsigned>(first));
  std::vector<int> rem_list;
  for (unsigned tmp = rem_mask; tmp != 0U; tmp &= (tmp - 1U)) {
    rem_list.push_back(std::countr_zero(tmp));
  }
  const int avail = static_cast<int>(rem_list.size()) + 1;

  for (std::size_t wi = 0; wi < G.sites.size(); ++wi) {
    const int mw = G.sites[wi].multiplicity;
    if (mw > avail) {
      continue;
    }
    if (mw == 1) {
      OrbitAssign orb{static_cast<int>(wi), {first}, orbit_sse(G, G.sites[wi], q, {first})};
      if (cur_sse + orb.sse < best_sse - 1e-12) {
        cur_orbits.push_back(std::move(orb));
        exact_bucket_dfs(
            G, q, rem_mask, cur_sse + cur_orbits.back().sse, cur_orbits, best_sse, best_orbits);
        cur_orbits.pop_back();
      }
      continue;
    }

    const int choose = mw - 1;
    const int total = static_cast<int>(rem_list.size());
    std::vector<int> comb(static_cast<std::size_t>(choose));
    std::iota(comb.begin(), comb.end(), 0);
    std::vector<int> subset(static_cast<std::size_t>(mw));
    subset[0] = first;
    while (true) {
      unsigned used_bits = 1U << static_cast<unsigned>(first);
      for (int k = 0; k < choose; ++k) {
        const int atom = rem_list[static_cast<std::size_t>(comb[static_cast<std::size_t>(k)])];
        subset[static_cast<std::size_t>(k) + 1] = atom;
        used_bits |= (1U << static_cast<unsigned>(atom));
      }
      OrbitAssign orb = fit_orbit_on_subset(G, static_cast<int>(wi), q, subset);
      if (cur_sse + orb.sse < best_sse - 1e-12) {
        cur_orbits.push_back(std::move(orb));
        exact_bucket_dfs(G,
                         q,
                         mask ^ used_bits,
                         cur_sse + cur_orbits.back().sse,
                         cur_orbits,
                         best_sse,
                         best_orbits);
        cur_orbits.pop_back();
      }
      int pos = choose - 1;
      while (pos >= 0 && comb[static_cast<std::size_t>(pos)] == total - choose + pos) {
        --pos;
      }
      if (pos < 0) {
        break;
      }
      ++comb[static_cast<std::size_t>(pos)];
      for (int k = pos + 1; k < choose; ++k) {
        comb[static_cast<std::size_t>(k)] = comb[static_cast<std::size_t>(k - 1)] + 1;
      }
    }
  }
}

// Solve optimal homomorphism Pi(Q) for fixed Q (Cotton -> centered input) across all buckets.
std::pair<std::vector<int>, double> solve_homomorphism(const CsmGroupData& G,
                                                       const std::vector<Vec3>& pos,
                                                       const std::vector<double>& weights,
                                                       const std::vector<std::vector<int>>& buckets,
                                                       const Mat3& Q,
                                                       int exact_limit,
                                                       bool allow_exact) {
  const int n = static_cast<int>(pos.size());
  const auto un = static_cast<std::size_t>(n);
  const auto h = static_cast<std::size_t>(G.order);
  const Mat3 Qt = Q.transpose();

  std::vector<int> full_perms(h * un, 0);
  double total_weighted_sse = 0.0;

  for (const std::vector<int>& b : buckets) {
    const int m = static_cast<int>(b.size());
    const auto um = static_cast<std::size_t>(m);
    const double bw = weights[static_cast<std::size_t>(b[0])];
    std::vector<Vec3> q(um);
    for (int i = 0; i < m; ++i) {
      q[static_cast<std::size_t>(i)] =
          Qt * pos[static_cast<std::size_t>(b[static_cast<std::size_t>(i)])];
    }

    std::vector<int> best_p;
    double best_sse = kInf;

    std::vector<int> hung_p;
    double hung_sse = kInf;
    if (try_generator_hungarian_bucket(G, q, hung_p, hung_sse)) {
      best_p = std::move(hung_p);
      best_sse = hung_sse;
    }

    if (best_sse > 1e-12) {
      auto [pack_p, pack_sse] = pack_bucket_wyckoff(G, q);
      if (pack_sse < best_sse - 1e-12) {
        best_p = std::move(pack_p);
        best_sse = pack_sse;
      }
    }

    if (allow_exact && m <= exact_limit && m <= 12 && best_sse > 1e-12) {
      std::vector<OrbitAssign> cur_orbits;
      std::vector<OrbitAssign> exact_orbits;
      double exact_sse = best_sse;
      const unsigned all_bits = (1U << static_cast<unsigned>(m)) - 1U;
      exact_bucket_dfs(G, q, all_bits, 0.0, cur_orbits, exact_sse, exact_orbits);
      if (!exact_orbits.empty() && exact_sse < best_sse - 1e-12) {
        best_p = orbits_to_bucket_perms(G, exact_orbits, m);
        best_sse = exact_sse;
      }
    }

    total_weighted_sse += bw * best_sse;
    for (std::size_t g = 0; g < h; ++g) {
      for (int i = 0; i < m; ++i) {
        const int src = b[static_cast<std::size_t>(i)];
        const int dst = b[static_cast<std::size_t>(best_p[g * um + static_cast<std::size_t>(i)])];
        full_perms[g * un + static_cast<std::size_t>(src)] = dst;
      }
    }
  }
  return {std::move(full_perms), total_weighted_sse};
}

Mat3 exp_so3(const Vec3& w) {
  const double theta = w.norm();
  if (theta < 1e-14) {
    Mat3 K = Mat3::Zero();
    K(0, 1) = -w.z();
    K(0, 2) = w.y();
    K(1, 0) = w.z();
    K(1, 2) = -w.x();
    K(2, 0) = -w.y();
    K(2, 1) = w.x();
    return Mat3::Identity() + K;
  }
  return detail::rotation_matrix(w / theta, theta);
}

// Optimize Q in SO(3) (Cotton -> centered input) for fixed homomorphism perms via damped
// Riemannian Newton ascent on F(Q) = (1/|G|) sum_g tr(Q R_g Q^T M_g).
void optimize_orientation_so3(const CsmGroupData& G,
                              const std::vector<Vec3>& pos,
                              const std::vector<double>& weights,
                              const std::vector<int>& perms,
                              Mat3& Q) {
  const auto h = static_cast<std::size_t>(G.order);
  const auto n = pos.size();
  const double inv_h = 1.0 / static_cast<double>(G.order);

  std::vector<Mat3> M(h, Mat3::Zero());
  for (std::size_t g = 0; g < h; ++g) {
    Mat3 Mg = Mat3::Zero();
    for (std::size_t i = 0; i < n; ++i) {
      const auto j = static_cast<std::size_t>(perms[g * n + i]);
      Mg.noalias() += weights[i] * pos[i] * pos[j].transpose();
    }
    M[g] = Mg;
  }

  auto eval_fg = [&](const Mat3& Qcur, Vec3& grad) {
    double f = 0.0;
    Mat3 A = Mat3::Zero();
    const Mat3 Qt = Qcur.transpose();
    for (std::size_t g = 0; g < h; ++g) {
      const Mat3 B = Qt * M[g] * Qcur;
      const Mat3& R = G.ops[g].matrix;
      const Mat3 RB = R * B;
      f += RB.trace();
      A.noalias() += RB - B * R;
    }
    f *= inv_h;
    A *= inv_h;
    grad = Vec3(A(1, 2) - A(2, 1), A(2, 0) - A(0, 2), A(0, 1) - A(1, 0));
    return f;
  };

  Vec3 grad = Vec3::Zero();
  double f_cur = eval_fg(Q, grad);
  double lambda = 1e-4;
  constexpr double kEps = 1e-6;

  for (int iter = 0; iter < 25; ++iter) {
    if (grad.norm() < 1e-12) {
      break;
    }
    // Symmetric finite-difference 3x3 Riemannian Hessian of exact analytic gradient.
    Mat3 H = Mat3::Zero();
    for (int k = 0; k < 3; ++k) {
      Vec3 gp = Vec3::Zero();
      Vec3 gm = Vec3::Zero();
      const Vec3 dk = kEps * Vec3::Unit(k);
      (void)eval_fg(Q * exp_so3(dk), gp);
      (void)eval_fg(Q * exp_so3(-dk), gm);
      H.col(k) = (gp - gm) / (2.0 * kEps);
    }
    H = 0.5 * (H + H.transpose());

    const Mat3 base_neg_H = -H;
    Eigen::SelfAdjointEigenSolver<Mat3> es(base_neg_H);
    const double shift = std::max(0.0, -es.eigenvalues()(0));

    bool accepted = false;
    for (int tries = 0; tries < 14; ++tries) {
      const Mat3 neg_H = base_neg_H + (shift + lambda) * Mat3::Identity();
      Vec3 step = neg_H.ldlt().solve(grad);
      const double sn = step.norm();
      if (sn > 0.5) {
        step *= (0.5 / sn);
      }
      const Mat3 Q_try = Q * exp_so3(step);
      Vec3 g_try = Vec3::Zero();
      const double f_try = eval_fg(Q_try, g_try);
      if (f_try > f_cur + 1e-15) {
        Q = Q_try;
        f_cur = f_try;
        grad = g_try;
        lambda = std::max(lambda * 0.3, 1e-12);
        accepted = true;
        break;
      }
      lambda = std::min(lambda * 5.0, 1e8);
    }
    if (!accepted) {
      break;
    }
  }
}

CsmResult finalize_result(const std::string& pg,
                          const Vec3& center,
                          const Mat3& orientation,
                          const std::vector<Vec3>& pos,
                          const std::vector<double>& weights,
                          double q0,
                          const std::vector<Vec3>& p_hat,
                          std::vector<Operation> ops) {
  const std::size_t n = pos.size();
  CsmResult res;
  res.point_group = pg;
  res.center = center;
  res.orientation = orientation;
  res.positions.resize(n);
  double w_sse = 0.0;
  double total_w = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    res.positions[i] = center + p_hat[i];
    const double d2 = (pos[i] - p_hat[i]).squaredNorm();
    w_sse += weights[i] * d2;
    total_w += weights[i];
  }
  res.value = (q0 > 1e-24) ? std::clamp(100.0 * w_sse / q0, 0.0, 100.0) : 0.0;
  res.rmsd = (total_w > 0.0) ? std::sqrt(w_sse / total_w) : 0.0;
  res.operations = std::move(ops);
  return res;
}

std::vector<Vec3> project_from_ops(const std::vector<Vec3>& pos,
                                   const std::vector<Operation>& ops,
                                   const std::vector<int>& inv) {
  const std::size_t n = pos.size();
  const std::size_t h = ops.size();
  const double inv_h = 1.0 / static_cast<double>(h);
  std::vector<Vec3> p_hat(n, Vec3::Zero());
  for (std::size_t i = 0; i < n; ++i) {
    Vec3 avg = Vec3::Zero();
    for (std::size_t g = 0; g < h; ++g) {
      const auto ginv = static_cast<std::size_t>(inv[g]);
      const auto src = static_cast<std::size_t>(ops[ginv].image[i]);
      avg.noalias() += ops[g].matrix * pos[src];
    }
    p_hat[i] = inv_h * avg;
  }
  return p_hat;
}

CsmResult solve_order2(const std::string& pg,
                       const Vec3& center,
                       const std::vector<Vec3>& pos,
                       const std::vector<double>& weights,
                       const std::vector<std::vector<int>>& buckets,
                       double q0,
                       int n_orientations) {
  const std::size_t n = pos.size();
  const bool is_ci = (pg == "Ci");
  const bool is_cs = (pg == "Cs");

  auto build_involution = [&](const Mat3& R, std::vector<int>& full_pi) {
    full_pi.assign(n, 0);
    double sse = 0.0;
    for (const std::vector<int>& b : buckets) {
      const int m = static_cast<int>(b.size());
      const auto um = static_cast<std::size_t>(m);
      const double bw = weights[static_cast<std::size_t>(b[0])];
      std::vector<double> c(um * um);
      for (int i = 0; i < m; ++i) {
        const Vec3 rp = R * pos[static_cast<std::size_t>(b[static_cast<std::size_t>(i)])];
        for (int j = 0; j < m; ++j) {
          c[static_cast<std::size_t>(i) * um + static_cast<std::size_t>(j)] =
              0.25 *
              (rp - pos[static_cast<std::size_t>(b[static_cast<std::size_t>(j)])]).squaredNorm();
        }
      }
      const std::vector<int> pi = solve_involution(c, m);
      for (int i = 0; i < m; ++i) {
        const int src = b[static_cast<std::size_t>(i)];
        const int dst = b[static_cast<std::size_t>(pi[static_cast<std::size_t>(i)])];
        full_pi[static_cast<std::size_t>(src)] = dst;
        sse += bw * c[static_cast<std::size_t>(i) * um +
                      static_cast<std::size_t>(pi[static_cast<std::size_t>(i)])];
      }
    }
    return sse;
  };

  auto make_ops = [&](const Mat3& R, const Vec3& ax, const std::vector<int>& pi) {
    std::vector<Operation> ops(2);
    ops[0].kind = OperationKind::Identity;
    ops[0].matrix = Mat3::Identity();
    ops[0].image.resize(n);
    std::iota(ops[0].image.begin(), ops[0].image.end(), 0);
    if (is_ci) {
      ops[1].kind = OperationKind::Inversion;
    } else if (is_cs) {
      ops[1].kind = OperationKind::Reflection;
    } else {
      ops[1].kind = OperationKind::ProperRotation;
    }
    ops[1].order = is_ci || is_cs ? 1 : 2;
    ops[1].power = is_ci || is_cs ? 0 : 1;
    ops[1].axis = ax;
    ops[1].matrix = R;
    ops[1].image = pi;
    return ops;
  };

  if (is_ci) {
    std::vector<int> pi;
    (void)build_involution(-Mat3::Identity(), pi);
    auto ops = make_ops(-Mat3::Identity(), Vec3::UnitZ(), pi);
    auto p_hat = project_from_ops(pos, ops, {0, 1});
    return finalize_result(pg, center, Mat3::Identity(), pos, weights, q0, p_hat, std::move(ops));
  }

  // Cs or C2: multi-start on S^2 / {+-1}, alternating exact involution <-> exact 3x3 eigvec.
  const std::vector<Vec3> seeds = s2_seeds(pos, weights, n_orientations);

  double best_sse = kInf;
  Vec3 best_u = Vec3::UnitZ();
  std::vector<int> best_pi(n);
  std::iota(best_pi.begin(), best_pi.end(), 0);

  for (const Vec3& seed : seeds) {
    Vec3 u = seed.normalized();
    std::vector<int> pi;
    std::vector<int> prev_pi;
    for (int iter = 0; iter < 20; ++iter) {
      const Mat3 R = is_cs ? detail::reflection_matrix(u) : detail::rotation_matrix(u, detail::kPi);
      (void)build_involution(R, pi);
      if (pi == prev_pi) {
        break;
      }
      prev_pi = pi;
      Mat3 M = Mat3::Zero();
      for (std::size_t i = 0; i < n; ++i) {
        M.noalias() += weights[i] * pos[static_cast<std::size_t>(pi[i])] * pos[i].transpose();
      }
      Eigen::SelfAdjointEigenSolver<Mat3> es(M + M.transpose());
      u = es.eigenvectors().col(is_cs ? 0 : 2).normalized();
    }
    const Mat3 R_fin =
        is_cs ? detail::reflection_matrix(u) : detail::rotation_matrix(u, detail::kPi);
    const double sse = build_involution(R_fin, pi);
    if (sse < best_sse) {
      best_sse = sse;
      best_u = u;
      best_pi = std::move(pi);
    }
  }

  const Mat3 R_best =
      is_cs ? detail::reflection_matrix(best_u) : detail::rotation_matrix(best_u, detail::kPi);
  auto ops = make_ops(R_best, best_u, best_pi);
  auto p_hat = project_from_ops(pos, ops, {0, 1});
  const Mat3 orient = detail::basis_from_z_and_secondary(best_u, Vec3::UnitX());
  return finalize_result(pg, center, orient, pos, weights, q0, p_hat, std::move(ops));
}

CsmResult solve_dinfh(const Vec3& center,
                      const std::vector<Vec3>& pos,
                      const std::vector<double>& weights,
                      const std::vector<std::vector<int>>& buckets,
                      double q0,
                      int n_orientations) {
  const std::size_t n = pos.size();
  const std::vector<Vec3> seeds = s2_seeds(pos, weights, n_orientations);

  auto pair_along = [&](const Vec3& u, std::vector<int>& pi) {
    pi.assign(n, 0);
    double sse = 0.0;
    for (const std::vector<int>& b : buckets) {
      std::vector<std::pair<double, int>> proj;
      proj.reserve(b.size());
      for (int idx : b) {
        proj.emplace_back(pos[static_cast<std::size_t>(idx)].dot(u), idx);
      }
      std::sort(proj.begin(), proj.end());
      const std::size_t m = proj.size();
      for (std::size_t k = 0; k < m; ++k) {
        const int a = proj[k].second;
        const int partner = proj[m - 1 - k].second;
        pi[static_cast<std::size_t>(a)] = partner;
        const double z_sym = 0.5 * (proj[k].first - proj[m - 1 - k].first);
        sse += weights[static_cast<std::size_t>(a)] *
               (pos[static_cast<std::size_t>(a)] - z_sym * u).squaredNorm();
      }
    }
    return sse;
  };

  double best_sse = kInf;
  Vec3 best_u = Vec3::UnitZ();
  std::vector<int> best_pi(n);
  std::iota(best_pi.begin(), best_pi.end(), 0);

  for (const Vec3& seed : seeds) {
    Vec3 u = seed.normalized();
    std::vector<int> pi;
    std::vector<int> prev_pi;
    for (int iter = 0; iter < 20; ++iter) {
      (void)pair_along(u, pi);
      if (pi == prev_pi) {
        break;
      }
      prev_pi = pi;
      Mat3 S = Mat3::Zero();
      for (std::size_t i = 0; i < n; ++i) {
        const Vec3 d = pos[i] - pos[static_cast<std::size_t>(pi[i])];
        S.noalias() += 0.25 * weights[i] * d * d.transpose();
      }
      Eigen::SelfAdjointEigenSolver<Mat3> es(S);
      u = es.eigenvectors().col(2).normalized();
    }
    const double sse = pair_along(u, pi);
    if (sse < best_sse) {
      best_sse = sse;
      best_u = u;
      best_pi = std::move(pi);
    }
  }

  std::vector<Vec3> p_hat(n);
  for (std::size_t i = 0; i < n; ++i) {
    const double z_sym =
        0.5 * (pos[i].dot(best_u) - pos[static_cast<std::size_t>(best_pi[i])].dot(best_u));
    p_hat[i] = z_sym * best_u;
  }
  const Mat3 orient = detail::basis_from_z_and_secondary(best_u, Vec3::UnitX());
  return finalize_result("Dinfh", center, orient, pos, weights, q0, p_hat, {});
}

} // namespace

CsmResult csm(const Molecule& molecule, std::string_view point_group, const CsmOptions& options) {
  if (molecule.size() == 0) {
    throw Error("molecule has no atoms");
  }
  if (options.n_orientations < 1 || options.exact_bucket_limit < 0) {
    throw Error("invalid CSM options");
  }
  for (const Atom& a : molecule.atoms) {
    if (!a.position.allFinite() || !std::isfinite(a.mass)) {
      throw Error("non-finite atom coordinates or mass");
    }
  }

  const std::string pg(point_group);
  const bool is_infinite = (pg == "Cinfv" || pg == "Dinfh" || pg == "Kh");
  if (!is_infinite) {
    const int n_pg = detail::parse_n(pg);
    if (detail::expected_group_order(pg, n_pg) < 0) {
      throw Error("unknown point group: " + pg);
    }
  }

  Molecule mol = molecule;
  if (options.mass_weighted) {
    mol.resolve_masses();
  }
  const std::size_t n = mol.atoms.size();
  std::vector<double> weights(n, 1.0);
  double total_w = 0.0;
  Vec3 center = Vec3::Zero();
  for (std::size_t i = 0; i < n; ++i) {
    weights[i] = options.mass_weighted ? detail::effective_atom_mass(mol.atoms[i]) : 1.0;
    total_w += weights[i];
    center += weights[i] * mol.atoms[i].position;
  }
  center /= total_w;

  std::vector<Vec3> pos(n);
  double q0 = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    pos[i] = mol.atoms[i].position - center;
    q0 += weights[i] * pos[i].squaredNorm();
  }

  // Group atoms by atomic number (and mass if mass_weighted).
  std::vector<std::vector<int>> buckets;
  std::vector<std::pair<int, double>> bucket_keys;
  for (std::size_t i = 0; i < n; ++i) {
    const int z = mol.atoms[i].atomic_number;
    const double m = weights[i];
    std::size_t hit = buckets.size();
    for (std::size_t b = 0; b < buckets.size(); ++b) {
      if (bucket_keys[b].first == z &&
          (!options.mass_weighted || std::abs(bucket_keys[b].second - m) <= detail::kMassTol)) {
        hit = b;
        break;
      }
    }
    if (hit == buckets.size()) {
      buckets.emplace_back();
      bucket_keys.emplace_back(z, m);
    }
    buckets[hit].push_back(static_cast<int>(i));
  }

  if (pg == "C1") {
    Operation id;
    id.kind = OperationKind::Identity;
    id.matrix = Mat3::Identity();
    id.image.resize(n);
    std::iota(id.image.begin(), id.image.end(), 0);
    return finalize_result(pg, center, Mat3::Identity(), pos, weights, q0, pos, {std::move(id)});
  }

  if (pg == "Kh") {
    std::vector<Vec3> zero_pos(n, Vec3::Zero());
    return finalize_result(pg, center, Mat3::Identity(), pos, weights, q0, zero_pos, {});
  }

  if (q0 <= 1e-24) {
    std::vector<Operation> ops;
    if (!is_infinite) {
      const CsmGroupData& G = cached_group_data(pg);
      ops = G.ops;
      for (Operation& op : ops) {
        op.image.resize(n);
        std::iota(op.image.begin(), op.image.end(), 0);
      }
    }
    return finalize_result(pg, center, Mat3::Identity(), pos, weights, q0, pos, std::move(ops));
  }

  // Normalize working coordinates to unit RMS radius so all tolerances and damping are
  // strictly scale-invariant; rescale projected coordinates back to input units at the end.
  const double rms_scale = std::sqrt(q0 / total_w);
  const double inv_scale = 1.0 / rms_scale;
  std::vector<Vec3> norm_pos(n);
  for (std::size_t i = 0; i < n; ++i) {
    norm_pos[i] = inv_scale * pos[i];
  }
  const double norm_q0 = total_w;
  auto unscale = [&](CsmResult res) {
    for (std::size_t i = 0; i < n; ++i) {
      res.positions[i] = center + rms_scale * (res.positions[i] - center);
    }
    res.rmsd *= rms_scale;
    return res;
  };

  if (pg == "Cinfv") {
    Mat3 S = Mat3::Zero();
    for (std::size_t i = 0; i < n; ++i) {
      S.noalias() += weights[i] * norm_pos[i] * norm_pos[i].transpose();
    }
    Eigen::SelfAdjointEigenSolver<Mat3> es(S);
    const Vec3 u = es.eigenvectors().col(2).normalized();
    std::vector<Vec3> p_hat(n);
    for (std::size_t i = 0; i < n; ++i) {
      p_hat[i] = pos[i].dot(u) * u;
    }
    const Mat3 orient = detail::basis_from_z_and_secondary(u, Vec3::UnitX());
    return finalize_result(pg, center, orient, pos, weights, q0, p_hat, {});
  }

  if (pg == "Dinfh") {
    return unscale(
        solve_dinfh(center, norm_pos, weights, buckets, norm_q0, options.n_orientations));
  }

  if (pg == "Ci" || pg == "Cs" || pg == "C2") {
    return unscale(
        solve_order2(pg, center, norm_pos, weights, buckets, norm_q0, options.n_orientations));
  }

  // General finite point group solver: Cn (n>=3), Sn (n>=4), Cnv, Cnh, Dn, Dnh, Dnd,
  // T, Td, Th, O, Oh, I, Ih.
  const CsmGroupData& G = cached_group_data(pg);

  // Build candidate orientation seeds Q (Cotton -> centered input).
  std::vector<Mat3> seeds;
  const std::vector<Mat3> inertia = inertia_frames(norm_pos, weights);
  if (G.is_axial_2dof) {
    for (int k = 0; k < 3; ++k) {
      const Vec3 ax = inertia[0].col(k);
      seeds.emplace_back(detail::basis_from_z_and_secondary(ax, Vec3::UnitX()).transpose());
      seeds.emplace_back(detail::basis_from_z_and_secondary(-ax, Vec3::UnitX()).transpose());
    }
    for (const Vec3& u : fibonacci_hemisphere(options.n_orientations)) {
      seeds.emplace_back(detail::basis_from_z_and_secondary(u, Vec3::UnitX()).transpose());
    }
  } else {
    seeds = inertia;
    if (G.is_axial_3dof) {
      // Degenerate equatorial inertia axes have arbitrary azimuth around the principal Cn axis:
      // sweep azimuth over one fundamental period [0, 2*pi/n) around every principal axis.
      const int n_az = 8;
      const double period = 2.0 * detail::kPi / static_cast<double>(std::max(G.principal_n, 2));
      const bool polar_z = (G.name[0] == 'C'); // Cnv distinguishes +z and -z
      for (int k = 0; k < 3; ++k) {
        for (int sgn : {1, -1}) {
          if (!polar_z && sgn < 0) {
            continue;
          }
          const Vec3 z_ax = static_cast<double>(sgn) * inertia[0].col(k);
          const Mat3 base_Q = detail::basis_from_z_and_secondary(z_ax, Vec3::UnitX()).transpose();
          for (int a = 0; a < n_az; ++a) {
            const double ang = period * static_cast<double>(a) / static_cast<double>(n_az);
            seeds.emplace_back(base_Q * detail::rotation_matrix(Vec3::UnitZ(), ang));
          }
        }
      }
    }
    // Sample SO(3)/G^+ uniformly by filtering a dense Super-Fibonacci grid over all of SO(3)
    // to the Voronoi fundamental domain { Q : tr(Q) >= tr(Q * R_p) for all R_p in G^+ }.
    const int n_proper = std::max(1, static_cast<int>(G.proper_ops.size()));
    const int grid_n = std::min(options.n_orientations * n_proper, 2400);
    const std::vector<Mat3> grid = super_fibonacci_so3(std::max(grid_n, options.n_orientations));
    for (const Mat3& Q : grid) {
      const double tr_q = Q.trace();
      bool in_domain = true;
      for (const Mat3& Rp : G.proper_ops) {
        if ((Q * Rp).trace() > tr_q + 1e-12) {
          in_domain = false;
          break;
        }
      }
      if (in_domain) {
        seeds.push_back(Q);
      }
    }
  }

  // Stage 1: fast screen all seeds (without expensive B&B).
  struct ScoredSeed {
    double sse = kInf;
    Mat3 Q = Mat3::Identity();
    std::vector<int> perms;
  };
  std::vector<ScoredSeed> scored;
  scored.reserve(seeds.size());
  for (const Mat3& Q0 : seeds) {
    auto [perms, sse] = solve_homomorphism(
        G, norm_pos, weights, buckets, Q0, options.exact_bucket_limit, /*allow_exact=*/false);
    scored.push_back({sse, Q0, std::move(perms)});
  }
  std::sort(scored.begin(), scored.end(), [](const ScoredSeed& a, const ScoredSeed& b) {
    return a.sse < b.sse;
  });

  // Stage 2: alternating Q <-> Pi refinement on top distinct seeds (with exact B&B enabled).
  const std::size_t kTopRefine = std::min<std::size_t>(scored.size(), 16);
  double best_sse = kInf;
  Mat3 best_Q = Mat3::Identity();
  std::vector<int> best_perms;

  for (std::size_t si = 0; si < kTopRefine; ++si) {
    Mat3 Q = scored[si].Q;
    std::vector<int> perms = scored[si].perms;
    double cur_sse = scored[si].sse;
    for (int iter = 0; iter < 12; ++iter) {
      optimize_orientation_so3(G, norm_pos, weights, perms, Q);
      auto [new_perms, new_sse] = solve_homomorphism(
          G, norm_pos, weights, buckets, Q, options.exact_bucket_limit, /*allow_exact=*/true);
      const bool same = (new_perms == perms);
      if (new_sse < cur_sse - 1e-12 || iter == 0) {
        perms = std::move(new_perms);
        cur_sse = new_sse;
      } else {
        optimize_orientation_so3(G, norm_pos, weights, perms, Q);
        break;
      }
      if (same) {
        optimize_orientation_so3(G, norm_pos, weights, perms, Q);
        break;
      }
    }
    // Re-evaluate exact SSE at final (Q, perms).
    const Mat3 Qt = Q.transpose();
    std::vector<Vec3> q_all(n);
    for (std::size_t i = 0; i < n; ++i) {
      q_all[i] = Qt * norm_pos[i];
    }
    const double inv_h = 1.0 / static_cast<double>(G.order);
    double final_sse = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
      Vec3 avg = Vec3::Zero();
      for (int g = 0; g < G.order; ++g) {
        const auto ginv = static_cast<std::size_t>(G.inv[static_cast<std::size_t>(g)]);
        const auto src = static_cast<std::size_t>(perms[ginv * n + i]);
        avg.noalias() += G.ops[static_cast<std::size_t>(g)].matrix * q_all[src];
      }
      final_sse += weights[i] * (q_all[i] - inv_h * avg).squaredNorm();
    }
    if (final_sse < best_sse) {
      best_sse = final_sse;
      best_Q = Q;
      best_perms = std::move(perms);
      if (best_sse < 1e-14 * norm_q0) {
        break;
      }
    }
  }

  // Realize operations in centered input frame and compute nearest exact G-symmetric positions.
  std::vector<Operation> ops = G.ops;
  for (int g = 0; g < G.order; ++g) {
    Operation& op = ops[static_cast<std::size_t>(g)];
    op.matrix = best_Q * op.matrix * best_Q.transpose();
    op.axis = best_Q * op.axis;
    if (op.axis.squaredNorm() > 1e-24) {
      op.axis.normalize();
    }
    op.image.resize(n);
    const std::size_t off = static_cast<std::size_t>(g) * n;
    for (std::size_t i = 0; i < n; ++i) {
      op.image[i] = best_perms[off + i];
    }
  }
  const std::vector<Vec3> p_hat = project_from_ops(pos, ops, G.inv);
  return finalize_result(pg, center, best_Q.transpose(), pos, weights, q0, p_hat, std::move(ops));
}

} // namespace molsymm
