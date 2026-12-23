#include "internal.hpp"

#include "molsymm/analysis.hpp"
#include "molsymm/error.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <utility>

namespace molsymm::detail {

int find_image(
    const std::vector<Atom>& atoms, const ElementIndex& by_z, int from, const Mat3& R, double tol) {
  if (tol < 0.0 || from < 0 || static_cast<std::size_t>(from) >= atoms.size() ||
      static_cast<std::size_t>(from) >= by_z.atom_bucket.size()) {
    return -1;
  }
  const Vec3& p = atoms[static_cast<std::size_t>(from)].position;
  const double px = p.x();
  const double py = p.y();
  const double pz = p.z();
  const std::array<double, 3> target{{
      R(0, 0) * px + R(0, 1) * py + R(0, 2) * pz,
      R(1, 0) * px + R(1, 1) * py + R(1, 2) * pz,
      R(2, 0) * px + R(2, 1) * py + R(2, 2) * pz,
  }};
  const auto b = static_cast<std::size_t>(by_z.atom_bucket[static_cast<std::size_t>(from)]);
  const auto start = static_cast<std::size_t>(by_z.offsets[b]);
  const auto end = static_cast<std::size_t>(by_z.offsets[b + 1]);
  const double tc = target[static_cast<std::size_t>(by_z.bucket_axis[b])];
  const double pad = tol + 1e-12 * (1.0 + std::abs(tc));

  auto it = std::lower_bound(by_z.sorted_coord.begin() + static_cast<std::ptrdiff_t>(start),
                             by_z.sorted_coord.begin() + static_cast<std::ptrdiff_t>(end),
                             tc - pad);
  std::size_t k = static_cast<std::size_t>(it - by_z.sorted_coord.begin());
  const double hi = tc + pad;
  const double tol2 = tol * tol;
  int best = -1;
  double best_d2 = tol2 + 1.0;
  for (; k < end && by_z.sorted_coord[k] <= hi; ++k) {
    const int j = by_z.members[k];
    const Vec3& q = atoms[static_cast<std::size_t>(j)].position;
    const double dx = q.x() - target[0];
    const double dy = q.y() - target[1];
    const double dz = q.z() - target[2];
    const double d2 = dx * dx + dy * dy + dz * dz;
    if (d2 <= tol2 && d2 < best_d2) {
      best_d2 = d2;
      best = j;
    }
  }
  return best;
}

std::vector<int>
permutation(const std::vector<Atom>& atoms, const ElementIndex& by_z, const Mat3& R, double tol) {
  const int n = static_cast<int>(atoms.size());
  if (n <= 0) {
    return {};
  }
  const int n_probes = static_cast<int>(std::min<std::size_t>(by_z.probe_atoms.size(), 4));
  std::array<int, 4> probe_dst{};
  for (int p = 0; p < n_probes; ++p) {
    const int dst = find_image(atoms, by_z, by_z.probe_atoms[static_cast<std::size_t>(p)], R, tol);
    if (dst < 0) {
      return {};
    }
    for (int q = 0; q < p; ++q) {
      if (probe_dst[static_cast<std::size_t>(q)] == dst) {
        return {};
      }
    }
    probe_dst[static_cast<std::size_t>(p)] = dst;
  }

  std::vector<int> image(static_cast<std::size_t>(n), -1);
  std::vector<char> taken(static_cast<std::size_t>(n), 0);
  for (int p = 0; p < n_probes; ++p) {
    const int src = by_z.probe_atoms[static_cast<std::size_t>(p)];
    const int dst = probe_dst[static_cast<std::size_t>(p)];
    image[static_cast<std::size_t>(src)] = dst;
    taken[static_cast<std::size_t>(dst)] = 1;
  }
  for (int i = 0; i < n; ++i) {
    if (image[static_cast<std::size_t>(i)] >= 0) {
      continue;
    }
    const int j = find_image(atoms, by_z, i, R, tol);
    if (j < 0 || taken[static_cast<std::size_t>(j)]) {
      return {};
    }
    taken[static_cast<std::size_t>(j)] = 1;
    image[static_cast<std::size_t>(i)] = j;
  }
  return image;
}

bool classify_proper_rotation(const Mat3& M, int& order, int& power, Vec3& axis, int max_order) {
  const double tr = M.trace();
  const double c = std::clamp((tr - 1.0) * 0.5, -1.0, 1.0);
  Vec3 skew(M(2, 1) - M(1, 2), M(0, 2) - M(2, 0), M(1, 0) - M(0, 1));
  const double skew_norm = skew.norm();
  const double s = 0.5 * skew_norm;
  const double ang = std::atan2(s, c); // [0, π]
  if (ang < 1e-8) {
    order = 1;
    power = 0;
    axis = Vec3::UnitZ();
    return true;
  }
  if (skew_norm > 1e-4 || (c > 0.0 && skew_norm > 1e-8)) {
    axis = skew / skew_norm;
  } else {
    // Near 180°: axis is the +1 eigenvector of the symmetric part.
    Eigen::SelfAdjointEigenSolver<Mat3> es(0.5 * (M + M.transpose()));
    axis = Vec3::UnitZ();
    for (int k = 0; k < 3; ++k) {
      if (std::abs(es.eigenvalues()(k) - 1.0) < 1e-4) {
        axis = es.eigenvectors().col(k);
        break;
      }
    }
  }

  const int cap = std::max(max_order, 2);
  constexpr double kAngTol = 1e-3;
  const double turns = ang / (2.0 * kPi);
  int best_n = 0;
  int best_k = 1;
  double best_err = 1e9;
  for (int n = 2; n <= cap; ++n) {
    const int k = static_cast<int>(std::lround(turns * static_cast<double>(n)));
    if (k < 1 || k > n / 2) {
      continue;
    }
    const double err = std::abs(ang - 2.0 * kPi * k / n);
    if (err < best_err - 1e-12 && std::gcd(k, n) == 1) {
      best_err = err;
      best_n = n;
      best_k = k;
      if (best_err < 1e-10) {
        break;
      }
    }
  }
  if (best_n == 0 || best_err > kAngTol) {
    return false;
  }
  order = best_n;
  power = best_k;
  return true;
}

bool tag_operation_from_matrix(Operation& neu, double matrix_tol, int max_order) {
  const Mat3& M = neu.matrix;
  const double det = M.determinant();
  const double tr = M.trace();
  if (matrices_equal(M, Mat3::Identity(), matrix_tol)) {
    neu.kind = OperationKind::Identity;
    neu.order = 1;
    neu.power = 0;
    neu.axis = Vec3::UnitZ();
    neu.plane = PlaneKind::None;
    return true;
  }
  if (matrices_equal(M, -Mat3::Identity(), matrix_tol)) {
    neu.kind = OperationKind::Inversion;
    neu.order = 1;
    neu.power = 0;
    neu.axis = Vec3::UnitZ();
    neu.plane = PlaneKind::None;
    return true;
  }
  if (std::abs(det - 1.0) < 1e-6) {
    neu.kind = OperationKind::ProperRotation;
    int ord = 0;
    int pow = 0;
    Vec3 ax = Vec3::UnitZ();
    if (!classify_proper_rotation(M, ord, pow, ax, max_order)) {
      return false;
    }
    if (ord <= 1) {
      neu.kind = OperationKind::Identity;
      neu.order = 1;
      neu.power = 0;
      neu.axis = Vec3::UnitZ();
    } else {
      neu.order = ord;
      neu.power = pow;
      neu.axis = ax;
    }
    neu.plane = PlaneKind::None;
    return true;
  }
  if (std::abs(det + 1.0) < 1e-6) {
    if (matrices_equal(M * M, Mat3::Identity(), matrix_tol) && std::abs(tr - 1.0) < 1e-4) {
      neu.kind = OperationKind::Reflection;
      neu.order = 1;
      neu.power = 0;
      Eigen::SelfAdjointEigenSolver<Mat3> es(0.5 * (M + M.transpose()));
      neu.axis = Vec3::UnitZ();
      for (int k = 0; k < 3; ++k) {
        if (std::abs(es.eigenvalues()(k) + 1.0) < 1e-4) {
          neu.axis = es.eigenvectors().col(k);
          break;
        }
      }
      neu.plane = PlaneKind::None;
      return true;
    }
    neu.kind = OperationKind::ImproperRotation;
    Vec3 ax(M(2, 1) - M(1, 2), M(0, 2) - M(2, 0), M(1, 0) - M(0, 1));
    if (ax.norm() < 1e-4) {
      Eigen::SelfAdjointEigenSolver<Mat3> es(0.5 * (M + M.transpose()));
      for (int k = 0; k < 3; ++k) {
        if (std::abs(es.eigenvalues()(k) + 1.0) < 0.5) {
          ax = es.eigenvectors().col(k);
          break;
        }
      }
    }
    if (ax.norm() > 1e-12) {
      neu.axis = ax.normalized();
    } else {
      neu.axis = Vec3::UnitZ();
    }
    const Mat3 proper = reflection_matrix(neu.axis) * M;
    int prop_ord = 0;
    int prop_pow = 0;
    Vec3 prop_ax = neu.axis;
    if (!classify_proper_rotation(proper, prop_ord, prop_pow, prop_ax, max_order) || prop_ord < 2) {
      return false;
    }
    neu.order = prop_ord;
    neu.power = prop_pow;
    if (prop_ax.squaredNorm() > 1e-24) {
      neu.axis = prop_ax.normalized();
    }
    neu.plane = PlaneKind::None;
    return true;
  }
  return false;
}

namespace {

std::vector<int> compose_or_match(const std::vector<Atom>& atoms,
                                  const ElementIndex& by_z,
                                  std::span<const int> left_img,
                                  std::span<const int> right_img,
                                  const Mat3& M,
                                  double tol) {
  const std::size_t n = atoms.size();
  if (left_img.size() == n && right_img.size() == n) {
    const double tol2 = tol * tol;
    std::vector<int> composed(n);
    bool ok = true;
    for (std::size_t a = 0; a < n; ++a) {
      const int target = left_img[static_cast<std::size_t>(right_img[a])];
      if (target < 0 || static_cast<std::size_t>(target) >= n ||
          (M * atoms[a].position - atoms[static_cast<std::size_t>(target)].position).squaredNorm() >
              tol2) {
        ok = false;
        break;
      }
      composed[a] = target;
    }
    if (ok) {
      return composed;
    }
  }
  return permutation(atoms, by_z, M, tol);
}

bool contains_matrix(const std::vector<Operation>& ops,
                     const std::vector<double>& traces,
                     const Mat3& M,
                     double tr,
                     double matrix_tol,
                     double trace_tol) {
  for (std::size_t k = 0; k < ops.size(); ++k) {
    if (std::abs(traces[k] - tr) <= trace_tol && matrices_equal(ops[k].matrix, M, matrix_tol)) {
      return true;
    }
  }
  return false;
}

template <typename TryBuild>
void close_frontier(std::vector<Operation>& ops,
                    double matrix_tol,
                    int max_order,
                    TryBuild&& try_build) {
  if (static_cast<int>(ops.size()) > max_order) {
    throw Error("group order exceeded max_group_order");
  }
  const double trace_tol = 3.0 * matrix_tol;
  std::vector<double> traces;
  traces.reserve(static_cast<std::size_t>(std::min(max_order, 256)));
  for (const Operation& op : ops) {
    traces.push_back(op.matrix.trace());
  }
  std::size_t done = 0;
  while (done < ops.size()) {
    const std::size_t n = ops.size();
    for (std::size_t i = 0; i < n; ++i) {
      const std::size_t j_start = (i < done) ? done : 0;
      for (std::size_t j = j_start; j < n; ++j) {
        const Mat3 M = ops[i].matrix * ops[j].matrix;
        const double tr = M.trace();
        if (contains_matrix(ops, traces, M, tr, matrix_tol, trace_tol)) {
          continue;
        }
        Operation neu;
        neu.matrix = M;
        if (!try_build(ops[i], ops[j], neu)) {
          continue;
        }
        if (static_cast<int>(ops.size()) + 1 > max_order) {
          throw Error("group order exceeded max_group_order");
        }
        traces.push_back(tr);
        ops.push_back(std::move(neu));
      }
    }
    done = n;
  }
}

} // namespace

void close_group(std::vector<Operation>& ops,
                 const std::vector<Atom>& atoms,
                 const ElementIndex& by_z,
                 double match_tol,
                 double matrix_tol,
                 int max_order,
                 int max_axis_order) {
  const bool has_e = std::any_of(ops.begin(), ops.end(), [](const Operation& op) {
    return op.kind == OperationKind::Identity;
  });
  if (!has_e) {
    Operation e;
    e.kind = OperationKind::Identity;
    e.matrix = Mat3::Identity();
    e.image.resize(atoms.size());
    for (int i = 0; i < static_cast<int>(atoms.size()); ++i) {
      e.image[static_cast<std::size_t>(i)] = i;
    }
    ops.push_back(std::move(e));
  }

  for (Operation& op : ops) {
    if (op.image.empty() && !atoms.empty()) {
      op.image = permutation(atoms, by_z, op.matrix, match_tol);
    }
  }
  if (!atoms.empty()) {
    ops.erase(std::remove_if(ops.begin(),
                             ops.end(),
                             [&](const Operation& op) { return op.image.size() != atoms.size(); }),
              ops.end());
  }

  const int tag_cap = std::max(48, max_axis_order);
  close_frontier(
      ops, matrix_tol, max_order, [&](const Operation& lhs, const Operation& rhs, Operation& neu) {
        if (!atoms.empty()) {
          neu.image = compose_or_match(atoms, by_z, lhs.image, rhs.image, neu.matrix, match_tol);
          if (neu.image.empty()) {
            return false;
          }
        }
        return tag_operation_from_matrix(neu, matrix_tol, tag_cap);
      });
}

void close_group_abstract(std::vector<Operation>& ops, double matrix_tol, int max_order) {
  const bool has_e = std::any_of(ops.begin(), ops.end(), [&](const Operation& op) {
    return op.kind == OperationKind::Identity ||
           matrices_equal(op.matrix, Mat3::Identity(), matrix_tol);
  });
  if (!has_e) {
    Operation e;
    e.kind = OperationKind::Identity;
    e.matrix = Mat3::Identity();
    ops.push_back(std::move(e));
  }
  const int tag_cap = std::max(48, max_order);
  for (Operation& op : ops) {
    if (op.kind == OperationKind::Identity &&
        matrices_equal(op.matrix, Mat3::Identity(), matrix_tol)) {
      continue;
    }
    if (!tag_operation_from_matrix(op, matrix_tol, tag_cap)) {
      throw Error("unrecognized symmetry operation matrix");
    }
  }
  dedupe_operations(ops, matrix_tol);
  if (static_cast<int>(ops.size()) > max_order) {
    throw Error("group order exceeded max_group_order");
  }

  // Cayley-graph BFS: right-multiplying by the initial generators generates any finite group.
  std::vector<Mat3> gens;
  gens.reserve(ops.size());
  for (const Operation& op : ops) {
    if (op.kind != OperationKind::Identity) {
      gens.push_back(op.matrix);
    }
  }
  const double trace_tol = 3.0 * matrix_tol;
  std::vector<double> traces;
  traces.reserve(static_cast<std::size_t>(std::min(max_order, 256)));
  for (const Operation& op : ops) {
    traces.push_back(op.matrix.trace());
  }
  for (std::size_t head = 0; head < ops.size(); ++head) {
    const Mat3 base = ops[head].matrix;
    for (const Mat3& g : gens) {
      const Mat3 M = base * g;
      const double tr = M.trace();
      if (contains_matrix(ops, traces, M, tr, matrix_tol, trace_tol)) {
        continue;
      }
      Operation neu;
      neu.matrix = M;
      if (!tag_operation_from_matrix(neu, matrix_tol, tag_cap)) {
        throw Error("unrecognized symmetry operation matrix");
      }
      if (static_cast<int>(ops.size()) + 1 > max_order) {
        throw Error("group order exceeded max_group_order");
      }
      traces.push_back(tr);
      ops.push_back(std::move(neu));
    }
  }
}

void assign_conjugacy_classes(std::vector<Operation>& ops, double matrix_tol) {
  const int n = static_cast<int>(ops.size());
  std::vector<int> cls(static_cast<std::size_t>(n), -1);
  std::vector<double> traces(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    traces[static_cast<std::size_t>(i)] = ops[static_cast<std::size_t>(i)].matrix.trace();
  }
  const double trace_tol = 3.0 * matrix_tol + 1e-6;
  int next = 0;
  for (int i = 0; i < n; ++i) {
    const auto ui = static_cast<std::size_t>(i);
    if (cls[ui] >= 0) {
      continue;
    }
    cls[ui] = next;
    const OperationKind ki = ops[ui].kind;
    if (ki == OperationKind::Identity || ki == OperationKind::Inversion) {
      ++next;
      continue;
    }
    const double tri = traces[ui];
    std::vector<int> candidates;
    for (int j = i + 1; j < n; ++j) {
      const auto uj = static_cast<std::size_t>(j);
      if (cls[uj] < 0 && ops[uj].kind == ki && std::abs(traces[uj] - tri) <= trace_tol) {
        candidates.push_back(j);
      }
    }
    for (int g = 0; g < n && !candidates.empty(); ++g) {
      const Mat3& G = ops[static_cast<std::size_t>(g)].matrix;
      const Mat3 conj = G * ops[ui].matrix * G.transpose();
      for (std::size_t c = 0; c < candidates.size();) {
        const int j = candidates[c];
        if (matrices_equal(ops[static_cast<std::size_t>(j)].matrix, conj, matrix_tol)) {
          cls[static_cast<std::size_t>(j)] = next;
          candidates[c] = candidates.back();
          candidates.pop_back();
        } else {
          ++c;
        }
      }
    }
    ++next;
  }
  for (int i = 0; i < n; ++i) {
    ops[static_cast<std::size_t>(i)].class_index = cls[static_cast<std::size_t>(i)];
  }
}

std::vector<EquivalenceSet> orbits_from_operations(const std::vector<Operation>& ops, int n_atoms) {
  if (n_atoms <= 0) {
    return {};
  }
  std::vector<int> label(static_cast<std::size_t>(n_atoms), -1);
  std::vector<int> queue;
  queue.reserve(static_cast<std::size_t>(n_atoms));
  int next = 0;
  for (int i = 0; i < n_atoms; ++i) {
    if (label[static_cast<std::size_t>(i)] >= 0) {
      continue;
    }
    label[static_cast<std::size_t>(i)] = next;
    queue.clear();
    queue.push_back(i);
    for (std::size_t head = 0; head < queue.size(); ++head) {
      const int a = queue[head];
      for (const Operation& op : ops) {
        if (static_cast<int>(op.image.size()) != n_atoms) {
          continue;
        }
        const int j = op.image[static_cast<std::size_t>(a)];
        if (j >= 0 && j < n_atoms && label[static_cast<std::size_t>(j)] < 0) {
          label[static_cast<std::size_t>(j)] = next;
          queue.push_back(j);
        }
      }
    }
    ++next;
  }
  std::vector<EquivalenceSet> sets(static_cast<std::size_t>(next));
  for (int i = 0; i < n_atoms; ++i) {
    sets[static_cast<std::size_t>(label[static_cast<std::size_t>(i)])].atoms.push_back(i);
  }
  return sets;
}

void populate_group_metadata(Analysis& a, int n_group) {
  a.infinite = a.point_group == "Cinfv" || a.point_group == "Dinfh" || a.point_group == "Kh";
  a.order = a.infinite ? 0 : static_cast<int>(a.operations.size());
  a.symmetry_number = symmetry_number_for(a.point_group, n_group);
  if (!a.infinite) {
    assign_conjugacy_classes(a.operations, a.matrix_tol);
  }
  if (!a.operations.empty()) {
    a.equivalence_sets = orbits_from_operations(a.operations, a.molecule.size());
  }
  a.character_table = build_character_table(a.point_group, n_group, a.operations);
  a.subgroups = constructive_subgroups(a.point_group, n_group);
}

int dinfh_inversion_partner(const Analysis& a, int atom) {
  const int n = a.molecule.size();
  if (atom < 0 || atom >= n) {
    return -1;
  }
  const Atom& ai = a.molecule.atoms[static_cast<std::size_t>(atom)];
  const double mi = effective_atom_mass(ai);
  auto compatible = [&](int j) {
    if (j < 0 || j >= n) {
      return false;
    }
    const Atom& aj = a.molecule.atoms[static_cast<std::size_t>(j)];
    return aj.atomic_number == ai.atomic_number &&
           std::abs(effective_atom_mass(aj) - mi) <= kMassTol;
  };
  for (const Operation& op : a.operations) {
    if (op.kind == OperationKind::Inversion && static_cast<int>(op.image.size()) == n) {
      const int p = op.image[static_cast<std::size_t>(atom)];
      if (compatible(p)) {
        return p;
      }
      break;
    }
  }
  int partner = -1;
  double best_d2 = 1e18;
  for (int j = 0; j < n; ++j) {
    if (!compatible(j)) {
      continue;
    }
    const double d2 =
        (a.molecule.atoms[static_cast<std::size_t>(j)].position + ai.position).squaredNorm();
    if (d2 < best_d2) {
      best_d2 = d2;
      partner = j;
    }
  }
  return partner;
}

} // namespace molsymm::detail
