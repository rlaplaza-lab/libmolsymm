#include "internal.hpp"

#include "molsymm/analysis.hpp"
#include "molsymm/error.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <set>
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
  auto has_action = [&](const std::vector<int>& img, bool proper) {
    return std::any_of(ops.begin(), ops.end(), [&](const Operation& existing) {
      return (existing.matrix.determinant() > 0.0) == proper && existing.image == img;
    });
  };
  close_frontier(
      ops, matrix_tol, max_order, [&](const Operation& lhs, const Operation& rhs, Operation& neu) {
        if (!atoms.empty()) {
          neu.image = compose_or_match(atoms, by_z, lhs.image, rhs.image, neu.matrix, match_tol);
          if (neu.image.empty() || has_action(neu.image, neu.matrix.determinant() > 0.0)) {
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

namespace {

void add_kind(KindCounts& c, OperationKind kind) {
  switch (kind) {
  case OperationKind::Identity:
    ++c.identity;
    break;
  case OperationKind::ProperRotation:
    ++c.proper;
    break;
  case OperationKind::ImproperRotation:
    ++c.improper;
    break;
  case OperationKind::Reflection:
    ++c.reflection;
    break;
  case OperationKind::Inversion:
    ++c.inversion;
    break;
  }
}

} // namespace

KindCounts count_kinds(const std::vector<Operation>& ops) {
  KindCounts c;
  for (const Operation& op : ops) {
    add_kind(c, op.kind);
  }
  return c;
}

KindCounts count_kinds_indexed(const std::vector<Operation>& parent,
                               const std::vector<int>& indices) {
  KindCounts c;
  for (int idx : indices) {
    add_kind(c, parent[static_cast<std::size_t>(idx)].kind);
  }
  return c;
}

bool fingerprint_matches(const std::string& name, int n, const KindCounts& c) {
  if (c.identity != 1) {
    return false;
  }
  if (name == "C1") {
    return c.proper == 0 && c.improper == 0 && c.reflection == 0 && c.inversion == 0;
  }
  if (name == "Cs") {
    return c.reflection == 1 && c.proper == 0 && c.improper == 0 && c.inversion == 0;
  }
  if (name == "Ci") {
    return c.inversion == 1 && c.proper == 0 && c.improper == 0 && c.reflection == 0;
  }
  if (name == "T") {
    return c.proper == 11 && c.improper == 0 && c.reflection == 0 && c.inversion == 0;
  }
  if (name == "Td") {
    return c.proper == 11 && c.improper == 6 && c.reflection == 6 && c.inversion == 0;
  }
  if (name == "Th") {
    return c.proper == 11 && c.improper == 8 && c.reflection == 3 && c.inversion == 1;
  }
  if (name == "O") {
    return c.proper == 23 && c.improper == 0 && c.reflection == 0 && c.inversion == 0;
  }
  if (name == "Oh") {
    return c.proper == 23 && c.improper == 14 && c.reflection == 9 && c.inversion == 1;
  }
  if (name == "I") {
    return c.proper == 59 && c.improper == 0 && c.reflection == 0 && c.inversion == 0;
  }
  if (name == "Ih") {
    return c.proper == 59 && c.improper == 44 && c.reflection == 15 && c.inversion == 1;
  }
  if (name.empty() || n < 2) {
    return false;
  }
  if (name[0] == 'S') {
    return c.proper + c.improper + c.inversion == n - 1 && c.reflection == 0;
  }
  if (name[0] == 'C') {
    if (name.back() == 'v') {
      return c.proper == n - 1 && c.reflection == n && c.improper == 0 && c.inversion == 0;
    }
    if (name.back() == 'h') {
      if (n % 2 == 0) {
        return c.proper == n - 1 && c.reflection == 1 && c.inversion == 1 && c.improper == n - 2;
      }
      return c.proper == n - 1 && c.reflection == 1 && c.inversion == 0 && c.improper == n - 1;
    }
    return c.proper == n - 1 && c.reflection == 0 && c.improper == 0 && c.inversion == 0;
  }
  if (name[0] == 'D') {
    if (name.back() == 'h') {
      if (n % 2 == 0) {
        return c.proper == 2 * n - 1 && c.reflection == n + 1 && c.inversion == 1 &&
               c.improper == n - 2;
      }
      return c.proper == 2 * n - 1 && c.reflection == n + 1 && c.inversion == 0 &&
             c.improper == n - 1;
    }
    if (name.back() == 'd') {
      if (n % 2 == 1) {
        return c.proper == 2 * n - 1 && c.reflection == n && c.inversion == 1 &&
               c.improper == n - 1;
      }
      return c.proper == 2 * n - 1 && c.reflection == n && c.inversion == 0 && c.improper == n;
    }
    return c.proper == 2 * n - 1 && c.reflection == 0 && c.improper == 0 && c.inversion == 0;
  }
  return false;
}

bool operation_matches_atoms(const std::vector<Atom>& atoms, const Operation& op, double tol) {
  const std::size_t n = atoms.size();
  if (n == 0) {
    return true;
  }
  if (op.image.size() != n) {
    return false;
  }
  const double tol2 = tol * tol;
  std::vector<char> seen(n, 0);
  for (std::size_t a = 0; a < n; ++a) {
    const int dst = op.image[a];
    if (dst < 0 || static_cast<std::size_t>(dst) >= n || seen[static_cast<std::size_t>(dst)]) {
      return false;
    }
    seen[static_cast<std::size_t>(dst)] = 1;
    const auto udst = static_cast<std::size_t>(dst);
    if (atoms[a].atomic_number != atoms[udst].atomic_number ||
        std::abs(effective_atom_mass(atoms[a]) - effective_atom_mass(atoms[udst])) > kMassTol) {
      return false;
    }
    if ((op.matrix * atoms[a].position - atoms[udst].position).squaredNorm() > tol2) {
      return false;
    }
  }
  return true;
}

namespace {

bool composed_perm_matches(const Operation& lhs, const Operation& rhs, const Operation& prod) {
  const std::size_t n = lhs.image.size();
  if (n == 0) {
    return true;
  }
  if (rhs.image.size() != n || prod.image.size() != n) {
    return false;
  }
  for (std::size_t a = 0; a < n; ++a) {
    const int mid = rhs.image[a];
    if (mid < 0 || static_cast<std::size_t>(mid) >= n ||
        lhs.image[static_cast<std::size_t>(mid)] != prod.image[a]) {
      return false;
    }
  }
  return true;
}

double max_matrix_closure_error(const std::vector<Operation>& ops) {
  double worst = 0.0;
  const std::size_t h = ops.size();
  for (std::size_t i = 0; i < h; ++i) {
    for (std::size_t j = 0; j < h; ++j) {
      const Mat3 prod = ops[i].matrix * ops[j].matrix;
      double best = 1e18;
      for (std::size_t k = 0; k < h; ++k) {
        best = std::min(best, (prod - ops[k].matrix).norm());
      }
      worst = std::max(worst, best);
    }
  }
  return worst;
}

double subgroup_symmetrize_rmsd(const std::vector<Atom>& atoms, const std::vector<Operation>& ops) {
  const std::size_t n = atoms.size();
  if (n == 0 || ops.empty()) {
    return 0.0;
  }
  const double inv_g = 1.0 / static_cast<double>(ops.size());
  std::vector<Vec3> avg(n, Vec3::Zero());
  for (const Operation& op : ops) {
    if (op.image.size() != n) {
      return 1e18;
    }
    for (std::size_t j = 0; j < n; ++j) {
      const auto i = static_cast<std::size_t>(op.image[j]);
      avg[i] += op.matrix * atoms[j].position;
    }
  }
  double sum = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    sum += (inv_g * avg[i] - atoms[i].position).squaredNorm();
  }
  return std::sqrt(sum / static_cast<double>(n));
}

std::vector<Mat3> candidate_cotton_frames(const std::vector<Operation>& ops,
                                          const std::string& pg) {
  std::vector<Mat3> frames;
  auto push_unique = [&](const Mat3& R) {
    for (const Mat3& existing : frames) {
      if ((existing - R).norm() < 1e-6) {
        return;
      }
    }
    frames.push_back(R);
  };
  auto push_zx = [&](const Vec3& z, const Vec3& x) {
    push_unique(basis_from_z_and_secondary(z, x));
    push_unique(basis_from_z_and_secondary(-z, x));
  };

  if (pg == "C1" || pg == "Ci") {
    push_unique(Mat3::Identity());
    return frames;
  }

  const bool is_poly =
      pg == "T" || pg == "Td" || pg == "Th" || pg == "O" || pg == "Oh" || pg == "I" || pg == "Ih";
  std::vector<Vec3> z_cands;
  if (pg == "Cs") {
    for (const Operation& op : ops) {
      if (op.kind == OperationKind::Reflection && op.axis.squaredNorm() > 1e-24) {
        z_cands.push_back(op.axis.normalized());
        break;
      }
    }
  } else if (is_poly) {
    const bool tetra = (pg == "T" || pg == "Td" || pg == "Th");
    int target_n = 2;
    if (pg == "O" || pg == "Oh") {
      target_n = 4;
    } else if (pg == "I" || pg == "Ih") {
      target_n = 5;
    }
    for (const Operation& op : ops) {
      if (op.kind == OperationKind::ProperRotation && op.axis.squaredNorm() > 1e-24 &&
          (tetra ? is_half_turn_rotation(op) : (effective_rotation_order(op) == target_n))) {
        z_cands.push_back(op.axis.normalized());
        break;
      }
    }
  } else if (pg == "D2" || pg == "D2h") {
    for (const Operation& op : ops) {
      if (is_half_turn_rotation(op) && op.axis.squaredNorm() > 1e-24) {
        z_cands.push_back(op.axis.normalized());
      }
    }
  } else if (pg == "D2d" || (!pg.empty() && pg[0] == 'S')) {
    int best_s = 0;
    Vec3 best = Vec3::UnitZ();
    for (const Operation& op : ops) {
      if (op.kind == OperationKind::ImproperRotation && op.axis.squaredNorm() > 1e-24 &&
          op.order > best_s) {
        best_s = op.order;
        best = op.axis.normalized();
      }
    }
    if (best_s > 0) {
      z_cands.push_back(best);
    }
  } else {
    int best_n = 1;
    Vec3 best = Vec3::UnitZ();
    for (const Operation& op : ops) {
      if (op.kind == OperationKind::ProperRotation && op.axis.squaredNorm() > 1e-24 &&
          effective_rotation_order(op) > best_n) {
        best_n = effective_rotation_order(op);
        best = op.axis.normalized();
      }
    }
    if (best_n >= 2) {
      z_cands.push_back(best);
    }
  }

  for (const Vec3& z : z_cands) {
    bool added_sec = false;
    for (const Operation& op : ops) {
      if (op.axis.squaredNorm() < 1e-24 || std::abs(op.axis.normalized().dot(z)) >= 0.2) {
        continue;
      }
      if (!is_poly && op.kind == OperationKind::Reflection) {
        const Vec3 x = op.axis.normalized().cross(z);
        if (x.norm() > 1e-6) {
          push_zx(z, x);
          added_sec = true;
        }
      } else if (is_half_turn_rotation(op)) {
        const Vec3 x = op.axis.normalized();
        push_zx(z, x);
        if (is_poly) {
          push_zx(z, -x);
        }
        added_sec = true;
      }
    }
    if (!added_sec) {
      push_zx(z, Vec3::UnitX());
    }
  }
  return frames;
}

} // namespace

void dedupe_operations_by_action(std::vector<Operation>& ops,
                                 const std::vector<Atom>& atoms,
                                 double mat_tol) {
  if (atoms.empty()) {
    dedupe_operations(ops, mat_tol);
    return;
  }
  auto action_sse = [&](const Operation& op) {
    if (op.image.size() != atoms.size()) {
      return 1e18;
    }
    double sse = 0.0;
    for (std::size_t a = 0; a < atoms.size(); ++a) {
      sse += (op.matrix * atoms[a].position - atoms[static_cast<std::size_t>(op.image[a])].position)
                 .squaredNorm();
    }
    return sse;
  };

  std::vector<Operation> uniq;
  std::vector<double> uniq_sse;
  uniq.reserve(ops.size());
  uniq_sse.reserve(ops.size());
  for (Operation& op : ops) {
    const bool proper = op.matrix.determinant() > 0.0;
    const double sse = action_sse(op);
    std::size_t hit = uniq.size();
    for (std::size_t k = 0; k < uniq.size(); ++k) {
      const bool same_action =
          (uniq[k].matrix.determinant() > 0.0) == proper && uniq[k].image == op.image;
      if (same_action || matrices_equal(uniq[k].matrix, op.matrix, mat_tol)) {
        hit = k;
        break;
      }
    }
    if (hit == uniq.size()) {
      uniq.push_back(std::move(op));
      uniq_sse.push_back(sse);
    } else if (uniq[hit].kind != OperationKind::Identity && sse < uniq_sse[hit] - 1e-18) {
      uniq[hit] = std::move(op);
      uniq_sse[hit] = sse;
    }
  }
  ops.swap(uniq);
}

bool is_closed_finite_group(const std::vector<Operation>& ops,
                            const std::string& point_group,
                            int n_group,
                            double mat_tol) {
  const int expect = expected_group_order(point_group, n_group);
  if (expect <= 0 || static_cast<int>(ops.size()) != expect) {
    return false;
  }
  if (!fingerprint_matches(point_group, n_group, count_kinds(ops))) {
    return false;
  }
  const std::size_t h = ops.size();
  const double trace_tol = 3.0 * mat_tol;
  std::vector<double> traces(h);
  for (std::size_t i = 0; i < h; ++i) {
    traces[i] = ops[i].matrix.trace();
  }
  for (std::size_t i = 0; i < h; ++i) {
    for (std::size_t j = 0; j < h; ++j) {
      const Mat3 prod = ops[i].matrix * ops[j].matrix;
      const double tr = prod.trace();
      bool matched = false;
      for (std::size_t k = 0; k < h; ++k) {
        if (std::abs(traces[k] - tr) <= trace_tol && matrices_equal(ops[k].matrix, prod, mat_tol) &&
            composed_perm_matches(ops[i], ops[j], ops[k])) {
          matched = true;
          break;
        }
      }
      if (!matched) {
        return false;
      }
    }
  }
  return true;
}

bool exactify_group_operations(std::vector<Operation>& ops,
                               const std::string& point_group,
                               const std::vector<Atom>& atoms,
                               double primary_tol,
                               double mat_tol) {
  if (ops.empty()) {
    return false;
  }
  const int n_group = parse_n(point_group);
  const int expect = expected_group_order(point_group, n_group);
  if (expect <= 0 || static_cast<int>(ops.size()) != expect ||
      !fingerprint_matches(point_group, n_group, count_kinds(ops))) {
    return false;
  }

  if (max_matrix_closure_error(ops) <= 1e-12) {
    return is_closed_finite_group(ops, point_group, n_group, mat_tol);
  }

  if (expect > 240) {
    return false;
  }

  std::vector<Operation> exact_ops;
  try {
    exact_ops = realize_point_group(point_group);
  } catch (const Error&) {
    return false;
  }
  if (exact_ops.size() != ops.size()) {
    return false;
  }

  const std::size_t h = ops.size();
  const double match_frob_tol = std::max(6.0 * mat_tol, 0.25);
  const std::vector<Mat3> frames = candidate_cotton_frames(ops, point_group);

  for (const Mat3& R_to_cotton : frames) {
    Mat3 Q = R_to_cotton.transpose(); // Cotton -> analysis frame
    std::vector<int> match(h, -1);
    std::vector<char> used(h, 0);
    bool bijection = true;
    for (std::size_t i = 0; i < h; ++i) {
      int best_k = -1;
      double best_d = match_frob_tol;
      for (std::size_t k = 0; k < h; ++k) {
        if (used[k]) {
          continue;
        }
        const Mat3 cand = Q * exact_ops[k].matrix * Q.transpose();
        const double d = (cand - ops[i].matrix).norm();
        if (d < best_d) {
          best_d = d;
          best_k = static_cast<int>(k);
        }
      }
      if (best_k < 0) {
        bijection = false;
        break;
      }
      match[i] = best_k;
      used[static_cast<std::size_t>(best_k)] = 1;
    }
    if (!bijection) {
      continue;
    }

    // Refine Q in SO(3) to minimize sum_i ||Q G_i Q^T - O_i||_F^2.
    for (int iter = 0; iter < 6; ++iter) {
      Mat3 H = Mat3::Zero();
      for (std::size_t i = 0; i < h; ++i) {
        const Mat3& Gi = exact_ops[static_cast<std::size_t>(match[i])].matrix;
        const Mat3& Oi = ops[i].matrix;
        H.noalias() += Oi * Q * Gi.transpose() + Oi.transpose() * Q * Gi;
      }
      Eigen::JacobiSVD<Mat3> svd(H, Eigen::ComputeFullU | Eigen::ComputeFullV);
      const Mat3& U = svd.matrixU();
      const Mat3& V = svd.matrixV();
      Mat3 D = Mat3::Identity();
      if ((U * V.transpose()).determinant() < 0.0) {
        D(2, 2) = -1.0;
      }
      Q = U * D * V.transpose();
    }

    std::vector<Operation> refined(h);
    bool all_ok = true;
    for (std::size_t i = 0; i < h; ++i) {
      const Operation& ex = exact_ops[static_cast<std::size_t>(match[i])];
      Operation& dst = refined[i];
      dst = ex;
      dst.matrix = Q * ex.matrix * Q.transpose();
      dst.axis = Q * ex.axis;
      if (dst.axis.squaredNorm() > 1e-24) {
        dst.axis.normalize();
      }
      dst.image = ops[i].image;
      if (!operation_matches_atoms(atoms, dst, 2.0 * primary_tol)) {
        all_ok = false;
        break;
      }
    }
    if (all_ok && max_matrix_closure_error(refined) <= 1e-11 &&
        is_closed_finite_group(refined, point_group, n_group, 1e-6)) {
      ops = std::move(refined);
      return true;
    }
  }
  return false;
}

void extract_maximal_closed_subgroup(std::vector<Operation>& ops,
                                     const std::vector<Atom>& atoms,
                                     double primary_tol,
                                     double mat_tol,
                                     double angle_tol,
                                     bool spherical) {
  std::vector<Operation> pool;
  pool.reserve(ops.size());
  Operation identity_op;
  identity_op.kind = OperationKind::Identity;
  identity_op.matrix = Mat3::Identity();
  identity_op.image.resize(atoms.size());
  for (std::size_t a = 0; a < atoms.size(); ++a) {
    identity_op.image[a] = static_cast<int>(a);
  }
  pool.push_back(identity_op);

  for (const Operation& op : ops) {
    if (op.kind != OperationKind::Identity && operation_matches_atoms(atoms, op, primary_tol)) {
      pool.push_back(op);
    }
  }
  dedupe_operations_by_action(pool, atoms, mat_tol);

  const std::size_t m = pool.size();
  if (m <= 1) {
    ops = std::move(pool);
    return;
  }

  // Exact partial Cayley table on pool: require exact permutation homomorphism and
  // tolerate accumulated axis skew (exactify_group_operations enforces < 1e-11 afterward).
  const double cayley_mat_tol = std::max(4.0 * mat_tol, 0.08);
  const double trace_tol = 3.0 * cayley_mat_tol;
  std::vector<int> mul(m * m, -1);
  std::vector<double> traces(m);
  for (std::size_t i = 0; i < m; ++i) {
    traces[i] = pool[i].matrix.trace();
  }
  for (std::size_t i = 0; i < m; ++i) {
    mul[i] = static_cast<int>(i);
    mul[i * m] = static_cast<int>(i);
  }
  for (std::size_t i = 1; i < m; ++i) {
    for (std::size_t j = 1; j < m; ++j) {
      const Mat3 prod = pool[i].matrix * pool[j].matrix;
      const double tr = prod.trace();
      int best_k = -1;
      double best_err = cayley_mat_tol + 1.0;
      for (std::size_t k = 0; k < m; ++k) {
        if (std::abs(traces[k] - tr) <= trace_tol &&
            composed_perm_matches(pool[i], pool[j], pool[k])) {
          const double err = (pool[k].matrix - prod).cwiseAbs().maxCoeff();
          if (err <= cayley_mat_tol && err < best_err) {
            best_err = err;
            best_k = static_cast<int>(k);
          }
        }
      }
      mul[i * m + j] = best_k;
    }
  }

  auto close_indices = [&](const std::vector<int>& seeds) -> std::vector<int> {
    std::vector<char> in_set(m, 0);
    std::vector<int> elems;
    elems.reserve(m);
    in_set[0] = 1;
    elems.push_back(0);
    for (int s : seeds) {
      if (s > 0 && static_cast<std::size_t>(s) < m && !in_set[static_cast<std::size_t>(s)]) {
        in_set[static_cast<std::size_t>(s)] = 1;
        elems.push_back(s);
      }
    }
    std::size_t done = 0;
    while (done < elems.size()) {
      const std::size_t cur = elems.size();
      for (std::size_t i = 0; i < cur; ++i) {
        const std::size_t j_start = (i < done) ? done : 0;
        for (std::size_t j = j_start; j < cur; ++j) {
          const int p =
              mul[static_cast<std::size_t>(elems[i]) * m + static_cast<std::size_t>(elems[j])];
          if (p < 0) {
            return {};
          }
          if (!in_set[static_cast<std::size_t>(p)]) {
            in_set[static_cast<std::size_t>(p)] = 1;
            elems.push_back(p);
          }
        }
      }
      done = cur;
    }
    std::sort(elems.begin(), elems.end());
    return elems;
  };

  std::vector<int> valid_elems;
  std::vector<std::vector<int>> cyclic_reps;
  std::set<std::vector<int>> seen_cyclic;
  for (int i = 1; i < static_cast<int>(m); ++i) {
    std::vector<int> cyc = close_indices({i});
    if (!cyc.empty()) {
      valid_elems.push_back(i);
      if (seen_cyclic.insert(cyc).second) {
        cyclic_reps.push_back(std::move(cyc));
      }
    }
  }

  std::vector<Operation> best_ops{identity_op};
  double best_rmsd = 0.0;
  std::string best_pg = "C1";
  std::set<std::vector<int>> visited;
  std::vector<std::vector<int>> valid_subgroups;

  auto evaluate = [&](const std::vector<int>& indices) {
    if (indices.size() <= 1 || !visited.insert(indices).second) {
      return;
    }
    std::vector<Operation> sub;
    sub.reserve(indices.size());
    for (int idx : indices) {
      sub.push_back(pool[static_cast<std::size_t>(idx)]);
    }
    const std::string pg = classify_operations(sub, false, spherical, angle_tol);
    if (!exactify_group_operations(sub, pg, atoms, primary_tol, cayley_mat_tol)) {
      return;
    }
    valid_subgroups.push_back(indices);
    const double r = subgroup_symmetrize_rmsd(atoms, sub);
    const bool better =
        (sub.size() > best_ops.size()) ||
        (sub.size() == best_ops.size() &&
         (r < best_rmsd - 1e-12 || (std::abs(r - best_rmsd) <= 1e-12 && pg < best_pg)));
    if (better) {
      best_ops = std::move(sub);
      best_rmsd = r;
      best_pg = pg;
    }
  };

  // 1-generator cyclic subgroups.
  for (const std::vector<int>& cyc : cyclic_reps) {
    evaluate(cyc);
  }

  // 2-generator closures (using one generator per distinct cyclic subgroup).
  std::vector<int> gen_reps;
  gen_reps.reserve(cyclic_reps.size());
  for (const std::vector<int>& cyc : cyclic_reps) {
    if (cyc.size() >= 2) {
      gen_reps.push_back(cyc[1]);
    }
  }
  for (std::size_t a = 0; a < gen_reps.size(); ++a) {
    for (std::size_t b = a + 1; b < gen_reps.size(); ++b) {
      const int ga = gen_reps[a];
      const int gb = gen_reps[b];
      if (mul[static_cast<std::size_t>(ga) * m + static_cast<std::size_t>(gb)] < 0) {
        continue;
      }
      std::vector<int> closed = close_indices({ga, gb});
      evaluate(closed);
    }
  }

  // Iterated extension (handles 3-generator groups like Dnh, Th, Oh, Ih).
  std::size_t head = 0;
  while (head < valid_subgroups.size()) {
    const std::vector<int> base = valid_subgroups[head++];
    for (int h_elem : valid_elems) {
      if (std::binary_search(base.begin(), base.end(), h_elem)) {
        continue;
      }
      bool compat = true;
      for (int s : base) {
        if (mul[static_cast<std::size_t>(s) * m + static_cast<std::size_t>(h_elem)] < 0) {
          compat = false;
          break;
        }
      }
      if (!compat) {
        continue;
      }
      std::vector<int> seeds = base;
      seeds.push_back(h_elem);
      std::vector<int> extended = close_indices(seeds);
      evaluate(extended);
    }
  }

  ops = std::move(best_ops);
}

} // namespace molsymm::detail
