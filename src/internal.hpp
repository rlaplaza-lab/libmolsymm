#pragma once

#include "molsymm/molecule.hpp"
#include "molsymm/types.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <span>
#include <string>
#include <unordered_map>
#include <vector>

#include "molsymm/masses.hpp"

namespace molsymm {
struct Analysis;
}

namespace molsymm::detail {

inline constexpr double kPi = 3.14159265358979323846;
inline constexpr double kMassTol = 1e-4;

inline int parse_n(const std::string& name) {
  std::size_t i = 0;
  while (i < name.size() && !std::isdigit(static_cast<unsigned char>(name[i]))) {
    ++i;
  }
  if (i >= name.size()) {
    return 0;
  }
  constexpr int kMaxParsedOrder = 10000;
  int n = 0;
  while (i < name.size() && std::isdigit(static_cast<unsigned char>(name[i]))) {
    const int digit = name[i] - '0';
    if (n > (kMaxParsedOrder - digit) / 10) {
      return kMaxParsedOrder + 1;
    }
    n = n * 10 + digit;
    ++i;
  }
  return n;
}

inline bool parallel_axis_cos2(const Vec3& a, const Vec3& b, double cos_tol2) {
  const double na2 = a.squaredNorm();
  const double nb2 = b.squaredNorm();
  if (na2 < 1e-24 || nb2 < 1e-24) {
    return false;
  }
  const double d = a.dot(b);
  return d * d >= cos_tol2 * na2 * nb2;
}

inline bool parallel_axis(const Vec3& a, const Vec3& b, double angle_tol) {
  if (angle_tol >= 0.5 * kPi) {
    return a.squaredNorm() >= 1e-24 && b.squaredNorm() >= 1e-24;
  }
  const double c = std::cos(std::max(angle_tol, 0.0));
  return parallel_axis_cos2(a, b, c * c);
}

inline void canonicalize_direction(Vec3& d) {
  for (int k = 0; k < 3; ++k) {
    if (std::abs(d(k)) > 1e-10) {
      if (d(k) < 0) {
        d = -d;
      }
      break;
    }
  }
}

inline void canonicalize_axis(Vec3& u) {
  if (u.z() < -1e-12 || (std::abs(u.z()) < 1e-12 && u.y() < -1e-12) ||
      (std::abs(u.z()) < 1e-12 && std::abs(u.y()) < 1e-12 && u.x() < 0.0)) {
    u = -u;
  }
}

struct AxisBucketKey {
  std::int32_t ix = 0;
  std::int32_t iy = 0;
  std::int32_t iz = 0;
  bool operator==(const AxisBucketKey& o) const = default;
};

struct AxisBucketHash {
  std::size_t operator()(const AxisBucketKey& k) const {
    return (static_cast<std::size_t>(static_cast<std::uint32_t>(k.ix)) * 73856093U) ^
           (static_cast<std::size_t>(static_cast<std::uint32_t>(k.iy)) * 19349663U) ^
           (static_cast<std::size_t>(static_cast<std::uint32_t>(k.iz)) * 83492791U);
  }
};

struct AxisSet {
  std::vector<Vec3> axes;
  std::unordered_map<AxisBucketKey, std::vector<int>, AxisBucketHash> buckets;
  double inv_bin;
  double cos_tol2;

  explicit AxisSet(double angle_tol)
      : inv_bin(1.0 / std::max(angle_tol, 1e-4)), cos_tol2([&]() {
          const double c = std::cos(std::clamp(angle_tol, 0.0, 0.5 * kPi));
          return c * c;
        }()) {}

  static AxisBucketKey bucket_of(const Vec3& u, double inv) {
    return {static_cast<std::int32_t>(std::floor(u.x() * inv + 0.5)),
            static_cast<std::int32_t>(std::floor(u.y() * inv + 0.5)),
            static_cast<std::int32_t>(std::floor(u.z() * inv + 0.5))};
  }

  [[nodiscard]] bool matches_neighborhood(const AxisBucketKey& key, const Vec3& u) const {
    for (int dx = -1; dx <= 1; ++dx) {
      for (int dy = -1; dy <= 1; ++dy) {
        for (int dz = -1; dz <= 1; ++dz) {
          auto it = buckets.find({key.ix + dx, key.iy + dy, key.iz + dz});
          if (it == buckets.end()) {
            continue;
          }
          for (int idx : it->second) {
            if (parallel_axis_cos2(axes[static_cast<std::size_t>(idx)], u, cos_tol2)) {
              return true;
            }
          }
        }
      }
    }
    return false;
  }

  bool try_add(const Vec3& a) {
    if (a.squaredNorm() < 1e-20) {
      return false;
    }
    Vec3 u = a.normalized();
    canonicalize_axis(u);
    const AxisBucketKey key = bucket_of(u, inv_bin);
    if (matches_neighborhood(key, u)) {
      return false;
    }
    if (std::abs(u.z()) * inv_bin <= 1.5) {
      const AxisBucketKey neg_key = bucket_of(-u, inv_bin);
      if (neg_key != key && matches_neighborhood(neg_key, u)) {
        return false;
      }
    }
    buckets[key].push_back(static_cast<int>(axes.size()));
    axes.push_back(u);
    return true;
  }

  void add(const Vec3& a) { (void)try_add(a); }
};

inline Mat3 rotation_matrix(const Vec3& axis, double angle) {
  Vec3 u = axis.normalized();
  const double c = std::cos(angle);
  const double s = std::sin(angle);
  Mat3 K = Mat3::Zero();
  K(0, 1) = -u.z();
  K(0, 2) = u.y();
  K(1, 0) = u.z();
  K(1, 2) = -u.x();
  K(2, 0) = -u.y();
  K(2, 1) = u.x();
  return Mat3::Identity() + s * K + (1.0 - c) * (K * K);
}

inline Mat3 reflection_matrix(const Vec3& normal) {
  Vec3 n = normal.normalized();
  return Mat3::Identity() - 2.0 * n * n.transpose();
}

inline Mat3 improper_rotation_matrix(const Vec3& axis, double angle) {
  return reflection_matrix(axis) * rotation_matrix(axis, angle);
}

inline Mat3 inversion_matrix() {
  return -Mat3::Identity();
}

inline bool matrices_equal(const Mat3& a, const Mat3& b, double tol) {
  return (a - b).cwiseAbs().maxCoeff() <= tol;
}

inline bool axis_on_z(const Operation& op) {
  return op.axis.norm() > 1e-12 && std::abs(op.axis.normalized().z()) > 0.9;
}

inline bool axis_parallel_to_c4(const Vec3& axis, const std::vector<Operation>& ops) {
  if (axis.norm() < 1e-12) {
    return false;
  }
  const Vec3 u = axis.normalized();
  return std::any_of(ops.begin(), ops.end(), [&](const Operation& op) {
    return op.kind == OperationKind::ProperRotation && op.order == 4 && op.axis.norm() > 1e-12 &&
           std::abs(u.dot(op.axis.normalized())) > 0.9;
  });
}

inline bool is_half_turn_rotation(const Operation& op) {
  if (op.kind != OperationKind::ProperRotation || op.order < 2) {
    return false;
  }
  if (op.order == 2) {
    return true;
  }
  return (op.order % 2 == 0 && op.power == op.order / 2) ||
         std::abs(op.matrix.trace() + 1.0) < 1e-4;
}

inline Mat3 basis_from_z_and_secondary(Vec3 z, Vec3 secondary) {
  z.normalize();
  Vec3 y = z.cross(secondary);
  if (y.norm() < 1e-8) {
    secondary = (std::abs(z.x()) < 0.9) ? Vec3::UnitX() : Vec3::UnitY();
    y = z.cross(secondary);
  }
  y.normalize();
  const Vec3 x = y.cross(z);
  Mat3 R;
  R.row(0) = x.transpose();
  R.row(1) = y.transpose();
  R.row(2) = z.transpose();
  if (R.determinant() < 0.0) {
    R.row(1) *= -1.0;
  }
  return R;
}

inline void transform_frame(Molecule& mol, std::vector<Operation>& ops, const Mat3& R) {
  for (Atom& a : mol.atoms) {
    a.position = R * a.position;
  }
  for (Operation& op : ops) {
    op.matrix = R * op.matrix * R.transpose();
    op.axis = R * op.axis;
    if (op.axis.squaredNorm() > 1e-24) {
      op.axis.normalize();
    }
  }
}

inline void
tag_reflection_planes(std::vector<Operation>& ops, const std::string& point_group, int n) {
  const bool is_dnd_or_td = point_group == "Td" || (!point_group.empty() && point_group[0] == 'D' &&
                                                    point_group.back() == 'd');
  const bool split_even_axial = n >= 2 && (n % 2 == 0) && !point_group.empty() &&
                                (point_group[0] == 'C' || point_group[0] == 'D') &&
                                (point_group.back() == 'v' || point_group.back() == 'h');
  for (Operation& op : ops) {
    if (op.kind != OperationKind::Reflection || op.axis.squaredNorm() < 1e-24) {
      continue;
    }
    const Vec3 nrm = op.axis.normalized();
    const double dz = std::abs(nrm.dot(Vec3::UnitZ()));
    if (dz > 0.9) {
      op.plane = PlaneKind::Horizontal;
    } else if (!is_dnd_or_td && dz < 0.2) {
      op.plane = (!split_even_axial ||
                  std::abs(nrm.dot(Vec3::UnitX())) >= std::abs(nrm.dot(Vec3::UnitY())))
                     ? PlaneKind::Vertical
                     : PlaneKind::Dihedral;
    } else {
      op.plane = PlaneKind::Dihedral;
    }
  }
}

/// Dimensionless matrix tolerance from an axis/plane angle tolerance (radians).
/// A relative rotation by θ has Frobenius/entry scale ~ 2 sin(θ/2).
inline double matrix_tol_from_angle(double angle_tol) {
  return std::max(2.0 * std::sin(0.5 * std::max(angle_tol, 1e-8)), 1e-8);
}

inline void dedupe_operations(std::vector<Operation>& ops, double tol) {
  std::vector<Operation> uniq;
  uniq.reserve(ops.size());
  for (const Operation& op : ops) {
    bool found = false;
    for (const Operation& u : uniq) {
      if (matrices_equal(u.matrix, op.matrix, tol)) {
        found = true;
        break;
      }
    }
    if (!found) {
      uniq.push_back(op);
    }
  }
  ops.swap(uniq);
}

inline double effective_atom_mass(const Atom& a) {
  if (a.mass > 0.0) {
    return a.mass;
  }
  const double m = atomic_mass(a.atomic_number);
  return (m > 0.0) ? m : 1.0;
}

struct ElementIndex {
  std::vector<int> atom_bucket;
  std::vector<int> offsets;
  std::vector<int> bucket_axis;
  std::vector<int> members;
  std::vector<double> sorted_coord;
  int max_bucket_size = 0;
};

inline ElementIndex build_element_index(const std::vector<Atom>& atoms) {
  struct Species {
    int z = 0;
    double mass = 0.0;
    int count = 0;
  };
  std::vector<Species> species;
  ElementIndex idx;
  idx.atom_bucket.resize(atoms.size());
  for (std::size_t i = 0; i < atoms.size(); ++i) {
    const int z = atoms[i].atomic_number;
    const double m = effective_atom_mass(atoms[i]);
    int bucket = -1;
    for (std::size_t s = 0; s < species.size(); ++s) {
      if (species[s].z == z && std::abs(species[s].mass - m) <= kMassTol) {
        bucket = static_cast<int>(s);
        break;
      }
    }
    if (bucket < 0) {
      bucket = static_cast<int>(species.size());
      species.push_back({z, m, 0});
    }
    idx.atom_bucket[i] = bucket;
    ++species[static_cast<std::size_t>(bucket)].count;
  }
  idx.offsets.resize(species.size() + 1, 0);
  for (std::size_t s = 0; s < species.size(); ++s) {
    idx.offsets[s + 1] = idx.offsets[s] + species[s].count;
    idx.max_bucket_size = std::max(idx.max_bucket_size, species[s].count);
  }
  idx.members.resize(atoms.size());
  std::vector<int> cursor(idx.offsets.begin(),
                          idx.offsets.begin() + static_cast<std::ptrdiff_t>(species.size()));
  for (int i = 0; i < static_cast<int>(atoms.size()); ++i) {
    const auto b = static_cast<std::size_t>(idx.atom_bucket[static_cast<std::size_t>(i)]);
    idx.members[static_cast<std::size_t>(cursor[b]++)] = i;
  }
  idx.bucket_axis.resize(species.size(), 2);
  idx.sorted_coord.resize(atoms.size(), 0.0);
  for (std::size_t b = 0; b < species.size(); ++b) {
    const auto start = static_cast<std::size_t>(idx.offsets[b]);
    const auto end = static_cast<std::size_t>(idx.offsets[b + 1]);
    if (start >= end) {
      continue;
    }
    Vec3 lo = atoms[static_cast<std::size_t>(idx.members[start])].position;
    Vec3 hi = lo;
    for (std::size_t k = start + 1; k < end; ++k) {
      const Vec3& p = atoms[static_cast<std::size_t>(idx.members[k])].position;
      lo = lo.cwiseMin(p);
      hi = hi.cwiseMax(p);
    }
    const Vec3 span = hi - lo;
    int best_ax = 0;
    if (span.y() > span.x()) {
      best_ax = 1;
    }
    if (span.z() > span[best_ax]) {
      best_ax = 2;
    }
    idx.bucket_axis[b] = best_ax;
    std::sort(idx.members.begin() + static_cast<std::ptrdiff_t>(start),
              idx.members.begin() + static_cast<std::ptrdiff_t>(end),
              [&](int lhs, int rhs) {
                return atoms[static_cast<std::size_t>(lhs)].position[best_ax] <
                       atoms[static_cast<std::size_t>(rhs)].position[best_ax];
              });
    for (std::size_t k = start; k < end; ++k) {
      idx.sorted_coord[k] = atoms[static_cast<std::size_t>(idx.members[k])].position[best_ax];
    }
  }
  return idx;
}

int find_image(
    const std::vector<Atom>& atoms, const ElementIndex& by_z, int from, const Mat3& R, double tol);

std::vector<int>
permutation(const std::vector<Atom>& atoms, const ElementIndex& by_z, const Mat3& R, double tol);

CharacterTable
build_character_table(const std::string& name, int n, const std::vector<Operation>& ops);

int symmetry_number_for(const std::string& name, int n);

std::vector<std::string> constructive_subgroups(const std::string& name, int n);

int expected_group_order(const std::string& name, int n);

void close_group_abstract(std::vector<Operation>& ops, double matrix_tol, int max_order);
std::vector<Operation> realize_point_group(const std::string& name);

std::string classify_operations(const std::vector<Operation>& ops,
                                bool linear,
                                bool spherical_top,
                                double angle_tol);

bool classify_proper_rotation(const Mat3& M, int& order, int& power, Vec3& axis);

bool tag_operation_from_matrix(Operation& neu, double matrix_tol);

void close_group(std::vector<Operation>& ops,
                 const std::vector<Atom>& atoms,
                 const ElementIndex& by_z,
                 double match_tol,
                 double matrix_tol,
                 int max_order);

void assign_conjugacy_classes(std::vector<Operation>& ops, double matrix_tol);

std::vector<EquivalenceSet> orbits_from_operations(const std::vector<Operation>& ops, int n_atoms);

void populate_group_metadata(Analysis& a, int n_group);

int dinfh_inversion_partner(const Analysis& a, int atom);

void align_to_frame(Molecule& mol,
                    std::vector<Operation>& ops,
                    Mat3& orientation,
                    const Tolerances& tol,
                    const Vec3& sevals,
                    bool spherical,
                    bool linear,
                    const std::string& point_group,
                    const Vec3& input_x_in_frame,
                    const Vec3& input_z_in_frame);

} // namespace molsymm::detail

namespace molsymm {

std::vector<EquivalenceSet> build_equivalence_sets(const Molecule& mol, double tol);

} // namespace molsymm
