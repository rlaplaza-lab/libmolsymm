#include "molsymm/analysis.hpp"

#include "internal.hpp"
#include "molsymm/error.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <sstream>
#include <utility>
#include <vector>

namespace molsymm {
namespace {

Operation make_cn(const Vec3& axis,
                  int n,
                  int power,
                  const std::vector<Atom>& atoms,
                  const detail::ElementIndex& by_z,
                  double tol) {
  Operation op;
  op.kind = OperationKind::ProperRotation;
  op.order = n;
  op.power = power;
  op.axis = axis.normalized();
  op.matrix = detail::rotation_matrix(op.axis, 2.0 * detail::kPi * power / n);
  op.image = detail::permutation(atoms, by_z, op.matrix, tol);
  return op;
}

Operation make_sigma(const Vec3& normal,
                     PlaneKind plane,
                     const std::vector<Atom>& atoms,
                     const detail::ElementIndex& by_z,
                     double tol) {
  Operation op;
  op.kind = OperationKind::Reflection;
  op.order = 1;
  op.axis = normal.normalized();
  op.plane = plane;
  op.matrix = detail::reflection_matrix(op.axis);
  op.image = detail::permutation(atoms, by_z, op.matrix, tol);
  return op;
}

Operation make_sn(const Vec3& axis,
                  int n,
                  int power,
                  const std::vector<Atom>& atoms,
                  const detail::ElementIndex& by_z,
                  double tol) {
  Operation op;
  op.kind = OperationKind::ImproperRotation;
  op.order = n;
  op.power = power;
  op.axis = axis.normalized();
  op.matrix = detail::improper_rotation_matrix(op.axis, 2.0 * detail::kPi * power / n);
  op.image = detail::permutation(atoms, by_z, op.matrix, tol);
  return op;
}

bool atoms_collinear(const Molecule& mol, double tol) {
  if (mol.size() <= 2) {
    return true;
  }
  int i0 = 0;
  double rmax = 0.0;
  for (int i = 0; i < mol.size(); ++i) {
    const double r = mol.atoms[static_cast<std::size_t>(i)].position.norm();
    if (r > rmax) {
      rmax = r;
      i0 = i;
    }
  }
  if (rmax < tol) {
    return true;
  }
  const Vec3 axis = mol.atoms[static_cast<std::size_t>(i0)].position.normalized();
  for (int i = 0; i < mol.size(); ++i) {
    const Vec3& p = mol.atoms[static_cast<std::size_t>(i)].position;
    if (p.norm() < tol) {
      continue;
    }
    const double cross = axis.cross(p).norm();
    if (cross > tol) {
      return false;
    }
  }
  return true;
}

struct AxisOrder {
  int n = 1;
  std::vector<int> image;
};

std::vector<int> step_perm(const std::vector<int>& cur, const std::vector<int>& gen) {
  std::vector<int> next(cur.size());
  for (std::size_t i = 0; i < cur.size(); ++i) {
    next[i] = gen[static_cast<std::size_t>(cur[i])];
  }
  return next;
}

AxisOrder highest_order_on_axis(const std::vector<Atom>& atoms,
                                const detail::ElementIndex& by_z,
                                const Vec3& axis,
                                int max_n,
                                double tol) {
  // Scan upward: skip n if a proper divisor failed; after first hit g, only multiples of g.
  std::vector<char> failed(static_cast<std::size_t>(max_n) + 1, 0);
  int best_n = 1;
  std::vector<int> best_image;
  for (int n = 2; n <= max_n; ++n) {
    bool ruled_out = false;
    for (int d = 2; d < n; ++d) {
      if (n % d == 0 && failed[static_cast<std::size_t>(d)]) {
        ruled_out = true;
        break;
      }
    }
    if (ruled_out) {
      failed[static_cast<std::size_t>(n)] = 1;
      continue;
    }
    // Higher orders on this axis must be multiples of the current hit; do not mark
    // non-multiples failed (that would poison composites like C6 after C2 via C3).
    if (best_n > 1 && n % best_n != 0) {
      continue;
    }
    Mat3 R = detail::rotation_matrix(axis, 2.0 * detail::kPi / n);
    std::vector<int> image = detail::permutation(atoms, by_z, R, tol);
    if (!image.empty()) {
      best_n = n;
      best_image = std::move(image);
    } else {
      failed[static_cast<std::size_t>(n)] = 1;
    }
  }
  if (best_n < 2) {
    return {};
  }
  return {best_n, std::move(best_image)};
}

bool orbit_spans_r3(const std::vector<Atom>& atoms, const std::vector<int>& orbit, double tol) {
  int i0 = -1;
  double rmax2 = tol * tol;
  for (int idx : orbit) {
    const double r2 = atoms[static_cast<std::size_t>(idx)].position.squaredNorm();
    if (r2 > rmax2) {
      rmax2 = r2;
      i0 = idx;
    }
  }
  if (i0 < 0) {
    return false;
  }
  const Vec3 u0 = atoms[static_cast<std::size_t>(i0)].position.normalized();
  int i1 = -1;
  double nmax2 = tol * tol;
  for (int idx : orbit) {
    const double c2 = u0.cross(atoms[static_cast<std::size_t>(idx)].position).squaredNorm();
    if (c2 > nmax2) {
      nmax2 = c2;
      i1 = idx;
    }
  }
  if (i1 < 0) {
    return false;
  }
  const Vec3 nrm = u0.cross(atoms[static_cast<std::size_t>(i1)].position).normalized();
  return std::any_of(orbit.begin(), orbit.end(), [&](int idx) {
    return std::abs(nrm.dot(atoms[static_cast<std::size_t>(idx)].position)) > tol;
  });
}

std::vector<std::size_t> spanning_seed_indices(const std::vector<Atom>& atoms,
                                               const std::vector<int>& orbit) {
  const std::size_t m = orbit.size();
  auto pos = [&](std::size_t k) -> const Vec3& {
    return atoms[static_cast<std::size_t>(orbit[k])].position;
  };
  std::size_t s0 = 0;
  double best0 = -1.0;
  for (std::size_t k = 0; k < m; ++k) {
    const double d2 = pos(k).squaredNorm();
    if (d2 > best0) {
      best0 = d2;
      s0 = k;
    }
  }
  std::size_t s1 = s0;
  double best1 = -1.0;
  for (std::size_t k = 0; k < m; ++k) {
    const double d2 = (pos(k) - pos(s0)).squaredNorm();
    if (d2 > best1) {
      best1 = d2;
      s1 = k;
    }
  }
  Vec3 u01 = pos(s1) - pos(s0);
  if (u01.squaredNorm() > 1e-24) {
    u01.normalize();
  }
  std::size_t s2 = s1;
  double best2 = -1.0;
  for (std::size_t k = 0; k < m; ++k) {
    const double d2 = (pos(k) - pos(s0)).cross(u01).squaredNorm();
    if (d2 > best2) {
      best2 = d2;
      s2 = k;
    }
  }
  Vec3 n012 = (pos(s1) - pos(s0)).cross(pos(s2) - pos(s0));
  if (n012.squaredNorm() > 1e-24) {
    n012.normalize();
  }
  std::size_t s3 = s2;
  double best3 = -1.0;
  for (std::size_t k = 0; k < m; ++k) {
    const double d = std::abs((pos(k) - pos(s0)).dot(n012));
    if (d > best3) {
      best3 = d;
      s3 = k;
    }
  }
  std::vector<std::size_t> seeds;
  for (std::size_t s : {s0, s1, s2, s3}) {
    if (std::find(seeds.begin(), seeds.end(), s) == seeds.end()) {
      seeds.push_back(s);
    }
  }
  return seeds;
}

Vec3 sign_principal_axis(Vec3 v) {
  if (v.norm() < 1e-15) {
    return Vec3::UnitZ();
  }
  v.normalize();
  int best = 0;
  for (int i = 1; i < 3; ++i) {
    if (std::abs(v(i)) > std::abs(v(best)) + 1e-15) {
      best = i;
    }
  }
  if (v(best) < 0.0) {
    v = -v;
  }
  return v;
}

struct OpSummary {
  bool has_inversion = false;
  bool has_sigma_h = false;
  bool has_sigma_v = false;
  int highest_cn = 1;
  int n_perp_c2 = 0;
  int n_c3 = 0;
  int n_c4 = 0;
  int n_c5 = 0;
  Vec3 primary_axis = Vec3::UnitZ();
  std::vector<Vec3> c2_axes;
};

OpSummary summarize_operations(const std::vector<Operation>& ops, double angle_tol) {
  OpSummary s;
  detail::AxisSet c2(angle_tol);
  detail::AxisSet c3(angle_tol);
  detail::AxisSet c4(angle_tol);
  detail::AxisSet c5(angle_tol);
  for (const Operation& op : ops) {
    if (op.kind == OperationKind::Inversion) {
      s.has_inversion = true;
      continue;
    }
    if (op.kind != OperationKind::ProperRotation) {
      continue;
    }
    const int eff_order = detail::effective_rotation_order(op);
    if (eff_order > s.highest_cn) {
      s.highest_cn = eff_order;
      s.primary_axis = op.axis.normalized();
    }
    if (detail::is_half_turn_rotation(op)) {
      c2.add(op.axis);
    }
    if (eff_order == 3) {
      c3.add(op.axis);
    } else if (eff_order == 4) {
      c4.add(op.axis);
    } else if (eff_order == 5) {
      c5.add(op.axis);
    }
  }
  s.n_c3 = static_cast<int>(c3.axes.size());
  s.n_c4 = static_cast<int>(c4.axes.size());
  s.n_c5 = static_cast<int>(c5.axes.size());
  for (const Vec3& ax : c2.axes) {
    if (std::abs(ax.dot(s.primary_axis)) < 0.2) {
      ++s.n_perp_c2;
    }
  }
  for (const Operation& op : ops) {
    if (op.kind != OperationKind::Reflection || op.axis.squaredNorm() < 1e-24) {
      continue;
    }
    if (std::abs(op.axis.normalized().dot(s.primary_axis)) > 0.9) {
      s.has_sigma_h = true;
    } else {
      s.has_sigma_v = true;
    }
  }
  s.c2_axes = std::move(c2.axes);
  return s;
}

Vec3 pick_secondary_in_plane(const std::vector<Operation>& ops,
                             const Vec3& primary,
                             const Vec3& preferred_x) {
  Vec3 best = Vec3::Zero();
  double best_score = -1.0;
  auto consider = [&](Vec3 cand) {
    cand = cand - cand.dot(primary) * primary;
    if (cand.norm() < 1e-8) {
      return;
    }
    cand.normalize();
    if (cand.dot(preferred_x) < 0.0) {
      cand = -cand;
    }
    const double score = cand.dot(preferred_x);
    if (score > best_score) {
      best_score = score;
      best = cand;
    }
  };
  for (const Operation& op : ops) {
    if (op.kind == OperationKind::ProperRotation && op.order == 2 &&
        std::abs(op.axis.normalized().dot(primary)) < 0.2) {
      consider(op.axis.normalized());
    }
  }
  if (best_score >= 0.0) {
    return best;
  }
  for (const Operation& op : ops) {
    if (op.kind == OperationKind::Reflection && std::abs(op.axis.normalized().dot(primary)) < 0.2) {
      consider(op.axis.cross(primary));
    }
  }
  if (best_score >= 0.0) {
    return best;
  }
  Vec3 fallback = preferred_x - preferred_x.dot(primary) * primary;
  if (fallback.norm() < 1e-8) {
    fallback = (std::abs(primary.x()) < 0.9) ? Vec3::UnitX() : Vec3::UnitY();
    fallback = fallback - fallback.dot(primary) * primary;
  }
  return fallback.normalized();
}

Vec3 pick_spherical_primary(const std::vector<Operation>& ops,
                            const Vec3& input_z,
                            const Vec3& input_x) {
  int best_n = 1;
  for (const Operation& op : ops) {
    if (op.kind == OperationKind::ProperRotation && op.order > best_n) {
      best_n = op.order;
    }
  }
  Vec3 best = Vec3::UnitZ();
  double best_abs = -1.0;
  double best_signed = 0.0;
  double best_abs_x = -1.0;
  for (const Operation& op : ops) {
    if (op.kind != OperationKind::ProperRotation || op.order != best_n) {
      continue;
    }
    Vec3 a = op.axis.normalized();
    double oz = a.dot(input_z);
    if (oz < 0.0) {
      a = -a;
      oz = -oz;
    }
    const double abs_z = std::abs(a.dot(input_z));
    const double abs_x = std::abs(a.dot(input_x));
    const bool better = abs_z > best_abs + 1e-12 ||
                        (std::abs(abs_z - best_abs) <= 1e-12 &&
                         (oz > best_signed + 1e-12 ||
                          (std::abs(oz - best_signed) <= 1e-12 && abs_x > best_abs_x + 1e-12)));
    if (better) {
      best_abs = abs_z;
      best_signed = oz;
      best_abs_x = abs_x;
      best = a;
    }
  }
  return best;
}

} // namespace

namespace detail {

std::string classify_point_group(const std::vector<Operation>& ops,
                                 bool linear,
                                 bool has_inversion,
                                 bool has_sigma_h,
                                 bool has_sigma_v,
                                 int highest_cn,
                                 int n_perp_c2,
                                 int n_c3,
                                 int n_c4,
                                 int n_c5,
                                 bool spherical_top) {
  if (linear) {
    return has_inversion || has_sigma_h ? "Dinfh" : "Cinfv";
  }

  auto name_n = [](char family, int n, const char* suffix) {
    std::ostringstream os;
    os << family << n << suffix;
    return os.str();
  };

  if (spherical_top && n_c3 >= 4) {
    if (n_c5 >= 6) {
      return has_inversion ? "Ih" : "I";
    }
    if (n_c4 >= 3) {
      return has_inversion ? "Oh" : "O";
    }
    bool has_s4 = false;
    bool has_sigma = false;
    for (const Operation& op : ops) {
      if (op.kind == OperationKind::ImproperRotation && op.order == 4) {
        has_s4 = true;
      }
      if (op.kind == OperationKind::Reflection) {
        has_sigma = true;
      }
    }
    if (has_s4 || (has_sigma && !has_inversion)) {
      return "Td";
    }
    if (has_inversion) {
      return "Th";
    }
    return "T";
  }

  if (highest_cn >= 2 && n_perp_c2 >= highest_cn) {
    if (has_sigma_h) {
      return name_n('D', highest_cn, "h");
    }
    // Dnd has σd and typically S_{2n}
    bool has_sigma_d = false;
    bool has_s2n = false;
    for (const Operation& op : ops) {
      if (op.kind == OperationKind::Reflection) {
        has_sigma_d = true;
      } else if (op.kind == OperationKind::ImproperRotation && op.order == 2 * highest_cn) {
        has_s2n = true;
      }
      if (has_sigma_d && has_s2n) {
        break;
      }
    }
    if (has_sigma_d || has_s2n) {
      return name_n('D', highest_cn, "d");
    }
    return name_n('D', highest_cn, "");
  }

  if (highest_cn >= 2) {
    if (has_sigma_h) {
      return name_n('C', highest_cn, "h");
    }
    if (has_sigma_v) {
      return name_n('C', highest_cn, "v");
    }
    for (const Operation& op : ops) {
      if (op.kind == OperationKind::ImproperRotation && op.order == 2 * highest_cn) {
        return name_n('S', 2 * highest_cn, "");
      }
    }
    return name_n('C', highest_cn, "");
  }

  if (has_inversion) {
    return "Ci";
  }
  for (const Operation& op : ops) {
    if (op.kind == OperationKind::Reflection) {
      return "Cs";
    }
  }
  return "C1";
}

std::string classify_operations(const std::vector<Operation>& ops,
                                bool linear,
                                bool spherical_top,
                                double angle_tol) {
  const OpSummary s = summarize_operations(ops, angle_tol);
  return classify_point_group(ops,
                              linear,
                              s.has_inversion,
                              s.has_sigma_h,
                              s.has_sigma_v,
                              s.highest_cn,
                              s.n_perp_c2,
                              s.n_c3,
                              s.n_c4,
                              s.n_c5,
                              spherical_top || s.n_c3 >= 4);
}

int symmetry_number_for(const std::string& name, int n) {
  if (name == "C1" || name == "Cs" || name == "Ci" || name == "Cinfv" || name == "Kh") {
    return 1;
  }
  if (name == "Dinfh") {
    return 2;
  }
  if (name == "T" || name == "Td" || name == "Th") {
    return 12;
  }
  if (name == "O" || name == "Oh") {
    return 24;
  }
  if (name == "I" || name == "Ih") {
    return 60;
  }
  if (!name.empty() && name[0] == 'D') {
    return 2 * n;
  }
  if (!name.empty() && name[0] == 'S') {
    return std::max(n / 2, 1);
  }
  if (!name.empty() && name[0] == 'C') {
    return std::max(n, 1);
  }
  return 1;
}

void align_to_frame(Molecule& mol,
                    std::vector<Operation>& ops,
                    Mat3& orientation,
                    const Tolerances& tol,
                    const Vec3& sevals,
                    bool spherical,
                    bool linear,
                    const std::string& point_group,
                    const Vec3& input_x_in_frame,
                    const Vec3& input_z_in_frame) {
  const double imean =
      (std::abs(sevals(0)) + std::abs(sevals(1)) + std::abs(sevals(2))) / 3.0 + 1e-12;
  const bool deg_xy = std::abs(sevals(0) - sevals(1)) / imean < tol.inertia;
  const bool deg_yz = std::abs(sevals(1) - sevals(2)) / imean < tol.inertia;

  Vec3 preferred_x = input_x_in_frame;
  if (preferred_x.norm() < 1e-8) {
    preferred_x = Vec3::UnitX();
  } else {
    preferred_x.normalize();
  }

  Vec3 z_axis = Vec3::UnitZ();
  Vec3 secondary = Vec3::UnitX();

  const bool degenerate = spherical || deg_xy || deg_yz;
  const bool is_cubic_or_icosa = point_group == "T" || point_group == "Td" || point_group == "Th" ||
                                 point_group == "O" || point_group == "Oh" || point_group == "I" ||
                                 point_group == "Ih";
  const bool is_sn_or_d2d = point_group == "D2d" || (!point_group.empty() && point_group[0] == 'S');

  if (linear) {
    z_axis = Vec3::UnitX();
    secondary = pick_secondary_in_plane(ops, z_axis, preferred_x);
    if (secondary.norm() < 1e-8) {
      secondary = Vec3::UnitY();
    }
  } else if (point_group == "C1" || point_group == "Ci") {
    z_axis = Vec3::UnitZ();
    secondary = Vec3::UnitX();
  } else if (!degenerate && (point_group == "D2" || point_group == "D2h")) {
    z_axis = pick_spherical_primary(ops, Vec3::UnitZ(), Vec3::UnitX());
    secondary = pick_secondary_in_plane(ops, z_axis, Vec3::UnitX());
  } else if (point_group == "Cs") {
    for (const Operation& op : ops) {
      if (op.kind == OperationKind::Reflection && op.axis.squaredNorm() > 1e-24) {
        z_axis = op.axis.normalized();
        if (z_axis.dot(input_z_in_frame) < 0.0) {
          z_axis = -z_axis;
        }
        break;
      }
    }
    secondary = preferred_x;
  } else if (is_cubic_or_icosa || point_group == "D2" || point_group == "D2h") {
    z_axis = pick_spherical_primary(ops, input_z_in_frame, preferred_x);
    secondary = pick_secondary_in_plane(ops, z_axis, preferred_x);
  } else if (is_sn_or_d2d) {
    int best_s = 0;
    Vec3 primary = Vec3::UnitZ();
    for (const Operation& op : ops) {
      if (op.kind == OperationKind::ImproperRotation && op.axis.squaredNorm() > 1e-24 &&
          op.order > best_s) {
        best_s = op.order;
        primary = op.axis.normalized();
      }
    }
    z_axis = (primary.dot(input_z_in_frame) < 0.0) ? -primary : primary;
    secondary = pick_secondary_in_plane(ops, z_axis, preferred_x);
  } else {
    int best_n = 1;
    Vec3 primary = Vec3::UnitZ();
    for (const Operation& op : ops) {
      if (op.kind == OperationKind::ProperRotation && op.axis.squaredNorm() > 1e-24) {
        const int eff_n = effective_rotation_order(op);
        if (eff_n > best_n) {
          best_n = eff_n;
          primary = op.axis.normalized();
        }
      }
    }
    if (best_n >= 2) {
      if (!degenerate) {
        const std::array<Vec3, 3> axes{{Vec3::UnitX(), Vec3::UnitY(), Vec3::UnitZ()}};
        int best_axis = 0;
        double best_abs = -1.0;
        for (int i = 0; i < 3; ++i) {
          const double a = std::abs(primary.dot(axes[static_cast<std::size_t>(i)]));
          if (a > best_abs) {
            best_abs = a;
            best_axis = i;
          }
        }
        z_axis =
            (primary.dot(axes[static_cast<std::size_t>(best_axis)]) < 0.0) ? -primary : primary;
        const Vec3 preferred_sec = (best_axis == 0) ? Vec3::UnitY() : Vec3::UnitX();
        secondary = pick_secondary_in_plane(ops, z_axis, preferred_sec);
      } else {
        z_axis = (primary.dot(input_z_in_frame) < 0.0) ? -primary : primary;
        secondary = pick_secondary_in_plane(ops, z_axis, preferred_x);
      }
    }
  }

  Mat3 R = basis_from_z_and_secondary(z_axis, secondary);
  orientation = R;
  transform_frame(mol, ops, R);
}

} // namespace detail

Analysis analyze(const Molecule& molecule, const Tolerances& tol) {
  if (molecule.size() == 0) {
    throw Error("molecule has no atoms");
  }
  if (!std::isfinite(tol.primary) || tol.primary <= 0.0 || !std::isfinite(tol.angle) ||
      tol.angle < 0.0 || !std::isfinite(tol.inertia) || tol.inertia < 0.0 ||
      tol.max_axis_order < 1 || tol.max_group_order < 1) {
    throw Error("invalid symmetry tolerances");
  }
  for (const Atom& a : molecule.atoms) {
    if (!a.position.allFinite() || !std::isfinite(a.mass)) {
      throw Error("non-finite atom coordinates or mass");
    }
  }

  Analysis result;
  result.original = molecule;
  result.original.resolve_masses();

  if (molecule.size() == 1) {
    result.point_group = "Kh";
    result.order = 0;
    result.symmetry_number = 1;
    result.infinite = true;
    result.molecule = result.original;
    result.center_of_mass = result.molecule.atoms[0].position;
    result.molecule.atoms[0].position = Vec3::Zero();
    result.equivalence_sets = {EquivalenceSet{{0}}};
    result.subgroups = {"C1", "Cs", "Ci", "Kh"};
    result.character_table = detail::build_character_table("Kh", 0, {});
    return result;
  }

  Molecule mol = molecule;
  mol.resolve_masses();
  const Vec3 com = center_of_mass(mol);
  result.center_of_mass = com;
  for (Atom& a : mol.atoms) {
    a.position -= com;
  }

  Mat3 I = inertia_tensor(mol, Vec3::Zero());
  Eigen::SelfAdjointEigenSolver<Mat3> inertia_solver(I);
  Vec3 evals = inertia_solver.eigenvalues();
  Mat3 evecs = inertia_solver.eigenvectors();
  std::array<int, 3> order{{0, 1, 2}};
  std::sort(order.begin(), order.end(), [&](int a, int b) { return evals(a) < evals(b); });
  Mat3 sorted = Mat3::Zero();
  Vec3 sevals = Vec3::Zero();
  for (int i = 0; i < 3; ++i) {
    sevals(i) = evals(order[static_cast<std::size_t>(i)]);
    sorted.col(i) = sign_principal_axis(evecs.col(order[static_cast<std::size_t>(i)]));
  }
  if (sorted.determinant() < 0) {
    sorted.col(1) *= -1;
  }

  Mat3 to_frame = sorted.transpose();
  const Vec3 input_x_in_frame = to_frame * Vec3::UnitX();
  const Vec3 input_z_in_frame = to_frame * Vec3::UnitZ();
  for (Atom& a : mol.atoms) {
    a.position = to_frame * a.position;
  }

  const double imean =
      (std::abs(sevals(0)) + std::abs(sevals(1)) + std::abs(sevals(2))) / 3.0 + 1e-12;
  const bool spherical = std::abs(sevals(0) - sevals(1)) / imean < tol.inertia &&
                         std::abs(sevals(1) - sevals(2)) / imean < tol.inertia;
  result.linear = atoms_collinear(mol, tol.primary);

  result.equivalence_sets = build_equivalence_sets(mol, tol.primary);

  const detail::ElementIndex by_z = detail::build_element_index(mol.atoms);

  std::vector<Operation> ops;
  {
    Operation e;
    e.kind = OperationKind::Identity;
    e.matrix = Mat3::Identity();
    e.image.resize(static_cast<std::size_t>(mol.size()));
    for (int i = 0; i < mol.size(); ++i) {
      e.image[static_cast<std::size_t>(i)] = i;
    }
    ops.push_back(e);
  }

  {
    const Mat3 inv_mat = detail::inversion_matrix();
    std::vector<int> image = detail::permutation(mol.atoms, by_z, inv_mat, tol.primary);
    if (!image.empty()) {
      Operation inv;
      inv.kind = OperationKind::Inversion;
      inv.matrix = inv_mat;
      inv.image = std::move(image);
      ops.push_back(inv);
    }
  }

  double max_radius = 0.0;
  for (const Atom& a : mol.atoms) {
    max_radius = std::max(max_radius, a.position.norm());
  }
  // Fine candidate deduplication so slightly misaligned inertia/atom vectors never shadow
  // true rotation axes on large molecules or degenerate inertia subspaces.
  const double cand_hi = std::max(std::min(tol.angle, 1e-3), 1e-6);
  const double cand_angle_tol =
      std::clamp(tol.primary / (4.0 * std::max(max_radius, 1.0)), 1e-6, cand_hi);

  detail::AxisSet axis_set(cand_angle_tol);
  axis_set.add(Vec3::UnitX());
  axis_set.add(Vec3::UnitY());
  axis_set.add(Vec3::UnitZ());

  constexpr std::size_t kFullPairsLimit = 64;
  std::size_t chosen_spanning_eq = result.equivalence_sets.size();
  auto chosen_spanning_size = static_cast<std::size_t>(-1);
  for (std::size_t eq_idx = 0; eq_idx < result.equivalence_sets.size(); ++eq_idx) {
    const auto& orbit = result.equivalence_sets[eq_idx].atoms;
    if (orbit.size() >= 3 && orbit.size() < chosen_spanning_size &&
        orbit_spans_r3(mol.atoms, orbit, tol.primary)) {
      chosen_spanning_size = orbit.size();
      chosen_spanning_eq = eq_idx;
    }
  }

  auto for_each_candidate_pair = [&](auto&& fn) {
    for (std::size_t eq_idx = 0; eq_idx < result.equivalence_sets.size(); ++eq_idx) {
      const auto& orbit = result.equivalence_sets[eq_idx].atoms;
      if (orbit.size() < 2) {
        continue;
      }
      if (chosen_spanning_eq < result.equivalence_sets.size() && eq_idx != chosen_spanning_eq) {
        continue;
      }
      if (orbit.size() <= kFullPairsLimit) {
        for (std::size_t i = 0; i < orbit.size(); ++i) {
          const Vec3& pi = mol.atoms[static_cast<std::size_t>(orbit[i])].position;
          for (std::size_t j = i + 1; j < orbit.size(); ++j) {
            fn(pi, mol.atoms[static_cast<std::size_t>(orbit[j])].position);
          }
        }
      } else {
        const auto seeds = spanning_seed_indices(mol.atoms, orbit);
        for (std::size_t s : seeds) {
          const Vec3& pi = mol.atoms[static_cast<std::size_t>(orbit[s])].position;
          for (std::size_t j = 0; j < orbit.size(); ++j) {
            if (j != s) {
              fn(pi, mol.atoms[static_cast<std::size_t>(orbit[j])].position);
            }
          }
        }
      }
    }
  };

  for (const EquivalenceSet& eq_set : result.equivalence_sets) {
    Vec3 centroid = Vec3::Zero();
    for (int atom_idx : eq_set.atoms) {
      const Vec3& pi = mol.atoms[static_cast<std::size_t>(atom_idx)].position;
      centroid += pi;
      if (pi.norm() > tol.primary) {
        axis_set.add(pi);
      }
    }
    if (eq_set.atoms.size() >= 2 && centroid.norm() > tol.primary) {
      axis_set.add(centroid);
    }
    if (eq_set.atoms.size() >= 3) {
      // Plane normals of triples in an orbit recover Cn / S2n axes for off-origin rings
      // even when the molecule is an accidental spherical top.
      const auto seeds = spanning_seed_indices(mol.atoms, eq_set.atoms);
      const Vec3& p0 = mol.atoms[static_cast<std::size_t>(eq_set.atoms[seeds[0]])].position;
      if (seeds.size() >= 3) {
        const Vec3& p1 = mol.atoms[static_cast<std::size_t>(eq_set.atoms[seeds[1]])].position;
        const Vec3& p2 = mol.atoms[static_cast<std::size_t>(eq_set.atoms[seeds[2]])].position;
        axis_set.add((p1 - p0).cross(p2 - p0));
      }
      if (eq_set.atoms.size() <= 16) {
        const std::size_t s0 = seeds[0];
        for (std::size_t j = 0; j < eq_set.atoms.size(); ++j) {
          if (j == s0) {
            continue;
          }
          const Vec3 d1 = mol.atoms[static_cast<std::size_t>(eq_set.atoms[j])].position - p0;
          for (std::size_t k = j + 1; k < eq_set.atoms.size(); ++k) {
            if (k == s0) {
              continue;
            }
            const Vec3 d2 = mol.atoms[static_cast<std::size_t>(eq_set.atoms[k])].position - p0;
            axis_set.add(d1.cross(d2));
          }
        }
      }
    }
  }
  for_each_candidate_pair([&](const Vec3& pi, const Vec3& pj) {
    axis_set.add(pi + pj);
    axis_set.add(pi.cross(pj));
    axis_set.add(pj - pi);
  });
  // T/Th/O: C3 axes are body diagonals of the C2 (inertia) frame. Atom/pair
  // heuristics miss them when no atom lies on a C3 (e.g. hexaaqua Th).
  if (spherical) {
    for (int sx : {-1, 1}) {
      for (int sy : {-1, 1}) {
        axis_set.add(Vec3(static_cast<double>(sx), static_cast<double>(sy), 1.0));
      }
    }
  }
  const std::vector<Vec3>& axes = axis_set.axes;

  const int max_possible_n = std::min(tol.max_axis_order, std::max(by_z.max_bucket_size, 1));

  if (result.linear) {
    Operation c2 = make_cn(Vec3::UnitX(), 2, 1, mol.atoms, by_z, tol.primary);
    if (!c2.image.empty()) {
      ops.push_back(c2);
    }
    Operation sig = make_sigma(Vec3::UnitY(), PlaneKind::Vertical, mol.atoms, by_z, tol.primary);
    if (!sig.image.empty()) {
      ops.push_back(sig);
    }
    Operation sigh = make_sigma(Vec3::UnitX(), PlaneKind::Horizontal, mol.atoms, by_z, tol.primary);
    if (!sigh.image.empty()) {
      ops.push_back(sigh);
    }
  } else {
    for (const Vec3& axis : axes) {
      AxisOrder ao = highest_order_on_axis(mol.atoms, by_z, axis, max_possible_n, tol.primary);
      if (ao.n >= 2) {
        const std::vector<int> gen_image = ao.image;
        std::vector<int> cur_image = gen_image;
        for (int k = 1; k < ao.n; ++k) {
          Operation op;
          op.kind = OperationKind::ProperRotation;
          op.order = ao.n;
          op.power = k;
          op.axis = axis.normalized();
          op.matrix = detail::rotation_matrix(op.axis, 2.0 * detail::kPi * k / ao.n);
          if (k > 1) {
            cur_image = step_perm(cur_image, gen_image);
          }
          op.image = cur_image;
          ops.push_back(std::move(op));
        }
        Operation sn_op = make_sn(axis, 2 * ao.n, 1, mol.atoms, by_z, tol.primary);
        if (!sn_op.image.empty()) {
          ops.push_back(std::move(sn_op));
        }
      }
      Operation sig = make_sigma(axis, PlaneKind::None, mol.atoms, by_z, tol.primary);
      if (!sig.image.empty()) {
        ops.push_back(std::move(sig));
      }
    }

    constexpr double kPairSigmaAngle = 1e-6;
    detail::AxisSet pair_normals(kPairSigmaAngle);
    for (const Vec3& ax : axes) {
      pair_normals.add(ax);
    }
    const double primary2 = tol.primary * tol.primary;
    for_each_candidate_pair([&](const Vec3& pi, const Vec3& pj) {
      const Vec3 nrm = pi - pj;
      if (nrm.squaredNorm() < primary2 || !pair_normals.try_add(nrm)) {
        return;
      }
      Operation sig = make_sigma(nrm, PlaneKind::None, mol.atoms, by_z, tol.primary);
      if (!sig.image.empty()) {
        ops.push_back(std::move(sig));
      }
    });
  }

  const double mat_tol = detail::matrix_tol_from_angle(tol.angle);
  if (result.linear) {
    detail::dedupe_operations(ops, mat_tol);
  } else {
    detail::dedupe_operations_by_action(ops, mol.atoms, mat_tol);
  }

  const int max_tag_order = std::max(48, 2 * tol.max_axis_order);
  if (!result.linear) {
    detail::close_group(
        ops, mol.atoms, by_z, tol.primary, mat_tol, tol.max_group_order, max_tag_order);
  }

  OpSummary summary = summarize_operations(ops, tol.angle);

  // If three mutually perpendicular C2s are known but C3s are missing, seed
  // body diagonals of that C2 frame (inertia-frame seeding may be misaligned).
  if (summary.n_c3 < 4 && summary.c2_axes.size() >= 3) {
    Vec3 x = summary.c2_axes[0].normalized();
    Vec3 y = Vec3::Zero();
    bool found_y = false;
    for (std::size_t i = 1; i < summary.c2_axes.size(); ++i) {
      if (std::abs(summary.c2_axes[i].normalized().dot(x)) < 0.2) {
        y = summary.c2_axes[i].normalized();
        found_y = true;
        break;
      }
    }
    if (found_y) {
      Vec3 z = x.cross(y).normalized();
      for (std::size_t i = 1; i < summary.c2_axes.size(); ++i) {
        if (std::abs(summary.c2_axes[i].normalized().dot(z)) > 0.9) {
          z = summary.c2_axes[i].normalized();
          y = z.cross(x).normalized();
          break;
        }
      }
      bool added = false;
      for (int sx : {-1, 1}) {
        for (int sy : {-1, 1}) {
          const Vec3 diag =
              (static_cast<double>(sx) * x + static_cast<double>(sy) * y + z).normalized();
          AxisOrder ao = highest_order_on_axis(mol.atoms, by_z, diag, max_possible_n, tol.primary);
          if (ao.n < 3) {
            continue;
          }
          std::vector<int> cur_image = ao.image;
          for (int k = 1; k < ao.n; ++k) {
            Operation op;
            op.kind = OperationKind::ProperRotation;
            op.order = ao.n;
            op.power = k;
            op.axis = diag;
            op.matrix = detail::rotation_matrix(diag, 2.0 * detail::kPi * k / ao.n);
            if (k > 1) {
              cur_image = step_perm(cur_image, ao.image);
            }
            op.image = cur_image;
            ops.push_back(std::move(op));
            added = true;
          }
        }
      }
      if (added) {
        detail::dedupe_operations_by_action(ops, mol.atoms, mat_tol);
        detail::close_group(
            ops, mol.atoms, by_z, tol.primary, mat_tol, tol.max_group_order, max_tag_order);
        summary = summarize_operations(ops, tol.angle);
      }
    }
  }

  result.point_group = detail::classify_point_group(ops,
                                                    result.linear,
                                                    summary.has_inversion,
                                                    summary.has_sigma_h,
                                                    summary.has_sigma_v,
                                                    summary.highest_cn,
                                                    summary.n_perp_c2,
                                                    summary.n_c3,
                                                    summary.n_c4,
                                                    summary.n_c5,
                                                    spherical);

  int n_group = detail::parse_n(result.point_group);
  if (n_group == 0) {
    n_group = summary.highest_cn;
  }

  if (!result.linear) {
    const bool valid_group =
        detail::exactify_group_operations(
            ops, result.point_group, mol.atoms, tol.primary, mat_tol) &&
        detail::is_closed_finite_group(ops, result.point_group, n_group, mat_tol);
    if (!valid_group) {
      detail::extract_maximal_closed_subgroup(
          ops, mol.atoms, tol.primary, mat_tol, tol.angle, spherical);
      summary = summarize_operations(ops, tol.angle);
      result.point_group = detail::classify_point_group(ops,
                                                        result.linear,
                                                        summary.has_inversion,
                                                        summary.has_sigma_h,
                                                        summary.has_sigma_v,
                                                        summary.highest_cn,
                                                        summary.n_perp_c2,
                                                        summary.n_c3,
                                                        summary.n_c4,
                                                        summary.n_c5,
                                                        spherical);
      n_group = detail::parse_n(result.point_group);
      if (n_group == 0) {
        n_group = summary.highest_cn;
      }
      detail::exactify_group_operations(ops, result.point_group, mol.atoms, tol.primary, mat_tol);
    }
  }

  Mat3 extra = Mat3::Identity();
  detail::align_to_frame(mol,
                         ops,
                         extra,
                         tol,
                         sevals,
                         spherical,
                         result.linear,
                         result.point_group,
                         input_x_in_frame,
                         input_z_in_frame);

  detail::tag_reflection_planes(ops, result.point_group, n_group);

  result.orientation = extra * to_frame;
  result.molecule = std::move(mol);
  result.operations = std::move(ops);
  result.matrix_tol = mat_tol;
  detail::populate_group_metadata(result, n_group);
  result.rmsd = result.symmetrize();

  return result;
}

} // namespace molsymm
