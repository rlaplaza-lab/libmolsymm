#include "molsymm/wyckoff.hpp"

#include "internal.hpp"
#include "molsymm/error.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <mutex>
#include <unordered_map>
#include <utility>

namespace molsymm::detail {
namespace {

constexpr double kMatTol = 1e-8;
constexpr int kMaxOrder = 240;

Operation from_matrix(const Mat3& M) {
  Operation op;
  op.matrix = M;
  return op;
}

void retag_operations(std::vector<Operation>& ops) {
  for (Operation& op : ops) {
    if (!tag_operation_from_matrix(op, kMatTol, kMaxOrder)) {
      throw Error("unrecognized symmetry operation matrix");
    }
  }
}

void conjugate(std::vector<Operation>& ops, const Mat3& R) {
  for (Operation& op : ops) {
    op.matrix = R * op.matrix * R.transpose();
  }
}

void cotton_orient(std::vector<Operation>& ops, const std::string& name) {
  if (!name.empty() && (name[0] == 'C' || name[0] == 'D' || name[0] == 'S') && name != "Cs" &&
      name != "Ci" && name.find("inf") == std::string::npos) {
    int best_n = 1;
    Vec3 primary = Vec3::UnitZ();
    for (const Operation& op : ops) {
      if ((op.kind == OperationKind::ProperRotation ||
           op.kind == OperationKind::ImproperRotation) &&
          op.order > best_n) {
        best_n = op.order;
        primary = op.axis.normalized();
      }
    }
    Vec3 secondary = Vec3::UnitX();
    for (const Operation& op : ops) {
      if (op.kind == OperationKind::ProperRotation && op.order == 2 &&
          std::abs(op.axis.normalized().dot(primary)) < 0.2) {
        secondary = op.axis.normalized();
        break;
      }
    }
    if (std::abs(primary.z()) < 0.99 || std::abs(secondary.x()) < 0.99) {
      conjugate(ops, basis_from_z_and_secondary(primary, secondary));
      retag_operations(ops);
    }
    double ang = 0.0;
    bool found = false;
    for (const Operation& op : ops) {
      if (op.kind == OperationKind::Reflection &&
          std::abs(op.axis.normalized().dot(Vec3::UnitZ())) < 0.2) {
        const Vec3 n = op.axis.normalized();
        ang = std::atan2(n.x(), -n.y());
        found = true;
        break;
      }
    }
    if (!found) {
      for (const Operation& op : ops) {
        if (op.kind == OperationKind::ProperRotation && op.order == 2 &&
            std::abs(op.axis.normalized().dot(Vec3::UnitZ())) < 0.2) {
          const Vec3 a = op.axis.normalized();
          ang = std::atan2(a.y(), a.x());
          found = true;
          break;
        }
      }
    }
    if (found && std::abs(ang) > 1e-10) {
      conjugate(ops, rotation_matrix(Vec3::UnitZ(), -ang));
      retag_operations(ops);
    }
    return;
  }

  if (name == "Cs") {
    for (const Operation& op : ops) {
      if (op.kind == OperationKind::Reflection) {
        conjugate(ops, basis_from_z_and_secondary(op.axis.normalized(), Vec3::UnitX()));
        retag_operations(ops);
        break;
      }
    }
    return;
  }

  if (name == "T" || name == "Td" || name == "Th" || name == "O" || name == "Oh" || name == "I" ||
      name == "Ih") {
    const bool tetra = (name == "T" || name == "Td" || name == "Th");
    int target_n = 2;
    if (name == "O" || name == "Oh") {
      target_n = 4;
    } else if (name == "I" || name == "Ih") {
      target_n = 5;
    }
    Vec3 primary = Vec3::UnitZ();
    double best_abs = -1.0;
    for (const Operation& op : ops) {
      if (op.kind != OperationKind::ProperRotation) {
        continue;
      }
      const bool match =
          tetra ? is_half_turn_rotation(op)
                : (op.order == target_n && (op.power == 1 || op.power == target_n - 1));
      if (!match) {
        continue;
      }
      Vec3 a = op.axis.normalized();
      if (a.z() < 0.0) {
        a = -a;
      }
      if (std::abs(a.z()) > best_abs) {
        best_abs = std::abs(a.z());
        primary = a;
      }
    }
    Vec3 secondary = Vec3::UnitX();
    for (const Operation& op : ops) {
      if (is_half_turn_rotation(op) && std::abs(op.axis.normalized().dot(primary)) < 0.2) {
        secondary = op.axis.normalized();
        break;
      }
    }
    if (best_abs >= 0.0) {
      conjugate(ops, basis_from_z_and_secondary(primary, secondary));
      retag_operations(ops);
    }
    for (const Operation& op : ops) {
      if (!is_half_turn_rotation(op) || std::abs(op.axis.normalized().dot(Vec3::UnitZ())) > 0.2) {
        continue;
      }
      const double ang = std::atan2(op.axis.normalized().y(), op.axis.normalized().x());
      if (std::abs(ang) > 1e-10) {
        conjugate(ops, rotation_matrix(Vec3::UnitZ(), -ang));
        retag_operations(ops);
      }
      break;
    }
  }
}

std::vector<Operation> generators_for(const std::string& name) {
  const Vec3 z = Vec3::UnitZ();
  const Vec3 x = Vec3::UnitX();
  const Mat3 inv = -Mat3::Identity();
  const Mat3 sh = reflection_matrix(z);
  const Mat3 sv = reflection_matrix(Vec3::UnitY());
  const int n = parse_n(name);
  auto rot = [](const Vec3& ax, double ang) { return rotation_matrix(ax, ang); };

  if (name == "C1") {
    return {};
  }
  if (name == "Cs") {
    return {from_matrix(sh)};
  }
  if (name == "Ci") {
    return {from_matrix(inv)};
  }
  if (name == "T") {
    return {from_matrix(rot(Vec3(1, 1, 1), 2.0 * kPi / 3.0)), from_matrix(rot(z, kPi))};
  }
  if (name == "Th") {
    return {from_matrix(rot(Vec3(1, 1, 1), 2.0 * kPi / 3.0)),
            from_matrix(rot(z, kPi)),
            from_matrix(inv)};
  }
  if (name == "Td") {
    return {from_matrix(rot(Vec3(1, 1, 1), 2.0 * kPi / 3.0)), from_matrix(sh * rot(z, 0.5 * kPi))};
  }
  if (name == "O") {
    return {from_matrix(rot(Vec3(1, 1, 1), 2.0 * kPi / 3.0)), from_matrix(rot(z, 0.5 * kPi))};
  }
  if (name == "Oh") {
    return {from_matrix(rot(Vec3(1, 1, 1), 2.0 * kPi / 3.0)),
            from_matrix(rot(z, 0.5 * kPi)),
            from_matrix(inv)};
  }
  if (name == "I" || name == "Ih") {
    const double phi = 0.5 * (1.0 + std::sqrt(5.0));
    std::vector<Operation> gens{from_matrix(rot(Vec3(1, 1, 1), 2.0 * kPi / 3.0)),
                                from_matrix(rot(Vec3(0, 1, phi), 2.0 * kPi / 5.0))};
    if (name == "Ih") {
      gens.push_back(from_matrix(inv));
    }
    return gens;
  }
  if (!name.empty() && name[0] == 'S' && n >= 2) {
    return {from_matrix(sh * rot(z, 2.0 * kPi / n))};
  }
  if (!name.empty() && name[0] == 'C' && n >= 2) {
    const Mat3 cn = rot(z, 2.0 * kPi / n);
    if (name.back() == 'v') {
      return {from_matrix(cn), from_matrix(sv)};
    }
    if (name.back() == 'h') {
      return {from_matrix(cn), from_matrix(sh)};
    }
    return {from_matrix(cn)};
  }
  if (!name.empty() && name[0] == 'D' && n >= 2) {
    const Mat3 cn = rot(z, 2.0 * kPi / n);
    const Mat3 c2x = rot(x, kPi);
    if (name.back() == 'h') {
      return {from_matrix(cn), from_matrix(c2x), from_matrix(sh)};
    }
    if (name.back() == 'd') {
      return {from_matrix(sh * rot(z, kPi / n)), from_matrix(c2x)};
    }
    return {from_matrix(cn), from_matrix(c2x)};
  }
  throw Error("unsupported or infinite point group: " + name);
}

} // namespace

std::vector<Operation> realize_point_group(const std::string& name) {
  if (name == "Cinfv" || name == "Dinfh" || name == "Kh") {
    throw Error("asymmetric unit is undefined for infinite point groups");
  }
  const int n = parse_n(name);
  const int expect = expected_group_order(name, n);
  if (expect < 0) {
    throw Error("unknown point group: " + name);
  }
  if (expect > kMaxOrder) {
    throw Error("group order exceeded max_group_order");
  }
  std::vector<Operation> ops = generators_for(name);
  close_group_abstract(ops, kMatTol, kMaxOrder);
  cotton_orient(ops, name);
  if (static_cast<int>(ops.size()) != expect) {
    throw Error("failed to realize point group " + name + " (order " + std::to_string(ops.size()) +
                " != " + std::to_string(expect) + ")");
  }
  tag_reflection_planes(ops, name, n);
  return ops;
}

} // namespace molsymm::detail

namespace molsymm {
namespace {

constexpr double kPosTol = 1e-3;

std::vector<Operation> stabilizer(const std::vector<Operation>& ops, const Vec3& p, double tol) {
  std::vector<Operation> stab;
  for (const Operation& op : ops) {
    if ((op.matrix * p - p).norm() <= tol) {
      stab.push_back(op);
    }
  }
  return stab;
}

Mat3 site_projector_of(const std::vector<Operation>& stab) {
  Mat3 P = Mat3::Zero();
  for (const Operation& op : stab) {
    P += op.matrix;
  }
  return P / static_cast<double>(stab.size());
}

int stratum_dof(const Mat3& projector) {
  Eigen::SelfAdjointEigenSolver<Mat3> es(0.5 * (projector + projector.transpose()));
  int dof = 0;
  for (int k = 0; k < 3; ++k) {
    if (es.eigenvalues()(k) > 0.5) {
      ++dof;
    }
  }
  return dof;
}

Vec3 eigenspace_axis(const Mat3& P, bool plus) {
  Eigen::SelfAdjointEigenSolver<Mat3> es(0.5 * (P + P.transpose()));
  for (int k = 0; k < 3; ++k) {
    if (plus ? es.eigenvalues()(k) > 0.5 : es.eigenvalues()(k) <= 0.5) {
      Vec3 v = es.eigenvectors().col(k).normalized();
      detail::canonicalize_direction(v);
      return v;
    }
  }
  return Vec3::UnitZ();
}

bool axes_equivalent(const Vec3& a, const Vec3& b, const std::vector<Operation>& ops, double tol) {
  const Vec3 ua = a.normalized();
  const Vec3 ub = b.normalized();
  return std::any_of(ops.begin(), ops.end(), [&](const Operation& op) {
    const Vec3 img = op.matrix * ua;
    return (img - ub).norm() <= tol || (img + ub).norm() <= tol;
  });
}

std::vector<Vec3> expand_orbit(const std::vector<Operation>& ops, const Vec3& p, double tol) {
  std::vector<Vec3> orbit;
  for (const Operation& op : ops) {
    const Vec3 q = op.matrix * p;
    if (std::none_of(
            orbit.begin(), orbit.end(), [&](const Vec3& r) { return (r - q).norm() <= tol; })) {
      orbit.push_back(q);
    }
  }
  return orbit;
}

std::vector<Vec3>
chamber_of(const std::vector<Operation>& ops, const Mat3& projector, const Vec3& test, double tol) {
  const Vec3 t = projector * test;
  if (t.norm() < tol) {
    return {};
  }
  std::vector<Vec3> normals;
  for (const Operation& op : ops) {
    const Vec3 gt = op.matrix * t;
    if ((gt - projector * gt).norm() > tol) {
      continue; // off-stratum images are not chamber walls
    }
    Vec3 n = projector * (gt - t);
    if (n.norm() < tol) {
      continue;
    }
    n.normalize();
    if (n.dot(t) < 0.0) {
      n = -n;
    }
    if (n.dot(t) <= tol) {
      continue;
    }
    if (std::none_of(
            normals.begin(), normals.end(), [&](const Vec3& e) { return (e - n).norm() < 1e-6; })) {
      normals.push_back(n);
    }
  }
  return normals;
}

struct SiteSeed {
  Vec3 test;
  Mat3 projector;
  int multiplicity = 1;
  int dof = 3;
  std::string site_symmetry;
  Vec3 sort_key = Vec3::Zero();
};

std::vector<WyckoffSite> wyckoff_positions_from_ops(const std::vector<Operation>& ops) {
  const int order = static_cast<int>(ops.size());

  std::vector<Vec3> axis_dirs;
  for (const Operation& op : ops) {
    if (op.kind != OperationKind::ProperRotation || op.order < 2 || op.axis.norm() < 1e-12) {
      continue;
    }
    Vec3 a = op.axis.normalized();
    detail::canonicalize_direction(a);
    if (std::none_of(axis_dirs.begin(), axis_dirs.end(), [&](const Vec3& e) {
          return axes_equivalent(e, a, ops, 1e-6);
        })) {
      axis_dirs.push_back(a);
    }
  }

  std::vector<Vec3> plane_normals;
  for (const Operation& op : ops) {
    if (op.kind != OperationKind::Reflection || op.axis.norm() < 1e-12) {
      continue;
    }
    Vec3 n = op.axis.normalized();
    detail::canonicalize_direction(n);
    if (std::none_of(plane_normals.begin(), plane_normals.end(), [&](const Vec3& e) {
          return axes_equivalent(e, n, ops, 1e-6);
        })) {
      plane_normals.push_back(n);
    }
  }

  std::vector<SiteSeed> seeds;

  auto add_seed = [&](const Vec3& raw, bool require_nonzero) {
    if (require_nonzero && raw.norm() < kPosTol) {
      return;
    }
    const auto stab = stabilizer(ops, raw, kPosTol);
    if (stab.empty()) {
      return;
    }
    const Mat3 P = site_projector_of(stab);
    const Vec3 snapped = P * raw;
    const int dof = stratum_dof(P);
    if (require_nonzero && snapped.norm() < kPosTol) {
      return;
    }
    const int mult = order / static_cast<int>(stab.size());
    if (mult * static_cast<int>(stab.size()) != order) {
      return;
    }
    for (const SiteSeed& s : seeds) {
      if (s.multiplicity != mult || s.dof != dof) {
        continue;
      }
      if (dof == 0 || dof == 3) {
        return;
      }
      if (dof == 1 && axes_equivalent(eigenspace_axis(P, true), s.sort_key, ops, 1e-5)) {
        return;
      }
      if (dof == 2 && axes_equivalent(eigenspace_axis(P, false), s.sort_key, ops, 1e-5)) {
        return;
      }
    }

    SiteSeed seed;
    seed.test = (snapped.norm() >= kPosTol) ? snapped : raw;
    seed.projector = P;
    seed.multiplicity = mult;
    seed.dof = dof;
    seed.site_symmetry = detail::classify_operations(stab, false, false, 1e-2);
    if (dof == 0) {
      seed.sort_key = Vec3::Zero();
    } else if (dof == 1) {
      seed.sort_key = eigenspace_axis(P, true);
      if (seed.test.norm() < kPosTol) {
        seed.test = seed.sort_key;
      }
    } else if (dof == 2) {
      seed.sort_key = eigenspace_axis(P, false);
    } else {
      seed.sort_key = Vec3(1, 2, 3);
    }
    seeds.push_back(seed);
  };

  add_seed(Vec3::Zero(), false);

  for (const Vec3& a : axis_dirs) {
    add_seed(a, true);
  }

  for (const Vec3& n : plane_normals) {
    Vec3 u = n.cross(Vec3::UnitZ());
    if (u.norm() < 1e-6) {
      u = n.cross(Vec3::UnitX());
    }
    u.normalize();
    const Vec3 v = n.cross(u).normalized();
    Vec3 p = u + 0.37 * v;
    p -= p.dot(n) * n;
    // Check stabilizer size directly against all ops so p does not fall on any
    // rotation axis or secondary mirror plane (not just orbit representatives).
    for (int attempt = 0; attempt < 32; ++attempt) {
      if (p.norm() > kPosTol && stabilizer(ops, p.normalized(), kPosTol).size() == 2) {
        break;
      }
      const double phi = 0.37 + 0.61803398875 * static_cast<double>(attempt + 1);
      p = std::cos(phi) * u + std::sin(phi) * v;
      p -= p.dot(n) * n;
    }
    add_seed(p.normalized(), true);
  }

  {
    Vec3 g(0.91, 0.37, 0.53);
    for (int attempt = 0; attempt < 64; ++attempt) {
      if (stabilizer(ops, g, kPosTol).size() == 1) {
        break;
      }
      const double t = static_cast<double>(attempt + 1);
      g = Vec3(0.91 + 0.61803398875 * std::sin(1.7 * t),
               0.37 + 0.75487766625 * std::cos(2.3 * t),
               0.53 + 0.56984029099 * std::sin(3.1 * t));
      if (g.norm() < 0.5) {
        g = Vec3(1.1, 0.43, 0.67) + 0.1 * t * Vec3(0.3, -0.7, 0.5);
      }
    }
    add_seed(g, true);
  }

  std::sort(seeds.begin(), seeds.end(), [](const SiteSeed& a, const SiteSeed& b) {
    if (a.multiplicity != b.multiplicity) {
      return a.multiplicity < b.multiplicity;
    }
    if (a.dof != b.dof) {
      return a.dof < b.dof;
    }
    for (int k = 0; k < 3; ++k) {
      if (std::abs(a.sort_key(k) - b.sort_key(k)) > 1e-8) {
        return a.sort_key(k) < b.sort_key(k);
      }
    }
    return false;
  });

  std::vector<WyckoffSite> sites;
  sites.reserve(seeds.size());
  std::map<int, int> letter_count;
  for (const SiteSeed& seed : seeds) {
    WyckoffSite site;
    const int letter_i = letter_count[seed.multiplicity]++;
    site.label = std::to_string(seed.multiplicity) + static_cast<char>('a' + letter_i);
    site.site_symmetry = seed.site_symmetry;
    site.multiplicity = seed.multiplicity;
    site.degrees_of_freedom = seed.dof;
    site.projector = seed.projector;
    site.chamber = chamber_of(ops, seed.projector, seed.test, kPosTol);
    sites.push_back(std::move(site));
  }
  return sites;
}

struct CanonicalGroup {
  std::vector<Operation> ops;
  std::vector<WyckoffSite> sites;
};

const CanonicalGroup& canonical_group(const std::string& point_group) {
  static std::mutex mu;
  static std::unordered_map<std::string, CanonicalGroup> cache;
  {
    std::scoped_lock lock(mu);
    auto it = cache.find(point_group);
    if (it != cache.end()) {
      return it->second;
    }
  }
  CanonicalGroup built;
  built.ops = detail::realize_point_group(point_group);
  built.sites = wyckoff_positions_from_ops(built.ops);
  std::scoped_lock lock(mu);
  auto [it, _] = cache.emplace(point_group, std::move(built));
  return it->second;
}

const WyckoffSite* find_site(const std::vector<WyckoffSite>& sites, const std::string& label) {
  for (const WyckoffSite& s : sites) {
    if (s.label == label) {
      return &s;
    }
  }
  return nullptr;
}

bool is_origin_site(const WyckoffSite& s) {
  return s.degrees_of_freedom == 0;
}

void enumerate_orbits_dfs( // NOLINT(misc-no-recursion)
    const std::vector<WyckoffSite>& sites,
    std::size_t start_idx,
    int z,
    int remaining,
    bool origin_avail,
    std::vector<WyckoffOrbit>& current,
    std::vector<std::vector<WyckoffOrbit>>& out) {
  if (remaining == 0) {
    out.push_back(current);
    return;
  }
  for (std::size_t i = start_idx; i < sites.size(); ++i) {
    const WyckoffSite& s = sites[i];
    if (s.multiplicity > remaining) {
      break;
    }
    const bool orig = is_origin_site(s);
    if (orig && !origin_avail) {
      continue;
    }
    current.push_back({z, s.label, s.multiplicity, s.degrees_of_freedom});
    enumerate_orbits_dfs(sites,
                         orig ? i + 1 : i,
                         z,
                         remaining - s.multiplicity,
                         origin_avail && !orig,
                         current,
                         out);
    current.pop_back();
  }
}

int plan_dof(const WyckoffPlan& p) {
  int d = 0;
  for (const auto& o : p.orbits) {
    d += o.degrees_of_freedom;
  }
  return d;
}

WyckoffPlan wyckoff_plan_from_sites(const std::string& point_group,
                                    int order,
                                    const std::vector<WyckoffSite>& sites,
                                    const std::vector<std::string>& site_labels,
                                    const std::vector<int>& atomic_numbers) {
  if (!atomic_numbers.empty() && atomic_numbers.size() != site_labels.size()) {
    throw Error("atomic_numbers size must match site_labels");
  }
  bool origin_used = false;
  WyckoffPlan plan;
  plan.point_group = point_group;
  plan.order = order;
  plan.orbits.reserve(site_labels.size());
  for (std::size_t i = 0; i < site_labels.size(); ++i) {
    const WyckoffSite* s = find_site(sites, site_labels[i]);
    if (s == nullptr) {
      throw Error("unknown Wyckoff site label: " + site_labels[i]);
    }
    if (is_origin_site(*s)) {
      if (origin_used) {
        throw Error("origin Wyckoff site used more than once");
      }
      origin_used = true;
    }
    plan.orbits.push_back({atomic_numbers.empty() ? 0 : atomic_numbers[i],
                           s->label,
                           s->multiplicity,
                           s->degrees_of_freedom});
  }
  return plan;
}

Analysis assemble_with_ops(const WyckoffPlan& plan,
                           std::vector<Operation> ops,
                           const std::vector<WyckoffSite>& sites,
                           const std::vector<Vec3>& au_positions) {
  if (au_positions.size() != plan.orbits.size()) {
    throw Error("assemble: expected one position per orbit");
  }
  if (plan.orbits.empty()) {
    throw Error("assemble: plan has no orbits");
  }

  Molecule mol;
  for (std::size_t oi = 0; oi < plan.orbits.size(); ++oi) {
    const WyckoffOrbit& orb = plan.orbits[oi];
    const WyckoffSite* site = find_site(sites, orb.label);
    if (site == nullptr) {
      throw Error("assemble: unknown site " + orb.label);
    }
    const Vec3& raw = au_positions[oi];
    if (!raw.allFinite()) {
      throw Error("assemble: non-finite position");
    }
    Vec3 p;
    if (raw.norm() <= kPosTol) {
      if (site->degrees_of_freedom != 0 && site->multiplicity != 1) {
        throw Error("assemble: non-origin site requires a non-zero position");
      }
      p = Vec3::Zero();
    } else if (site->degrees_of_freedom == 0) {
      throw Error("assemble: origin site requires a near-zero position");
    } else {
      const std::vector<Vec3> probe = expand_orbit(ops, raw, kPosTol);
      double best_res = 1e300;
      std::size_t best_k = 0;
      for (std::size_t k = 0; k < probe.size(); ++k) {
        const double res = (probe[k] - site->projector * probe[k]).norm();
        if (res < best_res) {
          best_res = res;
          best_k = k;
        }
      }
      if (best_res > kPosTol) {
        throw Error("assemble: position is off the " + orb.label + " stratum");
      }
      p = site->projector * probe[best_k];
    }

    std::vector<Vec3> orbit = expand_orbit(ops, p, kPosTol);
    if (static_cast<int>(orbit.size()) != orb.multiplicity) {
      throw Error("assemble: orbit size " + std::to_string(orbit.size()) + " != multiplicity " +
                  std::to_string(orb.multiplicity) + " for " + orb.label);
    }
    std::size_t best = 0;
    double best_d = (orbit[0] - raw).norm();
    for (std::size_t k = 1; k < orbit.size(); ++k) {
      const double d = (orbit[k] - raw).norm();
      if (d < best_d) {
        best_d = d;
        best = k;
      }
    }
    if (best != 0) {
      std::swap(orbit[0], orbit[best]);
    }

    for (const Vec3& q : orbit) {
      for (const Atom& prev : mol.atoms) {
        if ((q - prev.position).norm() <= kPosTol) {
          throw Error("assemble: coincident atoms from distinct orbits");
        }
      }
    }
    for (const Vec3& q : orbit) {
      mol.atoms.push_back({orb.atomic_number, q, 0.0});
    }
  }
  mol.resolve_masses();

  const Vec3 com = center_of_mass(mol);
  const bool com_invariant = std::all_of(ops.begin(), ops.end(), [&](const Operation& op) {
    return (op.matrix * com - com).norm() <= kPosTol;
  });
  if (com_invariant) {
    for (Atom& a : mol.atoms) {
      a.position -= com;
    }
  }

  const auto by_z = detail::build_element_index(mol.atoms);
  for (Operation& op : ops) {
    op.image = detail::permutation(mol.atoms, by_z, op.matrix, kPosTol);
    if (op.image.empty()) {
      throw Error("assemble: group operation does not permute the assembled molecule");
    }
  }

  const int n_group = detail::parse_n(plan.point_group);
  Analysis result;
  result.point_group = plan.point_group;
  result.molecule = mol;
  result.original = std::move(mol);
  result.operations = std::move(ops);
  result.matrix_tol = detail::matrix_tol_from_angle(1e-2);
  detail::populate_group_metadata(result, n_group);
  return result;
}

} // namespace

std::vector<WyckoffSite> wyckoff_positions(const std::string& point_group) {
  return canonical_group(point_group).sites;
}

std::vector<WyckoffPlan> wyckoff_plans(const std::string& point_group,
                                       const std::vector<int>& atomic_numbers) {
  const auto& cg = canonical_group(point_group);
  const int order = static_cast<int>(cg.ops.size());
  if (atomic_numbers.empty()) {
    return {};
  }

  std::map<int, int> counts;
  for (int z : atomic_numbers) {
    ++counts[z];
  }

  struct Partial {
    std::vector<WyckoffOrbit> orbits;
    bool origin_used = false;
  };
  std::vector<Partial> acc{{{}, false}};

  for (const auto& [z, count] : counts) {
    std::vector<Partial> next;
    for (const Partial& part : acc) {
      std::vector<std::vector<WyckoffOrbit>> assigns;
      std::vector<WyckoffOrbit> buf;
      enumerate_orbits_dfs(cg.sites, 0, z, count, !part.origin_used, buf, assigns);
      for (auto& asg : assigns) {
        Partial p = part;
        for (const WyckoffOrbit& oc : asg) {
          if (oc.degrees_of_freedom == 0) {
            p.origin_used = true;
          }
        }
        p.orbits.insert(p.orbits.end(), asg.begin(), asg.end());
        next.push_back(std::move(p));
      }
    }
    acc = std::move(next);
    if (acc.empty()) {
      return {};
    }
  }

  std::vector<WyckoffPlan> plans;
  plans.reserve(acc.size());
  for (Partial& p : acc) {
    std::sort(p.orbits.begin(), p.orbits.end(), [](const WyckoffOrbit& a, const WyckoffOrbit& b) {
      if (a.atomic_number != b.atomic_number) {
        return a.atomic_number < b.atomic_number;
      }
      return a.label < b.label;
    });
    plans.push_back({point_group, order, std::move(p.orbits)});
  }

  std::sort(plans.begin(), plans.end(), [](const WyckoffPlan& a, const WyckoffPlan& b) {
    if (a.orbits.size() != b.orbits.size()) {
      return a.orbits.size() < b.orbits.size();
    }
    return plan_dof(a) < plan_dof(b);
  });
  return plans;
}

std::vector<WyckoffPlan> wyckoff_plans(const std::string& point_group, int n_sites) {
  if (n_sites < 0) {
    throw Error("n_sites must be non-negative");
  }
  if (n_sites == 0) {
    return {};
  }
  return wyckoff_plans(point_group, std::vector<int>(static_cast<std::size_t>(n_sites), 0));
}

WyckoffPlan wyckoff_plan(const std::string& point_group,
                         const std::vector<std::string>& site_labels,
                         const std::vector<int>& atomic_numbers) {
  const auto& cg = canonical_group(point_group);
  return wyckoff_plan_from_sites(
      point_group, static_cast<int>(cg.ops.size()), cg.sites, site_labels, atomic_numbers);
}

Analysis assemble_from_au(const std::string& point_group,
                          const std::vector<int>& representative_numbers,
                          const std::vector<Vec3>& au_positions,
                          const std::vector<std::string>& site_labels) {
  if (representative_numbers.size() != au_positions.size() ||
      au_positions.size() != site_labels.size()) {
    throw Error("assemble_from_au: numbers, positions, and site labels must match");
  }
  const auto& cg = canonical_group(point_group);
  const WyckoffPlan plan = wyckoff_plan_from_sites(
      point_group, static_cast<int>(cg.ops.size()), cg.sites, site_labels, representative_numbers);
  return assemble_with_ops(plan, cg.ops, cg.sites, au_positions);
}

Analysis WyckoffPlan::assemble(const std::vector<Vec3>& au_positions) const {
  const auto& cg = canonical_group(point_group);
  return assemble_with_ops(*this, cg.ops, cg.sites, au_positions);
}

} // namespace molsymm
