#include "internal.hpp"

#include "molsymm/analysis.hpp"
#include "molsymm/error.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <ranges>
#include <utility>

namespace molsymm::detail {

std::vector<std::string> constructive_subgroups(const std::string& name, int n) {
  std::vector<std::string> s{"C1"};
  auto add = [&](const std::string& g) {
    if (std::find(s.begin(), s.end(), g) == s.end()) {
      s.push_back(g);
    }
  };
  auto cn = [](int k) { return "C" + std::to_string(k); };
  auto cnv = [](int k) { return "C" + std::to_string(k) + "v"; };
  auto cnh = [](int k) { return "C" + std::to_string(k) + "h"; };
  auto dn = [](int k) { return "D" + std::to_string(k); };
  auto dnh = [](int k) { return "D" + std::to_string(k) + "h"; };
  auto dnd = [](int k) { return "D" + std::to_string(k) + "d"; };

  if (name == "Cs" || name == "Ci") {
    add(name);
    return s;
  }
  if (name == "Cinfv") {
    add("Cs");
    add("Cinfv");
    return s;
  }
  if (name == "Dinfh") {
    add("Cs");
    add("Ci");
    add("Cinfv");
    add("Dinfh");
    return s;
  }
  if (name == "Kh") {
    add("Cs");
    add("Ci");
    add("Kh");
    return s;
  }
  if (name == "Td") {
    for (auto g : {"C2", "C3", "Cs", "S4", "D2", "C2v", "C3v", "D2d", "T", "Td"}) {
      add(g);
    }
    return s;
  }
  if (name == "T") {
    for (auto g : {"C2", "C3", "D2", "T"}) {
      add(g);
    }
    return s;
  }
  if (name == "Th") {
    for (auto g : {"C2", "C3", "Ci", "Cs", "C2v", "C2h", "S6", "D2", "D2h", "T", "Th"}) {
      add(g);
    }
    return s;
  }
  if (name == "O") {
    for (auto g : {"C2", "C3", "C4", "D2", "D3", "D4", "T", "O"}) {
      add(g);
    }
    return s;
  }
  if (name == "Oh") {
    for (auto g :
         {"C2", "C3",  "C4",  "Ci", "Cs",  "C2v", "C2h", "C3v", "C4v", "C4h", "S4", "S6",
          "D2", "D2h", "D2d", "D3", "D3d", "D4",  "D4h", "Td",  "Th",  "T",   "O",  "Oh"}) {
      add(g);
    }
    return s;
  }
  if (name == "I" || name == "Ih") {
    for (auto g : {"C2", "C3", "C5", "D2", "D3", "D5", "T", "I"}) {
      add(g);
    }
    if (name == "Ih") {
      for (auto g :
           {"Ci", "Cs", "C2v", "C2h", "C3v", "C5v", "S6", "S10", "D2h", "D3d", "D5d", "Th", "Ih"}) {
        add(g);
      }
    }
    return s;
  }

  // Axial families. Divisor loops start at 2 so C1v / D1 / D1h are never listed.
  if (!name.empty() && name[0] == 'C') {
    if (n >= 2) {
      for (int k = 2; k <= n; ++k) {
        if (n % k == 0) {
          add(cn(k));
        }
      }
    }
    if (name.back() == 'v') {
      add("Cs");
      if (n >= 2) {
        add(cnv(n));
      }
      for (int k = 2; k < n; ++k) {
        if (n % k == 0) {
          add(cnv(k));
        }
      }
    } else if (name.back() == 'h') {
      add("Cs");
      if (n % 2 == 0) {
        add("Ci");
      }
      if (n >= 2) {
        add(cnh(n));
      }
      add(cn(n));
      for (int k = 2; k < n; ++k) {
        if (n % k == 0) {
          add(cnh(k));
          add(cn(k));
        }
      }
      // Even Cnh contains S_k for even k|n (C4h→S4, C8h→S4/S8, …).
      for (int k = 4; k <= n; ++k) {
        if (k % 2 == 0 && n % k == 0) {
          add("S" + std::to_string(k));
        }
      }
    } else if (n >= 2) {
      add(cn(n));
    }
    return s;
  }
  if (!name.empty() && name[0] == 'S' && n >= 2) {
    // Proper rotations: C_k for k|(n/2).
    for (int k = 2; k <= n / 2; ++k) {
      if ((n / 2) % k == 0) {
        add(cn(k));
      }
    }
    add("S" + std::to_string(n));
    // S_m ⊂ S_n when m|n, m even ≥4, and n/m odd (S12→S4; not S8→S4).
    for (int m = 4; m < n; ++m) {
      if (m % 2 == 0 && n % m == 0 && (n / m) % 2 == 1) {
        add("S" + std::to_string(m));
      }
    }
    if (n % 4 == 2) {
      add("Ci");
    }
    return s;
  }
  if (!name.empty() && name[0] == 'D') {
    for (int k = 2; k <= n; ++k) {
      if (n % k == 0) {
        add(cn(k));
        add(dn(k));
      }
    }
    add("C2");
    if (name.back() == 'h') {
      add("Cs");
      add(cnh(n));
      add(cnv(n));
      add(dn(n));
      add(dnh(n));
      add("C2v");
      if (n % 2 == 0) {
        add("Ci");
        add("C2h");
        add("D2h");
      }
      for (int k = 2; k < n; ++k) {
        if (n % k == 0) {
          add(dnh(k));
          add(cnh(k));
          add(cnv(k));
          // Dmd ⊂ Dnh iff m|n and (n/m) even (D4h→D2d, D6h→D3d, D8h→D2d/D4d;
          // not D2d⊂D6h).
          if ((n / k) % 2 == 0) {
            add(dnd(k));
          }
        }
      }
      for (int k = 4; k <= n; ++k) {
        if (k % 2 == 0 && n % k == 0) {
          add("S" + std::to_string(k));
        }
      }
    } else if (name.back() == 'd') {
      add("Cs");
      add(cnv(n));
      add(dn(n));
      add(dnd(n));
      add("S" + std::to_string(2 * n));
      for (int k = 2; k < n; ++k) {
        if (n % k == 0) {
          add(cnv(k));
          // Dkd, S_{2k} ⊂ Dnd iff k|n and (n/k) odd ((S_{2n})^{n/k} = S_{2k}).
          if ((n / k) % 2 == 1) {
            add(dnd(k));
            add("S" + std::to_string(2 * k));
          }
        }
      }
      // Odd Dnd has no C2v; even Dnd does.
      if (n % 2 == 0) {
        add("C2v");
      } else {
        add("Ci");
        add("C2h");
      }
    } else {
      add(dn(n));
    }
    return s;
  }
  add(name);
  return s;
}

int expected_group_order(const std::string& name, int n) {
  if (name == "C1") {
    return 1;
  }
  if (name == "Cs" || name == "Ci") {
    return 2;
  }
  if (name == "T") {
    return 12;
  }
  if (name == "Td" || name == "Th" || name == "O") {
    return 24;
  }
  if (name == "Oh") {
    return 48;
  }
  if (name == "I") {
    return 60;
  }
  if (name == "Ih") {
    return 120;
  }
  if (name.empty()) {
    return -1;
  }
  if (name[0] == 'S' && n > 0) {
    return n;
  }
  if (name[0] == 'C' && n > 0) {
    if (name.back() == 'v' || name.back() == 'h') {
      return 2 * n;
    }
    return n;
  }
  if (name[0] == 'D' && n > 0) {
    if (name.back() == 'h' || name.back() == 'd') {
      return 4 * n;
    }
    return 2 * n;
  }
  return -1;
}

} // namespace molsymm::detail

namespace molsymm {
namespace {

constexpr double kSubgroupMatTol = 5e-3;
constexpr double kAxisDotTol = 0.2;

bool axes_parallel(const Vec3& a, const Vec3& b) {
  if (a.norm() < 1e-12 || b.norm() < 1e-12) {
    return false;
  }
  return std::abs(a.normalized().dot(b.normalized())) > 0.9;
}

bool axes_perpendicular(const Vec3& a, const Vec3& b) {
  if (a.norm() < 1e-12 || b.norm() < 1e-12) {
    return false;
  }
  return std::abs(a.normalized().dot(b.normalized())) < kAxisDotTol;
}

bool is_cn_generator(const Operation& op, int cn) {
  if (op.kind != OperationKind::ProperRotation || cn < 2 || op.axis.norm() < 1e-12) {
    return false;
  }
  if (op.order == cn && (op.power == 1 || op.power == cn - 1)) {
    return true;
  }
  if (op.order > cn && op.order % cn == 0 && op.power > 0) {
    const int step = op.order / cn;
    return op.power == step || op.power == op.order - step;
  }
  const double ang = std::acos(std::clamp((op.matrix.trace() - 1.0) * 0.5, -1.0, 1.0));
  return std::abs(ang - 2.0 * detail::kPi / cn) < 1e-3;
}

bool is_sn_generator(const Operation& op, int sn) {
  if (op.kind != OperationKind::ImproperRotation || sn < 2 || op.axis.norm() < 1e-12) {
    return false;
  }
  if (op.order == sn && (op.power == 1 || op.power == sn - 1)) {
    return true;
  }
  // S12^3 generates S4; same divisor pattern as is_cn_generator.
  if (op.order > sn && op.order % sn == 0 && op.power > 0) {
    const int step = op.order / sn;
    if (op.power == step || op.power == op.order - step) {
      return true;
    }
  }
  // Closure often leaves power=1; recover from σ·S when orders are compatible.
  if (op.order < sn || op.order % sn != 0) {
    return false;
  }
  const Mat3 proper = detail::reflection_matrix(op.axis) * op.matrix;
  const double ang = std::acos(std::clamp((proper.trace() - 1.0) * 0.5, -1.0, 1.0));
  return std::abs(ang - 2.0 * detail::kPi / static_cast<double>(sn)) < 1e-3;
}

struct ParentTable {
  const std::vector<Operation>* parent = nullptr;
  int identity = -1;
  std::vector<int> prod;

  explicit ParentTable(const std::vector<Operation>& ops)
      : parent(&ops), prod(ops.size() * ops.size(), -2) {
    for (std::size_t i = 0; i < ops.size(); ++i) {
      if (ops[i].kind == OperationKind::Identity) {
        identity = static_cast<int>(i);
        break;
      }
    }
  }

  [[nodiscard]] int index_of(const Operation& op) const {
    if (&op >= parent->data() && &op < parent->data() + parent->size()) {
      return static_cast<int>(&op - parent->data());
    }
    for (std::size_t i = 0; i < parent->size(); ++i) {
      if (detail::matrices_equal((*parent)[i].matrix, op.matrix, kSubgroupMatTol)) {
        return static_cast<int>(i);
      }
    }
    return -1;
  }

  int mul(int i, int j) {
    const std::size_t h = parent->size();
    const std::size_t slot = static_cast<std::size_t>(i) * h + static_cast<std::size_t>(j);
    if (prod[slot] != -2) {
      return prod[slot];
    }
    if (i == identity) {
      prod[slot] = j;
      return j;
    }
    if (j == identity) {
      prod[slot] = i;
      return i;
    }
    const Mat3 M = (*parent)[static_cast<std::size_t>(i)].matrix *
                   (*parent)[static_cast<std::size_t>(j)].matrix;
    int hit = -1;
    for (std::size_t k = 0; k < h; ++k) {
      if (detail::matrices_equal((*parent)[k].matrix, M, kSubgroupMatTol)) {
        hit = static_cast<int>(k);
        break;
      }
    }
    prod[slot] = hit;
    return hit;
  }
};

struct KindCounts {
  int identity = 0;
  int proper = 0;
  int improper = 0;
  int reflection = 0;
  int inversion = 0;
};

KindCounts count_kinds_indexed(const std::vector<Operation>& parent,
                               const std::vector<int>& indices) {
  KindCounts c;
  for (int idx : indices) {
    switch (parent[static_cast<std::size_t>(idx)].kind) {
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
  return c;
}

bool fingerprint_matches(const std::string& name, int n, const KindCounts& c) {
  if (c.identity != 1) {
    return false;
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
    // Dn contributes 2n − 1 proper rotations (Cn powers + n perpendicular C2).
    if (name.back() == 'h') {
      if (n % 2 == 0) {
        // Even Dnh: S_n / S_n^{n-1} only among Sn (i and σh are separate) → n − 2 impropers.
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

bool needs_principal_z(const std::string& name) {
  if (name.empty()) {
    return false;
  }
  if (name == "T" || name == "Td" || name == "Th" || name == "O" || name == "Oh" || name == "I" ||
      name == "Ih" || name == "Cs" || name == "Ci" || name == "C1") {
    return false;
  }
  return name[0] == 'C' || name[0] == 'D' || name[0] == 'S';
}

Vec3 principal_axis_of(const std::string& name, int n, const std::vector<Operation>& ops) {
  if (!name.empty() && (name[0] == 'S' || name == "D2d")) {
    const int sn = (name == "D2d") ? 4 : n;
    for (const Operation& op : ops) {
      if (is_sn_generator(op, sn)) {
        return op.axis.normalized();
      }
    }
  }
  int best_order = 0;
  Vec3 best = Vec3::UnitZ();
  for (const Operation& op : ops) {
    if (op.kind == OperationKind::ProperRotation && op.axis.norm() > 1e-12) {
      const int eff_order = detail::effective_rotation_order(op);
      if (eff_order > best_order) {
        best_order = eff_order;
        best = op.axis.normalized();
      }
    }
  }
  if (best_order >= 2) {
    return best;
  }
  for (const Operation& op : ops) {
    if (detail::is_half_turn_rotation(op) && op.axis.norm() > 1e-12) {
      return op.axis.normalized();
    }
  }
  return Vec3::UnitZ();
}

void reorient_principal_to_z(Analysis& a, const std::string& name, int n) {
  if (!needs_principal_z(name)) {
    return;
  }
  const Vec3 z = principal_axis_of(name, n, a.operations);
  if (std::abs(z.z()) <= 0.9) {
    Vec3 secondary = Vec3::UnitX();
    for (const Operation& op : a.operations) {
      if (op.kind == OperationKind::ProperRotation && detail::is_half_turn_rotation(op) &&
          axes_perpendicular(op.axis, z)) {
        secondary = op.axis.normalized();
        break;
      }
      if (op.kind == OperationKind::Reflection && axes_perpendicular(op.axis, z)) {
        secondary = op.axis.cross(z).normalized();
        if (secondary.norm() > 1e-8) {
          break;
        }
      }
    }
    const Mat3 Q = detail::basis_from_z_and_secondary(z, secondary);
    detail::transform_frame(a.molecule, a.operations, Q);
    a.orientation = Q * a.orientation;
  }

  detail::tag_reflection_planes(a.operations, name, std::max(n, 2));
}

bool try_realize(const std::string& name,
                 int n,
                 ParentTable& table,
                 std::initializer_list<const Operation*> gens,
                 int expect,
                 std::vector<Operation>& out) {
  if (table.identity < 0) {
    return false;
  }
  std::vector<char> seen(table.parent->size(), 0);
  std::vector<int> kept;
  kept.reserve(static_cast<std::size_t>(expect) + 1);
  auto push = [&](int idx) {
    if (idx >= 0 && !seen[static_cast<std::size_t>(idx)]) {
      seen[static_cast<std::size_t>(idx)] = 1;
      kept.push_back(idx);
    }
  };
  push(table.identity);
  for (const Operation* g : gens) {
    const int idx = table.index_of(*g);
    if (idx >= 0) {
      push(idx);
    }
  }
  if (static_cast<int>(kept.size()) > expect) {
    return false;
  }
  std::size_t done = 0;
  while (done < kept.size()) {
    const std::size_t m = kept.size();
    for (std::size_t i = 0; i < m; ++i) {
      const std::size_t j_start = (i < done) ? done : 0;
      for (std::size_t j = j_start; j < m; ++j) {
        const int p = table.mul(kept[i], kept[j]);
        if (p < 0) {
          continue;
        }
        push(p);
        if (static_cast<int>(kept.size()) > expect) {
          return false;
        }
      }
    }
    done = m;
  }
  if (static_cast<int>(kept.size()) != expect ||
      !fingerprint_matches(name, n, count_kinds_indexed(*table.parent, kept))) {
    return false;
  }
  out.clear();
  out.reserve(kept.size());
  for (int idx : kept) {
    out.push_back((*table.parent)[static_cast<std::size_t>(idx)]);
  }
  return true;
}

bool realize_subgroup(const std::string& name,
                      int n,
                      const std::vector<Operation>& parent,
                      std::vector<Operation>& out) {
  const int expect = detail::expected_group_order(name, n);
  if (expect < 0) {
    return false;
  }

  ParentTable table(parent);
  auto attempt = [&](std::initializer_list<const Operation*> gens) {
    return try_realize(name, n, table, gens, expect, out);
  };

  if (name == "Cs") {
    return std::ranges::any_of(parent, [&](const Operation& op) {
      return op.kind == OperationKind::Reflection && attempt({&op});
    });
  }
  if (name == "Ci") {
    return std::ranges::any_of(parent, [&](const Operation& op) {
      return op.kind == OperationKind::Inversion && attempt({&op});
    });
  }

  if (name == "T") {
    for (const Operation& c3 : parent) {
      if (c3.kind != OperationKind::ProperRotation || c3.order != 3) {
        continue;
      }
      for (const Operation& c2 : parent) {
        if (!detail::is_half_turn_rotation(c2)) {
          continue;
        }
        // Prefer face-axis C2 (‖ a C4 in O/Oh); skip edge-axis C2 that generate O.
        const bool face = detail::axis_parallel_to_c4(c2.axis, parent) ||
                          (c2.order == 4 && detail::is_half_turn_rotation(c2));
        const bool td_c2 = c2.order == 2 && !detail::axis_parallel_to_c4(c2.axis, parent);
        if (!face && !td_c2) {
          continue;
        }
        if (face && attempt({&c3, &c2})) {
          return true;
        }
      }
      for (const Operation& c2 : parent) {
        if (c2.order == 2 && detail::is_half_turn_rotation(c2) && attempt({&c3, &c2})) {
          return true;
        }
      }
    }
    return false;
  }

  if (name == "Th") {
    const Operation* inv = nullptr;
    for (const Operation& op : parent) {
      if (op.kind == OperationKind::Inversion) {
        inv = &op;
        break;
      }
    }
    if (inv == nullptr) {
      return false;
    }
    for (const Operation& c3 : parent) {
      if (c3.kind != OperationKind::ProperRotation || c3.order != 3) {
        continue;
      }
      for (const Operation& c2 : parent) {
        if (!detail::is_half_turn_rotation(c2)) {
          continue;
        }
        const bool face = detail::axis_parallel_to_c4(c2.axis, parent) ||
                          (c2.order == 4 && detail::is_half_turn_rotation(c2));
        if (face && attempt({&c3, inv, &c2})) {
          return true;
        }
      }
      for (const Operation& c2 : parent) {
        if (detail::is_half_turn_rotation(c2) && attempt({&c3, inv, &c2})) {
          return true;
        }
      }
    }
    return false;
  }

  if (name == "Td" || name == "O" || name == "Oh" || name == "I" || name == "Ih") {
    const Operation* g0 = nullptr;
    const Operation* g1 = nullptr;
    const Operation* g2 = nullptr;
    auto find_first = [&](auto pred) -> const Operation* {
      for (const Operation& op : parent) {
        if (pred(op)) {
          return &op;
        }
      }
      return nullptr;
    };
    if (name == "Td") {
      g0 = find_first([](const Operation& op) {
        return op.kind == OperationKind::ProperRotation && op.order == 3;
      });
      g1 = find_first([](const Operation& op) {
        return op.kind == OperationKind::ImproperRotation && op.order == 4;
      });
      if (g1 == nullptr) {
        g1 = find_first([](const Operation& op) { return op.kind == OperationKind::Reflection; });
      }
    } else if (name == "O" || name == "Oh") {
      g0 = find_first([](const Operation& op) {
        return op.kind == OperationKind::ProperRotation && op.order == 4 && op.power == 1;
      });
      g1 = find_first([](const Operation& op) {
        return op.kind == OperationKind::ProperRotation && op.order == 3;
      });
      if (name == "Oh") {
        g2 = find_first([](const Operation& op) { return op.kind == OperationKind::Inversion; });
      }
    } else {
      g0 = find_first([](const Operation& op) {
        return op.kind == OperationKind::ProperRotation && op.order == 5 && op.power == 1;
      });
      g1 = find_first([](const Operation& op) {
        return op.kind == OperationKind::ProperRotation && op.order == 3;
      });
      if (name == "Ih") {
        g2 = find_first([](const Operation& op) { return op.kind == OperationKind::Inversion; });
      }
    }
    if (g0 == nullptr || g1 == nullptr) {
      return false;
    }
    return (g2 != nullptr) ? attempt({g0, g1, g2}) : attempt({g0, g1});
  }

  if (!name.empty() && name[0] == 'S' && n >= 2) {
    for (int pass = 0; pass < 2; ++pass) {
      const bool require_z = (pass == 0);
      for (const Operation& op : parent) {
        if (!is_sn_generator(op, n)) {
          continue;
        }
        if (require_z && !detail::axis_on_z(op)) {
          continue;
        }
        if (attempt({&op})) {
          return true;
        }
      }
    }
    return false;
  }

  if (!name.empty() && name[0] == 'C' && name.back() != 's' && name.back() != 'i') {
    for (int pass = 0; pass < 2; ++pass) {
      const bool require_z = (pass == 0);
      for (const Operation& cn : parent) {
        if (!is_cn_generator(cn, n)) {
          continue;
        }
        if (require_z && !detail::axis_on_z(cn)) {
          continue;
        }
        if (name.back() != 'v' && name.back() != 'h') {
          if (attempt({&cn})) {
            return true;
          }
          continue;
        }
        for (const Operation& sig : parent) {
          if (sig.kind != OperationKind::Reflection || sig.axis.norm() < 1e-12) {
            continue;
          }
          if (name.back() == 'v' && axes_perpendicular(sig.axis, cn.axis) && attempt({&cn, &sig})) {
            return true;
          }
          if (name.back() == 'h' && axes_parallel(sig.axis, cn.axis) && attempt({&cn, &sig})) {
            return true;
          }
        }
      }
    }
    return false;
  }

  if (!name.empty() && name[0] == 'D') {
    for (int pass = 0; pass < 2; ++pass) {
      const bool require_z = (pass == 0);
      for (const Operation& cn : parent) {
        if (n < 2 || !is_cn_generator(cn, n)) {
          continue;
        }
        if (require_z && !detail::axis_on_z(cn)) {
          continue;
        }
        for (const Operation& c2 : parent) {
          if (!detail::is_half_turn_rotation(c2) || !axes_perpendicular(c2.axis, cn.axis)) {
            continue;
          }
          if (name.back() != 'h' && name.back() != 'd') {
            if (attempt({&cn, &c2})) {
              return true;
            }
            continue;
          }
          for (const Operation& sig : parent) {
            if (sig.kind != OperationKind::Reflection || sig.axis.norm() < 1e-12) {
              continue;
            }
            if (name.back() == 'h') {
              if (axes_parallel(sig.axis, cn.axis) && attempt({&cn, &c2, &sig})) {
                return true;
              }
            } else if (axes_perpendicular(sig.axis, cn.axis) && attempt({&cn, &c2, &sig})) {
              return true;
            }
          }
        }
      }
    }
    if (n == 2 && (name == "D2" || name == "D2h" || name == "D2d")) {
      for (std::size_t i = 0; i < parent.size(); ++i) {
        if (!detail::is_half_turn_rotation(parent[i])) {
          continue;
        }
        for (std::size_t j = i + 1; j < parent.size(); ++j) {
          if (!detail::is_half_turn_rotation(parent[j]) ||
              !axes_perpendicular(parent[i].axis, parent[j].axis)) {
            continue;
          }
          if (name == "D2") {
            if (attempt({&parent[i], &parent[j]})) {
              return true;
            }
            continue;
          }
          for (const Operation& sig : parent) {
            if (sig.kind != OperationKind::Reflection || sig.axis.norm() < 1e-12) {
              continue;
            }
            if (name == "D2h" && axes_parallel(sig.axis, parent[i].axis) &&
                attempt({&parent[i], &parent[j], &sig})) {
              return true;
            }
            if (name == "D2d" && axes_perpendicular(sig.axis, parent[i].axis) &&
                attempt({&parent[i], &parent[j], &sig})) {
              return true;
            }
          }
        }
      }
    }
    return false;
  }

  return false;
}

} // namespace

void Analysis::select_subgroup(const std::string& name) {
  auto it = std::find(subgroups.begin(), subgroups.end(), name);
  if (it == subgroups.end()) {
    throw Error("subgroup not listed: " + name);
  }
  if (name == point_group) {
    return;
  }
  if (point_group == "Kh") {
    operations = detail::realize_point_group(name);
    for (Operation& op : operations) {
      op.image.resize(static_cast<std::size_t>(molecule.size()));
      for (int i = 0; i < molecule.size(); ++i) {
        op.image[static_cast<std::size_t>(i)] = i;
      }
    }
    point_group = name;
    detail::populate_group_metadata(*this, detail::parse_n(name));
    return;
  }
  if (name == "C1") {
    operations.erase(
        std::remove_if(operations.begin(),
                       operations.end(),
                       [](const Operation& op) { return op.kind != OperationKind::Identity; }),
        operations.end());
    point_group = "C1";
    detail::populate_group_metadata(*this, 1);
    return;
  }
  if (name == "Cinfv") {
    operations.erase(std::remove_if(operations.begin(),
                                    operations.end(),
                                    [](const Operation& op) {
                                      return op.kind == OperationKind::Inversion ||
                                             (op.kind == OperationKind::Reflection &&
                                              op.plane == PlaneKind::Horizontal);
                                    }),
                     operations.end());
    point_group = "Cinfv";
    detail::populate_group_metadata(*this, 0);
    return;
  }

  const int n = detail::parse_n(name);
  std::vector<Operation> kept;
  if (!realize_subgroup(name, n, operations, kept)) {
    throw Error("cannot realize subgroup " + name);
  }

  operations = std::move(kept);
  for (Operation& op : operations) {
    if (op.kind == OperationKind::ProperRotation && op.order > 1 && op.power > 0) {
      const int g = std::gcd(op.order, op.power);
      if (g > 1 && (n <= 0 || op.order > n)) {
        op.order /= g;
        op.power /= g;
      }
    }
  }
  point_group = name;
  reorient_principal_to_z(*this, name, n);
  detail::populate_group_metadata(*this, n);
}

} // namespace molsymm
