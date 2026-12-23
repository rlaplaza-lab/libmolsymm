#include "molsymm/molsymm.hpp"

#include "fixtures.hpp"

#include <Eigen/Geometry>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#ifndef MOLSYMM_TEST_DATA_DIR
#error "MOLSYMM_TEST_DATA_DIR must be defined"
#endif

namespace {

using molsymm::test::allene;
using molsymm::test::ammonia;
using molsymm::test::benzene;
using molsymm::test::co;
using molsymm::test::co2;
using molsymm::test::kPi;
using molsymm::test::methane;
using molsymm::test::sf6;
using molsymm::test::water;

int g_failed = 0;
int g_passed = 0;

void expect(bool cond, const std::string& msg) {
  if (!cond) {
    std::cerr << "FAIL: " << msg << "\n";
    ++g_failed;
  } else {
    ++g_passed;
  }
}

int atomic_number_from_symbol(const std::string& sym) {
  static const char* symbols[] = {
      "",   "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne", "Na", "Mg", "Al",
      "Si", "P",  "S",  "Cl", "Ar", "K",  "Ca", "Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co",
      "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr", "Nb",
      "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I",  "Xe", "Cs",
      "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm",
      "Yb", "Lu", "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au", "Hg"};
  for (int z = 1; z <= 80; ++z) {
    if (sym == symbols[z]) {
      return z;
    }
  }
  throw std::runtime_error("unknown element symbol: " + sym);
}

molsymm::Molecule load_xyz(const std::string& path) {
  std::ifstream in(path);
  if (!in) {
    throw std::runtime_error("cannot open " + path);
  }
  int nat = 0;
  std::string line;
  std::getline(in, line);
  nat = std::stoi(line);
  std::getline(in, line); // comment
  std::vector<int> z;
  std::vector<double> xyz;
  z.reserve(static_cast<std::size_t>(nat));
  xyz.reserve(static_cast<std::size_t>(nat) * 3);
  for (int i = 0; i < nat; ++i) {
    if (!std::getline(in, line)) {
      throw std::runtime_error("truncated XYZ in " + path);
    }
    std::istringstream ss(line);
    std::string sym;
    double x = 0.0;
    double y = 0.0;
    double zz = 0.0;
    ss >> sym >> x >> y >> zz;
    if (!ss) {
      throw std::runtime_error("bad XYZ atom line in " + path);
    }
    z.push_back(atomic_number_from_symbol(sym));
    xyz.push_back(x);
    xyz.push_back(y);
    xyz.push_back(zz);
  }
  return molsymm::Molecule(z, xyz);
}

bool has_subgroup(const molsymm::Analysis& a, const std::string& name) {
  return std::find(a.subgroups.begin(), a.subgroups.end(), name) != a.subgroups.end();
}

void test_point_groups() {
  auto check = [](const molsymm::Molecule& mol, const std::string& expect_pg, int sigma) {
    auto a = molsymm::analyze(mol);
    expect(a.point_group == expect_pg, "group " + expect_pg + " got " + a.point_group);
    expect(a.symmetry_number == sigma,
           "sigma " + expect_pg + " expect " + std::to_string(sigma) + " got " +
               std::to_string(a.symmetry_number));
  };

  check(water(), "C2v", 2);
  check(ammonia(), "C3v", 3);
  check(methane(), "Td", 12);
  check(benzene(), "D6h", 12);
  check(allene(), "D2d", 4);
  check(sf6(), "Oh", 24);
  check(co2(), "Dinfh", 2);
  check(co(), "Cinfv", 1);

  {
    auto s4 = molsymm::analyze(allene());
    s4.select_subgroup("S4");
    expect(s4.point_group == "S4" && s4.order == 4, "allene select_subgroup S4");
    expect(s4.symmetry_number == 2,
           "S4 symmetry number expect 2 got " + std::to_string(s4.symmetry_number));
  }

  {
    molsymm::Molecule m;
    m.atoms.push_back({8, {0, 0, 0}, 0});
    m.resolve_masses();
    auto a = molsymm::analyze(m);
    expect(a.point_group == "Kh", "single atom Kh");
  }

  {
    auto w = water();
    w.atoms[1].position.x() += 0.05;
    molsymm::Tolerances loose;
    loose.primary = 1e-2;
    auto a = molsymm::analyze(w, loose);
    expect(a.point_group == "C2v", "perturbed water recovers C2v got " + a.point_group);
    a.symmetrize();
  }
}

bool is_pure_cn_or_sn(const std::string& pg) {
  if (pg.size() < 2 || (pg[0] != 'C' && pg[0] != 'S')) {
    return false;
  }
  for (std::size_t i = 1; i < pg.size(); ++i) {
    if (!std::isdigit(static_cast<unsigned char>(pg[i]))) {
      return false;
    }
  }
  return true;
}

void expect_character_table_consistent(const molsymm::Analysis& a, const std::string& label) {
  const auto& ct = a.character_table;
  expect(!ct.irrep_names.empty(), label + " character table non-empty");
  if (a.infinite || a.order <= 0 || ct.characters.empty()) {
    return;
  }
  bool all_one = true;
  for (double chi : ct.characters.front()) {
    if (std::abs(chi - 1.0) > 1e-8) {
      all_one = false;
      break;
    }
  }
  expect(all_one, label + " totally symmetric row is +1 on every class");
  expect(!ct.irrep_dims.empty(), label + " irrep_dims non-empty");
  if (ct.irrep_dims.empty()) {
    return;
  }
  // Real Mulliken tables for Cn/Sn/Cnh (n≥3) and T/Th fold complex E pairs into
  // one 2D E, so Σ dim² / complex orthogonality do not hold.
  const bool folded_t_th = (a.point_group == "T" || a.point_group == "Th");
  const bool folded_cn_sn = is_pure_cn_or_sn(a.point_group);
  bool folded_cnh = false;
  if (a.point_group.size() >= 3 && a.point_group[0] == 'C' && a.point_group.back() == 'h') {
    int n_ax = 0;
    for (char ch : a.point_group) {
      if (ch >= '0' && ch <= '9') {
        n_ax = n_ax * 10 + (ch - '0');
      }
    }
    folded_cnh = (n_ax >= 3);
  }
  if (!folded_cn_sn && !folded_t_th && !folded_cnh) {
    int dim2 = 0;
    for (int d : ct.irrep_dims) {
      dim2 += d * d;
    }
    expect(dim2 == a.order,
           label + " sum dim^2 expect " + std::to_string(a.order) + " got " + std::to_string(dim2));
  }
  if (folded_cn_sn || folded_cnh) {
    return;
  }

  // Great orthogonality: (1/|G|) Σ_c |c| χ_i(c) χ_j(c) = δ_ij
  // Folded E rows in T/Th are 1E⊕2E, so ⟨E,E⟩ = 2|G| instead of |G|.
  expect(ct.class_sizes.size() == ct.characters.front().size(),
         label + " class_sizes matches character columns");
  if (ct.class_sizes.size() == ct.characters.front().size()) {
    const int nir = static_cast<int>(ct.irrep_names.size());
    const int ncl = static_cast<int>(ct.class_sizes.size());
    for (int i = 0; i < nir; ++i) {
      for (int j = i; j < nir; ++j) {
        double sum = 0.0;
        for (int c = 0; c < ncl; ++c) {
          sum += static_cast<double>(ct.class_sizes[static_cast<std::size_t>(c)]) *
                 ct.characters[static_cast<std::size_t>(i)][static_cast<std::size_t>(c)] *
                 ct.characters[static_cast<std::size_t>(j)][static_cast<std::size_t>(c)];
        }
        double want = 0.0;
        if (i == j) {
          want = static_cast<double>(a.order);
          if (folded_t_th && ct.irrep_dims[static_cast<std::size_t>(i)] == 2) {
            want *= 2.0;
          }
        }
        expect(std::abs(sum - want) < 1e-6,
               label + " orthogonality " + ct.irrep_names[static_cast<std::size_t>(i)] + "/" +
                   ct.irrep_names[static_cast<std::size_t>(j)] + " got " + std::to_string(sum));
      }
    }
  }
}

bool operations_form_finite_group(const molsymm::Analysis& a) {
  if (a.infinite || a.order <= 0) {
    return true;
  }
  const auto& ops = a.operations;
  if (static_cast<int>(ops.size()) != a.order) {
    return false;
  }
  constexpr double kOrthTol = 1e-5;
  constexpr double kCloseTol = 5e-3;
  for (std::size_t i = 0; i < ops.size(); ++i) {
    const molsymm::Mat3& R = ops[i].matrix;
    if ((R.transpose() * R - molsymm::Mat3::Identity()).cwiseAbs().maxCoeff() > kOrthTol) {
      return false;
    }
    if (std::abs(std::abs(R.determinant()) - 1.0) > kOrthTol) {
      return false;
    }
    for (std::size_t j = i + 1; j < ops.size(); ++j) {
      if ((ops[i].matrix - ops[j].matrix).cwiseAbs().maxCoeff() <= 1e-6) {
        return false;
      }
    }
  }
  for (const auto& a_op : ops) {
    for (const auto& b_op : ops) {
      const molsymm::Mat3 P = a_op.matrix * b_op.matrix;
      bool found = false;
      for (const auto& c_op : ops) {
        if ((c_op.matrix - P).cwiseAbs().maxCoeff() <= kCloseTol) {
          found = true;
          break;
        }
      }
      if (!found) {
        return false;
      }
    }
  }
  return true;
}

void test_subgroups_and_table() {
  auto a = molsymm::analyze(benzene());
  expect(has_subgroup(a, "D6") && has_subgroup(a, "C6v") && has_subgroup(a, "C2v"),
         "D6h subgroups include D6, C6v, C2v");
  expect(operations_form_finite_group(a), "benzene closed group");
  expect_character_table_consistent(a, "benzene");
  {
    // Group orbits: 6 C + 6 H.
    expect(a.equivalence_sets.size() == 2, "benzene has 2 equivalence sets");
    std::vector<int> sizes;
    sizes.reserve(a.equivalence_sets.size());
    for (const auto& s : a.equivalence_sets) {
      sizes.push_back(static_cast<int>(s.atoms.size()));
    }
    std::sort(sizes.begin(), sizes.end());
    expect(sizes.size() == 2 && sizes[0] == 6 && sizes[1] == 6, "benzene orbits are 6+6");
  }

  for (const auto& [name, order] :
       {std::pair{"D6", 12}, {"C6v", 12}, {"C2", 2}, {"C3", 3}, {"D2", 4}, {"C2v", 4}}) {
    auto sub = a;
    sub.select_subgroup(name);
    expect(sub.point_group == name && sub.order == order,
           std::string("benzene select_subgroup ") + name);
    expect(operations_form_finite_group(sub), std::string("benzene/") + name + " closed");
    expect_character_table_consistent(sub, std::string("benzene/") + name);
  }

  {
    // Cotton D6h: E_1g(σh) = -2, A2g(σh) = +1
    const auto& ct = a.character_table;
    int i_e1g = -1;
    int i_a2g = -1;
    int c_sigh = -1;
    for (std::size_t i = 0; i < ct.irrep_names.size(); ++i) {
      if (ct.irrep_names[i] == "E_1g") {
        i_e1g = static_cast<int>(i);
      }
      if (ct.irrep_names[i] == "A2g") {
        i_a2g = static_cast<int>(i);
      }
    }
    for (const auto& op : a.operations) {
      if (op.kind == molsymm::OperationKind::Reflection &&
          op.plane == molsymm::PlaneKind::Horizontal) {
        c_sigh = op.class_index;
        break;
      }
    }
    expect(i_e1g >= 0 && i_a2g >= 0 && c_sigh >= 0, "benzene E_1g/A2g/σh indices");
    if (i_e1g >= 0 && i_a2g >= 0 && c_sigh >= 0) {
      expect(std::abs(
                 ct.characters[static_cast<std::size_t>(i_e1g)][static_cast<std::size_t>(c_sigh)] +
                 2.0) < 1e-6,
             "benzene E_1g(σh) = -2");
      expect(std::abs(
                 ct.characters[static_cast<std::size_t>(i_a2g)][static_cast<std::size_t>(c_sigh)] -
                 1.0) < 1e-6,
             "benzene A2g(σh) = +1");
    }
  }

  {
    auto d3h = molsymm::analyze(load_xyz(std::string(MOLSYMM_TEST_DATA_DIR) +
                                         "/iqmol/Molecules/Cyclic_Alkanes/Cyclopropane.xyz"));
    expect(d3h.point_group == "D3h", "cyclopropane is D3h got " + d3h.point_group);
    expect_character_table_consistent(d3h, "cyclopropane");
    {
      const auto& names = d3h.character_table.irrep_names;
      const bool has_prime = std::any_of(names.begin(), names.end(), [](const std::string& s) {
        return !s.empty() && s.back() == '\'';
      });
      const bool has_g = std::any_of(names.begin(), names.end(), [](const std::string& s) {
        return !s.empty() && s.back() == 'g';
      });
      expect(has_prime && !has_g, "odd D3h uses '/'' not g/u");
    }
    expect(has_subgroup(d3h, "C2v") && !has_subgroup(d3h, "Ci") && !has_subgroup(d3h, "D2h"),
           "D3h subgroups");
    auto dn = d3h;
    dn.select_subgroup("D3");
    expect(dn.point_group == "D3" && dn.order == 6 && has_subgroup(dn, "C2") &&
               !has_subgroup(dn, "C2v"),
           "D3 from D3h");
    dn.select_subgroup("C3");
    expect(dn.point_group == "C3" && dn.order == 3, "D3→C3 order 3");
    auto c3h = d3h;
    c3h.select_subgroup("C3h");
    expect(c3h.point_group == "C3h" && c3h.order == 6, "D3h→C3h order 6");
    expect_character_table_consistent(c3h, "cyclopropane/C3h");
  }

  auto m = molsymm::analyze(methane());
  m.select_subgroup("T");
  expect(m.point_group == "T" && m.order == 12, "methane select_subgroup T");
  expect_character_table_consistent(m, "methane/T");

  {
    auto w = molsymm::analyze(water());
    expect(operations_form_finite_group(w), "water closed group");
  }

  {
    auto d2d = molsymm::analyze(allene());
    expect(operations_form_finite_group(d2d), "allene closed group");
    const auto& names = d2d.character_table.irrep_names;
    expect(std::find(names.begin(), names.end(), "E") != names.end(), "D2d has E");
    expect(std::none_of(names.begin(),
                        names.end(),
                        [](const std::string& n) {
                          return !n.empty() && (n.back() == 'g' || n.back() == 'u');
                        }),
           "D2d irreps have no g/u");
  }
}

void test_displacements_water() {
  auto a = molsymm::analyze(water());
  expect_character_table_consistent(a, "water");
  auto d = molsymm::unique_displacements(a, 1e-3);
  expect(static_cast<int>(d.displacements.size()) == 6,
         "water has 6 unique displacements, got " + std::to_string(d.displacements.size()));
  for (std::size_t u = 0; u < d.displacements.size(); ++u) {
    expect(!d.displacements[u].irreps.empty(),
           "water displacement " + std::to_string(u) + " has irreps");
    expect(!d.displacements[u].preserved_subgroup.empty(),
           "water displacement " + std::to_string(u) + " has preserved_subgroup");
  }

  // Planted Hessian: identity on 3N (in original frame)
  const int n = a.original.size();
  const int n3 = 3 * n;
  Eigen::MatrixXd H = Eigen::MatrixXd::Identity(n3, n3);
  // Make it totally symmetric by projecting
  H = molsymm::symmetrize_hessian(a, H);

  auto energy = [&](const molsymm::Molecule& m) {
    Eigen::VectorXd x(n3);
    for (int i = 0; i < n; ++i) {
      molsymm::Vec3 dr = m.atoms[static_cast<std::size_t>(i)].position -
                         a.original.atoms[static_cast<std::size_t>(i)].position;
      x.segment<3>(3 * i) = dr;
    }
    return 0.5 * x.dot(H * x);
  };
  auto grad = [&](const molsymm::Molecule& m) {
    Eigen::VectorXd x(n3);
    for (int i = 0; i < n; ++i) {
      molsymm::Vec3 dr = m.atoms[static_cast<std::size_t>(i)].position -
                         a.original.atoms[static_cast<std::size_t>(i)].position;
      x.segment<3>(3 * i) = dr;
    }
    return Eigen::VectorXd(H * x);
  };

  std::vector<double> ep(d.displacements.size());
  std::vector<double> em(d.displacements.size());
  for (std::size_t u = 0; u < d.displacements.size(); ++u) {
    ep[u] = energy(d.plus[u]);
    em[u] = energy(d.minus[u]);
  }
  Eigen::VectorXd g_rec = d.gradient_from_energies(ep, em);
  expect(g_rec.norm() < 1e-6, "water equilibrium reconstructed gradient ~0");

  std::vector<Eigen::VectorXd> gp(d.displacements.size());
  std::vector<Eigen::VectorXd> gm(d.displacements.size());
  for (std::size_t u = 0; u < d.displacements.size(); ++u) {
    gp[u] = grad(d.plus[u]);
    gm[u] = grad(d.minus[u]);
  }
  Eigen::MatrixXd H_rec = d.hessian_from_gradients(gp, gm);
  H_rec = molsymm::symmetrize_hessian(a, H_rec);
  const double err = (H_rec - H).norm() / (H.norm() + 1e-15);
  expect(err < 1e-6, "water hessian rebuild relative err " + std::to_string(err));
}

void test_displacements_methane() {
  auto a = molsymm::analyze(methane());
  auto d = molsymm::unique_displacements(a, 1e-3);
  expect(static_cast<int>(d.displacements.size()) == 3,
         "methane has 3 unique displacements, got " + std::to_string(d.displacements.size()));

  // Planted Hessian rebuild for a degenerate Td orbit.
  const int n = a.original.size();
  const int n3 = 3 * n;
  Eigen::MatrixXd H = Eigen::MatrixXd::Identity(n3, n3);
  H = molsymm::symmetrize_hessian(a, H);
  auto grad = [&](const molsymm::Molecule& m) {
    Eigen::VectorXd x(n3);
    for (int i = 0; i < n; ++i) {
      molsymm::Vec3 dr = m.atoms[static_cast<std::size_t>(i)].position -
                         a.original.atoms[static_cast<std::size_t>(i)].position;
      x.segment<3>(3 * i) = dr;
    }
    return Eigen::VectorXd(H * x);
  };
  std::vector<Eigen::VectorXd> gp(d.displacements.size());
  std::vector<Eigen::VectorXd> gm(d.displacements.size());
  for (std::size_t u = 0; u < d.displacements.size(); ++u) {
    gp[u] = grad(d.plus[u]);
    gm[u] = grad(d.minus[u]);
  }
  Eigen::MatrixXd H_rec = d.hessian_from_gradients(gp, gm);
  H_rec = molsymm::symmetrize_hessian(a, H_rec);
  const double err = (H_rec - H).norm() / (H.norm() + 1e-15);
  expect(err < 1e-6, "methane hessian rebuild relative err " + std::to_string(err));
}

void test_project_external_linear() {
  // Axis exactly along +x: old UnitX/UnitY projection drops a rotational mode.
  molsymm::Molecule mol = co2();
  for (auto& atom : mol.atoms) {
    const double z = atom.position.z();
    atom.position.x() = z;
    atom.position.z() = 0.0;
  }
  auto a = molsymm::analyze(mol);
  expect(a.point_group == "Dinfh" && a.linear, "CO2 on x is Dinfh");

  const int n = a.original.size();
  const int n3 = 3 * n;
  Eigen::MatrixXd H = Eigen::MatrixXd::Identity(n3, n3);
  H = molsymm::project_external(a, H);

  const molsymm::Vec3 com = a.center_of_mass;
  const molsymm::Mat3 Rinv = a.orientation.transpose();
  const molsymm::Vec3 axis = (Rinv * molsymm::Vec3::UnitZ()).normalized();
  expect(std::abs(std::abs(axis.x()) - 1.0) < 1e-6, "oriented molecular axis along ±x");

  auto rot_about = [&](const molsymm::Vec3& ax) {
    Eigen::VectorXd r = Eigen::VectorXd::Zero(n3);
    for (int i = 0; i < n; ++i) {
      molsymm::Vec3 pos = a.original.atoms[static_cast<std::size_t>(i)].position - com;
      r.segment<3>(3 * i) = ax.cross(pos);
    }
    return r;
  };
  int rot_checked = 0;
  const molsymm::Vec3 frame_axes[2] = {molsymm::Vec3::UnitX(), molsymm::Vec3::UnitY()};
  for (const molsymm::Vec3& frame_ax : frame_axes) {
    Eigen::VectorXd r = rot_about(Rinv * frame_ax);
    if (r.norm() < 1e-8) {
      continue;
    }
    r.normalize();
    const double resid = (H * r).norm();
    expect(resid < 1e-8, "linear rot mode in kernel, resid=" + std::to_string(resid));
    ++rot_checked;
  }
  expect(rot_checked == 2, "both analysis-frame perp rotations are nontrivial");

  Eigen::VectorXd stretch = Eigen::VectorXd::Zero(n3);
  for (int i = 0; i < n; ++i) {
    molsymm::Vec3 pos = a.original.atoms[static_cast<std::size_t>(i)].position - com;
    const double along = pos.dot(axis);
    if (std::abs(along) > 1e-8) {
      stretch.segment<3>(3 * i) = axis * (along > 0 ? 1.0 : -1.0);
    }
  }
  expect(stretch.norm() > 1e-8, "axial stretch mode exists");
  stretch.normalize();
  expect((H * stretch).norm() > 0.5, "axial stretch not projected out");
}

void test_character_tables_spot() {
  {
    auto a = molsymm::analyze(sf6());
    expect(a.point_group == "Oh", "SF6 Oh");
    expect_character_table_consistent(a, "SF6");
    // C4^2 must land in the face-axis 3C2 class, not 6C4.
    bool saw_c4sq_as_3c2 = false;
    for (const auto& op : a.operations) {
      if (op.kind == molsymm::OperationKind::ProperRotation && op.order == 4 &&
          (op.power == 2 || std::abs(op.matrix.trace() + 1.0) < 1e-4)) {
        expect(op.class_index >= 0 &&
                   static_cast<std::size_t>(op.class_index) < a.character_table.class_labels.size(),
               "Oh C4^2 has class label");
        expect(a.character_table.class_labels[static_cast<std::size_t>(op.class_index)].find(
                   "3C2") != std::string::npos,
               "Oh C4^2 labeled 3C2, got " +
                   a.character_table.class_labels[static_cast<std::size_t>(op.class_index)]);
        saw_c4sq_as_3c2 = true;
        break;
      }
    }
    expect(saw_c4sq_as_3c2, "Oh has a C4^2 element");
  }
  {
    auto a = molsymm::analyze(allene());
    expect(a.point_group == "D2d", "allene D2d");
    expect_character_table_consistent(a, "allene");
  }
  {
    // Ethylene glycol C2h from corpus
    molsymm::Tolerances tol;
    tol.primary = 1e-3;
    auto a = molsymm::analyze(load_xyz(std::string(MOLSYMM_TEST_DATA_DIR) +
                                       "/iqmol/Molecules/Alcohols/Ethelene_Glycol.xyz"),
                              tol);
    expect(a.point_group == "C2h", "ethylene glycol C2h got " + a.point_group);
    expect_character_table_consistent(a, "C2h");
    const auto& names = a.character_table.irrep_names;
    expect(std::find(names.begin(), names.end(), "Ag") != names.end() &&
               std::find(names.begin(), names.end(), "Bu") != names.end(),
           "C2h uses g/u names");
  }
  {
    auto a = molsymm::analyze(allene());
    a.select_subgroup("S4");
    expect(a.point_group == "S4" && a.order == 4, "allene→S4");
    expect_character_table_consistent(a, "S4");
    // Cotton S4: B = (1, -1, 1, -1) on (E, S4, C2, S4^3)
    const auto& ct = a.character_table;
    int i_b = -1;
    for (std::size_t i = 0; i < ct.irrep_names.size(); ++i) {
      if (ct.irrep_names[i] == "B") {
        i_b = static_cast<int>(i);
      }
    }
    expect(i_b >= 0, "S4 has B");
    if (i_b >= 0) {
      for (const auto& op : a.operations) {
        if (op.kind == molsymm::OperationKind::ImproperRotation && op.order == 4) {
          expect(std::abs(ct.characters[static_cast<std::size_t>(i_b)]
                                       [static_cast<std::size_t>(op.class_index)] +
                          1.0) < 1e-6,
                 "S4 B(S4) = -1");
          break;
        }
      }
    }
  }
  {
    auto a = molsymm::analyze(load_xyz(std::string(MOLSYMM_TEST_DATA_DIR) +
                                       "/iqmol/Molecules/Coordination/4-Planar.xyz"));
    expect(a.point_group == "D4h", "4-planar D4h got " + a.point_group);
    expect_character_table_consistent(a, "D4h");
  }
  {
    auto a = molsymm::analyze(
        load_xyz(std::string(MOLSYMM_TEST_DATA_DIR) + "/iqmol/Molecules/Alkanes/Ethane.xyz"));
    expect(a.point_group == "D3d", "ethane D3d got " + a.point_group);
    expect_character_table_consistent(a, "D3d");
  }
}

struct ManifestRow {
  std::string rel_path;
  std::string expect_pg;
  int expect_order = 1;
  int expect_sigma = 1;
  double primary = 1e-3;
  double max_rmsd = 1e-3;
};

std::vector<ManifestRow> load_manifest(const std::string& path) {
  std::ifstream in(path);
  if (!in) {
    throw std::runtime_error("cannot open manifest " + path);
  }
  std::vector<ManifestRow> rows;
  std::string line;
  std::getline(in, line); // header
  while (std::getline(in, line)) {
    if (line.empty()) {
      continue;
    }
    std::istringstream ss(line);
    ManifestRow r;
    std::string order_s;
    std::string sigma_s;
    std::string primary_s;
    std::string rmsd_s;
    std::string source;
    if (!std::getline(ss, r.rel_path, '\t') || !std::getline(ss, r.expect_pg, '\t') ||
        !std::getline(ss, order_s, '\t') || !std::getline(ss, sigma_s, '\t') ||
        !std::getline(ss, primary_s, '\t') || !std::getline(ss, rmsd_s, '\t') ||
        !std::getline(ss, source, '\t')) {
      throw std::runtime_error("bad manifest line: " + line);
    }
    r.expect_order = std::stoi(order_s);
    r.expect_sigma = std::stoi(sigma_s);
    r.primary = std::stod(primary_s);
    r.max_rmsd = std::stod(rmsd_s);
    rows.push_back(std::move(r));
  }
  return rows;
}

bool operations_permute_atoms(const molsymm::Analysis& a, double tol) {
  if (a.operations.empty()) {
    return false;
  }
  if (!a.infinite && a.order > 0 && static_cast<int>(a.operations.size()) != a.order) {
    return false;
  }
  const int n = a.molecule.size();
  const double match = std::max(tol, 1e-4);
  for (const molsymm::Operation& op : a.operations) {
    std::vector<bool> claimed(static_cast<std::size_t>(n), false);
    for (int i = 0; i < n; ++i) {
      const molsymm::Vec3 rp = op.matrix * a.molecule.atoms[static_cast<std::size_t>(i)].position;
      const int zi = a.molecule.atoms[static_cast<std::size_t>(i)].atomic_number;
      int best = -1;
      double best_d = match;
      for (int j = 0; j < n; ++j) {
        if (claimed[static_cast<std::size_t>(j)]) {
          continue;
        }
        if (a.molecule.atoms[static_cast<std::size_t>(j)].atomic_number != zi) {
          continue;
        }
        const double d = (rp - a.molecule.atoms[static_cast<std::size_t>(j)].position).norm();
        if (d <= best_d) {
          best_d = d;
          best = j;
        }
      }
      if (best < 0) {
        return false;
      }
      claimed[static_cast<std::size_t>(best)] = true;
    }
  }
  return true;
}

void check_manifest_row(const ManifestRow& c, const std::string& data_root) {
  molsymm::Tolerances tol;
  tol.primary = c.primary;
  auto a = molsymm::analyze(load_xyz(data_root + "/" + c.rel_path), tol);
  expect(a.point_group == c.expect_pg,
         c.rel_path + " group " + c.expect_pg + " got " + a.point_group);
  expect(a.order == c.expect_order,
         c.rel_path + " order expect " + std::to_string(c.expect_order) + " got " +
             std::to_string(a.order));
  expect(a.symmetry_number == c.expect_sigma,
         c.rel_path + " sigma expect " + std::to_string(c.expect_sigma) + " got " +
             std::to_string(a.symmetry_number));
  expect(a.rmsd < c.max_rmsd,
         c.rel_path + " rmsd " + std::to_string(a.rmsd) + " max " + std::to_string(c.max_rmsd));
  expect(operations_permute_atoms(a, c.primary), c.rel_path + " ops permute atoms");
  if (!a.infinite) {
    expect_character_table_consistent(a, c.rel_path);
  }
}

void expect_hessian_rebuild(const molsymm::Analysis& a,
                            Eigen::MatrixXd H,
                            const std::string& label,
                            int want_nd = -1) {
  auto d = molsymm::unique_displacements(a, 1e-3);
  if (want_nd >= 0) {
    expect(static_cast<int>(d.displacements.size()) == want_nd,
           label + " nd expect " + std::to_string(want_nd) + " got " +
               std::to_string(d.displacements.size()));
  }
  const int n = a.original.size();
  const int n3 = 3 * n;
  H = molsymm::symmetrize_hessian(a, H);
  auto grad = [&](const molsymm::Molecule& m) {
    Eigen::VectorXd x(n3);
    for (int i = 0; i < n; ++i) {
      x.segment<3>(3 * i) = m.atoms[static_cast<std::size_t>(i)].position -
                            a.original.atoms[static_cast<std::size_t>(i)].position;
    }
    return Eigen::VectorXd(H * x);
  };
  std::vector<Eigen::VectorXd> gp(d.displacements.size());
  std::vector<Eigen::VectorXd> gm(d.displacements.size());
  for (std::size_t u = 0; u < d.displacements.size(); ++u) {
    gp[u] = grad(d.plus[u]);
    gm[u] = grad(d.minus[u]);
  }
  const Eigen::MatrixXd H_rec = molsymm::symmetrize_hessian(a, d.hessian_from_gradients(gp, gm));
  expect((H_rec - H).norm() < 1e-6, label + " Hessian rebuild");
}

void test_high_symmetry_counts() {
  const std::string root = MOLSYMM_TEST_DATA_DIR;
  auto check_nd = [&](const char* rel, double primary, int want) {
    molsymm::Tolerances tol;
    tol.primary = primary;
    auto a = molsymm::analyze(load_xyz(root + "/" + rel), tol);
    const int nd = static_cast<int>(molsymm::unique_displacements(a, 1e-3).displacements.size());
    expect(nd == want,
           std::string(rel) + " unique disp expect " + std::to_string(want) + " got " +
               std::to_string(nd));
  };
  check_nd("iqmol/Molecules/Cyclic_Alkanes/Cubane.xyz", 1e-3, 4);
  {
    auto cub = molsymm::analyze(load_xyz(root + "/iqmol/Molecules/Cyclic_Alkanes/Cubane.xyz"));
    expect(cub.point_group == "Oh", "cubane Oh");
    for (const auto& [name, nclass] : {std::pair<const char*, int>{"Th", 8}, {"Td", 5}}) {
      auto sub = cub;
      sub.select_subgroup(name);
      expect(static_cast<int>(sub.character_table.class_labels.size()) == nclass,
             std::string("cubane→") + name + " conjugacy class count");
    }
  }
  check_nd("iqmol/Molecules/Cyclic_Alkanes/Cyclopropane.xyz", 1e-3, 6);
  {
    auto c3h6 =
        molsymm::analyze(load_xyz(root + "/iqmol/Molecules/Cyclic_Alkanes/Cyclopropane.xyz"));
    Eigen::MatrixXd H = Eigen::MatrixXd::Identity(27, 27);
    H(0, 8) = H(8, 0) = 0.2;
    H(2, 11) = H(11, 2) = -0.15;
    expect_hessian_rebuild(c3h6, H, "cyclopropane D3h", 6);
  }
  // Ih: one carbon orbit; site-unique directions span R^3 → 3 unique Cartesians.
  check_nd("iqmol/Molecules/Fullerenes/Buckminsterfullerene.xyz", 1e-4, 3);

  molsymm::Tolerances tol;
  tol.primary = 1e-4;
  auto c60 = molsymm::analyze(
      load_xyz(root + "/iqmol/Molecules/Fullerenes/Buckminsterfullerene.xyz"), tol);
  int n_id = 0;
  int n_c5 = 0;
  int n_c52 = 0;
  int n_c3 = 0;
  int n_c2 = 0;
  for (const auto& op : c60.operations) {
    if (op.kind == molsymm::OperationKind::Identity) {
      ++n_id;
    } else if (op.kind == molsymm::OperationKind::ProperRotation && op.order == 5) {
      const int p = op.power > 0 ? op.power % 5 : 1;
      ((p == 1 || p == 4) ? n_c5 : n_c52)++;
    } else if (op.kind == molsymm::OperationKind::ProperRotation && op.order == 3) {
      ++n_c3;
    } else if (op.kind == molsymm::OperationKind::ProperRotation && op.order == 2) {
      ++n_c2;
    }
  }
  expect(n_id == 1 && n_c5 == 12 && n_c52 == 12 && n_c3 == 20 && n_c2 == 15,
         "C60 Ih proper class sizes");

  for (const auto& [name, order] : {std::pair<const char*, int>{"C2", 2},
                                    {"C3", 3},
                                    {"C5", 5},
                                    {"D2", 4},
                                    {"D3", 6},
                                    {"D5", 10},
                                    {"T", 12},
                                    {"I", 60},
                                    {"Ci", 2},
                                    {"Cs", 2},
                                    {"C2v", 4},
                                    {"C2h", 4},
                                    {"C3v", 6},
                                    {"C5v", 10},
                                    {"S6", 6},
                                    {"S10", 10},
                                    {"D2h", 8},
                                    {"D3d", 12},
                                    {"D5d", 20},
                                    {"Th", 24},
                                    {"Ih", 120}}) {
    auto sub = c60;
    sub.select_subgroup(name);
    expect(sub.point_group == name && sub.order == order,
           std::string("C60→") + name + " order " + std::to_string(order));
    expect_character_table_consistent(sub, std::string("C60/") + name);
  }

  {
    molsymm::Tolerances d5;
    d5.primary = 1e-4;
    auto d5h =
        molsymm::analyze(load_xyz(root + "/iqmol/Molecules/Host_Guest/Cucurbit-5-uril.xyz"), d5);
    expect(d5h.point_group == "D5h", "cucurbit-5 D5h got " + d5h.point_group);
    for (const auto& [name, order] :
         {std::pair<const char*, int>{"C5", 5}, {"C5v", 10}, {"C5h", 10}, {"D5", 10}}) {
      auto sub = d5h;
      sub.select_subgroup(name);
      expect(sub.point_group == name && sub.order == order,
             std::string("D5h→") + name + " order " + std::to_string(order));
      expect_character_table_consistent(sub, std::string("D5h/") + name);
    }
  }
  {
    molsymm::Tolerances d7;
    d7.primary = 1e-4;
    auto d7h =
        molsymm::analyze(load_xyz(root + "/iqmol/Molecules/Host_Guest/Cucurbit-7-uril.xyz"), d7);
    expect(d7h.point_group == "D7h", "cucurbit-7 D7h got " + d7h.point_group);
    for (const auto& [name, order] :
         {std::pair<const char*, int>{"C7", 7}, {"C7v", 14}, {"C7h", 14}}) {
      auto sub = d7h;
      sub.select_subgroup(name);
      expect(sub.point_group == name && sub.order == order,
             std::string("D7h→") + name + " order " + std::to_string(order));
      expect_character_table_consistent(sub, std::string("D7h/") + name);
    }
  }

  {
    auto bz = molsymm::analyze(benzene());
    for (const auto& [name, order] :
         {std::pair<const char*, int>{"C6h", 12}, {"C6v", 12}, {"C6", 6}}) {
      auto sub = bz;
      sub.select_subgroup(name);
      expect(sub.point_group == name && sub.order == order,
             std::string("benzene→") + name + " order " + std::to_string(order));
      expect_character_table_consistent(sub, std::string("benzene/") + name);
    }
  }
}

void test_xyz_corpus() {
  const std::string data_root = MOLSYMM_TEST_DATA_DIR;
  const auto rows = load_manifest(data_root + "/manifest.tsv");
  expect(!rows.empty(), "manifest non-empty");
  for (const ManifestRow& c : rows) {
    try {
      check_manifest_row(c, data_root);
    } catch (const std::exception& ex) {
      expect(false, c.rel_path + " exception: " + ex.what());
    }
  }
}

molsymm::Molecule rattle_molecule(molsymm::Molecule mol, double amplitude, unsigned seed) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> dist(-amplitude, amplitude);
  for (auto& atom : mol.atoms) {
    atom.position.x() += dist(rng);
    atom.position.y() += dist(rng);
    atom.position.z() += dist(rng);
  }
  return mol;
}

molsymm::Molecule rotate_molecule(molsymm::Molecule mol, const molsymm::Mat3& R) {
  for (auto& atom : mol.atoms) {
    atom.position = R * atom.position;
  }
  return mol;
}

void test_xyz_slight_rattle() {
  const std::string data_root = MOLSYMM_TEST_DATA_DIR;
  const char* files[] = {
      "iqmol/Molecules/Fullerenes/Buckminsterfullerene.xyz",
      "iqmol/Molecules/Cyclic_Alkanes/Cubane.xyz",
      "iqmol/Molecules/Cyclic_Alkanes/Adamantane.xyz",
      "iqmol/Molecules/Polyaromatic_Hydrocarbons/Coronene.xyz",
      "iqmol/Molecules/Polyaromatic_Hydrocarbons/Corannulene.xyz",
      "iqmol/Molecules/Organometalics/Ferrocene.xyz",
      "iqmol/Molecules/Cyclic_Alkanes/Cyclopropane.xyz",
      "iqmol/Molecules/Coordination/6-Octahedral.xyz",
  };
  const char* expect_pg[] = {"Ih", "Oh", "Td", "D6h", "C5v", "D5d", "D3h", "Oh"};
  const double primary[] = {1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3, 1e-3};
  unsigned seed = 42;
  for (std::size_t i = 0; i < std::size(files); ++i) {
    try {
      molsymm::Molecule mol = rattle_molecule(load_xyz(data_root + "/" + files[i]), 1e-4, seed++);
      molsymm::Tolerances tol;
      tol.primary = primary[i];
      auto a = molsymm::analyze(mol, tol);
      expect(a.point_group == expect_pg[i],
             std::string(files[i]) + " slight rattle group " + expect_pg[i] + " got " +
                 a.point_group);
    } catch (const std::exception& ex) {
      expect(false, std::string(files[i]) + " slight rattle exception: " + ex.what());
    }
  }
}

void test_xyz_large_rattle() {
  const std::string data_root = MOLSYMM_TEST_DATA_DIR;
  struct LargeRattleCase {
    const char* file;
    const char* expect_pg;
  };
  const LargeRattleCase cases[] = {
      {"iqmol/Molecules/Cyclic_Alkanes/Cubane.xyz", "Oh"},
      {"iqmol/Molecules/Cyclic_Alkanes/Cyclopropane.xyz", "D3h"},
      {"iqmol/Molecules/Coordination/6-Octahedral.xyz", "Oh"},
  };
  unsigned seed = 99;
  for (const LargeRattleCase& c : cases) {
    try {
      molsymm::Molecule mol = rattle_molecule(load_xyz(data_root + "/" + c.file), 5e-3, seed++);
      molsymm::Tolerances tight;
      tight.primary = 1e-3;
      auto a_tight = molsymm::analyze(mol, tight);
      expect(a_tight.point_group != c.expect_pg,
             std::string(c.file) + " large rattle at 1e-3 should drop " + c.expect_pg + " got " +
                 a_tight.point_group);
      molsymm::Tolerances loose;
      loose.primary = 2e-2;
      auto a_loose = molsymm::analyze(mol, loose);
      expect(a_loose.point_group == c.expect_pg,
             std::string(c.file) + " large rattle at 2e-2 recovers " + c.expect_pg + " got " +
                 a_loose.point_group);
    } catch (const std::exception& ex) {
      expect(false, std::string(c.file) + " large rattle exception: " + ex.what());
    }
  }
}

bool frame_coords_match(const molsymm::Analysis& a, const molsymm::Analysis& b, double tol) {
  if (a.molecule.size() != b.molecule.size()) {
    return false;
  }
  for (int i = 0; i < a.molecule.size(); ++i) {
    if ((a.molecule.atoms[static_cast<std::size_t>(i)].position -
         b.molecule.atoms[static_cast<std::size_t>(i)].position)
            .norm() > tol) {
      return false;
    }
  }
  if (a.operations.size() != b.operations.size()) {
    return false;
  }
  for (const auto& op_a : a.operations) {
    const bool matched =
        std::any_of(b.operations.begin(), b.operations.end(), [&](const auto& op_b) {
          return (op_a.matrix - op_b.matrix).cwiseAbs().maxCoeff() <= 1e-5;
        });
    if (!matched) {
      return false;
    }
  }
  return true;
}

void test_inertia_frame_stable() {
  const molsymm::Mat3 R =
      Eigen::AngleAxisd(0.7, molsymm::Vec3(1, 2, 3).normalized()).toRotationMatrix();

  auto check = [&](const molsymm::Molecule& mol, const std::string& label, bool check_frame) {
    auto a0 = molsymm::analyze(mol);
    auto a1 = molsymm::analyze(rotate_molecule(mol, R));
    expect(a0.point_group == a1.point_group, label + " rotated group " + a1.point_group);
    if (check_frame) {
      expect(frame_coords_match(a0, a1, 1e-8), label + " rotated analysis frame matches");
    }
  };

  check(water(), "water asymmetric/C2v", true);
  check(co2(), "co2 linear/Dinfh", true);

  auto axis_on_z = [](const molsymm::Analysis& a, int expect_n) {
    int best_n = 1;
    for (const auto& op : a.operations) {
      if (op.kind == molsymm::OperationKind::ProperRotation) {
        best_n = std::max(best_n, op.order);
      }
    }
    if (best_n != expect_n) {
      return false;
    }
    return std::any_of(a.operations.begin(), a.operations.end(), [&](const molsymm::Operation& op) {
      return op.kind == molsymm::OperationKind::ProperRotation && op.order == best_n &&
             std::abs(op.axis.normalized().z()) > 0.9;
    });
  };
  for (const auto& [mol, label, n] :
       {std::tuple{ammonia(), "ammonia", 3}, std::tuple{methane(), "methane", 3}}) {
    auto a0 = molsymm::analyze(mol);
    auto a1 = molsymm::analyze(rotate_molecule(mol, R));
    expect(a0.point_group == a1.point_group && a0.orientation.determinant() > 0.0 &&
               a1.orientation.determinant() > 0.0 && axis_on_z(a0, n) && axis_on_z(a1, n),
           std::string(label) + " oriented with Cn on z");
  }
}

void expect_near(const molsymm::Vec3& got, const molsymm::Vec3& want, const std::string& msg) {
  expect((got - want).norm() < 1e-12, msg + " |dr|=" + std::to_string((got - want).norm()));
}

template <typename Fn>
bool throws_error(Fn&& fn) {
  try {
    fn();
  } catch (const molsymm::Error&) {
    return true;
  } catch (const std::exception& ex) {
    expect(false, std::string("unexpected exception: ") + ex.what());
    return false;
  }
  return false;
}

void test_zmatrix() {
  using molsymm::ZMatrixAtom;
  const double half_pi = 0.5 * kPi;

  const std::vector<ZMatrixAtom> chain = {
      {6, 0, 0, 0, 0.0, 0.0, 0.0},
      {1, 1, 0, 0, 1.0, 0.0, 0.0},
      {1, 1, 2, 0, 1.0, half_pi, 0.0},
      {1, 1, 2, 3, 2.0, half_pi, half_pi},
  };
  const std::vector<molsymm::Vec3> pos = molsymm::zmatrix_positions(chain);
  expect_near(pos[0], molsymm::Vec3(0.0, 0.0, 0.0), "z-matrix atom 1 at origin");
  expect_near(pos[1], molsymm::Vec3(0.0, 1.0, 0.0), "z-matrix atom 2 along +y");
  expect_near(pos[2], molsymm::Vec3(1.0, 0.0, 0.0), "z-matrix atom 3 in the xy plane");
  expect_near(pos[3], molsymm::Vec3(0.0, 0.0, -2.0), "z-matrix atom 4 dihedral");

  const double water_angle = 104.5 * kPi / 180.0;
  const std::vector<ZMatrixAtom> water = {
      {8, 0, 0, 0, 0.0, 0.0, 0.0},
      {1, 1, 0, 0, 0.957, 0.0, 0.0},
      {1, 1, 2, 0, 0.957, water_angle, 0.0},
  };
  const molsymm::Molecule water_mol = molsymm::molecule_from_zmatrix(water);
  expect(water_mol.atoms[0].atomic_number == 8 && water_mol.atoms[2].atomic_number == 1,
         "z-matrix atomic numbers are kept");
  const molsymm::Analysis water_pg = molsymm::analyze(water_mol);
  expect(water_pg.point_group == "C2v", "water z-matrix is C2v, got " + water_pg.point_group);

  const double tet = std::acos(-1.0 / 3.0);
  const double twist = 2.0 * kPi / 3.0;
  const std::vector<ZMatrixAtom> methane = {
      {6, 0, 0, 0, 0.0, 0.0, 0.0},
      {1, 1, 0, 0, 1.09, 0.0, 0.0},
      {1, 1, 2, 0, 1.09, tet, 0.0},
      {1, 1, 2, 3, 1.09, tet, twist},
      {1, 1, 2, 3, 1.09, tet, -twist},
  };
  const molsymm::Analysis methane_pg = molsymm::analyze(molsymm::molecule_from_zmatrix(methane));
  expect(methane_pg.point_group == "Td", "methane z-matrix is Td, got " + methane_pg.point_group);

  expect(throws_error([] {
           const std::vector<ZMatrixAtom> rows = {
               {6, 0, 0, 0, 0.0, 0.0, 0.0},
               {1, 5, 0, 0, 1.0, 0.0, 0.0},
           };
           (void)molsymm::zmatrix_positions(rows);
         }),
         "out-of-range bond reference throws");
  expect(throws_error([] {
           const std::vector<ZMatrixAtom> rows = {
               {6, 0, 0, 0, 0.0, 0.0, 0.0},
               {1, 1, 0, 0, 1.0, 0.0, 0.0},
               {1, 1, 3, 0, 1.0, 0.5 * kPi, 0.0},
           };
           (void)molsymm::zmatrix_positions(rows);
         }),
         "forward angle reference throws");
  expect(throws_error([] {
           const std::vector<ZMatrixAtom> rows = {
               {6, 0, 0, 0, 0.0, 0.0, 0.0},
               {1, 1, 0, 0, 0.0, 0.0, 0.0},
           };
           (void)molsymm::zmatrix_positions(rows);
         }),
         "zero bond length throws");
  expect(throws_error([] {
           const std::vector<ZMatrixAtom> rows = {
               {6, 0, 0, 0, 0.0, 0.0, 0.0},
               {1, 1, 0, 0, 1.0, 0.0, 0.0},
               {1, 1, 2, 0, 1.0, kPi, 0.0},
               {1, 1, 2, 3, 1.0, 0.5 * kPi, 0.0},
           };
           (void)molsymm::zmatrix_positions(rows);
         }),
         "collinear dihedral references throw");
  expect(throws_error([] {
           const std::vector<ZMatrixAtom> rows = {
               {6, 0, 0, 0, 0.0, 0.0, 0.0},
               {1, 1, 0, 0, 1.0, 0.0, 0.0},
               {1, 1, 2, 0, 1.0, 0.0, 0.0},
               {1, 2, 3, 1, 1.0, 0.5 * kPi, 0.0},
           };
           (void)molsymm::zmatrix_positions(rows);
         }),
         "zero-length bond reference throws");
  expect(throws_error([] {
           const std::vector<ZMatrixAtom> rows;
           (void)molsymm::zmatrix_positions(rows);
         }),
         "empty z-matrix throws");
  expect(throws_error([] {
           const std::vector<ZMatrixAtom> rows = {
               {6, 0, 0, 0, 0.0, 0.0, 0.0},
               {1, 1, 0, 0, 1.0, 0.0, 0.0},
               {1, 1, 1, 0, 1.0, 0.5 * kPi, 0.0},
           };
           (void)molsymm::zmatrix_positions(rows);
         }),
         "angle_to == bond_to throws");
  expect(throws_error([] {
           const std::vector<ZMatrixAtom> rows = {
               {6, 0, 0, 0, 0.0, 0.0, 0.0},
               {1, 1, 0, 0, 1.0, 0.0, 0.0},
               {1, 1, 2, 0, 1.0, 0.5 * kPi, 0.0},
               {1, 1, 2, 1, 1.0, 0.5 * kPi, 0.0},
           };
           (void)molsymm::zmatrix_positions(rows);
         }),
         "dihedral_to == bond_to throws");
}

bool geometry_matches_ops(const molsymm::Analysis& a, const molsymm::Molecule& mol, double tol) {
  for (const auto& op : a.operations) {
    if (static_cast<int>(op.image.size()) != mol.size()) {
      return false;
    }
    for (int i = 0; i < mol.size(); ++i) {
      const molsymm::Vec3 pi =
          a.orientation * (mol.atoms[static_cast<std::size_t>(i)].position - a.center_of_mass);
      const int j = op.image[static_cast<std::size_t>(i)];
      const molsymm::Vec3 pj =
          a.orientation * (mol.atoms[static_cast<std::size_t>(j)].position - a.center_of_mass);
      if ((op.matrix * pi - pj).norm() > tol) {
        return false;
      }
    }
  }
  return true;
}

std::vector<molsymm::Vec3> input_positions(const molsymm::Analysis& a,
                                           const std::vector<int>& atoms) {
  std::vector<molsymm::Vec3> out;
  out.reserve(atoms.size());
  for (int atom : atoms) {
    out.push_back(a.frame_to_input(a.molecule.atoms[static_cast<std::size_t>(atom)].position));
  }
  return out;
}

double rms_vs_analysis(const molsymm::Analysis& a, const molsymm::Molecule& mol) {
  double sum = 0.0;
  for (int i = 0; i < a.molecule.size(); ++i) {
    const molsymm::Vec3 p =
        a.frame_to_input(a.molecule.atoms[static_cast<std::size_t>(i)].position);
    sum += (mol.atoms[static_cast<std::size_t>(i)].position - p).squaredNorm();
  }
  return std::sqrt(sum / std::max(a.molecule.size(), 1));
}

void expect_axes_in_stabilizer(const molsymm::Analysis& a,
                               const molsymm::FragmentSite& site,
                               int expect_count,
                               const std::string& label) {
  expect(static_cast<int>(site.free_axes.size()) == expect_count,
         label + " free-axis count " + std::to_string(site.free_axes.size()));
  for (const auto& axis_in : site.free_axes) {
    const molsymm::Vec3 v = a.orientation * axis_in;
    for (const auto& op : a.operations) {
      if (op.image[static_cast<std::size_t>(site.atom)] != site.atom) {
        continue;
      }
      expect((op.matrix * v - v).norm() < 1e-8, label + " free axis in stabilizer +1");
    }
  }
}

void test_fragmentation() {
  {
    auto a = molsymm::analyze(water());
    auto frag = molsymm::fragmentation(a);
    expect(frag.representatives == std::vector<int>({0, 1}), "water representatives");
    expect(frag.mask.size() == 3 && frag.mask[0] && frag.mask[1] && !frag.mask[2], "water mask");
    int covered = 0;
    std::vector<char> seen(3, 0);
    for (const auto& c : frag.copies) {
      for (int atom : c.atoms) {
        expect(!seen[static_cast<std::size_t>(atom)], "water copies disjoint");
        seen[static_cast<std::size_t>(atom)] = 1;
        ++covered;
      }
    }
    expect(covered == 3, "water copies cover all atoms");
    expect_axes_in_stabilizer(a, frag.sites[1], 2, "water H");

    auto reps = input_positions(a, frag.representatives);
    expect(rms_vs_analysis(a, molsymm::reconstruct(frag, reps)) < 1e-10,
           "water reconstruct matches analysis");

    // In-plane free-axis step is kept in the analysis frame; mirror-normal step is killed.
    const int h = frag.representatives[1];
    const molsymm::Vec3 h0 = a.molecule.atoms[static_cast<std::size_t>(h)].position;
    molsymm::Vec3 mirror_n = molsymm::Vec3::Zero();
    for (const auto& op : a.operations) {
      if (op.kind == molsymm::OperationKind::Reflection &&
          op.image[static_cast<std::size_t>(h)] == h) {
        mirror_n = op.axis.normalized();
        break;
      }
    }
    expect(mirror_n.norm() > 0.5, "water H has a fixing reflection");
    auto keep = reps;
    keep[1] += 0.05 * frag.sites[1].free_axes[0];
    auto mol_keep = molsymm::reconstruct(frag, keep);
    const molsymm::Vec3 h_keep =
        a.orientation * (mol_keep.atoms[static_cast<std::size_t>(h)].position - a.center_of_mass);
    expect((h_keep - h0 - 0.05 * (a.orientation * frag.sites[1].free_axes[0])).norm() < 1e-10,
           "water in-plane free-axis step kept");

    auto kill = reps;
    kill[1] += 0.05 * (a.orientation.transpose() * mirror_n);
    auto mol_kill = molsymm::reconstruct(frag, kill);
    const molsymm::Vec3 h_kill =
        a.orientation * (mol_kill.atoms[static_cast<std::size_t>(h)].position - a.center_of_mass);
    expect((h_kill - h0).norm() < 1e-10, "water mirror-normal step killed");

    reps[1] += molsymm::Vec3(0.25, 0.0, 0.0);
    expect(geometry_matches_ops(a, molsymm::reconstruct(frag, reps), 1e-8),
           "water rattle snaps to G");

    auto full = molsymm::subgroup_assembly(a, "C2v");
    expect(full.pieces.size() == 1, "water C2v assembly is one piece");
    expect(rms_vs_analysis(a, molsymm::assemble(full, {input_positions(a, full.pieces[0].atoms)})) <
               1e-10,
           "water full-group assemble matches");
  }

  {
    auto a = molsymm::analyze(methane());
    auto frag = molsymm::fragmentation(a);
    expect_axes_in_stabilizer(a, frag.sites[0], 0, "methane C");
    expect_axes_in_stabilizer(a, frag.sites[1], 1, "methane H");
    auto reps = input_positions(a, frag.representatives);
    auto carbon = reps;
    carbon[0] += molsymm::Vec3(0.1, -0.05, 0.02);
    expect(
        (a.orientation * (molsymm::reconstruct(frag, carbon).atoms[0].position - a.center_of_mass))
                .norm() < 1e-10,
        "methane carbon rattle projects to origin");

    const int h = frag.representatives[1];
    const molsymm::Vec3 h0 = a.molecule.atoms[static_cast<std::size_t>(h)].position;
    const molsymm::Vec3 axis = frag.sites[1].free_axes[0];
    auto along = reps;
    along[1] += 0.05 * axis;
    auto mol_along = molsymm::reconstruct(frag, along);
    const molsymm::Vec3 h_along =
        a.orientation * (mol_along.atoms[static_cast<std::size_t>(h)].position - a.center_of_mass);
    expect((h_along - h0 - 0.05 * (a.orientation * axis)).norm() < 1e-10,
           "methane free-axis step kept on H");

    molsymm::Vec3 ortho = axis.cross(molsymm::Vec3::UnitX());
    if (ortho.norm() < 1e-8) {
      ortho = axis.cross(molsymm::Vec3::UnitY());
    }
    ortho.normalize();
    auto across = reps;
    across[1] += 0.05 * ortho;
    auto mol_across = molsymm::reconstruct(frag, across);
    const molsymm::Vec3 h_across =
        a.orientation * (mol_across.atoms[static_cast<std::size_t>(h)].position - a.center_of_mass);
    expect((h_across - h0).norm() < 1e-10, "methane orthogonal step killed on H");

    expect(geometry_matches_ops(a, mol_along, 1e-8), "methane H rattle stays Td");
    const double r1 = h_along.norm();
    for (int i = 2; i < 5; ++i) {
      expect(std::abs((a.orientation *
                       (mol_along.atoms[static_cast<std::size_t>(i)].position - a.center_of_mass))
                          .norm() -
                      r1) < 1e-8,
             "methane H rattle copied across orbit");
    }
  }

  {
    auto a = molsymm::analyze(benzene());
    auto asmbl = molsymm::subgroup_assembly(a, "C2v");
    expect(asmbl.pieces.size() > 1, "benzene C2v has multiple pieces");
    std::vector<std::vector<molsymm::Vec3>> pieces;
    pieces.reserve(asmbl.pieces.size());
    for (const auto& p : asmbl.pieces) {
      pieces.push_back(input_positions(a, p.atoms));
    }
    expect(rms_vs_analysis(a, molsymm::assemble(asmbl, pieces)) < 1e-10,
           "benzene assemble of originals matches");

    std::size_t site = 0;
    bool first_piece = true;
    for (auto& piece : pieces) {
      for (auto& pos : piece) {
        if (!asmbl.sites[site].free_axes.empty()) {
          pos += (first_piece ? 0.04 : -0.03) * asmbl.sites[site].free_axes[0];
        }
        ++site;
      }
      first_piece = false;
    }
    auto mol_r = molsymm::assemble(asmbl, pieces);
    molsymm::Analysis sub = a;
    sub.select_subgroup("C2v");
    expect(geometry_matches_ops(sub, mol_r, 1e-7), "benzene dual-rattle is C2v");
    expect(!geometry_matches_ops(a, mol_r, 1e-4), "benzene dual-rattle breaks D6h");
  }

  expect(throws_error([] { (void)molsymm::fragmentation(molsymm::analyze(co())); }),
         "Cinfv fragmentation throws");
  {
    molsymm::Molecule m;
    m.atoms.push_back({10, {0, 0, 0}, 0});
    m.resolve_masses();
    expect(throws_error([&] { (void)molsymm::fragmentation(molsymm::analyze(m)); }),
           "Kh fragmentation throws");
  }
}

void test_symmetrize_data() {
  {
    molsymm::Molecule mol = water();
    mol.atoms[1].position.x() += 0.02;
    const int n = mol.size();
    const int n3 = 3 * n;
    Eigen::VectorXd forces = Eigen::VectorXd::Zero(n3);
    // Totally-symmetric stretch plus a C2v-breaking component on H1.
    forces.segment<3>(0) = molsymm::Vec3(0.0, 0.0, 0.1);
    forces.segment<3>(3) = molsymm::Vec3(0.05, 0.02, -0.05);
    forces.segment<3>(6) = molsymm::Vec3(0.0, -0.02, -0.05);
    Eigen::MatrixXd H = Eigen::MatrixXd::Identity(n3, n3);
    H(3, 3) += 0.3;

    molsymm::Tolerances tol;
    tol.primary = 1e-2;
    auto out = molsymm::symmetrize(mol, "C2v", &forces, &H, tol);
    expect(static_cast<int>(out.positions.size()) == n, "water symmetrize n positions");
    expect(out.forces.size() == n3, "water symmetrize forces size");
    expect(out.hessian.rows() == n3 && out.hessian.cols() == n3, "water symmetrize hessian size");

    molsymm::Molecule sym_mol = water();
    for (int i = 0; i < n; ++i) {
      sym_mol.atoms[static_cast<std::size_t>(i)].position =
          out.positions[static_cast<std::size_t>(i)];
    }
    auto a_sym = molsymm::analyze(sym_mol, tol);
    expect(a_sym.point_group == "C2v" && a_sym.rmsd < 1e-8, "water symmetrize recovers exact C2v");

    // Same noisy geometry → same projector → forces / Hessian are idempotent.
    auto again = molsymm::symmetrize(mol, "C2v", &out.forces, &out.hessian, tol);
    expect((again.forces - out.forces).norm() < 1e-8, "water forces idempotent under C2v");
    expect((again.hessian - out.hessian).norm() / (out.hessian.norm() + 1e-15) < 1e-8,
           "water hessian idempotent under C2v");

    expect(std::abs(out.forces(3)) < std::abs(forces(3)) - 1e-4,
           "water breaking Fx component reduced");
  }

  {
    molsymm::Molecule mol = water();
    Eigen::VectorXd forces = Eigen::VectorXd::Ones(9);
    auto only_f = molsymm::symmetrize(mol, "C2v", &forces, nullptr);
    expect(only_f.forces.size() == 9 && only_f.hessian.size() == 0, "forces-only omits hessian");
    Eigen::MatrixXd H = Eigen::MatrixXd::Identity(9, 9);
    auto only_h = molsymm::symmetrize(mol, "C2v", nullptr, &H);
    expect(only_h.forces.size() == 0 && only_h.hessian.rows() == 9, "hessian-only omits forces");
    auto geom = molsymm::symmetrize(mol, "C2v", nullptr, nullptr);
    expect(geom.forces.size() == 0 && geom.hessian.size() == 0 && geom.positions.size() == 3,
           "geometry-only omits derivatives");
  }

  {
    auto a = molsymm::analyze(benzene());
    auto asmbl = molsymm::subgroup_assembly(a, "C2v");
    std::vector<std::vector<molsymm::Vec3>> pieces;
    pieces.reserve(asmbl.pieces.size());
    for (const auto& p : asmbl.pieces) {
      pieces.push_back(input_positions(a, p.atoms));
    }
    std::size_t site = 0;
    for (auto& piece : pieces) {
      for (auto& pos : piece) {
        if (!asmbl.sites[site].free_axes.empty()) {
          // Small enough that analyze still reports D6h with a loose primary.
          pos += 0.005 * asmbl.sites[site].free_axes[0];
        }
        ++site;
      }
    }
    molsymm::Molecule mol = molsymm::assemble(asmbl, pieces);
    molsymm::Tolerances tol;
    tol.primary = 1e-2;
    auto keep_c2v = molsymm::symmetrize(mol, "C2v", nullptr, nullptr, tol);
    auto full = molsymm::symmetrize(mol, "D6h", nullptr, nullptr, tol);
    double keep_err = 0.0;
    double full_err = 0.0;
    for (int i = 0; i < mol.size(); ++i) {
      keep_err += (keep_c2v.positions[static_cast<std::size_t>(i)] -
                   mol.atoms[static_cast<std::size_t>(i)].position)
                      .squaredNorm();
      full_err += (full.positions[static_cast<std::size_t>(i)] -
                   mol.atoms[static_cast<std::size_t>(i)].position)
                      .squaredNorm();
    }
    expect(std::sqrt(keep_err / mol.size()) < 1e-4, "benzene C2v keeps C2v-preserving rattle");
    expect(std::sqrt(full_err / mol.size()) > std::sqrt(keep_err / mol.size()) + 1e-4,
           "benzene D6h removes more of the C2v-only rattle");
  }

  {
    molsymm::Molecule mol = co2();
    Eigen::VectorXd forces = Eigen::VectorXd::Zero(9);
    forces(0) = 0.1;   // C Fx — must vanish
    forces(5) = 0.2;   // O1 Fz
    forces(8) = -0.15; // O2 Fz — average to ±0.175
    auto out = molsymm::symmetrize(mol, "Dinfh", &forces, nullptr);
    expect(std::abs(out.forces(0)) < 1e-10 && std::abs(out.forces(1)) < 1e-10,
           "CO2 off-axis force removed");
    expect(std::abs(out.forces(5) + out.forces(8)) < 1e-10, "CO2 partner Fz opposite");
    expect(std::abs(std::abs(out.forces(5)) - 0.175) < 1e-10, "CO2 axial Fz averaged");
  }

  expect(throws_error([] {
           molsymm::Molecule mol = water();
           (void)molsymm::symmetrize(mol, "Td", nullptr, nullptr);
         }),
         "water Td subgroup throws");
}

void test_helpers_and_errors() {
  expect(std::abs(molsymm::atomic_mass(1) - 1.00794) < 1e-6, "atomic_mass H");
  expect(molsymm::atomic_mass(118) > 0.0, "atomic_mass Og");
  expect(molsymm::atomic_mass(0) == 0.0 && molsymm::atomic_mass(119) == 0.0,
         "atomic_mass out of range");

  const molsymm::Molecule w = water();
  const molsymm::Vec3 com = molsymm::center_of_mass(w);
  expect(com.norm() < 0.1, "water COM near origin");
  expect(molsymm::inertia_tensor(w, com)(2, 2) > 0.0, "water inertia");

  expect(throws_error([] {
           (void)molsymm::Molecule(std::vector<int>{8, 1}, std::vector<double>{0.0, 0.0, 0.0});
         }),
         "xyz length mismatch throws");
  expect(throws_error([] {
           Eigen::Matrix<double, 3, Eigen::Dynamic> xyz(3, 2);
           xyz.setZero();
           (void)molsymm::Molecule(std::vector<int>{8}, xyz);
         }),
         "xyz columns mismatch throws");

  molsymm::Molecule empty;
  expect(throws_error([&] { (void)molsymm::center_of_mass(empty); }), "empty COM throws");
  expect(throws_error([&] { (void)molsymm::analyze(empty); }), "empty analyze throws");
  expect(throws_error([&] { (void)molsymm::symmetrize(empty, "C1"); }), "symmetrize empty throws");
  expect(throws_error([] {
           molsymm::Tolerances tol;
           tol.max_group_order = 8;
           (void)molsymm::analyze(benzene(), tol);
         }),
         "max_group_order too small throws");

  {
    molsymm::Molecule m;
    m.atoms.push_back({0, molsymm::Vec3::Zero(), 0.0});
    m.resolve_masses();
    expect(m.atoms[0].mass == 1.0, "unknown Z mass fallback");
  }

  auto a = molsymm::analyze(water());
  expect(throws_error([&] { a.select_subgroup("NotAGroup"); }), "unknown subgroup throws");
  {
    auto c1 = a;
    c1.select_subgroup("C1");
    auto d1 = molsymm::unique_displacements(c1, 1e-3);
    expect(static_cast<int>(d1.displacements.size()) == 9, "C1 water has 9 unique displacements");
  }
  auto d = molsymm::unique_displacements(a, 1e-3);
  expect(throws_error([&] {
           (void)d.gradient_from_energies(std::vector<double>{0.0}, std::vector<double>{0.0, 0.0});
         }),
         "energy size mismatch throws");
  expect(throws_error([&] {
           std::vector<Eigen::VectorXd> gp(d.displacements.size(), Eigen::VectorXd::Zero(3));
           (void)d.hessian_from_gradients(gp, gp);
         }),
         "gradient vector length mismatch throws");
  expect(throws_error([&] {
           std::vector<Eigen::VectorXd> gp(1, Eigen::VectorXd::Zero(9));
           (void)d.hessian_from_gradients(gp, gp);
         }),
         "gradient array size mismatch throws");
  expect(throws_error([&] { (void)molsymm::symmetrize_gradient(a, Eigen::VectorXd::Ones(3)); }),
         "symmetrize_gradient size mismatch throws");
  expect(
      throws_error([&] { (void)molsymm::symmetrize_hessian(a, Eigen::MatrixXd::Identity(3, 3)); }),
      "symmetrize_hessian size mismatch throws");

  auto frag = molsymm::fragmentation(a);
  expect(throws_error([&] {
           (void)molsymm::reconstruct(frag, std::vector<molsymm::Vec3>(1, molsymm::Vec3::Zero()));
         }),
         "reconstruct rep count mismatch throws");
  auto asmbl = molsymm::subgroup_assembly(a, "C2v");
  expect(throws_error(
             [&] { (void)molsymm::assemble(asmbl, std::vector<std::vector<molsymm::Vec3>>{}); }),
         "assemble piece count mismatch throws");
  expect(throws_error([&] {
           std::vector<std::vector<molsymm::Vec3>> pieces(asmbl.pieces.size());
           pieces[0].assign(1, molsymm::Vec3::Zero());
           (void)molsymm::assemble(asmbl, pieces);
         }),
         "assemble piece position mismatch throws");

  {
    molsymm::Molecule atom;
    atom.atoms.push_back({10, molsymm::Vec3::Zero(), 20.1797});
    auto kh = molsymm::analyze(atom);
    expect(kh.point_group == "Kh" && kh.symmetrize() == 0.0, "Kh symmetrize no-op");
    expect(molsymm::symmetrize_gradient(kh, Eigen::VectorXd::Ones(3)).norm() < 1e-12,
           "Kh gradient zeros");
    Eigen::MatrixXd H = Eigen::MatrixXd::Identity(3, 3);
    H(0, 0) = 2.0;
    Eigen::MatrixXd Hs = molsymm::symmetrize_hessian(kh, H);
    expect(std::abs(Hs(0, 0) - Hs(1, 1)) < 1e-12, "Kh hessian isotropic");
    auto dkh = molsymm::unique_displacements(kh, 1e-3);
    expect(dkh.displacements.empty(), "Kh has no unique displacements");
    expect(has_subgroup(kh, "Cs") && has_subgroup(kh, "Ci"), "Kh lists Cs/Ci");
  }

  {
    auto lin = molsymm::analyze(co2());
    expect(lin.point_group == "Dinfh" && lin.symmetrize() < 1e-12, "Dinfh symmetrize");
    Eigen::VectorXd g = Eigen::VectorXd::Zero(9);
    g(0) = 0.1;
    g(5) = 0.2;
    g(8) = -0.15;
    Eigen::VectorXd gs = molsymm::symmetrize_gradient(lin, g);
    expect(std::abs(gs(0)) < 1e-10 && std::abs(gs(5) + gs(8)) < 1e-10, "Dinfh gradient");
    Eigen::MatrixXd H = Eigen::MatrixXd::Identity(9, 9);
    H(0, 1) = H(1, 0) = 0.3;
    Eigen::MatrixXd Hs = molsymm::symmetrize_hessian(lin, H);
    expect(std::abs(Hs(0, 0) - Hs(1, 1)) < 1e-10, "Dinfh hessian xx/yy");
    lin.select_subgroup("Cinfv");
    expect(lin.symmetrize() < 1e-12, "Cinfv symmetrize");
    Eigen::VectorXd gs2 = molsymm::symmetrize_gradient(lin, Eigen::VectorXd::Ones(9));
    expect(std::abs(gs2(0)) < 1e-10 && std::abs(gs2(1)) < 1e-10, "Cinfv kills perpendicular");
    (void)molsymm::symmetrize_hessian(lin, H);
  }

  {
    molsymm::Tolerances tol;
    tol.primary = 5e-2;
    auto bent = molsymm::analyze(
        molsymm::Molecule(std::vector<int>{6, 8, 8},
                          std::vector<double>{0.03, 0.0, 0.0, 0.0, 0.0, 1.16, 0.0, 0.0, -1.16}),
        tol);
    expect(bent.point_group == "Dinfh", "bent CO2 Dinfh got " + bent.point_group);
    expect(bent.symmetrize() > 1e-4, "bent Dinfh symmetrize moves atoms");

    auto zshift = molsymm::analyze(
        molsymm::Molecule(std::vector<int>{6, 8, 8},
                          std::vector<double>{0.0, 0.0, 0.03, 0.0, 0.0, 1.16, 0.0, 0.0, -1.16}),
        tol);
    expect(zshift.point_group == "Dinfh", "z-shifted CO2 Dinfh");
    (void)zshift.symmetrize();
    expect(zshift.molecule.atoms[0].position.norm() < 1e-12,
           "Dinfh symmetrize zeros central atom z");
    expect(std::abs(zshift.molecule.atoms[1].position.z() + zshift.molecule.atoms[2].position.z()) <
               1e-12,
           "Dinfh symmetrize balances outer O z");
  }

  {
    molsymm::Molecule atom;
    atom.atoms.push_back({10, molsymm::Vec3(1.0, -2.0, 3.0), 20.1797});
    for (const auto& [sg, want_ord] :
         {std::pair<const char*, int>{"Cs", 2}, {"Ci", 2}, {"C1", 1}}) {
      auto kh = molsymm::analyze(atom);
      kh.select_subgroup(sg);
      expect(kh.point_group == sg && kh.order == want_ord && !kh.infinite &&
                 static_cast<int>(kh.operations.size()) == want_ord,
             std::string("Kh->") + sg + " realized");
    }
  }

  {
    auto m = molsymm::analyze(methane());
    expect(m.equivalence_sets.size() == 2, "Td methane 2 orbits");
    m.select_subgroup("Cs");
    expect(m.equivalence_sets.size() == 4, "Cs methane 4 orbits");
    Eigen::MatrixXd H = Eigen::MatrixXd::Identity(15, 15);
    H(3, 6) = H(6, 3) = 0.25;
    expect_hessian_rebuild(m, H, "Cs subgroup methane");
  }

  {
    auto make_linear_seed = [](int n) {
      Eigen::MatrixXd H = Eigen::MatrixXd::Zero(3 * n, 3 * n);
      for (int i = 0; i < n; ++i) {
        H(3 * i, 3 * i) = 2.0 + 0.3 * i;
        H(3 * i + 1, 3 * i + 1) = 2.0 + 0.3 * i;
        H(3 * i + 2, 3 * i + 2) = 5.0 + 0.4 * i;
      }
      return H;
    };
    expect_hessian_rebuild(molsymm::analyze(co()), make_linear_seed(2), "CO Cinfv", 4);
    expect_hessian_rebuild(molsymm::analyze(co2()), make_linear_seed(3), "CO2 Dinfh", 4);
    auto co2_cinfv = molsymm::analyze(co2());
    co2_cinfv.select_subgroup("Cinfv");
    expect_hessian_rebuild(co2_cinfv, make_linear_seed(3), "CO2->Cinfv", 6);
  }

  {
    auto sf6_a = molsymm::analyze(sf6());
    auto d_sf6 = molsymm::unique_displacements(sf6_a, 1e-3);
    for (const auto& ud : d_sf6.displacements) {
      expect(ud.preserved_subgroup != "C2h" && ud.preserved_subgroup != "Ci" &&
                 ud.preserved_subgroup != "Oh",
             "SF6 single-atom displacement breaks inversion, got " + ud.preserved_subgroup);
      if (ud.atom == 0) {
        expect(ud.preserved_subgroup == "C4v", "SF6 central S displacement preserves C4v");
      }
    }
    auto d_co2 = molsymm::unique_displacements(molsymm::analyze(co2()), 1e-3);
    for (const auto& ud : d_co2.displacements) {
      expect(ud.preserved_subgroup == ((ud.direction.z() > 0.5) ? "Cinfv" : "Cs"),
             "CO2 displacement preserved_subgroup " + ud.preserved_subgroup);
    }
  }

  {
    molsymm::Molecule hod = water();
    hod.atoms[1].mass = 2.01410178;
    expect(molsymm::analyze(hod).point_group == "Cs", "HOD is Cs");

    molsymm::Molecule c6h3d3 = benzene();
    c6h3d3.atoms[6].mass = 2.01410178;
    c6h3d3.atoms[8].mass = 2.01410178;
    c6h3d3.atoms[10].mass = 2.01410178;
    expect(molsymm::analyze(c6h3d3).point_group == "D3h", "1,3,5-C6H3D3 is D3h");
  }

  {
    expect(throws_error([] {
             molsymm::Tolerances bad;
             bad.primary = -1e-3;
             (void)molsymm::analyze(water(), bad);
           }),
           "negative primary tol throws");
    expect(throws_error([] {
             molsymm::Tolerances bad;
             bad.max_axis_order = 0;
             (void)molsymm::analyze(water(), bad);
           }),
           "zero max_axis_order throws");
    expect(throws_error([] {
             molsymm::Molecule nan_mol = water();
             nan_mol.atoms[0].position.x() = std::numeric_limits<double>::quiet_NaN();
             (void)molsymm::analyze(nan_mol);
           }),
           "NaN coordinate throws");
  }

  // >120-atom orbit exercises orbit_spans_r3 + spanning_seed_indices in detect.cpp.
  {
    constexpr int kN = 32;
    constexpr double kR = 3.0;
    constexpr double kTheta0 = 0.031;
    constexpr double kZ0 = 1.2;
    constexpr double kTwoPi = 6.28318530717958647692;
    molsymm::Molecule d32h;
    d32h.atoms.reserve(4 * kN);
    for (int k = 0; k < kN; ++k) {
      const double base = kTwoPi * static_cast<double>(k) / static_cast<double>(kN);
      for (double sgn_t : {1.0, -1.0}) {
        const double ang = base + sgn_t * kTheta0;
        const double x = kR * std::cos(ang);
        const double y = kR * std::sin(ang);
        for (double sgn_z : {1.0, -1.0}) {
          d32h.atoms.push_back({6, molsymm::Vec3(x, y, sgn_z * kZ0), 0.0});
        }
      }
    }
    molsymm::Tolerances tol;
    tol.max_axis_order = kN;
    const auto d32h_res = molsymm::analyze(d32h, tol);
    expect(d32h_res.point_group == "D32h" && d32h_res.order == 128 &&
               d32h_res.equivalence_sets.size() == 1 &&
               d32h_res.equivalence_sets[0].atoms.size() == 128,
           "128-atom D32h orbit via spanning_seed_indices");
  }
}

} // namespace

void test_group_math();
void test_c_api();
void test_wyckoff();
void test_csm();

int main() {
  try {
    test_point_groups();
    test_subgroups_and_table();
    test_character_tables_spot();
    test_displacements_water();
    test_displacements_methane();
    test_project_external_linear();
    test_inertia_frame_stable();
    test_high_symmetry_counts();
    test_xyz_corpus();
    test_xyz_slight_rattle();
    test_xyz_large_rattle();
    test_zmatrix();
    test_fragmentation();
    test_symmetrize_data();
    test_helpers_and_errors();
    test_group_math();
    test_c_api();
    test_wyckoff();
    test_csm();
  } catch (const std::exception& ex) {
    std::cerr << "exception: " << ex.what() << "\n";
    return 1;
  }
  if (g_failed) {
    std::cerr << g_failed << " failures (" << g_passed << " checks passed)\n";
    return 1;
  }
  std::cout << "all tests passed (" << g_passed << " checks)\n";
  return 0;
}
