#include "molsymm/molsymm.hpp"

#include "fixtures.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using molsymm::test::co2;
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

bool has_sub(const molsymm::Analysis& a, const std::string& name) {
  return a.point_group == name ||
         std::find(a.subgroups.begin(), a.subgroups.end(), name) != a.subgroups.end();
}

void verify_csm_projection(const molsymm::Molecule& mol,
                           const std::string& pg,
                           const molsymm::CsmResult& res,
                           bool mass_weighted = false) {
  const std::size_t n = mol.atoms.size();
  expect(res.point_group == pg, "csm point_group " + pg);
  expect(res.value >= -1e-12 && res.value <= 100.0 + 1e-12, "csm value in [0,100] for " + pg);
  expect(res.positions.size() == n, "csm positions size for " + pg);
  expect(std::abs(res.orientation.determinant() - 1.0) < 1e-8, "csm orientation det=+1 for " + pg);

  // Recompute S(G) directly from res.positions and verify consistency.
  molsymm::Molecule m = mol;
  if (mass_weighted) {
    m.resolve_masses();
  }
  double wsum = 0.0;
  molsymm::Vec3 c = molsymm::Vec3::Zero();
  std::vector<double> w(n, 1.0);
  for (std::size_t i = 0; i < n; ++i) {
    if (mass_weighted) {
      w[i] = (m.atoms[i].mass > 0.0) ? m.atoms[i].mass
                                     : molsymm::atomic_mass(m.atoms[i].atomic_number);
    }
    wsum += w[i];
    c += w[i] * m.atoms[i].position;
  }
  c /= wsum;
  double q0 = 0.0;
  double sse = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    q0 += w[i] * (m.atoms[i].position - c).squaredNorm();
    sse += w[i] * (m.atoms[i].position - res.positions[i]).squaredNorm();
  }
  const double expect_val = (q0 > 1e-24) ? (100.0 * sse / q0) : 0.0;
  expect(std::abs(res.value - expect_val) < 1e-8,
         "csm formula match for " + pg + ": " + std::to_string(res.value) + " vs " +
             std::to_string(expect_val));
  expect(std::abs(res.rmsd - std::sqrt(sse / wsum)) < 1e-10, "csm rmsd match for " + pg);

  // Verify returned operations form a closed group and fix the projected positions exactly.
  if (!res.operations.empty()) {
    const std::size_t h = res.operations.size();
    double worst_closure = 0.0;
    for (std::size_t i = 0; i < h; ++i) {
      for (std::size_t j = 0; j < h; ++j) {
        const molsymm::Mat3 prod = res.operations[i].matrix * res.operations[j].matrix;
        double best = 1e18;
        for (std::size_t k = 0; k < h; ++k) {
          best = std::min(best, (prod - res.operations[k].matrix).norm());
        }
        worst_closure = std::max(worst_closure, best);
      }
      for (std::size_t a = 0; a < n; ++a) {
        const int dst = res.operations[i].image[a];
        const molsymm::Vec3 lhs = res.operations[i].matrix * (res.positions[a] - res.center);
        const molsymm::Vec3 rhs = res.positions[static_cast<std::size_t>(dst)] - res.center;
        expect((lhs - rhs).norm() < 1e-9, "csm operation fixes projected positions for " + pg);
      }
    }
    expect(worst_closure < 1e-11, "csm operations closed for " + pg);
  }

  // If projected positions are distinct, re-analyzing must yield pg or a supergroup.
  if (pg != "Kh" && !mass_weighted) {
    bool distinct = true;
    for (std::size_t i = 0; i < n && distinct; ++i) {
      for (std::size_t j = i + 1; j < n; ++j) {
        if ((res.positions[i] - res.positions[j]).norm() < 1e-4) {
          distinct = false;
          break;
        }
      }
    }
    if (distinct) {
      molsymm::Molecule proj = mol;
      for (std::size_t i = 0; i < n; ++i) {
        proj.atoms[i].position = res.positions[i];
      }
      molsymm::Tolerances tight;
      tight.primary = 1e-4;
      const auto a = molsymm::analyze(proj, tight);
      expect(has_sub(a, pg),
             "csm projected geometry has symmetry >= " + pg + " (got " + a.point_group + ")");
    }
  }
}

void test_exact_zero_all_families() {
  // Exact zero across every finite point-group family via Wyckoff assembly, tested after
  // arbitrary 3D rotation, translation, and atom permutation.
  const std::vector<std::string> groups{
      "C1",  "Cs", "Ci", "C2", "C3",  "C4",  "C5",  "C2v", "C3v", "C4v", "C2h",
      "C3h", "D2", "D3", "D4", "D2h", "D3h", "D4h", "D6h", "D2d", "D3d", "D4d",
      "S4",  "S6", "T",  "Td", "Th",  "O",   "Oh",  "I",   "Ih",
  };
  std::mt19937 rng(4242); // NOLINT(cert-msc32-c,cert-msc51-cpp) — reproducible test
  std::normal_distribution<double> gdist(0.0, 1.0);
  const molsymm::Vec3 seed(0.73, 0.41, 0.59);
  for (const std::string& pg : groups) {
    const auto sites = molsymm::wyckoff_positions(pg);
    // Pick a site that produces a genuine 3D molecule (avoid 1-atom Kh / 2-atom Dinfh).
    const molsymm::WyckoffSite* chosen = nullptr;
    for (const auto& s : sites) {
      if (s.multiplicity >= 3 && s.multiplicity <= 24 && s.degrees_of_freedom > 0) {
        chosen = &s;
        if (s.degrees_of_freedom == 3) {
          break;
        }
      }
    }
    if (chosen == nullptr) {
      for (const auto& s : sites) {
        if (s.degrees_of_freedom > 0) {
          chosen = &s;
        }
      }
    }
    expect(chosen != nullptr, pg + " has non-origin Wyckoff site");
    if (chosen == nullptr) {
      continue;
    }
    molsymm::Vec3 p = chosen->projector * seed;
    if (p.norm() < 1e-4) {
      p = chosen->projector * molsymm::Vec3(1.1, 0.7, 0.3);
    }
    p = 1.5 * p.normalized();
    const auto built = molsymm::assemble_from_au(pg, {6}, {p}, {chosen->label});
    // For tiny groups (C1/Cs/Ci/C2) whose general orbit has < 3 atoms, add a second off-axis atom.
    molsymm::Molecule mol = built.original;
    if (mol.size() < 3 && chosen->degrees_of_freedom >= 2) {
      const auto built2 =
          molsymm::assemble_from_au(pg,
                                    {6, 8},
                                    {p, chosen->projector * molsymm::Vec3(0.2, 1.3, 0.9)},
                                    {chosen->label, chosen->label});
      mol = built2.original;
    }
    // Apply an arbitrary proper rotation, translation, and atom-order shuffle.
    molsymm::Vec3 axis(gdist(rng), gdist(rng), gdist(rng));
    if (axis.norm() < 1e-6) {
      axis = molsymm::Vec3::UnitZ();
    }
    const molsymm::Mat3 R =
        Eigen::AngleAxisd(std::abs(gdist(rng)) + 0.3, axis.normalized()).toRotationMatrix();
    const molsymm::Vec3 shift(gdist(rng), gdist(rng), gdist(rng));
    std::vector<int> perm(static_cast<std::size_t>(mol.size()));
    std::iota(perm.begin(), perm.end(), 0);
    std::shuffle(perm.begin(), perm.end(), rng);
    molsymm::Molecule rotated;
    for (int idx : perm) {
      molsymm::Atom a = mol.atoms[static_cast<std::size_t>(idx)];
      a.position = R * a.position + shift;
      rotated.atoms.push_back(a);
    }
    const auto res = molsymm::csm(rotated, pg);
    expect(res.value < 1e-8,
           "exact zero rotated CSM for " + pg + " got " + std::to_string(res.value));
    verify_csm_projection(rotated, pg, res);
  }

  // Infinite groups: Cinfv, Dinfh, Kh.
  {
    const auto r_cinfv = molsymm::csm(co2(), "Cinfv");
    const auto r_dinfh = molsymm::csm(co2(), "Dinfh");
    expect(r_cinfv.value < 1e-10, "CO2 Cinfv CSM = 0");
    expect(r_dinfh.value < 1e-10, "CO2 Dinfh CSM = 0");
    verify_csm_projection(co2(), "Cinfv", r_cinfv);
    verify_csm_projection(co2(), "Dinfh", r_dinfh);

    const molsymm::Molecule atom(std::vector<int>{6}, std::vector<double>{1.0, 2.0, 3.0});
    expect(molsymm::csm(atom, "Kh").value < 1e-12, "single atom Kh CSM = 0");
    expect(molsymm::csm(atom, "Oh").value < 1e-12, "single atom Oh CSM = 0");
    const auto r_kh = molsymm::csm(water(), "Kh");
    expect(std::abs(r_kh.value - 100.0) < 1e-10, "multi-atom Kh CSM = 100");
  }
}

void test_analytical_and_invariance() {
  // Exact analytical: regular tetrahedron <-> square planar (D4h) has S = 100/3.
  const molsymm::Molecule tet(std::vector<int>{1, 1, 1, 1},
                              std::vector<double>{1, 1, 1, 1, -1, -1, -1, 1, -1, -1, -1, 1});
  const molsymm::Molecule sq(std::vector<int>{1, 1, 1, 1},
                             std::vector<double>{1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1, 0});
  const auto tet_d4h = molsymm::csm(tet, "D4h");
  const auto sq_td = molsymm::csm(sq, "Td");
  expect(std::abs(tet_d4h.value - 100.0 / 3.0) < 1e-4,
         "tetrahedron S(D4h) == 100/3, got " + std::to_string(tet_d4h.value));
  expect(std::abs(sq_td.value - 100.0 / 3.0) < 1e-4,
         "square S(Td) == 100/3, got " + std::to_string(sq_td.value));
  verify_csm_projection(tet, "D4h", tet_d4h);
  verify_csm_projection(sq, "Td", sq_td);

  // Regular octahedron (6 ligands) against D3h: exact analytical S(D3h) = 100/6 = 16.666667.
  const molsymm::Molecule oct(
      std::vector<int>{9, 9, 9, 9, 9, 9},
      std::vector<double>{1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1});
  const auto oct_d3h = molsymm::csm(oct, "D3h");
  expect(std::abs(oct_d3h.value - 100.0 / 6.0) < 1e-4,
         "octahedron S(D3h) == 100/6, got " + std::to_string(oct_d3h.value));
  verify_csm_projection(oct, "D3h", oct_d3h);

  // Additional exact analytical benchmarks: tet -> Ci (100/3), tet -> Dinfh (200/3),
  // square -> Dinfh/Cinfv (50), equilateral triangle -> Dinfh/Cinfv (50).
  const molsymm::Molecule tri(
      std::vector<int>{1, 1, 1},
      std::vector<double>{
          1.0, 0.0, 0.0, -0.5, std::sqrt(3.0) / 2.0, 0.0, -0.5, -std::sqrt(3.0) / 2.0, 0.0});
  expect(std::abs(molsymm::csm(tet, "Ci").value - 100.0 / 3.0) < 1e-4, "tet S(Ci) == 100/3");
  expect(std::abs(molsymm::csm(tet, "Dinfh").value - 200.0 / 3.0) < 1e-4, "tet S(Dinfh) == 200/3");
  expect(std::abs(molsymm::csm(sq, "Dinfh").value - 50.0) < 1e-4, "square S(Dinfh) == 50");
  expect(std::abs(molsymm::csm(sq, "Cinfv").value - 50.0) < 1e-4, "square S(Cinfv) == 50");
  expect(std::abs(molsymm::csm(tri, "Dinfh").value - 50.0) < 1e-4, "triangle S(Dinfh) == 50");
  expect(std::abs(molsymm::csm(tri, "Cinfv").value - 50.0) < 1e-4, "triangle S(Cinfv) == 50");

  // Distorted SF6: subgroup monotonicity + rotation/translation/permutation invariance.
  molsymm::Molecule dist_sf6 = sf6();
  std::mt19937 rng(77); // NOLINT(cert-msc32-c,cert-msc51-cpp) — reproducible test
  std::normal_distribution<double> nd(0.0, 0.12);
  for (auto& a : dist_sf6.atoms) {
    a.position += molsymm::Vec3(nd(rng), nd(rng), nd(rng));
  }
  const double s_c1 = molsymm::csm(dist_sf6, "C1").value;
  const double s_c2 = molsymm::csm(dist_sf6, "C2").value;
  const double s_c2v = molsymm::csm(dist_sf6, "C2v").value;
  const double s_d2h = molsymm::csm(dist_sf6, "D2h").value;
  const double s_d4h = molsymm::csm(dist_sf6, "D4h").value;
  const double s_oh = molsymm::csm(dist_sf6, "Oh").value;
  expect(s_c1 == 0.0 && s_c2 <= s_c2v + 1e-4 && s_c2v <= s_d2h + 1e-4 && s_d2h <= s_d4h + 1e-4 &&
             s_d4h <= s_oh + 1e-4 && s_oh > 0.05,
         "distorted SF6 monotonicity");
  for (const char* pg : {"Ci", "Cs", "C2", "C3", "S4", "C2v", "D2h", "D4h", "Oh"}) {
    verify_csm_projection(dist_sf6, pg, molsymm::csm(dist_sf6, pg));
  }

  // Rotation + translation + atom-order invariance.
  const molsymm::Mat3 R =
      Eigen::AngleAxisd(1.1, molsymm::Vec3(1.0, -2.0, 0.5).normalized()).toRotationMatrix();
  molsymm::Molecule shuffled;
  std::vector<int> perm(static_cast<std::size_t>(dist_sf6.size()));
  std::iota(perm.begin(), perm.end(), 0);
  std::reverse(perm.begin(), perm.end());
  for (int idx : perm) {
    molsymm::Atom a = dist_sf6.atoms[static_cast<std::size_t>(idx)];
    a.position = R * a.position + molsymm::Vec3(3.1, -2.4, 5.7);
    shuffled.atoms.push_back(a);
  }
  const double s_oh_shuf = molsymm::csm(shuffled, "Oh").value;
  expect(std::abs(s_oh - s_oh_shuf) < 1e-5, "Oh CSM rotation/translation/perm invariant");

  // Distorted non-involution groups (C3, S4, D3): verify SO(3) Riemannian refinement finds the
  // true optimum (strictly invariant under arbitrary rotation and consistent with projection).
  {
    molsymm::Molecule c3_mol =
        molsymm::assemble_from_au("C3", {6, 8}, {{1.4, 0.2, 0.5}, {0.8, -0.6, -0.9}}, {"3a", "3a"})
            .original;
    std::mt19937 rng3(314); // NOLINT(cert-msc32-c,cert-msc51-cpp) — reproducible test
    std::normal_distribution<double> nd3(0.0, 0.14);
    for (auto& a : c3_mol.atoms) {
      a.position += molsymm::Vec3(nd3(rng3), nd3(rng3), nd3(rng3));
    }
    const auto r_c3 = molsymm::csm(c3_mol, "C3");
    verify_csm_projection(c3_mol, "C3", r_c3);
    molsymm::Molecule c3_rot = c3_mol;
    const molsymm::Mat3 R3 =
        Eigen::AngleAxisd(0.87, molsymm::Vec3(-0.3, 1.4, 0.9).normalized()).toRotationMatrix();
    for (auto& a : c3_rot.atoms) {
      a.position = R3 * a.position + molsymm::Vec3(-1.2, 2.3, -0.7);
    }
    const auto r_c3_rot = molsymm::csm(c3_rot, "C3");
    expect(std::abs(r_c3.value - r_c3_rot.value) < 1e-6,
           "C3 CSM rotation-invariant to 1e-6: " + std::to_string(r_c3.value) + " vs " +
               std::to_string(r_c3_rot.value));
    // Verify stationarity: small perturbations of the optimal orientation cannot lower S(C3).
    for (int ax = 0; ax < 3; ++ax) {
      const molsymm::Mat3 Qopt = r_c3.orientation.transpose();
      const molsymm::Mat3 dR = Eigen::AngleAxisd(1e-3, molsymm::Vec3::Unit(ax)).toRotationMatrix();
      const molsymm::Mat3 Qpert = Qopt * dR;
      molsymm::Vec3 center = molsymm::Vec3::Zero();
      for (const auto& a : c3_mol.atoms) {
        center += a.position;
      }
      center /= static_cast<double>(c3_mol.size());
      double q0 = 0.0;
      double sse_pert = 0.0;
      const double inv_h = 1.0 / static_cast<double>(r_c3.operations.size());
      for (std::size_t i = 0; i < c3_mol.atoms.size(); ++i) {
        const molsymm::Vec3 pi = c3_mol.atoms[i].position - center;
        q0 += pi.squaredNorm();
        molsymm::Vec3 avg = molsymm::Vec3::Zero();
        for (const auto& op : r_c3.operations) {
          const molsymm::Mat3 R_g_cotton = r_c3.orientation * op.matrix * Qopt;
          const molsymm::Mat3 R_g_pert = Qpert * R_g_cotton * Qpert.transpose();
          int inv_src = -1;
          for (std::size_t j = 0; j < op.image.size(); ++j) {
            if (op.image[j] == static_cast<int>(i)) {
              inv_src = static_cast<int>(j);
              break;
            }
          }
          avg += R_g_pert * (c3_mol.atoms[static_cast<std::size_t>(inv_src)].position - center);
        }
        sse_pert += (pi - inv_h * avg).squaredNorm();
      }
      const double s_pert = 100.0 * sse_pert / q0;
      expect(s_pert >= r_c3.value - 1e-8,
             "C3 CSM optimal orientation is stationary along axis " + std::to_string(ax) + ": " +
                 std::to_string(s_pert) + " vs " + std::to_string(r_c3.value));
    }
  }

  // Distorted water: linear groups + mass-weighted option.
  molsymm::Molecule w = water();
  w.atoms[1].position += molsymm::Vec3(0.08, 0.05, -0.04);
  verify_csm_projection(w, "Cinfv", molsymm::csm(w, "Cinfv"));
  verify_csm_projection(w, "Dinfh", molsymm::csm(w, "Dinfh"));
  molsymm::CsmOptions mw_opts;
  mw_opts.mass_weighted = true;
  const auto w_mw = molsymm::csm(w, "C2v", mw_opts);
  const auto w_uw = molsymm::csm(w, "C2v");
  verify_csm_projection(w, "C2v", w_mw, true);
  expect(std::abs(w_mw.value - w_uw.value) > 1e-4, "mass_weighted differs from unweighted on H2O");

  // Isotope separation: HDO has S(C2v) = 0 unweighted, but S(C2v) > 1 when mass_weighted.
  molsymm::Molecule hdo = water();
  hdo.resolve_masses();
  hdo.atoms[2].mass = 2.014101778;
  expect(molsymm::csm(hdo, "C2v").value < 1e-10, "HDO unweighted C2v CSM == 0");
  expect(molsymm::csm(hdo, "C2v", mw_opts).value > 1.0, "HDO mass_weighted C2v CSM > 1");

  // Exact scale invariance across 4 orders of magnitude + idempotency + rotation invariance on
  // distorted axial/polyhedral spherical-top geometries (S4, C3h, D4, D4d, Oh).
  {
    std::mt19937 rng_s(909); // NOLINT(cert-msc32-c,cert-msc51-cpp) — reproducible test
    std::normal_distribution<double> nd_s(0.0, 0.08);
    const molsymm::Mat3 R_test =
        Eigen::AngleAxisd(1.37, molsymm::Vec3(0.4, -1.1, 0.7).normalized()).toRotationMatrix();
    for (const char* pg_cstr : {"S4", "C3h", "D4", "D4d", "Oh"}) {
      const std::string pg(pg_cstr);
      const auto sites = molsymm::wyckoff_positions(pg);
      const molsymm::WyckoffSite* chosen = nullptr;
      for (const auto& s : sites) {
        if (s.multiplicity >= 4 && s.multiplicity <= 24 && s.degrees_of_freedom > 0) {
          chosen = &s;
          if (s.degrees_of_freedom == 3) {
            break;
          }
        }
      }
      expect(chosen != nullptr, pg + " scale/rot test site");
      if (chosen == nullptr) {
        continue;
      }
      molsymm::Vec3 p = chosen->projector * molsymm::Vec3(0.73, 0.41, 0.59);
      p = 1.5 * p.normalized();
      molsymm::Molecule m = molsymm::assemble_from_au(pg, {6}, {p}, {chosen->label}).original;
      for (auto& a : m.atoms) {
        a.position += molsymm::Vec3(nd_s(rng_s), nd_s(rng_s), nd_s(rng_s));
      }
      const auto r1 = molsymm::csm(m, pg);
      verify_csm_projection(m, pg, r1);
      // Projection idempotency.
      molsymm::Molecule proj = m;
      for (std::size_t i = 0; i < proj.atoms.size(); ++i) {
        proj.atoms[i].position = r1.positions[i];
      }
      expect(molsymm::csm(proj, pg).value < 1e-8, pg + " projection idempotent");
      // Scale invariance (0.01x and 100x).
      for (double sc : {0.01, 100.0}) {
        molsymm::Molecule ms = m;
        for (auto& a : ms.atoms) {
          a.position *= sc;
        }
        const auto rs = molsymm::csm(ms, pg);
        expect(std::abs(rs.value - r1.value) < 1e-10, pg + " exact scale invariance value");
        expect(std::abs(rs.rmsd - sc * r1.rmsd) < 1e-10 * sc, pg + " exact scale invariance rmsd");
      }
      // Rotation + translation invariance.
      molsymm::Molecule mr = m;
      for (auto& a : mr.atoms) {
        a.position = R_test * a.position + molsymm::Vec3(2.1, -3.4, 1.7);
      }
      const auto rr = molsymm::csm(mr, pg);
      expect(std::abs(rr.value - r1.value) < 1e-4, pg + " rotation invariance on distorted top");
    }
  }

  // Consistency between csm and analyze/symmetrize: optimal CSM RMSD <= symmetrize RMSD.
  {
    molsymm::Molecule noisy_w = water();
    noisy_w.atoms[1].position += molsymm::Vec3(0.002, -0.001, 0.0015);
    molsymm::Tolerances loose;
    loose.primary = 1e-2;
    auto a = molsymm::analyze(noisy_w, loose);
    expect(a.point_group == "C2v", "noisy water detected as C2v");
    const double sym_rmsd = a.symmetrize();
    const auto c = molsymm::csm(noisy_w, "C2v");
    expect(c.rmsd <= sym_rmsd + 1e-10, "csm rmsd <= symmetrize rmsd for noisy C2v water");
  }
}

void test_large_bucket_and_errors() {
  // Large single-species cluster (24 atoms) exercises m > 16 involution & remaining > 20 packing.
  std::mt19937 rng(123); // NOLINT(cert-msc32-c,cert-msc51-cpp) — reproducible test
  std::normal_distribution<double> nd(0.0, 0.25);
  std::vector<int> z(24, 6);
  std::vector<double> xyz;
  xyz.reserve(72);
  for (int i = 0; i < 24; ++i) {
    const double ang = 2.0 * molsymm::test::kPi * i / 12.0;
    const double h = (i < 12) ? 1.0 : -1.0;
    xyz.push_back(2.5 * std::cos(ang) + nd(rng));
    xyz.push_back(2.5 * std::sin(ang) + nd(rng));
    xyz.push_back(h + nd(rng));
  }
  const molsymm::Molecule ring24(z, xyz);
  molsymm::CsmOptions fast;
  fast.n_orientations = 24;
  verify_csm_projection(ring24, "Ci", molsymm::csm(ring24, "Ci", fast));
  verify_csm_projection(ring24, "Cs", molsymm::csm(ring24, "Cs", fast));
  verify_csm_projection(ring24, "C2", molsymm::csm(ring24, "C2", fast));
  verify_csm_projection(ring24, "D6h", molsymm::csm(ring24, "D6h", fast));

  // Error checks.
  auto throws = [](auto&& fn) {
    try {
      (void)fn();
      return false;
    } catch (const molsymm::Error&) {
      return true;
    }
  };
  expect(throws([] { return molsymm::csm(molsymm::Molecule{}, "C2v"); }), "empty molecule throws");
  expect(throws([] { return molsymm::csm(water(), "NotAGroup"); }), "unknown group throws");
  expect(throws([] {
           molsymm::CsmOptions bad;
           bad.n_orientations = 0;
           return molsymm::csm(water(), "C2v", bad);
         }),
         "n_orientations=0 throws");
  expect(throws([] {
           molsymm::Molecule bad(
               std::vector<int>{8},
               std::vector<double>{std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0});
           return molsymm::csm(bad, "C2v");
         }),
         "NaN coordinate throws");
}

molsymm::Molecule make_polyhedron(const std::vector<molsymm::Vec3>& verts,
                                  bool with_center = false) {
  molsymm::Molecule mol;
  mol.atoms.reserve(verts.size() + (with_center ? 1U : 0U));
  if (with_center) {
    mol.atoms.push_back({6, molsymm::Vec3::Zero(), 0.0});
  }
  for (const molsymm::Vec3& v : verts) {
    mol.atoms.push_back({with_center ? 9 : 1, v, 0.0});
  }
  return mol;
}

std::vector<molsymm::Vec3> ring_verts(int n, double r = 1.0, double z = 0.0, double phase = 0.0) {
  std::vector<molsymm::Vec3> v;
  v.reserve(static_cast<std::size_t>(n));
  for (int k = 0; k < n; ++k) {
    const double a = phase + 2.0 * molsymm::test::kPi * static_cast<double>(k) / n;
    v.emplace_back(r * std::cos(a), r * std::sin(a), z);
  }
  return v;
}

std::vector<molsymm::Vec3> twisted_prism(int n, double r, double z, double twist) {
  auto v = ring_verts(n, r, z, 0.5 * twist);
  auto bot = ring_verts(n, r, -z, -0.5 * twist);
  v.insert(v.end(), bot.begin(), bot.end());
  return v;
}

molsymm::Molecule rotate_and_shuffle(const molsymm::Molecule& mol, std::mt19937& rng) {
  std::normal_distribution<double> nd(0.0, 1.0);
  molsymm::Vec3 axis(nd(rng), nd(rng), nd(rng));
  if (axis.norm() < 1e-6) {
    axis = molsymm::Vec3::UnitZ();
  }
  const molsymm::Mat3 R =
      Eigen::AngleAxisd(std::abs(nd(rng)) + 0.35, axis.normalized()).toRotationMatrix();
  const molsymm::Vec3 shift(nd(rng), nd(rng), nd(rng));
  std::vector<int> perm(mol.atoms.size());
  std::iota(perm.begin(), perm.end(), 0);
  std::shuffle(perm.begin(), perm.end(), rng);
  molsymm::Molecule out;
  out.atoms.reserve(mol.atoms.size());
  for (int idx : perm) {
    molsymm::Atom a = mol.atoms[static_cast<std::size_t>(idx)];
    a.position = R * a.position + shift;
    out.atoms.push_back(a);
  }
  return out;
}

void test_literature_shape_and_symmetry_measures() {
  // Literature CShM/CSM benchmarks (Zabrodsky et al. JACS 1992/1993; Pinsky & Avnir Inorg. Chem.
  // 1998; Alvarez et al. NJC 2002, Chem. Eur. J. 2004/2005, JACS 2004, CCR 2005; SHAPE/COSYMLIB).
  // For single-DOF orbits (TP-3/D3h, T-4/Td, SP-4/D4h, PP-5/D5h, OC-6/Oh, HP-6/D6h, CU-8/Oh,
  // OP-8/D8h, IC-12/Ih, COC-12/Oh), CSM S(G) is mathematically identical to CShM S(P).
  const double pi = molsymm::test::kPi;
  const double s2 = std::sqrt(2.0);
  const double s3 = std::sqrt(3.0);
  const double s5 = std::sqrt(5.0);
  const double r_o = std::sqrt(2.0 / 3.0);
  const double z_o = std::sqrt(1.0 / 3.0);
  std::mt19937 rng(202604); // NOLINT(cert-msc32-c,cert-msc51-cpp) — reproducible test

  auto check = [&](const char* label,
                   const molsymm::Molecule& mol,
                   const char* pg,
                   double expected,
                   double tol = 1e-4) {
    const molsymm::Molecule m = rotate_and_shuffle(mol, rng);
    const auto res = molsymm::csm(m, pg);
    expect(std::abs(res.value - expected) < tol,
           std::string(label) + " S(" + pg + "): expect " + std::to_string(expected) + " got " +
               std::to_string(res.value));
    verify_csm_projection(m, pg, res);
  };

  // Canonical polyhedra (CN = 3, 4, 5, 6, 8, 12).
  const std::vector<molsymm::Vec3> ts3{{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}};
  const std::vector<molsymm::Vec3> t4{{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};
  const std::vector<molsymm::Vec3> sp4 = ring_verts(4);
  const std::vector<molsymm::Vec3> ss4{{0, 0, 1}, {0, 0, -1}, {1, 0, 0}, {0, 1, 0}};
  auto vtbpy4 = ring_verts(3);
  vtbpy4.emplace_back(0, 0, 1);
  auto voc5 = ring_verts(4);
  voc5.emplace_back(0, 0, 1);
  auto tbpy5 = ring_verts(3);
  tbpy5.emplace_back(0, 0, 1);
  tbpy5.emplace_back(0, 0, -1);
  const std::vector<molsymm::Vec3> oc6{
      {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
  const auto tpr6 = twisted_prism(3, 1.0, 0.5 * s3, 0.0);
  const auto hp6 = ring_verts(6);
  auto ppy6 = ring_verts(5);
  ppy6.emplace_back(0, 0, 1);
  const auto cu8 = twisted_prism(4, r_o, z_o, 0.0);
  const double z_sa = std::pow(2.0, -0.75);
  const auto sapr8 = twisted_prism(4, 1.0, z_sa, 0.25 * pi);
  auto hbpy8 = ring_verts(6);
  hbpy8.emplace_back(0, 0, 1);
  hbpy8.emplace_back(0, 0, -1);
  const auto op8 = ring_verts(8);
  const double phi = 0.5 * (1.0 + s5);
  std::vector<molsymm::Vec3> ic12;
  std::vector<molsymm::Vec3> coc12;
  for (double a : {-1.0, 1.0}) {
    for (double b : {-1.0, 1.0}) {
      ic12.emplace_back(0, a, b * phi);
      ic12.emplace_back(a, b * phi, 0);
      ic12.emplace_back(b * phi, 0, a);
      coc12.emplace_back(a, b, 0);
      coc12.emplace_back(a, 0, b);
      coc12.emplace_back(0, a, b);
    }
  }
  auto acoc12 = ring_verts(6);
  auto caps = twisted_prism(3, 1.0 / s3, r_o, 0.0);
  for (const auto& p : caps) {
    acoc12.emplace_back(p.x() * std::cos(pi / 6.0) - p.y() * std::sin(pi / 6.0),
                        p.x() * std::sin(pi / 6.0) + p.y() * std::cos(pi / 6.0),
                        p.z());
  }

  const double r_sa_u = 1.0 / std::sqrt(1.0 + std::pow(2.0, -1.5));
  const double ov_sapr_cu = r_sa_u * (r_o * std::cos(pi / 8.0) + z_sa * z_o);
  const double ex_ic_coc = 10.0 * (5.0 - 2.0 * s5); // 5.278640

  // CN = 3, 4, 5, 6, 8, 12 reference values (bare Ln and centered MLn where distinct).
  check("TS-3 (L3)", make_polyhedron(ts3), "D3h", 25.0 * (2.0 - s3));
  check("TS-3 (ML3)", make_polyhedron(ts3, true), "D3h", 100.0 * (17.0 - 8.0 * s3) / 33.0);
  check("T-4 (ML4)", make_polyhedron(t4, true), "D4h", 100.0 / 3.0);
  check("SP-4 (ML4)", make_polyhedron(sp4, true), "Td", 100.0 / 3.0);
  check("SS-4 (L4)", make_polyhedron(ss4), "Td", 100.0 * (10.0 - 6.0 * s2) / 21.0);
  check("SS-4 (L4)", make_polyhedron(ss4), "D4h", 100.0 * (4.0 - 2.0 * s2) / 7.0);
  check("SS-4 (ML4)", make_polyhedron(ss4, true), "Td", 100.0 * (53.0 - 30.0 * s2) / 108.0);
  check("SS-4 (ML4)", make_polyhedron(ss4, true), "D4h", 100.0 * (21.0 - 10.0 * s2) / 36.0);
  check("vTBPY-4 (L4)", make_polyhedron(vtbpy4), "Td", 100.0 * (6.0 - 4.0 * s2) / 15.0);
  check("vTBPY-4 (ML4)", make_polyhedron(vtbpy4, true), "Td", 100.0 * (31.0 - 20.0 * s2) / 76.0);
  check("PP-5", make_polyhedron(ring_verts(5)), "Ci", 10.0 * (5.0 - s5));
  check("vOC-5", make_polyhedron(voc5), "D5h", 31.754778, 1e-3);
  check("TBPY-5", make_polyhedron(tbpy5), "D5h", 37.069161, 1e-3);
  // CSM S(OC-6, D3h) = 16.667 (free z/r) vs CShM S(TPR-6, OC-6) = S(TPR-6, Oh) = 16.737.
  check("OC-6", make_polyhedron(oc6), "D3h", 100.0 / 6.0);
  check("OC-6", make_polyhedron(oc6), "D6h", 100.0 / 3.0);
  check("TPR-6 (L6)", make_polyhedron(tpr6), "Oh", 100.0 * (4.0 - 2.0 * s2) / 7.0);
  check("TPR-6 (ML6)", make_polyhedron(tpr6, true), "Oh", 100.0 * (4.0 - 2.0 * s2) / 7.0);
  check("TPR-6 (L6)", make_polyhedron(tpr6), "D6h", 33.675223, 1e-3);
  check("HP-6", make_polyhedron(hp6), "Oh", 100.0 / 3.0);
  check("PPY-6 (L6)", make_polyhedron(ppy6), "Oh", 30.153065, 1e-3);
  check("PPY-6 (ML6)", make_polyhedron(ppy6, true), "Oh", 30.436996, 1e-3);
  check("CU-8", make_polyhedron(cu8), "D4d", (200.0 / 3.0) * std::pow(std::sin(pi / 8.0), 2));
  check("SAPR-8", make_polyhedron(sapr8), "Oh", 100.0 * (1.0 - ov_sapr_cu * ov_sapr_cu));
  check("HBPY-8", make_polyhedron(hbpy8), "Oh", 100.0 * (7.0 - 4.0 * s2) / 16.0);
  check("OP-8", make_polyhedron(op8), "Oh", 38.311459, 1e-3);
  check("CU-8", make_polyhedron(cu8), "D8h", 38.311459, 1e-3);
  check("SAPR-8", make_polyhedron(sapr8), "D8h", 26.120387, 1e-3);
  check("COC-12", make_polyhedron(coc12), "Ih", ex_ic_coc);
  check("IC-12", make_polyhedron(ic12), "Oh", ex_ic_coc);
  check("ACOC-12", make_polyhedron(acoc12), "Ih", 6.432045, 1e-3);
  check("ACOC-12", make_polyhedron(acoc12), "Oh", 7.362031, 1e-3);

  // Analytical distortion pathways: D2d spread (T-4 <-> SP-4), Bailar twist (D3h <-> Oh),
  // Jahn-Teller D4h axial stretch (OC-6), and D4 twist (CU-8 <-> D4d).
  const double th_td = std::acos(z_o);
  for (double th : {th_td, 0.5 * (th_td + 0.5 * pi), 4.0 * pi / 9.0}) {
    const double st = std::sin(th);
    const double ct = std::cos(th);
    const auto m = make_polyhedron({{st, 0, ct}, {-st, 0, ct}, {0, st, -ct}, {0, -st, -ct}});
    check("D2d spread", m, "Td", 100.0 * std::pow(std::sin(th - th_td), 2));
    check("D2d spread", m, "D4h", 100.0 * ct * ct);
  }
  for (double deg : {0.0, 30.0, 60.0}) {
    const double ph = deg * pi / 180.0;
    const auto m = make_polyhedron(twisted_prism(3, r_o, z_o, ph));
    const double cos_oh = (2.0 / 3.0) * std::cos(0.5 * ((pi / 3.0) - ph)) + (1.0 / 3.0);
    check("Bailar twist", m, "D3h", (200.0 / 3.0) * std::pow(std::sin(0.5 * ph), 2));
    check("Bailar twist", m, "Oh", 100.0 * (1.0 - cos_oh * cos_oh));
  }
  for (double c : {0.5, 1.5, 2.0}) {
    const auto m =
        make_polyhedron({{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, c}, {0, 0, -c}});
    check("Jahn-Teller", m, "Oh", 200.0 * (c - 1.0) * (c - 1.0) / (3.0 * (2.0 + c * c)));
  }
  for (double deg : {15.0, 22.5, 45.0}) {
    const double ph = deg * pi / 180.0;
    const auto m = make_polyhedron(twisted_prism(4, r_o, z_o, ph));
    const double cos_cu = (2.0 / 3.0) * std::cos(0.5 * ph) + (1.0 / 3.0);
    check("D4 twist", m, "Oh", 100.0 * (1.0 - cos_cu * cos_cu));
    check("D4 twist", m, "D4d", (200.0 / 3.0) * std::pow(std::sin(0.5 * (0.25 * pi - ph)), 2));
  }

  // Heteronuclear molecular CSM: staggered ethane (D3d) -> eclipsed (D3h).
  {
    const double z_c = 0.77;
    const double r_h = 1.02;
    const double z_h = 1.15;
    molsymm::Molecule eth;
    eth.atoms.push_back({6, {0, 0, z_c}, 0.0});
    eth.atoms.push_back({6, {0, 0, -z_c}, 0.0});
    for (const auto& p : twisted_prism(3, r_h, z_h, pi / 3.0)) {
      eth.atoms.push_back({1, p, 0.0});
    }
    check("ethane D3d",
          eth,
          "D3h",
          100.0 * (1.5 * r_h * r_h) / (2.0 * z_c * z_c + 6.0 * (r_h * r_h + z_h * z_h)));
  }
}

} // namespace

void test_csm() {
  test_exact_zero_all_families();
  test_analytical_and_invariance();
  test_literature_shape_and_symmetry_measures();
  test_large_bucket_and_errors();
  if (g_failed) {
    throw std::runtime_error(std::to_string(g_failed) + " csm failures (" +
                             std::to_string(g_passed) + " checks passed)");
  }
  std::cout << "csm checks passed (" << g_passed << ")\n";
}
