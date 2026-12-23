#include "molsymm/displacement.hpp"

#include "internal.hpp"
#include "molsymm/error.hpp"

#include <algorithm>
#include <cmath>

namespace molsymm {
namespace {

bool dirs_same_orbit(const Vec3& a, const Vec3& b, double tol) {
  return (a - b).norm() <= tol || (a + b).norm() <= tol;
}

std::vector<const Operation*> stabilizer(const Analysis& analysis, int atom) {
  std::vector<const Operation*> stab;
  for (const Operation& op : analysis.operations) {
    if (static_cast<int>(op.image.size()) != analysis.molecule.size()) {
      continue;
    }
    if (op.image[static_cast<std::size_t>(atom)] == atom) {
      stab.push_back(&op);
    }
  }
  return stab;
}

/// One representative direction per site-symmetry invariant subspace of R^3.
std::vector<Vec3> site_unique_directions(const Analysis& analysis, int atom) {
  const Vec3 pos = analysis.molecule.atoms[static_cast<std::size_t>(atom)].position;
  auto stab = stabilizer(analysis, atom);
  const double sub_tol = std::clamp(analysis.matrix_tol, 1e-4, 5e-2);

  auto op_rank = [](OperationKind kind) {
    if (kind == OperationKind::ProperRotation) {
      return 2;
    }
    if (kind == OperationKind::Reflection) {
      return 1;
    }
    return 0;
  };
  std::vector<const Operation*> sorted_stab = stab;
  std::sort(
      sorted_stab.begin(), sorted_stab.end(), [&](const Operation* lhs, const Operation* rhs) {
        const int lp = op_rank(lhs->kind);
        const int rp = op_rank(rhs->kind);
        return (lp != rp) ? (lp > rp) : (lhs->order > rhs->order);
      });

  std::vector<Vec3> candidates;
  if (pos.norm() > 1e-8) {
    candidates.emplace_back(pos.normalized());
  }
  for (const Operation* op : sorted_stab) {
    if (op->axis.norm() > 1e-8) {
      candidates.emplace_back(op->axis.normalized());
    }
  }
  candidates.emplace_back(Vec3::UnitZ());
  candidates.emplace_back(Vec3::UnitX());
  candidates.emplace_back(Vec3::UnitY());

  auto residual = [](Vec3 v, const std::vector<Vec3>& basis) {
    for (const Vec3& b : basis) {
      v -= b.dot(v) * b;
    }
    return v;
  };
  auto append_ortho = [&](std::vector<Vec3>& basis, const Vec3& v) {
    const Vec3 r = residual(v, basis);
    if (r.norm() > sub_tol) {
      basis.push_back(r.normalized());
    }
  };

  std::vector<Vec3> used_basis;
  std::vector<Vec3> unique;
  // Claim 1-D stabilizer-invariant subspaces before 2-D/3-D irreps so an oblique candidate
  // never merges two 1-D irreps.
  for (int pass = 0; pass < 2 && used_basis.size() < 3; ++pass) {
    const bool only_1d = (pass == 0);
    for (const Vec3& raw_cand : candidates) {
      Vec3 cand = residual(raw_cand, used_basis);
      if (cand.norm() <= sub_tol) {
        continue;
      }
      cand.normalize();

      std::vector<Vec3> subspace;
      for (const Operation* op : stab) {
        Vec3 v = residual(op->matrix * cand, used_basis);
        if (v.norm() <= sub_tol) {
          continue;
        }
        v.normalize();
        append_ortho(subspace, v);
      }
      if (subspace.empty()) {
        subspace.push_back(cand);
      }
      if (only_1d && subspace.size() != 1) {
        continue;
      }

      Vec3 rep = subspace.front();
      detail::canonicalize_direction(rep);
      unique.push_back(rep);
      for (const Vec3& b : subspace) {
        append_ortho(used_basis, b);
      }
      if (used_basis.size() >= 3) {
        break;
      }
    }
  }
  return unique;
}

Eigen::VectorXd rotate_vec3n(const Eigen::VectorXd& v, const Mat3& R) {
  const Eigen::Index n = v.size() / 3;
  Eigen::VectorXd out(v.size());
  Eigen::Map<const Eigen::Matrix<double, 3, Eigen::Dynamic>> in_map(v.data(), 3, n);
  Eigen::Map<Eigen::Matrix<double, 3, Eigen::Dynamic>> out_map(out.data(), 3, n);
  out_map.noalias() = R * in_map;
  return out;
}

Eigen::MatrixXd rotate_mat3n(const Eigen::MatrixXd& H, const Mat3& R) {
  const Eigen::Index n = H.rows() / 3;
  const Mat3 Rt = R.transpose();
  Eigen::MatrixXd out(H.rows(), H.cols());
  Eigen::Matrix<double, 3, Eigen::Dynamic> strip(3, H.cols());
  for (Eigen::Index i = 0; i < n; ++i) {
    strip.noalias() = R * H.middleRows<3>(3 * i);
    for (Eigen::Index j = 0; j < n; ++j) {
      out.block<3, 3>(3 * i, 3 * j).noalias() = strip.middleCols<3>(3 * j) * Rt;
    }
  }
  return out;
}

std::string preserved_subgroup_of(const Analysis& analysis, int atom, const Vec3& dir) {
  if (analysis.point_group == "C1" || dir.squaredNorm() < 1e-24) {
    return analysis.point_group;
  }
  const Vec3 u = dir.normalized();
  bool has_sigma = false;
  int max_cn = 1;
  for (const Operation& op : analysis.operations) {
    if (op.kind == OperationKind::Identity) {
      continue;
    }
    if (static_cast<int>(op.image.size()) != analysis.molecule.size()) {
      continue;
    }
    if (op.image[static_cast<std::size_t>(atom)] != atom) {
      continue;
    }
    const Vec3 Rd = op.matrix * u;
    if ((Rd - u).norm() > 1e-6) {
      continue;
    }
    if (op.kind == OperationKind::Reflection) {
      has_sigma = true;
    } else if (op.kind == OperationKind::ProperRotation) {
      max_cn = std::max(max_cn, detail::effective_rotation_order(op));
    }
  }
  if (has_sigma && max_cn >= 2) {
    return "C" + std::to_string(max_cn) + "v";
  }
  if (has_sigma) {
    return "Cs";
  }
  if (max_cn >= 2) {
    return "C" + std::to_string(max_cn);
  }
  return "C1";
}

std::vector<std::string> project_irreps(const Analysis& analysis, int atom, const Vec3& dir) {
  std::vector<std::string> out;
  const CharacterTable& ct = analysis.character_table;
  if (ct.irrep_names.empty() || analysis.operations.empty()) {
    throw Error("character table missing for irrep projection");
  }
  const int g = static_cast<int>(analysis.operations.size());
  for (std::size_t ir = 0; ir < ct.irrep_names.size(); ++ir) {
    double proj = 0.0;
    for (const Operation& op : analysis.operations) {
      if (op.class_index < 0 || op.class_index >= static_cast<int>(ct.characters[ir].size())) {
        continue;
      }
      if (static_cast<int>(op.image.size()) != analysis.molecule.size()) {
        continue;
      }
      if (op.image[static_cast<std::size_t>(atom)] != atom) {
        continue;
      }
      const double chi_disp = dir.dot(op.matrix * dir);
      proj += ct.characters[ir][static_cast<std::size_t>(op.class_index)] * chi_disp;
    }
    proj *= static_cast<double>(ct.irrep_dims[ir]) / static_cast<double>(std::max(g, 1));
    if (std::abs(proj) > 1e-6) {
      out.push_back(ct.irrep_names[ir]);
    }
  }
  return out;
}

Molecule to_original_frame(const Analysis& analysis, const Molecule& frame_mol) {
  Molecule out = analysis.original;
  for (int i = 0; i < out.size(); ++i) {
    out.atoms[static_cast<std::size_t>(i)].position =
        analysis.frame_to_input(frame_mol.atoms[static_cast<std::size_t>(i)].position);
  }
  return out;
}

} // namespace

DisplacementSet unique_displacements(const Analysis& analysis, double step) {
  if (!std::isfinite(step) || step <= 0.0) {
    throw Error("displacement step must be finite and positive");
  }
  DisplacementSet set;
  set.step = step;
  set.analysis = analysis;

  if (analysis.point_group == "Kh" || analysis.molecule.size() == 0) {
    return set;
  }

  const int n = analysis.molecule.size();
  auto fill_images = [&](UniqueDisplacement& ud, int atom) {
    for (std::size_t oi = 0; oi < analysis.operations.size(); ++oi) {
      const Operation& op = analysis.operations[oi];
      if (static_cast<int>(op.image.size()) != n) {
        continue;
      }
      DisplacementImage im;
      im.operation_index = static_cast<int>(oi);
      im.target_atom = op.image[static_cast<std::size_t>(atom)];
      im.rotation = op.matrix;
      ud.images.push_back(im);
    }
  };

  if (analysis.point_group == "Cinfv" || analysis.point_group == "Dinfh") {
    std::vector<char> seen(static_cast<std::size_t>(n), 0);
    for (int i = 0; i < n; ++i) {
      if (seen[static_cast<std::size_t>(i)]) {
        continue;
      }
      seen[static_cast<std::size_t>(i)] = 1;
      int partner = i;
      if (analysis.point_group == "Dinfh") {
        const int inv_p = detail::dinfh_inversion_partner(analysis, i);
        if (inv_p >= 0 && inv_p < n) {
          partner = inv_p;
          seen[static_cast<std::size_t>(partner)] = 1;
        }
      }
      const Vec3 pi = analysis.molecule.atoms[static_cast<std::size_t>(i)].position;
      const bool on_center = (partner == i) && pi.norm() < 1e-3;
      for (const Vec3& dir : {Vec3(Vec3::UnitZ()), Vec3(Vec3::UnitX())}) {
        UniqueDisplacement ud;
        ud.atom = i;
        ud.direction = dir;
        ud.preserved_subgroup = (dir.z() > 0.5) ? "Cinfv" : "Cs";
        if (analysis.point_group == "Dinfh") {
          if (dir.z() > 0.5) {
            ud.irreps = on_center ? std::vector<std::string>{"Σu+"}
                                  : std::vector<std::string>{"Σg+", "Σu+"};
          } else {
            ud.irreps =
                on_center ? std::vector<std::string>{"Πu"} : std::vector<std::string>{"Πg", "Πu"};
          }
        } else {
          ud.irreps = {(dir.z() > 0.5) ? "Σ+" : "Π"};
        }
        fill_images(ud, i);
        set.displacements.push_back(std::move(ud));
      }
    }
  } else if (analysis.point_group == "C1") {
    for (int i = 0; i < n; ++i) {
      for (int c = 0; c < 3; ++c) {
        UniqueDisplacement ud;
        ud.atom = i;
        ud.direction = Vec3::Zero();
        ud.direction(c) = 1.0;
        ud.preserved_subgroup = "C1";
        ud.irreps = {"A"};
        DisplacementImage im;
        im.operation_index = 0;
        im.target_atom = i;
        im.rotation = Mat3::Identity();
        ud.images.push_back(im);
        set.displacements.push_back(ud);
      }
    }
  } else {
    for (const EquivalenceSet& es : analysis.equivalence_sets) {
      const int a = *std::min_element(es.atoms.begin(), es.atoms.end());
      for (const Vec3& dir : site_unique_directions(analysis, a)) {
        UniqueDisplacement ud;
        ud.atom = a;
        ud.direction = dir;
        ud.irreps = project_irreps(analysis, a, dir);
        ud.preserved_subgroup = preserved_subgroup_of(analysis, a, dir);
        fill_images(ud, a);
        set.displacements.push_back(ud);
      }
    }
  }

  // ± geometries: displace ONLY the representative atom (unique Cartesian),
  // returned in the original input frame.
  for (const UniqueDisplacement& ud : set.displacements) {
    auto displaced = [&](double signed_step) {
      Molecule m = analysis.molecule;
      m.atoms[static_cast<std::size_t>(ud.atom)].position += signed_step * ud.direction;
      return to_original_frame(analysis, m);
    };
    set.plus.push_back(displaced(step));
    set.minus.push_back(displaced(-step));
  }

  return set;
}

Eigen::VectorXd DisplacementSet::gradient_from_energies(std::span<const double> e_plus,
                                                        std::span<const double> e_minus) const {
  const int n = analysis.original.size();
  if (static_cast<int>(e_plus.size()) != static_cast<int>(displacements.size()) ||
      static_cast<int>(e_minus.size()) != static_cast<int>(displacements.size())) {
    throw Error("energy array size mismatch");
  }

  // Build gradient in analysis frame, averaging over stabilizer images per target atom
  // so non-totally-symmetric displacements cancel anharmonic finite-difference bias.
  Eigen::VectorXd g_frame = Eigen::VectorXd::Zero(3 * n);
  std::vector<Vec3> contrib(static_cast<std::size_t>(n));
  std::vector<int> counts(static_cast<std::size_t>(n));
  for (std::size_t u = 0; u < displacements.size(); ++u) {
    const double dE = (e_plus[u] - e_minus[u]) / (2.0 * step);
    const UniqueDisplacement& ud = displacements[u];
    std::fill(contrib.begin(), contrib.end(), Vec3::Zero());
    std::fill(counts.begin(), counts.end(), 0);
    for (const DisplacementImage& im : ud.images) {
      const auto tgt = static_cast<std::size_t>(im.target_atom);
      contrib[tgt] += im.rotation * ud.direction;
      ++counts[tgt];
    }
    for (int i = 0; i < n; ++i) {
      const int cnt = counts[static_cast<std::size_t>(i)];
      if (cnt > 0) {
        g_frame.segment<3>(3 * i) +=
            (dE / static_cast<double>(cnt)) * contrib[static_cast<std::size_t>(i)];
      }
    }
  }

  return rotate_vec3n(g_frame, analysis.orientation.transpose());
}

Eigen::MatrixXd
DisplacementSet::hessian_from_gradients(std::span<const Eigen::VectorXd> g_plus,
                                        std::span<const Eigen::VectorXd> g_minus) const {
  const int n = analysis.original.size();
  const int n3 = 3 * n;
  if (static_cast<int>(g_plus.size()) != static_cast<int>(displacements.size()) ||
      static_cast<int>(g_minus.size()) != static_cast<int>(displacements.size())) {
    throw Error("gradient array size mismatch");
  }

  const Mat3 R = analysis.orientation;
  const Mat3 Rinv = R.transpose();

  std::vector<Operation> linear_ops;
  const std::vector<Operation>* expand_ops = &analysis.operations;
  if (analysis.point_group == "Cinfv" || analysis.point_group == "Dinfh") {
    linear_ops = analysis.operations;
    Operation c4z;
    c4z.kind = OperationKind::ProperRotation;
    c4z.order = 4;
    c4z.power = 1;
    c4z.axis = Vec3::UnitZ();
    c4z.matrix = detail::rotation_matrix(Vec3::UnitZ(), 0.5 * detail::kPi);
    c4z.image.resize(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
      c4z.image[static_cast<std::size_t>(i)] = i;
    }
    linear_ops.push_back(c4z);
    if (analysis.point_group == "Dinfh") {
      Operation s4i;
      s4i.kind = OperationKind::ImproperRotation;
      s4i.order = 4;
      s4i.power = 1;
      s4i.axis = Vec3::UnitZ();
      s4i.matrix = -c4z.matrix;
      s4i.image.resize(static_cast<std::size_t>(n));
      bool valid_inv = true;
      for (int i = 0; i < n; ++i) {
        const int p = detail::dinfh_inversion_partner(analysis, i);
        if (p < 0 || p >= n) {
          valid_inv = false;
          break;
        }
        s4i.image[static_cast<std::size_t>(i)] = p;
      }
      if (valid_inv) {
        linear_ops.push_back(std::move(s4i));
      }
    }
    expand_ops = &linear_ops;
  }

  // Each column of the displacement basis E is supported on a single atom's 3 rows, so
  // H E = C decouples into N independent 3x3 normal-equation solves in O(N^2) total time.
  std::vector<std::vector<Vec3>> atom_dirs(static_cast<std::size_t>(n));
  std::vector<Mat3> gram(static_cast<std::size_t>(n), Mat3::Zero());
  Eigen::MatrixXd rhs = Eigen::MatrixXd::Zero(n3, n3);
  Eigen::VectorXd c_img(n3);

  for (std::size_t u = 0; u < displacements.size(); ++u) {
    if (g_plus[u].size() != n3 || g_minus[u].size() != n3) {
      throw Error("gradient vector length mismatch");
    }
    const Eigen::VectorXd col = rotate_vec3n((g_plus[u] - g_minus[u]) / (2.0 * step), R);

    const int src_atom = displacements[u].atom;
    const Vec3& src_dir = displacements[u].direction;

    for (const Operation& op : *expand_ops) {
      if (static_cast<int>(op.image.size()) != n) {
        continue;
      }
      const int target = op.image[static_cast<std::size_t>(src_atom)];
      Vec3 d_rot = op.matrix * src_dir;
      const double nrm = d_rot.norm();
      if (nrm < 1e-12) {
        continue;
      }
      d_rot /= nrm;
      auto& seen_dirs = atom_dirs[static_cast<std::size_t>(target)];
      const bool already_seen = std::any_of(seen_dirs.begin(), seen_dirs.end(), [&](const Vec3& s) {
        return dirs_same_orbit(d_rot, s, 1e-6);
      });
      if (already_seen) {
        continue;
      }
      seen_dirs.push_back(d_rot);

      for (int i = 0; i < n; ++i) {
        const int j = op.image[static_cast<std::size_t>(i)];
        c_img.segment<3>(3 * j) = (op.matrix * col.segment<3>(3 * i)) / nrm;
      }
      gram[static_cast<std::size_t>(target)].noalias() += d_rot * d_rot.transpose();
      rhs.middleCols<3>(3 * target).noalias() += c_img * d_rot.transpose();
    }
  }

  Eigen::MatrixXd H_f = Eigen::MatrixXd::Zero(n3, n3);
  for (int target = 0; target < n; ++target) {
    const Mat3& G = gram[static_cast<std::size_t>(target)];
    if (G.squaredNorm() < 1e-24) {
      continue;
    }
    Eigen::SelfAdjointEigenSolver<Mat3> es(G);
    const Vec3& ev = es.eigenvalues();
    const double cutoff = 1e-12 * std::max(ev.maxCoeff(), 1.0);
    Vec3 inv_ev = Vec3::Zero();
    for (int k = 0; k < 3; ++k) {
      if (ev(k) > cutoff) {
        inv_ev(k) = 1.0 / ev(k);
      }
    }
    const Mat3 G_pinv = es.eigenvectors() * inv_ev.asDiagonal() * es.eigenvectors().transpose();
    H_f.middleCols<3>(3 * target).noalias() = rhs.middleCols<3>(3 * target) * G_pinv;
  }
  H_f = 0.5 * (H_f + H_f.transpose());

  return rotate_mat3n(H_f, Rinv);
}

namespace {

void project_linear_hessian_block(Eigen::Matrix3d& block) {
  Eigen::Matrix3d out = Eigen::Matrix3d::Zero();
  out(0, 0) = out(1, 1) = 0.5 * (block(0, 0) + block(1, 1));
  out(2, 2) = block(2, 2);
  block = out;
}

} // namespace

Eigen::VectorXd symmetrize_gradient(const Analysis& analysis, const Eigen::VectorXd& gradient) {
  const int n = analysis.original.size();
  if (gradient.size() != 3 * n) {
    throw Error("gradient size mismatch");
  }

  const Eigen::VectorXd g_f = rotate_vec3n(gradient, analysis.orientation);

  Eigen::VectorXd avg = Eigen::VectorXd::Zero(3 * n);
  if (analysis.point_group != "Kh") {
    if (analysis.point_group == "Cinfv" || analysis.point_group == "Dinfh") {
      for (int i = 0; i < n; ++i) {
        avg(3 * i + 2) = g_f(3 * i + 2);
      }
      if (analysis.point_group == "Dinfh") {
        std::vector<char> done(static_cast<std::size_t>(n), 0);
        for (int i = 0; i < n; ++i) {
          if (done[static_cast<std::size_t>(i)]) {
            continue;
          }
          const int j = detail::dinfh_inversion_partner(analysis, i);
          if (j < 0 || j >= n) {
            continue;
          }
          const double fz = 0.5 * (avg(3 * i + 2) - avg(3 * j + 2));
          avg(3 * i + 2) = fz;
          avg(3 * j + 2) = -fz;
          done[static_cast<std::size_t>(i)] = 1;
          done[static_cast<std::size_t>(j)] = 1;
        }
      }
    } else if (!analysis.operations.empty()) {
      int nop = 0;
      for (const Operation& op : analysis.operations) {
        if (static_cast<int>(op.image.size()) != n) {
          continue;
        }
        ++nop;
        for (int i = 0; i < n; ++i) {
          const int j = op.image[static_cast<std::size_t>(i)];
          avg.segment<3>(3 * j) += op.matrix * g_f.segment<3>(3 * i);
        }
      }
      if (nop > 0) {
        avg /= static_cast<double>(nop);
      }
    } else {
      avg = g_f;
    }
  }

  return rotate_vec3n(avg, analysis.orientation.transpose());
}

Eigen::MatrixXd symmetrize_hessian(const Analysis& analysis, const Eigen::MatrixXd& hessian) {
  const int n = analysis.original.size();
  const int n3 = 3 * n;
  if (hessian.rows() != n3 || hessian.cols() != n3) {
    throw Error("hessian size mismatch");
  }

  const Eigen::MatrixXd H_f = rotate_mat3n(hessian, analysis.orientation);

  Eigen::MatrixXd avg = Eigen::MatrixXd::Zero(n3, n3);
  if (analysis.point_group == "Kh") {
    const double iso = H_f.trace() / 3.0;
    avg = iso * Eigen::MatrixXd::Identity(n3, n3);
  } else if (analysis.point_group == "Cinfv" || analysis.point_group == "Dinfh") {
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        Eigen::Matrix3d block = H_f.block<3, 3>(3 * i, 3 * j);
        project_linear_hessian_block(block);
        avg.block<3, 3>(3 * i, 3 * j) = block;
      }
    }
    if (analysis.point_group == "Dinfh") {
      Eigen::MatrixXd paired = avg;
      for (int i = 0; i < n; ++i) {
        const int ii = detail::dinfh_inversion_partner(analysis, i);
        if (ii < 0 || ii >= n) {
          continue;
        }
        for (int j = 0; j < n; ++j) {
          const int jj = detail::dinfh_inversion_partner(analysis, j);
          if (jj < 0 || jj >= n) {
            continue;
          }
          paired.block<3, 3>(3 * i, 3 * j) =
              0.5 * (avg.block<3, 3>(3 * i, 3 * j) + avg.block<3, 3>(3 * ii, 3 * jj));
        }
      }
      avg = paired;
    }
  } else if (!analysis.operations.empty()) {
    std::vector<const Operation*> valid_ops;
    valid_ops.reserve(analysis.operations.size());
    for (const Operation& op : analysis.operations) {
      if (static_cast<int>(op.image.size()) == n) {
        valid_ops.push_back(&op);
      }
    }
    if (!valid_ops.empty()) {
      // Average only orbit-representative rows, then expand to remaining rows via
      // H_avg[h(r), h(j)] = R_h H_avg[r, j] R_h^T in O(N^2) total work.
      std::vector<int> rep_of(static_cast<std::size_t>(n), -1);
      std::vector<const Operation*> op_from_rep(static_cast<std::size_t>(n), nullptr);
      std::vector<int> reps;
      for (int i = 0; i < n; ++i) {
        if (rep_of[static_cast<std::size_t>(i)] >= 0) {
          continue;
        }
        reps.push_back(i);
        rep_of[static_cast<std::size_t>(i)] = i;
        for (const Operation* op : valid_ops) {
          const int v = op->image[static_cast<std::size_t>(i)];
          if (v >= 0 && v < n && rep_of[static_cast<std::size_t>(v)] < 0) {
            rep_of[static_cast<std::size_t>(v)] = i;
            op_from_rep[static_cast<std::size_t>(v)] = op;
          }
        }
      }

      Eigen::Matrix<double, 3, Eigen::Dynamic> strip(3, n3);
      std::vector<int> inv_img(static_cast<std::size_t>(n), -1);
      for (const Operation* op : valid_ops) {
        std::fill(inv_img.begin(), inv_img.end(), -1);
        for (int k = 0; k < n; ++k) {
          const int img = op->image[static_cast<std::size_t>(k)];
          if (img >= 0 && img < n) {
            inv_img[static_cast<std::size_t>(img)] = k;
          }
        }
        const Mat3 Rt = op->matrix.transpose();
        for (int r : reps) {
          const int src = inv_img[static_cast<std::size_t>(r)];
          if (src < 0) {
            continue;
          }
          strip.noalias() = op->matrix * H_f.middleRows<3>(3 * src);
          for (int j = 0; j < n; ++j) {
            const int jj = op->image[static_cast<std::size_t>(j)];
            avg.block<3, 3>(3 * r, 3 * jj).noalias() += strip.middleCols<3>(3 * j) * Rt;
          }
        }
      }

      const double inv_nop = 1.0 / static_cast<double>(valid_ops.size());
      for (int r : reps) {
        avg.middleRows<3>(3 * r) *= inv_nop;
      }
      for (int v = 0; v < n; ++v) {
        const Operation* op = op_from_rep[static_cast<std::size_t>(v)];
        if (op == nullptr) {
          continue;
        }
        const int r = rep_of[static_cast<std::size_t>(v)];
        const Mat3 Rt = op->matrix.transpose();
        strip.noalias() = op->matrix * avg.middleRows<3>(3 * r);
        for (int j = 0; j < n; ++j) {
          const int jj = op->image[static_cast<std::size_t>(j)];
          avg.block<3, 3>(3 * v, 3 * jj).noalias() = strip.middleCols<3>(3 * j) * Rt;
        }
      }
    }
  } else {
    avg = H_f;
  }

  return rotate_mat3n(avg, analysis.orientation.transpose());
}

Symmetrized symmetrize(const Molecule& mol,
                       std::string_view point_group,
                       const Eigen::VectorXd* forces,
                       const Eigen::MatrixXd* hessian,
                       const Tolerances& tol) {
  if (mol.size() == 0) {
    throw Error("molecule has no atoms");
  }
  Analysis a = analyze(mol, tol);
  if (point_group != a.point_group) {
    a.select_subgroup(std::string(point_group));
  }

  const int n = a.original.size();
  Symmetrized out;
  out.rmsd = a.symmetrize();
  out.positions.resize(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    out.positions[static_cast<std::size_t>(i)] =
        a.frame_to_input(a.molecule.atoms[static_cast<std::size_t>(i)].position);
  }
  if (forces != nullptr) {
    out.forces = symmetrize_gradient(a, *forces);
  }
  if (hessian != nullptr) {
    out.hessian = symmetrize_hessian(a, *hessian);
  }
  return out;
}

Eigen::MatrixXd project_external(const Analysis& analysis, const Eigen::MatrixXd& hessian) {
  const int n = analysis.original.size();
  const int n3 = 3 * n;
  if (hessian.rows() != n3 || hessian.cols() != n3) {
    throw Error("hessian size mismatch");
  }

  std::vector<Eigen::VectorXd> modes;
  for (int c = 0; c < 3; ++c) {
    Eigen::VectorXd t = Eigen::VectorXd::Zero(n3);
    for (int i = 0; i < n; ++i) {
      t(3 * i + c) = 1.0;
    }
    if (t.norm() > 1e-12) {
      modes.push_back(t.normalized());
    }
  }

  const Vec3 com = analysis.center_of_mass;
  auto rot_mode = [&](const Vec3& axis) {
    Eigen::VectorXd r = Eigen::VectorXd::Zero(n3);
    for (int i = 0; i < n; ++i) {
      Vec3 pos = analysis.original.atoms[static_cast<std::size_t>(i)].position - com;
      r.segment<3>(3 * i) = axis.cross(pos);
    }
    return r;
  };
  if (analysis.linear) {
    // Remove rotations about analysis-frame x,y (molecular axis is z after orientation).
    const Mat3 Rinv = analysis.orientation.transpose();
    for (const Vec3& frame_ax : {Vec3(Vec3::UnitX()), Vec3(Vec3::UnitY())}) {
      Eigen::VectorXd r = rot_mode(Rinv * frame_ax);
      if (r.norm() > 1e-8) {
        modes.push_back(r.normalized());
      }
    }
  } else {
    for (int c = 0; c < 3; ++c) {
      Eigen::VectorXd r = rot_mode(Vec3::Unit(c));
      if (r.norm() > 1e-8) {
        modes.push_back(r.normalized());
      }
    }
  }

  std::vector<Eigen::VectorXd> basis;
  for (Eigen::VectorXd v : modes) {
    for (const Eigen::VectorXd& b : basis) {
      v -= b.dot(v) * b;
    }
    if (v.norm() > 1e-8) {
      basis.push_back(v.normalized());
    }
  }

  if (basis.empty()) {
    return hessian;
  }
  const auto m = static_cast<Eigen::Index>(basis.size());
  Eigen::MatrixXd B(n3, m);
  for (Eigen::Index k = 0; k < m; ++k) {
    B.col(k) = basis[static_cast<std::size_t>(k)];
  }
  const Eigen::MatrixXd HB = hessian * B;
  const Eigen::MatrixXd BTH = B.transpose() * hessian;
  const Eigen::MatrixXd M = B.transpose() * HB;

  Eigen::MatrixXd H = hessian;
  H.noalias() -= HB * B.transpose();
  H.noalias() -= B * BTH;
  H.noalias() += (B * M) * B.transpose();
  return H;
}

} // namespace molsymm
