#include "molsymm/molsymm.h"

#include "molsymm/molsymm.hpp"

#include <Eigen/Dense>
#include <cstddef>
#include <cstring>
#include <memory>
#include <span>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

static_assert(sizeof(molsymm_zatom) == sizeof(molsymm::ZMatrixAtom),
              "C and C++ Z-matrix rows must have the same size");
static_assert(std::is_trivially_copyable_v<molsymm_zatom> &&
                  std::is_trivially_copyable_v<molsymm::ZMatrixAtom>,
              "Z-matrix row types must be trivially copyable");
static_assert(offsetof(molsymm_zatom, atomic_number) ==
                  offsetof(molsymm::ZMatrixAtom, atomic_number),
              "atomic_number offset");
static_assert(offsetof(molsymm_zatom, bond_to) == offsetof(molsymm::ZMatrixAtom, bond_to),
              "bond_to offset");
static_assert(offsetof(molsymm_zatom, angle_to) == offsetof(molsymm::ZMatrixAtom, angle_to),
              "angle_to offset");
static_assert(offsetof(molsymm_zatom, dihedral_to) == offsetof(molsymm::ZMatrixAtom, dihedral_to),
              "dihedral_to offset");
static_assert(offsetof(molsymm_zatom, distance) == offsetof(molsymm::ZMatrixAtom, distance),
              "distance offset");
static_assert(offsetof(molsymm_zatom, angle) == offsetof(molsymm::ZMatrixAtom, angle),
              "angle offset");
static_assert(offsetof(molsymm_zatom, dihedral) == offsetof(molsymm::ZMatrixAtom, dihedral),
              "dihedral offset");

struct molsymm_analysis {
  molsymm::Analysis a;
};

struct molsymm_displacements {
  molsymm::DisplacementSet set;
};

struct molsymm_fragmentation {
  molsymm::Fragmentation frag;
};

struct molsymm_assembly {
  molsymm::SubgroupAssembly assembly;
};

struct molsymm_wyckoff_table {
  std::vector<molsymm::WyckoffSite> sites;
};

struct molsymm_wyckoff_plans {
  std::vector<molsymm::WyckoffPlan> plans;
};

namespace {

using RowMajorMatrixMap =
    Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>;
using ConstRowMajorMatrixMap =
    Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>;

thread_local std::string g_error;

template <typename F>
int guard(F&& f) {
  try {
    f();
    return 0;
  } catch (const std::exception& ex) {
    g_error = ex.what();
    return -1;
  } catch (...) {
    g_error = "unknown error";
    return -1;
  }
}

const char* require_cstr(const char* s) {
  if (!s) {
    throw molsymm::Error("invalid arguments");
  }
  return s;
}

template <typename T>
const T& require_ref(const T* p) {
  if (!p) {
    throw molsymm::Error("invalid arguments");
  }
  return *p;
}

template <typename T>
T& require_mut(T* p) {
  if (!p) {
    throw molsymm::Error("invalid arguments");
  }
  return *p;
}

template <typename T>
const T& at_checked(const std::vector<T>& v, int index, const char* msg = "index out of range") {
  if (index < 0 || static_cast<std::size_t>(index) >= v.size()) {
    throw molsymm::Error(msg);
  }
  return v[static_cast<std::size_t>(index)];
}

template <typename Handle, typename F>
int create_handle(Handle** out, F&& build) {
  if (out) {
    *out = nullptr;
  }
  return guard([&] {
    if (!out) {
      throw molsymm::Error("invalid arguments");
    }
    auto handle = std::make_unique<Handle>(Handle{build()});
    *out = handle.release();
  });
}

void require_c_buf(const char* buf, int buflen) {
  if (!buf || buflen <= 0) {
    throw molsymm::Error("invalid arguments");
  }
}

void copy_c_string(const std::string& s, char* buf, int buflen) {
  require_c_buf(buf, buflen);
  if (s.size() + 1 > static_cast<std::size_t>(buflen)) {
    throw molsymm::Error("buffer too small");
  }
  std::memcpy(buf, s.c_str(), s.size() + 1);
}

void write_vec3(double* xyz, const molsymm::Vec3& v) {
  require_mut(xyz);
  xyz[0] = v.x();
  xyz[1] = v.y();
  xyz[2] = v.z();
}

void write_positions_xyz(double* xyz_out, std::span<const molsymm::Vec3> pos) {
  require_mut(xyz_out);
  for (std::size_t i = 0; i < pos.size(); ++i) {
    xyz_out[3 * i] = pos[i].x();
    xyz_out[3 * i + 1] = pos[i].y();
    xyz_out[3 * i + 2] = pos[i].z();
  }
}

void write_molecule_xyz(double* xyz_out, const molsymm::Molecule& mol) {
  require_mut(xyz_out);
  for (std::size_t i = 0; i < mol.atoms.size(); ++i) {
    const auto& p = mol.atoms[i].position;
    xyz_out[3 * i] = p.x();
    xyz_out[3 * i + 1] = p.y();
    xyz_out[3 * i + 2] = p.z();
  }
}

molsymm::Molecule molecule_from_c(const int* atomic_numbers, const double* xyz, int n) {
  if (!atomic_numbers || !xyz || n <= 0) {
    throw molsymm::Error("invalid arguments");
  }
  const auto count = static_cast<std::size_t>(n);
  return molsymm::Molecule(std::span<const int>{atomic_numbers, count},
                           std::span<const double>{xyz, 3 * count});
}

std::vector<molsymm::ZMatrixAtom> zrows_from_c(const molsymm_zatom* atoms, int n) {
  if (!atoms || n <= 0) {
    throw molsymm::Error("invalid arguments");
  }
  std::vector<molsymm::ZMatrixAtom> rows(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    const auto& a = atoms[i];
    rows[static_cast<std::size_t>(i)] = {
        a.atomic_number, a.bond_to, a.angle_to, a.dihedral_to, a.distance, a.angle, a.dihedral};
  }
  return rows;
}

} // namespace

extern "C" {

const char* molsymm_last_error(void) {
  return g_error.c_str();
}

int molsymm_analyze(const int* atomic_numbers,
                    const double* xyz,
                    int n,
                    double primary_tol,
                    molsymm_analysis** out) {
  return create_handle(out, [&] {
    molsymm::Tolerances tol;
    tol.primary = primary_tol;
    return molsymm::analyze(molecule_from_c(atomic_numbers, xyz, n), tol);
  });
}

int molsymm_zmatrix_to_xyz(const molsymm_zatom* atoms, int n, double* xyz_out) {
  return guard([&] {
    require_mut(xyz_out);
    write_positions_xyz(xyz_out, molsymm::zmatrix_positions(zrows_from_c(atoms, n)));
  });
}

int molsymm_analyze_zmatrix(const molsymm_zatom* atoms,
                            int n,
                            double primary_tol,
                            molsymm_analysis** out) {
  return create_handle(out, [&] {
    molsymm::Tolerances tol;
    tol.primary = primary_tol;
    return molsymm::analyze(molsymm::molecule_from_zmatrix(zrows_from_c(atoms, n)), tol);
  });
}

void molsymm_free(molsymm_analysis* a) {
  delete a;
}

int molsymm_point_group(const molsymm_analysis* a, char* buf, int buflen) {
  return guard([&] { copy_c_string(require_ref(a).a.point_group, buf, buflen); });
}

int molsymm_symmetry_number(const molsymm_analysis* a, int* out) {
  return guard([&] { require_mut(out) = require_ref(a).a.symmetry_number; });
}

int molsymm_order(const molsymm_analysis* a, int* out) {
  return guard([&] { require_mut(out) = require_ref(a).a.order; });
}

int molsymm_rmsd(const molsymm_analysis* a, double* out) {
  return guard([&] { require_mut(out) = require_ref(a).a.rmsd; });
}

int molsymm_n_atoms(const molsymm_analysis* a, int* out) {
  return guard([&] { require_mut(out) = require_ref(a).a.original.size(); });
}

int molsymm_n_operations(const molsymm_analysis* a, int* out) {
  return guard([&] { require_mut(out) = static_cast<int>(require_ref(a).a.operations.size()); });
}

int molsymm_operation_matrix(const molsymm_analysis* a, int index, double* mat9) {
  return guard([&] {
    require_mut(mat9);
    const auto& M =
        at_checked(require_ref(a).a.operations, index, "operation index out of range").matrix;
    RowMajorMatrixMap(mat9, 3, 3) = M;
  });
}

int molsymm_n_irreps(const molsymm_analysis* a, int* out) {
  return guard([&] {
    require_mut(out) = static_cast<int>(require_ref(a).a.character_table.irrep_names.size());
  });
}

int molsymm_irrep_name(const molsymm_analysis* a, int index, char* buf, int buflen) {
  return guard([&] {
    require_c_buf(buf, buflen);
    copy_c_string(
        at_checked(require_ref(a).a.character_table.irrep_names, index, "irrep index out of range"),
        buf,
        buflen);
  });
}

int molsymm_n_subgroups(const molsymm_analysis* a, int* out) {
  return guard([&] { require_mut(out) = static_cast<int>(require_ref(a).a.subgroups.size()); });
}

int molsymm_subgroup_name(const molsymm_analysis* a, int index, char* buf, int buflen) {
  return guard([&] {
    require_c_buf(buf, buflen);
    copy_c_string(
        at_checked(require_ref(a).a.subgroups, index, "subgroup index out of range"), buf, buflen);
  });
}

int molsymm_select_subgroup(molsymm_analysis* a, const char* name) {
  return guard([&] { require_mut(a).a.select_subgroup(require_cstr(name)); });
}

int molsymm_symmetrize(molsymm_analysis* a, double* rmsd, double* xyz_out) {
  return guard([&] {
    auto& analysis = require_mut(a).a;
    const double r = analysis.symmetrize();
    if (rmsd) {
      *rmsd = r;
    }
    if (xyz_out) {
      for (int i = 0; i < analysis.molecule.size(); ++i) {
        write_vec3(
            xyz_out + 3 * i,
            analysis.frame_to_input(analysis.molecule.atoms[static_cast<std::size_t>(i)].position));
      }
    }
  });
}

int molsymm_symmetrize_data(const int* atomic_numbers,
                            const double* xyz,
                            int n,
                            const char* point_group,
                            double primary_tol,
                            const double* forces,
                            const double* hessian,
                            double* rmsd,
                            double* xyz_out,
                            double* forces_out,
                            double* hessian_out) {
  return guard([&] {
    if (!point_group || !xyz_out) {
      throw molsymm::Error("invalid arguments");
    }
    molsymm::Molecule mol = molecule_from_c(atomic_numbers, xyz, n);
    molsymm::Tolerances tol;
    tol.primary = primary_tol;

    const auto n3 = static_cast<Eigen::Index>(n) * 3;
    Eigen::VectorXd forces_vec;
    const Eigen::VectorXd* forces_ptr = nullptr;
    if (forces) {
      forces_vec = Eigen::VectorXd::Map(forces, n3);
      forces_ptr = &forces_vec;
    }
    Eigen::MatrixXd hess_mat;
    const Eigen::MatrixXd* hess_ptr = nullptr;
    if (hessian) {
      hess_mat = ConstRowMajorMatrixMap(hessian, n3, n3);
      hess_ptr = &hess_mat;
    }

    molsymm::Symmetrized out = molsymm::symmetrize(mol, point_group, forces_ptr, hess_ptr, tol);
    if (rmsd) {
      *rmsd = out.rmsd;
    }
    write_positions_xyz(xyz_out, out.positions);
    if (forces && forces_out) {
      Eigen::Map<Eigen::VectorXd>(forces_out, n3) = out.forces;
    }
    if (hessian && hessian_out) {
      RowMajorMatrixMap(hessian_out, n3, n3) = out.hessian;
    }
  });
}

int molsymm_unique_displacements(const molsymm_analysis* a,
                                 double step,
                                 molsymm_displacements** out) {
  return create_handle(out, [&] { return molsymm::unique_displacements(require_ref(a).a, step); });
}

void molsymm_free_displacements(molsymm_displacements* d) {
  delete d;
}

int molsymm_n_displacements(const molsymm_displacements* d, int* out) {
  return guard(
      [&] { require_mut(out) = static_cast<int>(require_ref(d).set.displacements.size()); });
}

int molsymm_displacement_n_atoms(const molsymm_displacements* d, int* out) {
  return guard([&] { require_mut(out) = require_ref(d).set.analysis.original.size(); });
}

int molsymm_displacement_atom(const molsymm_displacements* d, int index, int* atom) {
  return guard(
      [&] { require_mut(atom) = at_checked(require_ref(d).set.displacements, index).atom; });
}

int molsymm_displacement_direction(const molsymm_displacements* d, int index, double* xyz) {
  return guard(
      [&] { write_vec3(xyz, at_checked(require_ref(d).set.displacements, index).direction); });
}

int molsymm_displacement_preserved(const molsymm_displacements* d,
                                   int index,
                                   char* buf,
                                   int buflen) {
  return guard([&] {
    require_c_buf(buf, buflen);
    copy_c_string(
        at_checked(require_ref(d).set.displacements, index).preserved_subgroup, buf, buflen);
  });
}

int molsymm_displacement_geometry(const molsymm_displacements* d,
                                  int index,
                                  int plus,
                                  double* xyz_out) {
  return guard([&] {
    require_mut(xyz_out);
    const auto& s = require_ref(d).set;
    write_molecule_xyz(xyz_out, at_checked(plus ? s.plus : s.minus, index));
  });
}

int molsymm_gradient_from_energies(const molsymm_displacements* d,
                                   const double* e_plus,
                                   const double* e_minus,
                                   double* grad_out) {
  return guard([&] {
    if (!e_plus || !e_minus || !grad_out) {
      throw molsymm::Error("invalid arguments");
    }
    const auto& s = require_ref(d).set;
    const auto nu = s.displacements.size();
    Eigen::VectorXd g = s.gradient_from_energies({e_plus, nu}, {e_minus, nu});
    Eigen::Map<Eigen::VectorXd>(grad_out, g.size()) = g;
  });
}

int molsymm_hessian_from_gradients(const molsymm_displacements* d,
                                   const double* g_plus,
                                   const double* g_minus,
                                   double* hess_out) {
  return guard([&] {
    if (!g_plus || !g_minus || !hess_out) {
      throw molsymm::Error("invalid arguments");
    }
    const auto& s = require_ref(d).set;
    const int nu = static_cast<int>(s.displacements.size());
    const auto n3 = static_cast<std::ptrdiff_t>(s.analysis.original.size()) * 3;
    std::vector<Eigen::VectorXd> gp(static_cast<std::size_t>(nu));
    std::vector<Eigen::VectorXd> gm(static_cast<std::size_t>(nu));
    for (int u = 0; u < nu; ++u) {
      const std::ptrdiff_t off = static_cast<std::ptrdiff_t>(u) * n3;
      gp[static_cast<std::size_t>(u)] = Eigen::VectorXd::Map(g_plus + off, n3);
      gm[static_cast<std::size_t>(u)] = Eigen::VectorXd::Map(g_minus + off, n3);
    }
    RowMajorMatrixMap(hess_out, n3, n3) = s.hessian_from_gradients(gp, gm);
  });
}

int molsymm_make_fragmentation(const molsymm_analysis* a, molsymm_fragmentation** out) {
  return create_handle(out, [&] { return molsymm::fragmentation(require_ref(a).a); });
}

void molsymm_free_fragmentation(molsymm_fragmentation* f) {
  delete f;
}

int molsymm_n_representatives(const molsymm_fragmentation* f, int* out) {
  return guard(
      [&] { require_mut(out) = static_cast<int>(require_ref(f).frag.representatives.size()); });
}

int molsymm_representative_atom(const molsymm_fragmentation* f, int index, int* atom) {
  return guard([&] { require_mut(atom) = at_checked(require_ref(f).frag.representatives, index); });
}

int molsymm_n_copies(const molsymm_fragmentation* f, int* out) {
  return guard([&] { require_mut(out) = static_cast<int>(require_ref(f).frag.copies.size()); });
}

int molsymm_copy_n_atoms(const molsymm_fragmentation* f, int copy, int* out) {
  return guard([&] {
    require_mut(out) = static_cast<int>(
        at_checked(require_ref(f).frag.copies, copy, "copy index out of range").atoms.size());
  });
}

int molsymm_copy_atoms(const molsymm_fragmentation* f, int copy, int* atoms_out) {
  return guard([&] {
    require_mut(atoms_out);
    const auto& atoms =
        at_checked(require_ref(f).frag.copies, copy, "copy index out of range").atoms;
    if (!atoms.empty()) {
      std::memcpy(atoms_out, atoms.data(), atoms.size() * sizeof(int));
    }
  });
}

int molsymm_fragment_mask(const molsymm_fragmentation* f, unsigned char* mask_out) {
  return guard([&] {
    require_mut(mask_out);
    const auto& mask = require_ref(f).frag.mask;
    if (!mask.empty()) {
      std::memcpy(mask_out, mask.data(), mask.size() * sizeof(unsigned char));
    }
  });
}

int molsymm_n_free_axes(const molsymm_fragmentation* f, int site, int* out) {
  return guard([&] {
    require_mut(out) = static_cast<int>(
        at_checked(require_ref(f).frag.sites, site, "site index out of range").free_axes.size());
  });
}

int molsymm_free_axis(const molsymm_fragmentation* f, int site, int axis, double* xyz) {
  return guard([&] {
    require_mut(xyz);
    const auto& axes =
        at_checked(require_ref(f).frag.sites, site, "site index out of range").free_axes;
    write_vec3(xyz, at_checked(axes, axis, "axis index out of range"));
  });
}

int molsymm_reconstruct(const molsymm_fragmentation* f, const double* rep_xyz, double* xyz_out) {
  return guard([&] {
    if (!rep_xyz || !xyz_out) {
      throw molsymm::Error("invalid arguments");
    }
    const auto& frag = require_ref(f).frag;
    std::vector<molsymm::Vec3> reps(frag.representatives.size());
    for (std::size_t i = 0; i < reps.size(); ++i) {
      reps[i] = molsymm::Vec3(rep_xyz[3 * i], rep_xyz[3 * i + 1], rep_xyz[3 * i + 2]);
    }
    write_molecule_xyz(xyz_out, molsymm::reconstruct(frag, reps));
  });
}

int molsymm_subgroup_assembly(const molsymm_analysis* a,
                              const char* subgroup,
                              molsymm_assembly** out) {
  return create_handle(
      out, [&] { return molsymm::subgroup_assembly(require_ref(a).a, require_cstr(subgroup)); });
}

void molsymm_free_assembly(molsymm_assembly* asm_) {
  delete asm_;
}

int molsymm_assembly_n_pieces(const molsymm_assembly* asm_, int* out) {
  return guard(
      [&] { require_mut(out) = static_cast<int>(require_ref(asm_).assembly.pieces.size()); });
}

int molsymm_assembly_n_atoms(const molsymm_assembly* asm_, int* out) {
  return guard([&] {
    require_mut(out) = static_cast<int>(require_ref(asm_).assembly.atomic_numbers.size());
  });
}

int molsymm_assembly_piece_n_atoms(const molsymm_assembly* asm_, int piece, int* out) {
  return guard([&] {
    require_mut(out) = static_cast<int>(
        at_checked(require_ref(asm_).assembly.pieces, piece, "piece index out of range")
            .atoms.size());
  });
}

int molsymm_assembly_piece_atoms(const molsymm_assembly* asm_, int piece, int* atoms_out) {
  return guard([&] {
    require_mut(atoms_out);
    const auto& atoms =
        at_checked(require_ref(asm_).assembly.pieces, piece, "piece index out of range").atoms;
    if (!atoms.empty()) {
      std::memcpy(atoms_out, atoms.data(), atoms.size() * sizeof(int));
    }
  });
}

int molsymm_assembly_n_free_axes(const molsymm_assembly* asm_, int site, int* out) {
  return guard([&] {
    require_mut(out) = static_cast<int>(
        at_checked(require_ref(asm_).assembly.sites, site, "site index out of range")
            .free_axes.size());
  });
}

int molsymm_assembly_free_axis(const molsymm_assembly* asm_, int site, int axis, double* xyz) {
  return guard([&] {
    require_mut(xyz);
    const auto& axes =
        at_checked(require_ref(asm_).assembly.sites, site, "site index out of range").free_axes;
    write_vec3(xyz, at_checked(axes, axis, "axis index out of range"));
  });
}

int molsymm_assemble(const molsymm_assembly* asm_, const double* piece_xyz, double* xyz_out) {
  return guard([&] {
    if (!piece_xyz || !xyz_out) {
      throw molsymm::Error("invalid arguments");
    }
    const auto& assembly = require_ref(asm_).assembly;
    std::vector<std::vector<molsymm::Vec3>> pieces(assembly.pieces.size());
    std::size_t offset = 0;
    for (std::size_t p = 0; p < assembly.pieces.size(); ++p) {
      const std::size_t na = assembly.pieces[p].atoms.size();
      pieces[p].resize(na);
      for (std::size_t i = 0; i < na; ++i) {
        const std::size_t k = 3 * (offset + i);
        pieces[p][i] = molsymm::Vec3(piece_xyz[k], piece_xyz[k + 1], piece_xyz[k + 2]);
      }
      offset += na;
    }
    write_molecule_xyz(xyz_out, molsymm::assemble(assembly, pieces));
  });
}

int molsymm_wyckoff_positions(const char* point_group, molsymm_wyckoff_table** out) {
  return create_handle(out, [&] { return molsymm::wyckoff_positions(require_cstr(point_group)); });
}

void molsymm_free_wyckoff_table(molsymm_wyckoff_table* t) {
  delete t;
}

int molsymm_wyckoff_n_sites(const molsymm_wyckoff_table* t, int* out) {
  return guard([&] { require_mut(out) = static_cast<int>(require_ref(t).sites.size()); });
}

int molsymm_wyckoff_site_label(const molsymm_wyckoff_table* t, int index, char* buf, int buflen) {
  return guard([&] {
    require_c_buf(buf, buflen);
    copy_c_string(at_checked(require_ref(t).sites, index).label, buf, buflen);
  });
}

int molsymm_wyckoff_site_symmetry(const molsymm_wyckoff_table* t,
                                  int index,
                                  char* buf,
                                  int buflen) {
  return guard([&] {
    require_c_buf(buf, buflen);
    copy_c_string(at_checked(require_ref(t).sites, index).site_symmetry, buf, buflen);
  });
}

int molsymm_wyckoff_site_multiplicity(const molsymm_wyckoff_table* t, int index, int* out) {
  return guard([&] { require_mut(out) = at_checked(require_ref(t).sites, index).multiplicity; });
}

int molsymm_wyckoff_site_dof(const molsymm_wyckoff_table* t, int index, int* out) {
  return guard(
      [&] { require_mut(out) = at_checked(require_ref(t).sites, index).degrees_of_freedom; });
}

int molsymm_wyckoff_plans_composition(const char* point_group,
                                      const int* atomic_numbers,
                                      int n,
                                      molsymm_wyckoff_plans** out) {
  return create_handle(out, [&] {
    if (!point_group || n < 0 || (n > 0 && !atomic_numbers)) {
      throw molsymm::Error("invalid arguments");
    }
    std::vector<int> zs;
    if (n > 0) {
      zs.assign(atomic_numbers, atomic_numbers + n);
    }
    return molsymm::wyckoff_plans(point_group, zs);
  });
}

int molsymm_wyckoff_plans_nsites(const char* point_group,
                                 int n_sites,
                                 molsymm_wyckoff_plans** out) {
  return create_handle(out,
                       [&] { return molsymm::wyckoff_plans(require_cstr(point_group), n_sites); });
}

void molsymm_free_wyckoff_plans(molsymm_wyckoff_plans* p) {
  delete p;
}

int molsymm_wyckoff_n_plans(const molsymm_wyckoff_plans* p, int* out) {
  return guard([&] { require_mut(out) = static_cast<int>(require_ref(p).plans.size()); });
}

int molsymm_wyckoff_plan_n_orbits(const molsymm_wyckoff_plans* p, int plan, int* out) {
  return guard([&] {
    require_mut(out) = static_cast<int>(
        at_checked(require_ref(p).plans, plan, "plan index out of range").orbits.size());
  });
}

int molsymm_wyckoff_plan_orbit_label(
    const molsymm_wyckoff_plans* p, int plan, int orbit, char* buf, int buflen) {
  return guard([&] {
    require_c_buf(buf, buflen);
    const auto& orbits = at_checked(require_ref(p).plans, plan, "plan index out of range").orbits;
    copy_c_string(at_checked(orbits, orbit, "orbit index out of range").label, buf, buflen);
  });
}

int molsymm_wyckoff_plan_orbit_z(const molsymm_wyckoff_plans* p, int plan, int orbit, int* out) {
  return guard([&] {
    require_mut(out);
    const auto& orbits = at_checked(require_ref(p).plans, plan, "plan index out of range").orbits;
    *out = at_checked(orbits, orbit, "orbit index out of range").atomic_number;
  });
}

int molsymm_assemble_from_au(const char* point_group,
                             const int* representative_numbers,
                             const double* au_xyz,
                             int n_orbits,
                             const char** site_labels,
                             molsymm_analysis** out) {
  return create_handle(out, [&] {
    if (!point_group || n_orbits < 0 ||
        (n_orbits > 0 && (!representative_numbers || !au_xyz || !site_labels))) {
      throw molsymm::Error("invalid arguments");
    }
    std::vector<int> zs;
    if (n_orbits > 0) {
      zs.assign(representative_numbers, representative_numbers + n_orbits);
    }
    std::vector<molsymm::Vec3> pos(static_cast<std::size_t>(n_orbits));
    std::vector<std::string> labels(static_cast<std::size_t>(n_orbits));
    for (int i = 0; i < n_orbits; ++i) {
      const auto idx = static_cast<std::size_t>(i);
      pos[idx] = molsymm::Vec3(au_xyz[3 * idx], au_xyz[3 * idx + 1], au_xyz[3 * idx + 2]);
      if (!site_labels[i]) {
        throw molsymm::Error("null site label");
      }
      labels[idx] = site_labels[i];
    }
    return molsymm::assemble_from_au(point_group, zs, pos, labels);
  });
}

int molsymm_csm(const int* atomic_numbers,
                const double* xyz,
                int n,
                const char* point_group,
                int mass_weighted,
                int n_orientations,
                double* value_out,
                double* rmsd_out,
                double* xyz_out,
                double* orientation_out) {
  return guard([&] {
    if (!atomic_numbers || !xyz || n <= 0 || !point_group || !value_out) {
      throw molsymm::Error("invalid arguments");
    }
    const auto un = static_cast<std::size_t>(n);
    molsymm::Molecule mol(std::span<const int>(atomic_numbers, un),
                          std::span<const double>(xyz, 3 * un));
    molsymm::CsmOptions opts;
    opts.mass_weighted = (mass_weighted != 0);
    if (n_orientations > 0) {
      opts.n_orientations = n_orientations;
    }
    const molsymm::CsmResult res = molsymm::csm(mol, point_group, opts);
    *value_out = res.value;
    if (rmsd_out) {
      *rmsd_out = res.rmsd;
    }
    if (xyz_out) {
      for (std::size_t i = 0; i < un; ++i) {
        xyz_out[3 * i] = res.positions[i].x();
        xyz_out[3 * i + 1] = res.positions[i].y();
        xyz_out[3 * i + 2] = res.positions[i].z();
      }
    }
    if (orientation_out) {
      for (int r = 0; r < 3; ++r) {
        for (int c = 0; c < 3; ++c) {
          orientation_out[3 * r + c] = res.orientation(r, c);
        }
      }
    }
  });
}

} // extern "C"
