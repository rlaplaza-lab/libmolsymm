#include "molsymm/molsymm.hpp"

#include <Eigen/Dense>
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <cstring>
#include <memory>
#include <span>
#include <utility>
#include <vector>

#ifndef MOLSYMM_VERSION
#define MOLSYMM_VERSION "0.0.0"
#endif

namespace nb = nanobind;

namespace {

static_assert(sizeof(molsymm::Vec3) == 3 * sizeof(double), "Vec3 must pack 3 doubles");

using NpMatrix = nb::ndarray<nb::numpy, double, nb::ndim<2>, nb::c_contig, nb::device::cpu>;
using NpVector = nb::ndarray<nb::numpy, double, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using NpConstAny = nb::ndarray<const double, nb::c_contig, nb::device::cpu>;

constexpr const char* kZEntryHint =
    "z-matrix entry must be (Z), (Z, bond_to, R), (Z, bond_to, R, angle_to, angle), "
    "or (Z, bond_to, R, angle_to, angle, dihedral_to, dihedral)";

molsymm::ZMatrixAtom zatom_from_python(nb::handle entry) {
  if (!nb::isinstance<nb::sequence>(entry) || nb::isinstance<nb::str>(entry)) {
    throw molsymm::Error(kZEntryHint);
  }
  auto seq = nb::cast<nb::sequence>(entry);
  const std::size_t n = nb::len(seq);
  if (n != 1 && n != 3 && n != 5 && n != 7) {
    throw molsymm::Error(kZEntryHint);
  }
  molsymm::ZMatrixAtom atom;
  atom.atomic_number = nb::cast<int>(seq[0]);
  if (n >= 3) {
    atom.bond_to = nb::cast<int>(seq[1]);
    atom.distance = nb::cast<double>(seq[2]);
  }
  if (n >= 5) {
    atom.angle_to = nb::cast<int>(seq[3]);
    atom.angle = nb::cast<double>(seq[4]);
  }
  if (n >= 7) {
    atom.dihedral_to = nb::cast<int>(seq[5]);
    atom.dihedral = nb::cast<double>(seq[6]);
  }
  return atom;
}

std::vector<molsymm::ZMatrixAtom> zrows_from_python(const nb::sequence& entries) {
  std::vector<molsymm::ZMatrixAtom> rows;
  rows.reserve(nb::len(entries));
  for (nb::handle entry : entries) {
    rows.push_back(zatom_from_python(entry));
  }
  return rows;
}

// Owned C-contiguous buffers; Eigen map/view returns corrupted columns on some builds.
nb::object cast_move(NpMatrix m) {
  return m.cast(nb::rv_policy::move);
}
nb::object cast_move(NpVector v) {
  return v.cast(nb::rv_policy::move);
}

NpMatrix owned_matrix(std::size_t rows, std::size_t cols) {
  auto buf = std::make_unique<double[]>(rows * cols);
  double* data = buf.get();
  nb::capsule owner(data, [](void* p) noexcept { delete[] static_cast<double*>(p); });
  (void)buf.release();
  return NpMatrix(data, {rows, cols}, owner);
}

NpVector owned_vector(std::size_t n) {
  auto buf = std::make_unique<double[]>(n);
  double* data = buf.get();
  nb::capsule owner(data, [](void* p) noexcept { delete[] static_cast<double*>(p); });
  (void)buf.release();
  return NpVector(data, {n}, owner);
}

NpMatrix positions_to_rows(std::span<const molsymm::Vec3> pos) {
  NpMatrix xyz = owned_matrix(pos.size(), 3);
  double* data = xyz.data();
  for (std::size_t i = 0; i < pos.size(); ++i) {
    data[3 * i + 0] = pos[i].x();
    data[3 * i + 1] = pos[i].y();
    data[3 * i + 2] = pos[i].z();
  }
  return xyz;
}

NpMatrix molecule_to_rows(const molsymm::Molecule& mol) {
  const auto n = static_cast<std::size_t>(mol.size());
  NpMatrix xyz = owned_matrix(n, 3);
  double* data = xyz.data();
  for (std::size_t i = 0; i < n; ++i) {
    const molsymm::Vec3& p = mol.atoms[i].position;
    data[3 * i + 0] = p.x();
    data[3 * i + 1] = p.y();
    data[3 * i + 2] = p.z();
  }
  return xyz;
}

nb::list molecules_to_list(const std::vector<molsymm::Molecule>& mols) {
  nb::list out;
  for (const auto& mol : mols) {
    out.append(cast_move(molecule_to_rows(mol)));
  }
  return out;
}

template <typename Derived>
NpMatrix matrix_to_numpy(const Eigen::MatrixBase<Derived>& m) {
  const auto rows = static_cast<std::size_t>(m.rows());
  const auto cols = static_cast<std::size_t>(m.cols());
  NpMatrix out = owned_matrix(rows, cols);
  double* data = out.data();
  for (std::size_t r = 0; r < rows; ++r) {
    for (std::size_t c = 0; c < cols; ++c) {
      data[r * cols + c] = m(static_cast<Eigen::Index>(r), static_cast<Eigen::Index>(c));
    }
  }
  return out;
}

NpVector vector_to_numpy(const Eigen::VectorXd& v) {
  const auto n = static_cast<std::size_t>(v.size());
  NpVector out = owned_vector(n);
  if (n > 0) {
    std::memcpy(out.data(), v.data(), n * sizeof(double));
  }
  return out;
}

NpMatrix forces_to_rows(const Eigen::VectorXd& forces) {
  const auto n = static_cast<std::size_t>(forces.size() / 3);
  NpMatrix f = owned_matrix(n, 3);
  if (n > 0) {
    std::memcpy(f.data(), forces.data(), n * 3 * sizeof(double));
  }
  return f;
}

NpConstAny as_c_double_array(nb::handle obj, const char* err_msg) {
  if (nb::isinstance<nb::str>(obj) || nb::isinstance<nb::bytes>(obj)) {
    throw molsymm::Error(err_msg);
  }
  if (nb::isinstance<NpConstAny>(obj)) {
    return nb::cast<NpConstAny>(obj);
  }
  try {
    nb::object arr = nb::module_::import_("numpy").attr("asarray")(
        obj, nb::arg("dtype") = "float64", nb::arg("order") = "C");
    return nb::cast<NpConstAny>(arr);
  } catch (const nb::python_error&) {
    throw molsymm::Error(err_msg);
  } catch (const nb::cast_error&) {
    throw molsymm::Error(err_msg);
  }
}

molsymm::Molecule make_molecule(const std::vector<int>& numbers, nb::handle positions) {
  const auto n = static_cast<int>(numbers.size());
  const NpConstAny arr = as_c_double_array(positions, "positions must be (n,3) or (3,n)");
  if (arr.ndim() != 2) {
    throw molsymm::Error("positions must be (n,3) or (3,n)");
  }
  const auto rows = static_cast<int>(arr.shape(0));
  const auto cols = static_cast<int>(arr.shape(1));
  if (cols == 3) {
    if (rows != n) {
      throw molsymm::Error("numbers/positions size mismatch");
    }
    return molsymm::Molecule(numbers,
                             std::span<const double>{arr.data(), 3 * static_cast<std::size_t>(n)});
  }
  if (rows == 3) {
    if (cols != n) {
      throw molsymm::Error("numbers/positions size mismatch");
    }
    Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> m(
        arr.data(), 3, n);
    Eigen::Matrix<double, 3, Eigen::Dynamic> col = m;
    return molsymm::Molecule(numbers, col);
  }
  throw molsymm::Error("positions must be (n,3) or (3,n)");
}

Eigen::VectorXd parse_forces(nb::handle obj, int n) {
  const NpConstAny arr = as_c_double_array(obj, "forces must be (n,3), (3,n), or flat (3n,)");
  if (arr.ndim() == 1 && static_cast<int>(arr.shape(0)) == 3 * n) {
    return Eigen::Map<const Eigen::VectorXd>(arr.data(), 3 * n);
  }
  if (arr.ndim() == 2 && static_cast<int>(arr.shape(0)) == n && arr.shape(1) == 3) {
    return Eigen::Map<const Eigen::VectorXd>(arr.data(), 3 * n);
  }
  if (arr.ndim() == 2 && arr.shape(0) == 3 && static_cast<int>(arr.shape(1)) == n) {
    Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> m(
        arr.data(), 3, n);
    Eigen::Matrix<double, 3, Eigen::Dynamic> col = m;
    return Eigen::Map<const Eigen::VectorXd>(col.data(), 3 * n);
  }
  throw molsymm::Error("forces must be (n,3), (3,n), or flat (3n,)");
}

Eigen::MatrixXd parse_hessian(nb::handle obj, int n) {
  const NpConstAny arr = as_c_double_array(obj, "hessian must be (3n,3n)");
  if (arr.ndim() != 2 || static_cast<int>(arr.shape(0)) != 3 * n ||
      static_cast<int>(arr.shape(1)) != 3 * n) {
    throw molsymm::Error("hessian must be (3n,3n)");
  }
  return Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(
      arr.data(), 3 * n, 3 * n);
}

std::vector<molsymm::Vec3> parse_positions(nb::handle positions, int expected) {
  const NpConstAny arr = as_c_double_array(positions, "positions must be (n,3) or (3,n)");
  if (arr.ndim() != 2) {
    throw molsymm::Error("positions must be (n,3) or (3,n)");
  }
  const auto rows = static_cast<int>(arr.shape(0));
  const auto cols = static_cast<int>(arr.shape(1));
  const double* data = arr.data();
  const auto count = static_cast<std::size_t>(expected);
  std::vector<molsymm::Vec3> out(count);
  if (cols == 3 && rows == expected) {
    for (std::size_t i = 0; i < count; ++i) {
      const std::size_t k = 3 * i;
      out[i] = molsymm::Vec3(data[k], data[k + 1], data[k + 2]);
    }
    return out;
  }
  if (rows == 3 && cols == expected) {
    for (std::size_t i = 0; i < count; ++i) {
      out[i] = molsymm::Vec3(data[i], data[count + i], data[2 * count + i]);
    }
    return out;
  }
  throw molsymm::Error("positions must be (n,3) or (3,n)");
}

std::vector<Eigen::VectorXd> parse_gradient_list(nb::handle seq_obj) {
  if (!nb::isinstance<nb::sequence>(seq_obj) || nb::isinstance<nb::str>(seq_obj) ||
      nb::isinstance<nb::bytes>(seq_obj)) {
    throw molsymm::Error("gradients must be a sequence of 1-D arrays");
  }
  auto seq = nb::cast<nb::sequence>(seq_obj);
  std::vector<Eigen::VectorXd> out;
  out.reserve(nb::len(seq));
  for (nb::handle item : seq) {
    const NpConstAny arr = as_c_double_array(item, "each gradient must be a 1-D array");
    if (arr.ndim() != 1) {
      throw molsymm::Error("each gradient must be a 1-D array");
    }
    out.emplace_back(
        Eigen::Map<const Eigen::VectorXd>(arr.data(), static_cast<Eigen::Index>(arr.shape(0))));
  }
  return out;
}

std::vector<std::vector<std::vector<double>>>
free_axes_prop(const std::vector<molsymm::FragmentSite>& sites) {
  std::vector<std::vector<std::vector<double>>> out;
  out.reserve(sites.size());
  for (const auto& site : sites) {
    std::vector<std::vector<double>> axes;
    axes.reserve(site.free_axes.size());
    for (const auto& ax : site.free_axes) {
      axes.push_back({ax.x(), ax.y(), ax.z()});
    }
    out.push_back(std::move(axes));
  }
  return out;
}

} // namespace

NB_MODULE(molsymm, m) {
  m.doc() = "Molecular point-group symmetry, including Z-matrix input";
  m.attr("__version__") = MOLSYMM_VERSION;

  nb::class_<molsymm::Analysis>(m, "Analysis")
      .def_ro("point_group", &molsymm::Analysis::point_group)
      .def_ro("order", &molsymm::Analysis::order)
      .def_ro("symmetry_number", &molsymm::Analysis::symmetry_number)
      .def_ro("rmsd", &molsymm::Analysis::rmsd)
      .def_ro("subgroups", &molsymm::Analysis::subgroups)
      .def_prop_ro("atomic_numbers",
                   [](const molsymm::Analysis& a) {
                     std::vector<int> z;
                     z.reserve(static_cast<std::size_t>(a.molecule.size()));
                     for (const auto& atom : a.molecule.atoms) {
                       z.push_back(atom.atomic_number);
                     }
                     return z;
                   })
      .def_prop_ro(
          "frame_xyz",
          [](const molsymm::Analysis& a) { return cast_move(molecule_to_rows(a.molecule)); })
      .def_prop_ro("operations",
                   [](const molsymm::Analysis& a) {
                     nb::list mats;
                     for (const auto& op : a.operations) {
                       mats.append(cast_move(matrix_to_numpy(op.matrix)));
                     }
                     return mats;
                   })
      .def_prop_ro("irrep_names",
                   [](const molsymm::Analysis& a) { return a.character_table.irrep_names; })
      .def("symmetrize",
           [](molsymm::Analysis& a) {
             const double rms = a.symmetrize();
             std::vector<molsymm::Vec3> pos(static_cast<std::size_t>(a.molecule.size()));
             for (int i = 0; i < a.molecule.size(); ++i) {
               pos[static_cast<std::size_t>(i)] =
                   a.frame_to_input(a.molecule.atoms[static_cast<std::size_t>(i)].position);
             }
             return nb::make_tuple(rms, cast_move(positions_to_rows(pos)));
           })
      .def("select_subgroup", &molsymm::Analysis::select_subgroup, nb::arg("name"))
      .def(
          "displacements",
          [](const molsymm::Analysis& a, double step) {
            return molsymm::unique_displacements(a, step);
          },
          nb::arg("step") = 1e-3)
      .def("fragmentation", [](const molsymm::Analysis& a) { return molsymm::fragmentation(a); })
      .def(
          "subgroup_assembly",
          [](const molsymm::Analysis& a, const std::string& name) {
            return molsymm::subgroup_assembly(a, name);
          },
          nb::arg("name"));

  nb::class_<molsymm::DisplacementSet>(m, "DisplacementSet")
      .def_ro("step", &molsymm::DisplacementSet::step)
      .def_prop_ro("n",
                   [](const molsymm::DisplacementSet& d) {
                     return static_cast<int>(d.displacements.size());
                   })
      .def_prop_ro("plus",
                   [](const molsymm::DisplacementSet& d) { return molecules_to_list(d.plus); })
      .def_prop_ro("minus",
                   [](const molsymm::DisplacementSet& d) { return molecules_to_list(d.minus); })
      .def(
          "gradient_from_energies",
          [](const molsymm::DisplacementSet& d, const nb::object& ep, const nb::object& em) {
            const NpConstAny ep_arr = as_c_double_array(ep, "energies must be a 1-D array");
            const NpConstAny em_arr = as_c_double_array(em, "energies must be a 1-D array");
            if (ep_arr.ndim() != 1 || em_arr.ndim() != 1) {
              throw molsymm::Error("energies must be a 1-D array");
            }
            return cast_move(vector_to_numpy(
                d.gradient_from_energies(std::span<const double>{ep_arr.data(), ep_arr.shape(0)},
                                         std::span<const double>{em_arr.data(), em_arr.shape(0)})));
          },
          nb::arg("ep"),
          nb::arg("em"))
      .def(
          "hessian_from_gradients",
          [](const molsymm::DisplacementSet& d, const nb::object& gp, const nb::object& gm) {
            const auto gp_vecs = parse_gradient_list(gp);
            const auto gm_vecs = parse_gradient_list(gm);
            return cast_move(matrix_to_numpy(d.hessian_from_gradients(gp_vecs, gm_vecs)));
          },
          nb::arg("gp"),
          nb::arg("gm"));

  nb::class_<molsymm::Fragmentation>(m, "Fragmentation")
      .def_ro("representatives", &molsymm::Fragmentation::representatives)
      .def_prop_ro("copies",
                   [](const molsymm::Fragmentation& f) {
                     std::vector<std::vector<int>> out;
                     out.reserve(f.copies.size());
                     for (const auto& c : f.copies) {
                       out.push_back(c.atoms);
                     }
                     return out;
                   })
      .def_prop_ro("mask",
                   [](const molsymm::Fragmentation& f) {
                     return std::vector<int>(f.mask.begin(), f.mask.end());
                   })
      .def_prop_ro("free_axes",
                   [](const molsymm::Fragmentation& f) { return free_axes_prop(f.sites); })
      .def(
          "reconstruct",
          [](const molsymm::Fragmentation& f, const nb::object& positions) {
            return cast_move(molecule_to_rows(molsymm::reconstruct(
                f, parse_positions(positions, static_cast<int>(f.representatives.size())))));
          },
          nb::arg("positions"));

  nb::class_<molsymm::SubgroupAssembly>(m, "SubgroupAssembly")
      .def_ro("subgroup", &molsymm::SubgroupAssembly::subgroup)
      .def_prop_ro("pieces",
                   [](const molsymm::SubgroupAssembly& a) {
                     std::vector<std::vector<int>> out;
                     out.reserve(a.pieces.size());
                     for (const auto& p : a.pieces) {
                       out.push_back(p.atoms);
                     }
                     return out;
                   })
      .def_prop_ro("free_axes",
                   [](const molsymm::SubgroupAssembly& a) { return free_axes_prop(a.sites); })
      .def(
          "assemble",
          [](const molsymm::SubgroupAssembly& a, const nb::sequence& pieces) {
            if (static_cast<int>(nb::len(pieces)) != static_cast<int>(a.pieces.size())) {
              throw molsymm::Error("piece count mismatch");
            }
            std::vector<std::vector<molsymm::Vec3>> piece_pos(a.pieces.size());
            for (std::size_t p = 0; p < a.pieces.size(); ++p) {
              piece_pos[p] = parse_positions(pieces[p], static_cast<int>(a.pieces[p].atoms.size()));
            }
            return cast_move(molecule_to_rows(molsymm::assemble(a, piece_pos)));
          },
          nb::arg("pieces"));

  m.def(
      "analyze",
      [](const std::vector<int>& numbers, const nb::object& positions, double primary) {
        molsymm::Tolerances tol;
        tol.primary = primary;
        return molsymm::analyze(make_molecule(numbers, positions), tol);
      },
      nb::arg("numbers"),
      nb::arg("positions"),
      nb::arg("primary") = 1e-3);

  nb::class_<molsymm::Symmetrized>(m, "Symmetrized")
      .def_ro("rmsd", &molsymm::Symmetrized::rmsd)
      .def_prop_ro(
          "positions",
          [](const molsymm::Symmetrized& s) { return cast_move(positions_to_rows(s.positions)); })
      .def_prop_ro("forces",
                   [](const molsymm::Symmetrized& s) -> nb::object {
                     if (s.forces.size() == 0) {
                       return nb::none();
                     }
                     return cast_move(forces_to_rows(s.forces));
                   })
      .def_prop_ro("hessian", [](const molsymm::Symmetrized& s) -> nb::object {
        if (s.hessian.rows() == 0 || s.hessian.cols() == 0) {
          return nb::none();
        }
        return cast_move(matrix_to_numpy(s.hessian));
      });

  m.def(
      "symmetrize",
      [](const std::vector<int>& numbers,
         const nb::object& positions,
         const std::string& point_group,
         const nb::object& forces,
         const nb::object& hessian,
         double primary) {
        const auto n = static_cast<int>(numbers.size());
        molsymm::Molecule mol = make_molecule(numbers, positions);

        Eigen::VectorXd forces_vec;
        const Eigen::VectorXd* forces_ptr = nullptr;
        if (!forces.is_none()) {
          forces_vec = parse_forces(forces, n);
          forces_ptr = &forces_vec;
        }

        Eigen::MatrixXd hess_mat;
        const Eigen::MatrixXd* hess_ptr = nullptr;
        if (!hessian.is_none()) {
          hess_mat = parse_hessian(hessian, n);
          hess_ptr = &hess_mat;
        }

        molsymm::Tolerances tol;
        tol.primary = primary;
        return molsymm::symmetrize(mol, point_group, forces_ptr, hess_ptr, tol);
      },
      nb::arg("numbers"),
      nb::arg("positions"),
      nb::arg("point_group"),
      nb::arg("forces") = nb::none(),
      nb::arg("hessian") = nb::none(),
      nb::arg("primary") = 1e-3);

  m.def(
      "zmatrix_to_xyz",
      [](const nb::sequence& entries) {
        return cast_move(positions_to_rows(molsymm::zmatrix_positions(zrows_from_python(entries))));
      },
      nb::arg("entries"));

  m.def(
      "analyze_zmatrix",
      [](const nb::sequence& entries, double primary) {
        molsymm::Tolerances tol;
        tol.primary = primary;
        molsymm::Molecule mol = molsymm::molecule_from_zmatrix(zrows_from_python(entries));
        return molsymm::analyze(mol, tol);
      },
      nb::arg("entries"),
      nb::arg("primary") = 1e-3);

  nb::class_<molsymm::WyckoffSite>(m, "WyckoffSite")
      .def_ro("label", &molsymm::WyckoffSite::label)
      .def_ro("site_symmetry", &molsymm::WyckoffSite::site_symmetry)
      .def_ro("multiplicity", &molsymm::WyckoffSite::multiplicity)
      .def_ro("degrees_of_freedom", &molsymm::WyckoffSite::degrees_of_freedom)
      .def_prop_ro(
          "projector",
          [](const molsymm::WyckoffSite& s) { return cast_move(matrix_to_numpy(s.projector)); })
      .def_prop_ro("chamber", [](const molsymm::WyckoffSite& s) {
        return cast_move(positions_to_rows(s.chamber));
      });

  nb::class_<molsymm::WyckoffOrbit>(m, "WyckoffOrbit")
      .def_ro("atomic_number", &molsymm::WyckoffOrbit::atomic_number)
      .def_ro("label", &molsymm::WyckoffOrbit::label)
      .def_ro("multiplicity", &molsymm::WyckoffOrbit::multiplicity)
      .def_ro("degrees_of_freedom", &molsymm::WyckoffOrbit::degrees_of_freedom);

  nb::class_<molsymm::WyckoffPlan>(m, "WyckoffPlan")
      .def_ro("point_group", &molsymm::WyckoffPlan::point_group)
      .def_ro("order", &molsymm::WyckoffPlan::order)
      .def_ro("orbits", &molsymm::WyckoffPlan::orbits)
      .def(
          "assemble",
          [](const molsymm::WyckoffPlan& plan, const nb::object& positions) {
            return plan.assemble(parse_positions(positions, static_cast<int>(plan.orbits.size())));
          },
          nb::arg("positions"));

  m.def(
      "wyckoff_positions",
      [](const std::string& point_group) { return molsymm::wyckoff_positions(point_group); },
      nb::arg("point_group"));

  m.def(
      "wyckoff_plans",
      [](const std::string& point_group, const nb::object& composition) -> nb::object {
        if (nb::isinstance<nb::bool_>(composition)) {
          throw nb::type_error("composition must be an int or sequence of ints, not bool");
        }
        // NumPy arrays expose nb_index (so PyIndex_Check is true for 1-D arrays);
        // treat only Python ints and 0-D integer scalars (e.g. np.int64) as n_sites.
        const bool is_scalar_int =
            nb::isinstance<nb::int_>(composition) ||
            (PyIndex_Check(composition.ptr()) != 0 &&
             (!nb::hasattr(composition, "ndim") || nb::cast<int>(composition.attr("ndim")) == 0));
        if (is_scalar_int) {
          return nb::cast(molsymm::wyckoff_plans(point_group, nb::cast<int>(composition)));
        }
        return nb::cast(
            molsymm::wyckoff_plans(point_group, nb::cast<std::vector<int>>(composition)));
      },
      nb::arg("point_group"),
      nb::arg("composition"));

  m.def(
      "wyckoff_plan",
      [](const std::string& point_group,
         const std::vector<std::string>& site_labels,
         const std::vector<int>& atomic_numbers) {
        return molsymm::wyckoff_plan(point_group, site_labels, atomic_numbers);
      },
      nb::arg("point_group"),
      nb::arg("site_labels"),
      nb::arg("atomic_numbers") = std::vector<int>{});

  m.def(
      "assemble_from_au",
      [](const std::string& point_group,
         const std::vector<int>& numbers,
         const nb::object& positions,
         const std::vector<std::string>& site_labels) {
        return molsymm::assemble_from_au(
            point_group,
            numbers,
            parse_positions(positions, static_cast<int>(numbers.size())),
            site_labels);
      },
      nb::arg("point_group"),
      nb::arg("numbers"),
      nb::arg("positions"),
      nb::arg("site_labels"));

  nb::class_<molsymm::CsmResult>(m, "CsmResult")
      .def_ro("point_group", &molsymm::CsmResult::point_group)
      .def_ro("value", &molsymm::CsmResult::value)
      .def_ro("rmsd", &molsymm::CsmResult::rmsd)
      .def_prop_ro(
          "positions",
          [](const molsymm::CsmResult& r) { return cast_move(positions_to_rows(r.positions)); })
      .def_prop_ro("orientation", [](const molsymm::CsmResult& r) {
        return cast_move(matrix_to_numpy(r.orientation));
      });

  m.def(
      "csm",
      [](const std::vector<int>& numbers,
         const nb::object& positions,
         const std::string& point_group,
         bool mass_weighted,
         int n_orientations,
         int exact_bucket_limit) {
        molsymm::CsmOptions opts;
        opts.mass_weighted = mass_weighted;
        opts.n_orientations = n_orientations;
        opts.exact_bucket_limit = exact_bucket_limit;
        return molsymm::csm(make_molecule(numbers, positions), point_group, opts);
      },
      nb::arg("numbers"),
      nb::arg("positions"),
      nb::arg("point_group"),
      nb::arg("mass_weighted") = false,
      nb::arg("n_orientations") = 64,
      nb::arg("exact_bucket_limit") = 8);
}
