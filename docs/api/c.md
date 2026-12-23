# C API

Shared conventions (units, frames, indices) are on the
[home page](../index.md).

```c
#include "molsymm/molsymm.h"
```

Opaque handles: `molsymm_analysis*`, `molsymm_displacements*`,
`molsymm_fragmentation*`, `molsymm_assembly*`, `molsymm_wyckoff_table*`,
`molsymm_wyckoff_plans*`. Status `0` is success (`-1` on error, including when a
`char*` buffer is too small for the null-terminated string; handle output
pointers are nulled on failure); `molsymm_last_error()` returns the last
thread-local message. Free with `molsymm_free`, `molsymm_free_displacements`,
`molsymm_free_fragmentation`, `molsymm_free_assembly`,
`molsymm_free_wyckoff_table`, or `molsymm_free_wyckoff_plans`.

## Analyze and query

| Function | Description |
| --- | --- |
| `molsymm_analyze(z, xyz, n, primary, &out)` | Analyze Cartesian geometry |
| `molsymm_analyze_zmatrix(rows, n, primary, &out)` | Analyze Z-matrix |
| `molsymm_zmatrix_to_xyz(rows, n, xyz_out)` | Z-matrix → flat `xyz` |
| `molsymm_point_group` / `molsymm_order` / `molsymm_symmetry_number` / `molsymm_rmsd` | Metadata |
| `molsymm_n_atoms` / `molsymm_n_operations` / `molsymm_operation_matrix` | Geometry / ops |
| `molsymm_n_irreps` / `molsymm_irrep_name` | Character table labels |
| `molsymm_n_subgroups` / `molsymm_subgroup_name` / `molsymm_select_subgroup` | Subgroups |
| `molsymm_symmetrize(a, &rmsd, xyz_out)` | Symmetrize analysis geometry |
| `molsymm_symmetrize_data(...)` | One-shot geometry ± forces ± Hessian |
| `molsymm_csm(z, xyz, n, pg, mass_weighted, n_orientations, &value, rmsd_out, xyz_out, orient_out)` | Continuous symmetry measure `S(G)` in `[0, 100]` |

`molsymm_symmetrize_data`: `xyz` / `forces` length `3*n`; `hessian` row-major
`3n×3n`. Pass `NULL` to skip optional arrays.
`molsymm_csm`: `mass_weighted` is `0` (standard unweighted) or non-zero; pass
`n_orientations <= 0` for the default (`64`). `rmsd_out`, `xyz_out` (`3*n`,
input frame), and `orient_out` (row-major `3×3`) may be `NULL`.

## Displacements

| Function | Description |
| --- | --- |
| `molsymm_unique_displacements(a, step, &out)` | Build set |
| `molsymm_n_displacements` / `molsymm_displacement_n_atoms` / `molsymm_displacement_atom` / `molsymm_displacement_direction` / `molsymm_displacement_preserved` | Metadata |
| `molsymm_displacement_geometry(d, index, plus, xyz_out)` | `plus≠0` → +, else − |
| `molsymm_gradient_from_energies` / `molsymm_hessian_from_gradients` | FD assembly |

## Fragmentation and assembly

| Function | Description |
| --- | --- |
| `molsymm_make_fragmentation` / `molsymm_n_representatives` / `molsymm_representative_atom` / `molsymm_n_copies` / `molsymm_copy_n_atoms` / `molsymm_copy_atoms` / `molsymm_fragment_mask` / `molsymm_n_free_axes` / `molsymm_free_axis` / `molsymm_reconstruct` | Asymmetric unit |
| `molsymm_subgroup_assembly` / `molsymm_assembly_n_pieces` / `molsymm_assembly_n_atoms` / `molsymm_assembly_piece_n_atoms` / `molsymm_assembly_piece_atoms` / `molsymm_assembly_n_free_axes` / `molsymm_assembly_free_axis` / `molsymm_assemble` | Subgroup rebuild |
| `molsymm_wyckoff_positions` / `molsymm_wyckoff_n_sites` / `molsymm_wyckoff_site_label` / `molsymm_wyckoff_site_symmetry` / `molsymm_wyckoff_site_multiplicity` / `molsymm_wyckoff_site_dof` | Special positions |
| `molsymm_wyckoff_plans_composition` / `molsymm_wyckoff_plans_nsites` / `molsymm_wyckoff_n_plans` / `molsymm_wyckoff_plan_n_orbits` / `molsymm_wyckoff_plan_orbit_label` / `molsymm_wyckoff_plan_orbit_z` | Orbit plans |
| `molsymm_assemble_from_au` | Group + AU → `molsymm_analysis*` |

`rep_xyz` for reconstruct is `3 * n_rep`. `piece_xyz` for assemble is the
concatenated piece coordinates. `au_xyz` for `assemble_from_au` is `3 * n_orbits`;
`site_labels` is an array of `n_orbits` C strings.
