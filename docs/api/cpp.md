# C++ API

Shared conventions (units, frames, indices) are on the
[home page](../index.md).

```cpp
#include "molsymm/molsymm.hpp"
```

Umbrella header re-exports `analysis`, `csm`, `displacement`, `fragment`,
`molecule`, `types`, `wyckoff`, `zmatrix`, `masses`, and `error`.

CMake consumers link against `molsymm::molsymm` (requires C++20 and Eigen 3.4+):

```cmake
find_package(Molsymm REQUIRED) # lowercase find_package(molsymm) also works
target_link_libraries(my_app PRIVATE molsymm::molsymm)
```

## Core types

| Type | Role |
| --- | --- |
| `Molecule` | Atoms with atomic number, position, mass; ctors from flat `xyz` or `3×N` Eigen matrix |
| `Tolerances` | `primary` (Å, default `1e-3`), `angle`, `inertia`, `max_axis_order`, `max_group_order` |
| `Analysis` | Result of `analyze`: `point_group`, `order`, `symmetry_number`, frame/original molecules, `equivalence_sets`, `operations`, `character_table`, `subgroups`, `rmsd`; `select_subgroup`, `symmetrize` (updates `molecule` in analysis frame), `frame_to_input` |
| `Symmetrized` | Result of `symmetrize(...)`: `rmsd`, `positions` (input frame), optional `forces` (`3N`), `hessian` (`3N×3N`) |
| `CsmOptions` / `CsmResult` | Options (`mass_weighted`, `n_orientations`, `exact_bucket_limit`) and result of `csm(...)`: `point_group`, `value` (`[0, 100]`), `rmsd`, `center`, `orientation`, `positions` (input frame), `operations` |
| `DisplacementSet` | Symmetry-reduced `plus`/`minus` geometries (input frame), `gradient_from_energies`, `hessian_from_gradients` |
| `Fragmentation` / `SubgroupAssembly` | Asymmetric-unit `representatives`, `copies`, `sites` (`free_axes`), and subgroup `pieces` |
| `WyckoffSite` / `WyckoffPlan` | Cotton-frame special-position metadata (`projector`, `chamber`) and constructive `assemble` |
| `ZMatrixAtom` | One Z-matrix row (1-based indices; Å / radians) |

## Workflow functions

| Function | Description |
| --- | --- |
| `analyze(mol, tol={})` | Detect point group → `Analysis` |
| `molecule_from_zmatrix(rows)` / `zmatrix_positions(rows)` | Z-matrix → `Molecule` / positions |
| `symmetrize(mol, point_group, forces*, hessian*, tol={})` | One-shot project → `Symmetrized` |
| `csm(mol, point_group, options={})` | Continuous symmetry measure `S(G)` for any point group → `CsmResult` |
| `unique_displacements(analysis, step=1e-3)` | → `DisplacementSet` with `plus` / `minus` |
| `fragmentation(analysis)` / `reconstruct(frag, reps)` | Asymmetric unit ↔ full molecule |
| `subgroup_assembly(analysis, name)` / `assemble(asm, pieces)` | Lower-symmetry assembly |
| `wyckoff_positions` / `wyckoff_plans` / `wyckoff_plan` / `assemble_from_au` | Group + site plan → `Analysis` |

Finite groups only (Cotton frame). `WyckoffPlan::assemble` returns an `Analysis`
usable with `fragmentation` / `subgroup_assembly`.

`DisplacementSet` provides `gradient_from_energies` and `hessian_from_gradients`.
`Symmetrized` holds `rmsd`, `positions` (input frame), optional `forces` / `hessian`.

C++-only helpers (not wrapped in other bindings): `symmetrize_gradient`,
`symmetrize_hessian`, `project_external`, `center_of_mass`, `inertia_tensor`,
`atomic_mass`.

```cpp
molsymm::Analysis a = molsymm::analyze(molsymm::Molecule(/*Z*/, /*xyz flat*/));
a.select_subgroup("C2v");
a.symmetrize();
auto frag = molsymm::fragmentation(a);
molsymm::Molecule full = molsymm::reconstruct(frag, reps);

auto built = molsymm::assemble_from_au(
    "Oh", {16, 9}, {molsymm::Vec3::Zero(), molsymm::Vec3(0, 0, 1.56)}, {"1a", "6a"});
auto measure = molsymm::csm(built.original, "D4h");
```
