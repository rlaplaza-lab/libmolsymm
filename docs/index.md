# libmolsymm

Point-group detection, character tables, subgroups, symmetrization,
continuous symmetry measures, asymmetric-unit reconstruction, constructive
Wyckoff assembly from a group label and site plan, and symmetry-reduced
finite-difference displacements.
C++20 core with C, Python, and Fortran bindings.

API reference: [Python](api/python.md), [C++](api/cpp.md), [C](api/c.md),
[Fortran](api/fortran.md). See the
[Continuous Symmetry Measures guide](csm.md) for evaluating `S(G)` properly
(conventions, coordination polyhedra, and solver options). Quickstarts live in
the [README](https://github.com/rlaplaza-lab/libmolsymm#readme).

## Install

```bash
pip install libmolsymm
```

From source (CMake):

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DMOLSYMM_BUILD_PYTHON=ON -DMOLSYMM_BUILD_FORTRAN=ON
cmake --build build -j && ctest --test-dir build --output-on-failure
```

The PyPI package is `libmolsymm`; the Python import name is `molsymm`.
The CMake package name is `Molsymm` (lowercase `molsymm` is also accepted); the
`pkg-config` package name is `molsymm`.

## Conventions

| Topic | Rule |
| --- | --- |
| Coordinates | Ångströms |
| Z-matrix angles | Radians |
| Z-matrix indices | 1-based; `0` means unused |
| Fortran atom / displacement / Wyckoff indices | 1-based (representatives, copies, pieces, displacements, sites, plans) |
| Python positions | Prefer `(n, 3)`; `(3, n)` is also accepted when `n != 3` (`(3, 3)` is always `(n=3, 3)`) |
| C `xyz` | Flat length `3*n` (`x0,y0,z0,…`) |
| Fortran `xyz` | Shape `(3, n)` |
| Primary tolerance | Default `1e-3` Å (geometry / equivalence) |
| Character tables | Real Mulliken form; cyclic/`Sn`/`Cnh` (folded base) and `T`/`Th` fold complex-conjugate `E` pairs into one 2D row, so `Σ dim²` ≠ group order there |

Analysis places the molecule in a Cotton / principal-axis frame with the
center of mass at the origin (`Analysis::symmetrize()` in C++ updates
`Analysis::molecule` in that frame; map back via `frame_to_input`). One-shot
`symmetrize`, `csm`, C/Python/Fortran `symmetrize`, displacement, and
reconstruct outputs are returned in the **original input frame**.

## Errors

| Binding | Behavior |
| --- | --- |
| C++ / Python | Throws `molsymm::Error` / a Python exception |
| C | Status `0` is success; message via `molsymm_last_error()` |
| Fortran | Check `status`; message via `ms_last_error()` |
