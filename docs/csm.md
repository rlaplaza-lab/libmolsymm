# Continuous Symmetry Measures

`libmolsymm` computes the **Continuous Symmetry Measure** (CSM) `S(G)` of
Avnir and Zabrodsky for any finite Schönflies point group (`C1`, `Cs`, `Ci`,
`Cn`, `Cnv`, `Cnh`, `Dn`, `Dnh`, `Dnd`, `Sn`, `T`, `Td`, `Th`, `O`, `Oh`, `I`,
`Ih`) as well as the infinite groups `Cinfv`, `Dinfh`, and `Kh`.

## Definition

Given atomic positions `p_i` (`i = 1..N`) and weights `w_i` with weighted
centroid `c = sum(w_i * p_i) / sum(w_i)`:

```text
S(G) = 100 * sum_i w_i * ||p_i - p_hat_i||^2 / sum_i w_i * ||p_i - c||^2
```

where `p_hat` is the nearest exact `G`-symmetric geometry, minimized jointly
over all proper 3D orientations `Q in SO(3)` and all element-preserving group
actions `pi: G -> S_N`:

- `S(G) = 0` when the structure already has exact `G` symmetry (or a supergroup
  of `G`).
- `S(G) = 100` when the nearest `G`-symmetric projection collapses every atom
  onto the centroid (for example `S(Kh) = 100` for any multi-atom molecule).
- `S(G)` is **dimensionless and scale-invariant**: multiplying all coordinates
  by a constant leaves `S(G)` unchanged while scaling `rmsd` proportionally.
- **Subgroup monotonicity**: if `H` is a subgroup of `G`, then exact optima
  satisfy `0 = S(C1) <= S(H) <= S(G) <= 100`.

Useful analytical reference values:

| Input geometry | Target `G` | Exact `S(G)` |
| --- | --- | --- |
| Regular tetrahedron (4 equivalent vertices) | `D4h` | `100 / 3 = 33.3333` |
| Regular square (4 equivalent vertices) | `Td` | `100 / 3 = 33.3333` |
| Regular octahedron (6 equivalent vertices) | `D3h` | `100 / 6 = 16.6667` |

## Evaluating CSMs Properly

### 1. Unweighted vs. mass-weighted

Standard Avnir-Zabrodsky CSMs (and literature values from SHAPE/CSM tools) are
**unweighted** (`w_i = 1`, centered at the geometric centroid). This is the
default (`mass_weighted=False` in Python/C++, `mass_weighted=0` in C,
`mass_weighted=.false.` in Fortran).

Enable `mass_weighted=True` only when you specifically want center-of-mass
centering, mass-weighted deviations, and isotope separation (e.g. distinguishing
`H` from `D` via custom masses).

### 2. Full-molecule vs. coordination-polyhedron CSMs

Symmetry permutations only map atoms with the **same atomic number** (and the
same mass within tolerance when `mass_weighted=True`):

- **Full-molecule CSM**: pass the molecule's real atomic numbers. Every atom
  must map onto an atom of the same element under `G`.
- **Geometric shape / coordination-polyhedron CSM**: for a heteroleptic complex
  `[ML2L'2]` where you want purely geometric distortion from `Td` or `D4h`
  regardless of donor identity, extract the coordination shell and pass
  identical placeholder atomic numbers for all donor vertices (e.g.
  `[1, 1, 1, 1]`). Including a central metal atom with its own atomic number is
  optional: if it sits at the centroid it contributes `0` to both numerator and
  denominator, whereas an off-center metal shifts the centroid and increases
  `S(G)`.

### 3. Interpreting `value`, `rmsd`, `positions`, and `orientation`

| Field | Meaning |
| --- | --- |
| `value` | Continuous symmetry measure `S(G)` in `[0, 100]` |
| `rmsd` | Root-mean-square deviation `sqrt(sum(w_i * ||p_i - p_hat_i||^2) / sum(w_i))` in Å |
| `positions` | Nearest exact `G`-symmetric geometry `p_hat` in the **original input frame** |
| `orientation` | Proper `3x3` rotation (`det = +1`) mapping centered input `p - c` into the canonical Cotton frame of `G` |
| `operations` *(C++)* | Exact `G` operations in the centered input frame with atom permutations (empty for `Cinfv`, `Dinfh`, `Kh`) |

Because `S(G) = 0` holds for any supergroup of `G` (for instance, a regular
octahedron has `S(D4h) = 0` as well as `S(Oh) = 0`), evaluate a set of
candidate point groups (e.g. `Td` vs. `D4h`, or a subgroup chain) rather than a
single group in isolation. Re-analyzing `positions` with `analyze` yields `G`
(or a supergroup) whenever the projected atoms remain distinct.

### 4. Tuning accuracy and speed

| Option | Default | Guidance |
| --- | --- | --- |
| `n_orientations` | `64` | Deterministic orientation multi-start budget (`S^2` Fibonacci hemisphere for `Cs`, `C2`, `Cn`, `Sn`, `Dinfh`; `SO(3)` Super-Fibonacci grid plus principal inertia frames for higher groups). Raise to `128`-`256` for strongly distorted molecules or large symmetric clusters whose inertia axes do not align with the target symmetry frame. |
| `exact_bucket_limit` | `8` | Maximum single-species atom count for exact Wyckoff-orbit branch-and-bound during refinement (capped internally at `12`). Larger same-element buckets use Hungarian generator matching + Wyckoff-coset packing + 2-opt local search. Set `0` for fast heuristic screening on large molecules. |

Special cases handled directly:

- `C1`, `Cinfv`, `Kh`: closed-form analytic solutions (no multi-start needed).
- `Ci`: exact minimum-weight involution (bitmask DP for same-element buckets up
  to 16 atoms; Hungarian cycle decomposition + local search above 16).
- `Cs`, `C2`, `Dinfh`: multi-start on `S^2` alternating exact involution /
  1D pairing with exact `3x3` eigenvector orientation updates.
- Higher finite groups: deterministic `SO(3)` multi-start alternating
  Wyckoff-orbit homomorphism search with damped Riemannian Newton refinement on
  `SO(3)`.

## Examples

### Python

```python
--8<-- "tests/test_python_types.py:csm"
```

### C++

```cpp
#include "molsymm/molsymm.hpp"

molsymm::Molecule mol(z, xyz);
molsymm::CsmOptions opts;
opts.n_orientations = 128; // higher multi-start budget for distorted geometries

auto td = molsymm::csm(mol, "Td", opts);
auto d4h = molsymm::csm(mol, "D4h", opts);
// td.value in [0, 100], td.rmsd (Å), td.positions (input frame), td.orientation (3x3)
```

### C

```c
double value = 0.0, rmsd = 0.0;
double xyz_proj[3 * N];
double orient[9];
/* mass_weighted=0 (unweighted), n_orientations=0 (default 64); optional outputs may be NULL */
if (molsymm_csm(z, xyz, N, "D4h", 0, 0, &value, &rmsd, xyz_proj, orient) != 0) {
  fprintf(stderr, "csm error: %s\n", molsymm_last_error());
}
```

### Fortran

```fortran
real(c_double) :: csm_val, csm_rmsd, xyz_proj(3, n)
integer(c_int) :: status

call ms_csm(z, xyz, "D4h", csm_val, status, rmsd=csm_rmsd, xyz_out=xyz_proj, &
            mass_weighted=.false., n_orientations=128)
```
