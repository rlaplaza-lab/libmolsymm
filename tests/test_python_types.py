"""Runtime shape checks and mypy-checked call patterns for the Python API."""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING

import numpy as np
import numpy.typing as npt

import molsymm

if TYPE_CHECKING:
    from molsymm import ZMatrixRow

Float64Array = npt.NDArray[np.float64]


def _water() -> tuple[list[int], Float64Array]:
    numbers = [8, 1, 1]
    positions = np.array(
        [
            [0.0, 0.0, 0.1173],
            [0.0, 0.7572, -0.4692],
            [0.0, -0.7572, -0.4692],
        ],
        dtype=np.float64,
    )
    return numbers, positions


def _assert_f64(arr: object, shape: tuple[int, ...]) -> Float64Array:
    assert isinstance(arr, np.ndarray)
    assert arr.dtype == np.float64
    assert arr.shape == shape
    assert arr.flags.c_contiguous
    return arr


def test_analyze_array_returns() -> None:
    assert isinstance(molsymm.__version__, str) and molsymm.__version__ == "3.3.0"
    numbers, positions = _water()
    a = molsymm.analyze(numbers, positions)
    assert a.point_group == "C2v"
    assert a.order == 4
    assert a.atomic_numbers == [8, 1, 1]
    assert isinstance(a.subgroups, list)
    assert isinstance(a.irrep_names, list)

    frame = _assert_f64(a.frame_xyz, (3, 3))
    # Analysis frame splits the H atoms along x (guards column-order bugs).
    assert abs(float(frame[1, 0] - frame[2, 0])) > 0.5
    assert len(a.operations) == a.order
    for op in a.operations:
        _assert_f64(op, (3, 3))


def test_symmetrize_method_and_module() -> None:
    numbers, positions = _water()
    a = molsymm.analyze(numbers, positions)
    rms, xyz = a.symmetrize()
    assert isinstance(rms, float)
    _assert_f64(xyz, (3, 3))

    # --8<-- [start:symmetrize_forces]
    forces = np.array(
        [
            [0.0, 0.0, 0.1],
            [0.05, 0.02, -0.05],
            [0.0, -0.02, -0.05],
        ],
        dtype=np.float64,
    )
    hessian = np.eye(9, dtype=np.float64)
    out = molsymm.symmetrize(
        numbers, positions, "C2v", forces=forces, hessian=hessian, primary=1e-2
    )
    pos = out.positions
    fout = out.forces
    hout = out.hessian
    # --8<-- [end:symmetrize_forces]
    _assert_f64(pos, (3, 3))
    assert fout is not None
    _assert_f64(fout, (3, 3))
    assert hout is not None
    _assert_f64(hout, (9, 9))

    geom = molsymm.symmetrize(numbers, positions, "C2v", primary=1e-2)
    assert geom.forces is None and geom.hessian is None
    _assert_f64(geom.positions, (3, 3))

    flat_out = molsymm.symmetrize(
        numbers, positions, "C2v", forces=forces.reshape(-1), primary=1e-2
    )
    assert flat_out.forces is not None
    _assert_f64(flat_out.forces, (3, 3))


def test_displacements() -> None:
    numbers, positions = _water()
    a = molsymm.analyze(numbers, positions)

    # --8<-- [start:displacements]
    d = a.displacements(step=1e-3)
    plus: list[Float64Array] = d.plus
    minus: list[Float64Array] = d.minus
    assert d.n == len(plus) == len(minus)
    g = d.gradient_from_energies([0.0] * d.n, [0.0] * d.n)
    h = d.hessian_from_gradients(
        [np.zeros(9, dtype=np.float64) for _ in range(d.n)],
        [np.zeros(9, dtype=np.float64) for _ in range(d.n)],
    )
    # --8<-- [end:displacements]
    assert d.step == 1e-3
    for p, m in zip(plus, minus, strict=True):
        _assert_f64(p, (3, 3))
        _assert_f64(m, (3, 3))
    _assert_f64(g, (9,))
    _assert_f64(h, (9, 9))


def test_fragmentation_and_assembly() -> None:
    numbers, positions = _water()
    a = molsymm.analyze(numbers, positions)

    # --8<-- [start:fragmentation]
    frag = a.fragmentation()
    reps: list[int] = frag.representatives
    full = frag.reconstruct(positions[reps])
    # --8<-- [end:fragmentation]
    assert len(frag.free_axes) == len(reps)
    for site_axes in frag.free_axes:
        for axis in site_axes:
            assert len(axis) == 3
    _assert_f64(full, (3, 3))
    assert np.allclose(full, positions, atol=1e-6)

    # --8<-- [start:subgroup_assembly]
    asmbl = a.subgroup_assembly("C2v")
    pieces: list[Float64Array] = [positions[atoms] for atoms in asmbl.pieces]
    rebuilt = asmbl.assemble(pieces)
    # --8<-- [end:subgroup_assembly]
    assert asmbl.subgroup == "C2v"
    site = 0
    for atoms in asmbl.pieces:
        for _ in atoms:
            axes = asmbl.free_axes[site]
            if axes:
                assert len(axes[0]) == 3
            site += 1
    _assert_f64(rebuilt, (3, 3))
    assert np.allclose(rebuilt, positions, atol=1e-6)


def test_wyckoff() -> None:
    # --8<-- [start:wyckoff]
    sites = molsymm.wyckoff_positions("Oh")
    plans = molsymm.wyckoff_plans("Oh", [16, 9, 9, 9, 9, 9, 9])
    a = molsymm.assemble_from_au(
        "Oh",
        [16, 9],
        np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.56]]),
        site_labels=["1a", "6a"],
    )
    frag = a.fragmentation()
    # --8<-- [end:wyckoff]
    assert any(s.label == "1a" and s.degrees_of_freedom == 0 for s in sites)
    assert any(s.label == "6a" and s.multiplicity == 6 for s in sites)
    _assert_f64(sites[0].projector, (3, 3))
    assert sites[0].chamber.ndim == 2 and sites[0].chamber.shape[1] == 3
    assert sites[0].chamber.dtype == np.float64
    assert len(plans) == 1
    assert a.point_group == "Oh"
    assert len(a.atomic_numbers) == 7
    assert len(frag.representatives) == 2
    plan = molsymm.wyckoff_plan("Oh", ["1a", "6a"], [16, 9])
    assert plan.point_group == "Oh" and plan.order == 48
    assert len(plan.orbits) == 2 and plan.orbits[0].label == "1a"
    built = plan.assemble(np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.56]], dtype=np.float64))
    assert built.point_group == "Oh"
    p12 = molsymm.wyckoff_plans("Oh", 12)
    assert len(p12) >= 2
    try:
        molsymm.wyckoff_positions("Cinfv")
        raise AssertionError("expected Cinfv to fail")
    except RuntimeError:
        pass


def test_zmatrix() -> None:
    angle = 104.5 * np.pi / 180.0
    entries: Sequence[ZMatrixRow] = [
        (8,),
        (1, 1, 0.957),
        (1, 1, 0.957, 2, angle),
    ]
    _assert_f64(molsymm.zmatrix_to_xyz(entries), (3, 3))
    assert molsymm.analyze_zmatrix(entries).point_group == "C2v"


def test_select_subgroup() -> None:
    numbers, positions = _water()
    a = molsymm.analyze(numbers, positions)
    a.select_subgroup("Cs")
    assert a.point_group == "Cs" and a.order == 2


def test_csm_types() -> None:
    numbers, positions = _water()
    # --8<-- [start:csm]
    # Full-molecule CSM against candidate groups (standard unweighted S(G) in [0, 100]):
    res_c2v = molsymm.csm(numbers, positions, "C2v")
    res_lin = molsymm.csm(numbers, positions, "Dinfh")
    value: float = res_c2v.value
    nearest = res_lin.positions  # nearest exact Dinfh geometry in the input frame

    # Coordination-polyhedron shape analysis (use identical Z for purely geometric CSM):
    tet = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], dtype=np.float64)
    s_td = molsymm.csm([1, 1, 1, 1], tet, "Td", n_orientations=64).value  # 0.0
    s_d4h = molsymm.csm([1, 1, 1, 1], tet, "D4h", n_orientations=64).value  # 100/3 ≈ 33.33
    # --8<-- [end:csm]
    assert res_c2v.point_group == "C2v"
    assert isinstance(value, float) and value < 1e-8
    assert isinstance(res_c2v.rmsd, float) and res_c2v.rmsd < 1e-8
    assert res_lin.value > 1.0
    assert s_td < 1e-8 and abs(s_d4h - 100.0 / 3.0) < 1e-4
    _assert_f64(nearest, (3, 3))
    _assert_f64(res_c2v.orientation, (3, 3))


if __name__ == "__main__":
    test_analyze_array_returns()
    test_symmetrize_method_and_module()
    test_displacements()
    test_fragmentation_and_assembly()
    test_wyckoff()
    test_zmatrix()
    test_select_subgroup()
    test_csm_types()
    print("python types ok")
