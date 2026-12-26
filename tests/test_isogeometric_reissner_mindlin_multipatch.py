"""Joined isogeometric Reissner-Mindlin patches: seams, kinks and junctions by shared rotations."""

import numpy as np
import pytest

from laminate_constitutive_model import Laminate, create_default_library
from shell_fem.processing.isogeometric import (
    KirchhoffLovePatch,
    KirchhoffLoveShell,
    ReissnerMindlinPatch,
    ReissnerMindlinShell,
)
from shell_fem.verification.blade_benchmarks import E, L, NU, R, RHO, T
from shell_fem.verification.shell_benchmarks import isotropic_laminate
from test_isogeometric_multipatch import arc, flat

STEEL = isotropic_laminate(E, NU, T, density=RHO)
G = E / (2.0 * (1.0 + NU))


def ring(shell, patches, sol):
    """Tip displacements and positions round the section."""
    pts = [(k, s) for k in range(len(patches)) for s in np.linspace(0.0, 1.0, 9)[:-1]]
    u = np.array([sol.displacement(k, s, 1.0) for k, s in pts])
    x = np.array([patches[k].surface.derivatives(s, 1.0)["x"] for k, s in pts])
    return x, u


def tube(n_patches, around, along, case):
    patches = [ReissnerMindlinPatch(arc(2 * np.pi * k / n_patches, 2 * np.pi * (k + 1) / n_patches), STEEL,
                                    spans=(around, along), material_axis=(0, 0, 1)) for k in range(n_patches)]
    for p in patches:
        p.clamp("t0")
        if case == "bending":
            p.add_area_load(np.array([0.0, 1000.0 / (2 * np.pi * R), 0.0]))
        else:  # a torque of 1 kN m per metre as a shear flow
            p.add_area_load(lambda x: 1000.0 / (2 * np.pi * R * R) * np.array([-x[1], x[0], 0.0]) / np.hypot(x[0], x[1]))
    shell = ReissnerMindlinShell(patches).connect()
    x, u = ring(shell, patches, shell.solve())
    if case == "bending":
        return float(u[:, 1].mean()), shell
    return float(np.mean((x[:, 0] * u[:, 1] - x[:, 1] * u[:, 0]) / R ** 2)), shell


def test_split_plate_matches_one_patch():
    lam = Laminate.from_angles(create_default_library().get("T300/5208"), [0, 90, 90, 0], 0.25e-3)
    one = ReissnerMindlinPatch(flat((0, 0, 0), (1, 0, 0), (0, 1, 0)), lam, spans=8)
    one.clamp("s0").add_pressure(100.0)
    left = ReissnerMindlinPatch(flat((0, 0, 0), (0.5, 0, 0), (0, 1, 0)), lam, spans=(4, 8))
    right = ReissnerMindlinPatch(flat((0.5, 0, 0), (1, 0, 0), (0.5, 1, 0)), lam, spans=(4, 8))
    left.clamp("s0").add_pressure(100.0)
    right.add_pressure(100.0)
    shell = ReissnerMindlinShell([left, right]).connect()
    assert len(shell.seams) == 1
    assert shell.n_dof == 6 * (left.n_control + right.n_control - left.shape[1])
    sol = shell.solve()
    w = one.solve().displacement(1.0, 0.5)[2]
    assert sol.displacement(1, 1.0, 0.5)[2] == pytest.approx(w, rel=1e-3)
    # the seam shares the rotation: no kink in the slope across it
    assert sol.rotation(0, 1.0, 0.5) == pytest.approx(sol.rotation(1, 0.0, 0.5), abs=1e-12)
    N, M, Q, _ = sol.resultants(0, 0.5, 0.5)
    assert abs(M[0]) == pytest.approx(100.0 * 0.75 ** 2 / 2, rel=2e-2)


def test_patched_tube_matches_the_closed_patch_and_beam_theory():
    v4, shell = tube(4, 4, 8, "bending")
    v1, _ = tube(1, 16, 8, "bending")  # one patch closed on itself by a seam
    assert len(shell.seams) == 4
    assert v4 == pytest.approx(v1, rel=1e-6)
    EI, kGA = np.pi * R ** 3 * T * E, 0.5 * 2 * np.pi * R * T * G
    assert v4 == pytest.approx(1000.0 * L ** 4 / (8 * EI) + 1000.0 * L ** 2 / (2 * kGA), rel=0.01)
    twist, _ = tube(4, 4, 8, "torsion")
    assert twist == pytest.approx(1000.0 * L ** 2 / (2 * G * 2 * np.pi * R ** 3 * T), rel=1e-3)


def test_kinked_box_in_torsion_matches_bredt():
    a = 0.5
    corners = [(a / 2, -a / 2), (a / 2, a / 2), (-a / 2, a / 2), (-a / 2, -a / 2)]
    patches = []
    for k in range(4):
        (x0, y0), (x1, y1) = corners[k], corners[(k + 1) % 4]
        p = ReissnerMindlinPatch(flat((x0, y0, 0), (x1, y1, 0), (x0, y0, L)), STEEL, spans=(4, 8), material_axis=(0, 0, 1))
        tangent = np.array([x1 - x0, y1 - y0, 0.0]) / a
        p.clamp("t0").add_area_load(1000.0 / (2 * a * a) * tangent)  # shear flow m / (2 A)
        patches.append(p)
    shell = ReissnerMindlinShell(patches).connect()
    assert len(shell.seams) == 4
    x, u = ring(shell, patches, shell.solve())
    twist = np.sum(x[:, 0] * u[:, 1] - x[:, 1] * u[:, 0]) / np.sum(x[:, 0] ** 2 + x[:, 1] ** 2)
    assert twist == pytest.approx(1000.0 * L ** 2 / (2 * G * a ** 3 * T), rel=0.01)  # Bredt: J = 4 A^2 t / perimeter


@pytest.mark.parametrize("options", [{}, {"membrane": "standard", "shear": "standard"}], ids=["projected", "standard"])
def test_junction_keeps_only_rigid_modes_without_a_penalty(options):
    """A T of three plates on one line: the shared rotations hold the web's angle."""
    web = flat((0, 0, 0), (0, -0.3, 0), (0, 0, 1))
    left = flat((-0.4, 0, 0), (0, 0, 0), (-0.4, 0, 1))
    right = flat((0, 0, 0), (0.4, 0, 0), (0, 0, 1))
    patches = [ReissnerMindlinPatch(s, STEEL, spans=(2, 3), material_axis=(0, 0, 1), **options) for s in (left, right, web)]
    shell = ReissnerMindlinShell(patches).connect()
    assert len(shell.seams) == 2
    rows, cols, vals = shell.stiffness_triplets()
    K = np.zeros((shell.n_dof, shell.n_dof))
    np.add.at(K, (rows, cols), vals)
    eig = np.linalg.eigvalsh(K)
    assert int(np.sum(eig < 1e-11 * eig.max())) == 6
    assert eig[6] > 1e-10 * eig.max()


def test_shells_refuse_the_other_theory_s_patches():
    kl = KirchhoffLovePatch(flat((0, 0, 0), (1, 0, 0), (0, 1, 0)), STEEL, spans=2)
    rm = ReissnerMindlinPatch(flat((0, 0, 0), (1, 0, 0), (0, 1, 0)), STEEL, spans=2)
    with pytest.raises(TypeError, match="joins ReissnerMindlinPatch"):
        ReissnerMindlinShell([kl])
    with pytest.raises(TypeError, match="joins KirchhoffLovePatch"):
        KirchhoffLoveShell([rm])


def test_kernel_blade_matches_the_quad8_blade_in_bending():
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

    from shell_fem.processing.isogeometric import KernelBladeReissnerMindlinShell, KernelBladeShell

    stations = [Station(0.0, 1.0, Airfoil.naca4("0030"), pitch_axis=0.3, twist=10.0),
                Station(10.0, 0.4, Airfoil.naca4("0015"), pitch_axis=0.3, twist=0.0)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.003, pitch_axis=0.3, spar_cap_thickness=0.008,
                        shear_web_thickness=0.002, web_positions=(0.18, 0.48), trailing_edge="pinch")
    lib = create_default_library()
    glass, carbon = lib.get("E-glass/epoxy"), lib.get("T300/5208")
    laminates = {"skin": Laminate.from_angles(glass, [0, 45, -45, -45, 45, 0], 0.5e-3),
                 "web": Laminate.from_angles(glass, [45, -45, -45, 45], 0.5e-3),
                 "cap": Laminate.from_angles(carbon, [0] * 16, 0.5e-3)}
    zs = np.linspace(0.0, 10.0, 21)
    shell = KernelBladeReissnerMindlinShell(geo, laminates, zs, 10, 0.2)
    assert len(shell.patches) == 8 and len(shell.seams) == 10
    assert shell.n_dof == 2 * KernelBladeShell(geo, laminates, zs, 10, 0.2).n_dof
    assert shell.patch("spar_cap_suction_surface").laminate.offset == pytest.approx(-0.004)
    sol = shell.clamp_root().add_traction((0.0, 1000.0, 0.0), kinds=("skin", "cap")).solve()
    corner = [(k, s) for k, p in enumerate(shell.patches) if shell.kinds[shell.names[k]] == "cap" for s in (0.0, 1.0)]
    v = np.mean([sol.displacement(k, s, 1.0)[1] for k, s in corner])
    assert v == pytest.approx(0.1769, rel=2e-3)  # example 34: the curved Quad8 mesh gives 0.17690
