"""Joined isogeometric Kirchhoff-Love patches: seams, kinks, junctions and the penalty clamp."""

import numpy as np
import pytest

from laminate_constitutive_model import Laminate, create_default_library
from shell_fem.processing.isogeometric import KirchhoffLovePatch, KirchhoffLoveShell, ParametricSurface, Seam
from shell_fem.verification.blade_benchmarks import E, L, NU, R, RHO, T
from shell_fem.verification.shell_benchmarks import isotropic_laminate

STEEL = isotropic_laminate(E, NU, T, density=RHO)
G = E / (2.0 * (1.0 + NU))


def flat(p0, p1, p2):
    """The parallelogram p0 + s (p1 - p0) + t (p2 - p0)."""
    p0, p1, p2 = (np.asarray(p, float) for p in (p0, p1, p2))
    zero = np.zeros(3)

    def d(s, t):
        return {"x": p0 + s * (p1 - p0) + t * (p2 - p0), "x_s": p1 - p0, "x_t": p2 - p0,
                "x_ss": zero, "x_st": zero, "x_tt": zero}

    return ParametricSurface(None, d)


def arc(a0, a1):
    """Part of the tube of radius R from angle a0 to a1, along z from 0 to L."""
    def d(s, t):
        a, da = a0 + (a1 - a0) * s, a1 - a0
        c, sn = np.cos(a), np.sin(a)
        return {"x": np.array([R * c, R * sn, L * t]), "x_s": np.array([-R * sn * da, R * c * da, 0.0]),
                "x_t": np.array([0.0, 0.0, L]), "x_ss": np.array([-R * c * da * da, -R * sn * da * da, 0.0]),
                "x_st": np.zeros(3), "x_tt": np.zeros(3)}

    return ParametricSurface(None, d)


def tube(n_patches, around, along, case):
    patches = [KirchhoffLovePatch(arc(2 * np.pi * k / n_patches, 2 * np.pi * (k + 1) / n_patches), STEEL,
                                  spans=(around, along), material_axis=(0, 0, 1)) for k in range(n_patches)]
    for p in patches:
        p.clamp("t0")
        if case == "bending":
            p.add_area_load(np.array([0.0, 1000.0 / (2 * np.pi * R), 0.0]))
        else:  # a torque of 1 kN m per metre as a shear flow
            p.add_area_load(lambda x: 1000.0 / (2 * np.pi * R * R) * np.array([-x[1], x[0], 0.0]) / np.hypot(x[0], x[1]))
    shell = KirchhoffLoveShell(patches).connect()
    sol = shell.solve()
    pts = [(k, s) for k in range(n_patches) for s in np.linspace(0.0, 1.0, 9)[:-1]]
    u = np.array([sol.displacement(k, s, 1.0) for k, s in pts])
    x = np.array([patches[k].surface.derivatives(s, 1.0)["x"] for k, s in pts])
    if case == "bending":
        return float(u[:, 1].mean()), shell
    return float(np.mean((x[:, 0] * u[:, 1] - x[:, 1] * u[:, 0]) / R ** 2)), shell


def test_split_plate_matches_one_patch():
    lam = Laminate.from_angles(create_default_library().get("T300/5208"), [0, 90, 90, 0], 0.25e-3)
    one = KirchhoffLovePatch(flat((0, 0, 0), (1, 0, 0), (0, 1, 0)), lam, spans=8)
    for edge in ("s0", "s1", "t0", "t1"):
        one.fix(edge)
    one.add_pressure(1000.0)
    w = one.solve().displacement(0.5, 0.5)[2]

    halves = [KirchhoffLovePatch(flat((x0, 0, 0), (x0 + 0.5, 0, 0), (x0, 1, 0)), lam, spans=(4, 8)) for x0 in (0.0, 0.5)]
    halves[0].fix("s0")
    halves[1].fix("s1")
    for p in halves:
        p.fix("t0").fix("t1").add_pressure(1000.0)
    shell = KirchhoffLoveShell(halves).connect()
    assert shell.seams == [Seam(0, "s1", 1, "s0", False)]
    sol = shell.solve()
    assert sol.displacement(0, 1.0, 0.5) == pytest.approx(sol.displacement(1, 0.0, 0.5))
    assert sol.displacement(0, 1.0, 0.5)[2] == pytest.approx(w, rel=1e-3)


def test_patched_tube_matches_the_closed_patch_and_beam_theory():
    v4, shell = tube(4, 4, 8, "bending")
    v1, _ = tube(1, 16, 8, "bending")  # one patch closed on itself by a seam
    assert len(shell.seams) == 4
    assert v4 == pytest.approx(v1, rel=1e-6)
    EI, kGA = np.pi * R ** 3 * T * E, 0.5 * 2 * np.pi * R * T * G
    # wall shear is membrane in a Kirchhoff-Love shell, so the beam's shear term is in it
    assert v4 == pytest.approx(1000.0 * L ** 4 / (8 * EI) + 1000.0 * L ** 2 / (2 * kGA), rel=0.01)
    twist, _ = tube(4, 4, 8, "torsion")
    assert twist == pytest.approx(1000.0 * L ** 2 / (2 * G * 2 * np.pi * R ** 3 * T), rel=1e-3)


def test_kinked_box_in_torsion_matches_bredt():
    a = 0.5
    corners = [(a / 2, -a / 2), (a / 2, a / 2), (-a / 2, a / 2), (-a / 2, -a / 2)]
    patches = []
    for k in range(4):
        (x0, y0), (x1, y1) = corners[k], corners[(k + 1) % 4]
        p = KirchhoffLovePatch(flat((x0, y0, 0), (x1, y1, 0), (x0, y0, L)), STEEL, spans=(4, 8), material_axis=(0, 0, 1))
        tangent = np.array([x1 - x0, y1 - y0, 0.0]) / a
        p.clamp("t0").add_area_load(1000.0 / (2 * a * a) * tangent)  # shear flow m / (2 A)
        patches.append(p)
    shell = KirchhoffLoveShell(patches).connect()
    assert len(shell.seams) == 4
    sol = shell.solve()
    pts = [(k, s) for k in range(4) for s in np.linspace(0.0, 1.0, 9)[:-1]]
    u = np.array([sol.displacement(k, s, 1.0) for k, s in pts])
    x = np.array([patches[k].surface.derivatives(s, 1.0)["x"] for k, s in pts])
    twist = np.sum(x[:, 0] * u[:, 1] - x[:, 1] * u[:, 0]) / np.sum(x[:, 0] ** 2 + x[:, 1] ** 2)
    J = a ** 3 * T  # Bredt: 4 A^2 t / perimeter
    assert twist == pytest.approx(1000.0 * L ** 2 / (2 * G * J), rel=0.01)


def test_junction_keeps_only_rigid_modes():
    """A T of three plates on one line: without the rotation penalty the web would hinge."""
    web = flat((0, 0, 0), (0, -0.3, 0), (0, 0, 1))
    left = flat((-0.4, 0, 0), (0, 0, 0), (-0.4, 0, 1))
    right = flat((0, 0, 0), (0.4, 0, 0), (0, 0, 1))
    patches = [KirchhoffLovePatch(s, STEEL, spans=(2, 3), material_axis=(0, 0, 1), membrane="standard")
               for s in (left, right, web)]
    shell = KirchhoffLoveShell(patches).connect()
    assert len(shell.seams) == 2  # left|right and left|web on the one junction line
    rows, cols, vals = shell.stiffness_triplets()
    K = np.zeros((shell.n_dof, shell.n_dof))
    np.add.at(K, (rows, cols), vals)
    eig = np.linalg.eigvalsh(K)
    assert int(np.sum(eig < 1e-8 * eig.max())) == 6
    unpenalised = KirchhoffLoveShell(patches, alpha=0.0).connect()
    rows, cols, vals = unpenalised.stiffness_triplets()
    K0 = np.zeros((unpenalised.n_dof, unpenalised.n_dof))
    np.add.at(K0, (rows, cols), vals)
    eig0 = np.linalg.eigvalsh(K0)
    assert int(np.sum(eig0 < 1e-8 * eig0.max())) > 6


def test_penalty_clamp_leaves_the_membrane_free():
    """The tube converges from the first span count: holding the whole second row did not."""
    v8, _ = tube(1, 16, 8, "bending")
    v16, _ = tube(1, 16, 16, "bending")
    assert v8 == pytest.approx(v16, rel=2e-3)


def test_seam_checks():
    lam = STEEL
    a = KirchhoffLovePatch(flat((0, 0, 0), (1, 0, 0), (0, 1, 0)), lam, spans=(2, 4))
    b = KirchhoffLovePatch(flat((1, 0, 0), (2, 0, 0), (1, 1, 0)), lam, spans=(2, 3))
    c = KirchhoffLovePatch(flat((5, 0, 0), (6, 0, 0), (5, 1, 0)), lam, spans=(2, 4))
    with pytest.raises(ValueError, match="different splines"):
        KirchhoffLoveShell([a, b]).couple(0, "s1", 1, "s0")
    with pytest.raises(ValueError, match="do not meet"):
        KirchhoffLoveShell([a, c]).couple(0, "s1", 1, "s0")
    with pytest.raises(ValueError, match="edges must be"):
        KirchhoffLoveShell([a, c]).couple(0, "x1", 1, "s0")
    with pytest.raises(ValueError, match="at least one patch"):
        KirchhoffLoveShell([])
    d = KirchhoffLovePatch(flat((1, 1, 0), (2, 1, 0), (1, 0, 0)), lam, spans=(2, 4))  # runs the other way
    shell = KirchhoffLoveShell([a, d]).connect()
    assert shell.seams == [Seam(0, "s1", 1, "s0", True)]


def test_kernel_blade_matches_the_quad8_blade_in_bending():
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

    from shell_fem.processing.isogeometric import KernelBladeShell

    stations = [Station(0.0, 1.0, Airfoil.naca4("0030"), pitch_axis=0.3, twist=10.0),
                Station(10.0, 0.4, Airfoil.naca4("0015"), pitch_axis=0.3, twist=0.0)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.003, pitch_axis=0.3, spar_cap_thickness=0.008,
                        shear_web_thickness=0.002, web_positions=(0.18, 0.48), trailing_edge="pinch")
    lib = create_default_library()
    glass, carbon = lib.get("E-glass/epoxy"), lib.get("T300/5208")
    laminates = {"skin": Laminate.from_angles(glass, [0, 45, -45, -45, 45, 0], 0.5e-3),
                 "web": Laminate.from_angles(glass, [45, -45, -45, 45], 0.5e-3),
                 "cap": Laminate.from_angles(carbon, [0] * 16, 0.5e-3)}
    shell = KernelBladeShell(geo, laminates, np.linspace(0.0, 10.0, 21), 10, 0.2)
    assert len(shell.patches) == 8 and len(shell.seams) == 10
    assert sorted(shell.kinds.values()).count("cap") == 2
    cap = shell.patch("spar_cap_suction_surface")
    assert cap.laminate.offset == pytest.approx(-0.004)  # stacked inside the skin
    g = cap.surface.derivatives(0.5, 0.5)
    assert np.cross(g["x_s"], g["x_t"])[1] > 0.0  # out of the section on the suction side
    sol = shell.clamp_root().add_traction((0.0, 1000.0, 0.0), kinds=("skin", "cap")).solve()
    corner = [(k, s) for k, p in enumerate(shell.patches) if shell.kinds[shell.names[k]] == "cap" for s in (0.0, 1.0)]
    v = np.mean([sol.displacement(k, s, 1.0)[1] for k, s in corner])
    assert v == pytest.approx(0.1769, rel=2e-3)  # example 34: the curved Quad8 mesh gives 0.17690
