"""A whole blade on DKT triangles: deflection, twist, frequencies and buckling, against curved Quad8.

The blade, laminates and loads are Example 29's with the tip open, as in Example 36: 10 m,
NACA 0030 to 0015, a box spar with carbon caps and two glass webs. Example 36 runs it on flat
DKQ quads. Here every quad of the same kernel mesh is cut into two triangles, so the skin,
caps and webs are all ``tri3_dkt``, the discrete Kirchhoff triangle with a constant-strain
membrane, under classical laminate theory.

* DKT on three meshes, each quad cut along its shorter diagonal;
* DKT on two meshes with the quads cut along one fixed diagonal or the other, and
  alternating from bay to bay, to show what the cut itself does;
* flat DKQ on the same nodes, and curved Quad8 as the reference.

Buckling factors are given apart for modes in the skin and caps and modes in the webs,
because the two converge from opposite sides. A square panel in shear with few elements
across, like a web, shows why: DKT's shear buckling load there depends on whether the cuts
run along the tension or along the compression. Writes results.json (every number of the
README) and figures/blade_dkt_triangles.png. ``--replot`` redraws from results.json.
"""

import dataclasses
import json
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "29_full_blade_loading"))
sys.path.insert(0, str(HERE.parent / "34_isogeometric_blade"))

import numpy as np

import implicit_geometry_kernel.mesh as kernel_mesh
from _shared.plotting import REFERENCE, SERIES, plt, save
from full_blade_loading import ULS, load_cases
from isogeometric_blade import box_motion, corners, geometry
from laminate_constitutive_model import CLPTModel, FSDTModel, Laminate, create_default_library
from shell_fem import (
    DOF, BladeBuilder, BoundaryConditions, LinearBucklingRunner, LoadCase, StructuralGlobalSolver, vibration_modes)
from shell_fem.pre_processing.load_library.blade_loads import clamp_root
from shell_fem.pre_processing.mesh_library.builders import RectangularPlateBuilder
from shell_fem.verification.buckling_benchmarks import SHEAR_COEFFICIENT
from shell_fem.verification.shell_benchmarks import isotropic_laminate

L = 10.0
N_FREQUENCIES = 6
PANEL_MESHES = (2, 3, 4, 8, 16)  # elements across the shear panel
N_BUCKLING = 30  # enough for the first web mode and the first skin mode on most meshes
QUAD8 = ("Quad8", "", 0.2)
RUNS = [QUAD8, ("DKQ", "", 0.2), ("DKQ", "", 0.1),
        ("DKT", "shorter", 0.2), ("DKT", "shorter", 0.1), ("DKT", "shorter", 0.05),
        ("DKT", "first", 0.2), ("DKT", "first", 0.1), ("DKT", "second", 0.2), ("DKT", "second", 0.1),
        ("DKT", "alternating", 0.2), ("DKT", "alternating", 0.1)]


def triangulated(mesh, cut):
    """The kernel's linear shell mesh with every quad cut into two triangles.

    ``cut`` is ``"shorter"`` (the shorter diagonal of each quad), ``"first"`` (corners 1-3),
    ``"second"`` (corners 2-4) or ``"alternating"`` (first and second in turn along the span).
    Both triangles keep the quad's node order, so its normal, and its layers and labels.
    """
    x, n = mesh.nodes, len(mesh.elements)
    bays = {z: k for k, z in enumerate(sorted({round(z, 9) for z in mesh.z0}))}
    elements, source = [], []
    for i, nodes in enumerate(mesh.elements):
        if len(nodes) == 3:
            elements.append(nodes)
            source.append(i)
            continue
        a, b, c, d = nodes
        first = {"shorter": np.linalg.norm(x[a] - x[c]) <= np.linalg.norm(x[b] - x[d]), "first": True,
                 "second": False, "alternating": bays[round(mesh.z0[i], 9)] % 2 == 0}[cut]
        elements += [(a, b, c), (a, c, d)] if first else [(a, b, d), (b, c, d)]
        source += [i, i]
    per_element = {}
    for f in dataclasses.fields(mesh):
        value = getattr(mesh, f.name)
        if f.name == "elements" or not isinstance(value, (tuple, np.ndarray)) or len(value) != n:
            continue
        per_element[f.name] = value[source] if isinstance(value, np.ndarray) else tuple(value[i] for i in source)
    return dataclasses.replace(mesh, elements=tuple(elements), **per_element)


def laminates():
    """Example 29's laminates, named by the kernel's wall labels."""
    library = create_default_library()
    glass, carbon = library.get("E-glass/epoxy"), library.get("T300/5208")
    skin = Laminate.from_angles(glass, [0, 45, -45, -45, 45, 0], 0.5e-3)
    web = Laminate.from_angles(glass, [45, -45, -45, 45], 0.5e-3)
    cap = Laminate.from_angles(carbon, [0] * 16, 0.5e-3)
    return {"skin_suction_surface": skin, "skin_pressure_surface": skin, "spar_cap_suction_surface": cap,
            "spar_cap_pressure_surface": cap, "shear_web_0": web, "shear_web_1": web}


def blade(element, cut, h):
    geo = geometry()
    mesh = kernel_mesh.shell_mesh(geo, h=h)
    if element == "Quad8":
        mesh = kernel_mesh.quadratic_shell_mesh(mesh, geo)
    elif element == "DKT":
        mesh = triangulated(mesh, cut)
    flat = element != "Quad8"
    builder = BladeBuilder.from_shell_mesh(mesh, geo, exclude=("tip_closure",), kirchhoff=flat)
    return geo, builder.build(laminates(), CLPTModel() if flat else FSDTModel())


def tip_motion(geo, b, displacements):
    """Mean translation of the spar box's four tip corners and their twist, from an (n, 6) array."""
    x = b.mesh.coordinates_array()
    nodes = [int(np.argmin(np.linalg.norm(x - c, axis=1))) for c in corners(geo, L)]
    u, twist = box_motion(x[nodes], displacements[nodes, :3])
    return [1e3 * float(u[0]), 1e3 * float(u[1]), float(np.degrees(twist))]


def buckling_by_wall(b, modes):
    """The lowest factor of a mode that peaks inside a web, and of one that peaks in the skin or caps."""
    x, web = b.mesh.coordinates_array(), set()
    ids = list(b.mesh.node_ids)
    for e in b.elements("webs"):
        web.update(b.mesh.element(e).node_ids)
    for e in b.elements("skin"):
        web.difference_update(b.mesh.element(e).node_ids)
    inside = np.array([n in web for n in ids])
    found = {}
    for mode in modes:
        k = int(np.argmax(np.linalg.norm(mode.displacement_array()[:, :3], axis=1)))
        found.setdefault("web" if inside[k] else "skin", dict(factor=float(mode.load_factor), z=float(x[k, 2])))
    return found


def run(element, cut, h):
    start = time.perf_counter()
    geo, b = blade(element, cut, h)
    bcs = clamp_root(b)
    cases = {c.name: c for c in load_cases(b)}
    uls = LoadCase.combine(ULS.terms(cases), name="ULS")
    out = dict(element=element, cut=cut, h=h, n_dof=int(b.mesh.n_dof), n_elements=int(b.mesh.n_elements))
    solutions = StructuralGlobalSolver().solve_many(b.mesh, bcs, [cases["aero"], cases["gravity"], uls])
    for name, solution in zip(("aero", "gravity", "ULS"), solutions):
        out[name] = tip_motion(geo, b, solution.displacement_array())
    out["frequencies_hz"] = vibration_modes(b.mesh, bcs, N_FREQUENCIES).frequencies_hz.tolist()
    modes = LinearBucklingRunner(b.mesh, bcs, uls, n_modes=N_BUCKLING).execute().get_results().modes
    out["buckling"] = dict(buckling_by_wall(b, modes), lowest=float(modes[0].load_factor),
                           searched_to=float(modes[-1].load_factor))
    out["seconds"] = time.perf_counter() - start
    return out


def shear_panel(element, n, along):
    """Shear buckling load of a simply supported square plate (b/t = 100) over its closed form.

    ``along`` is the principal stress, ``"tension"`` or ``"compression"``, that runs along the
    cuts of the DKT mesh. DKQ has no cuts and gives one value.
    """
    b, t, E, nu = 0.5, 0.005, 70.0e9, 0.3
    named = RectangularPlateBuilder(b, b, n, n, element=element).build_named(isotropic_laminate(E, nu, t), CLPTModel())
    mesh = named.mesh
    # positive N_xy pulls along (1, 1); the builder's cuts run along (1, 1) or (1, -1)
    x = mesh.coordinates_array()[[list(mesh.node_ids).index(k) for k in mesh.elements[0].node_ids[:3]]]
    sides = np.roll(x, -1, axis=0) - x
    cut = max(sides, key=np.linalg.norm)
    sign = 1.0 if (cut[0] * cut[1] > 0) == (along == "tension") else -1.0
    left, right, bottom, top = (named.nodes(k) for k in ("left", "right", "bottom", "top"))
    bcs = BoundaryConditions().fix(left + right, [DOF.UZ, DOF.RX]).fix(bottom + top, [DOF.UZ, DOF.RY])
    bcs.fix([mesh.closest_node((0.0, 0.0, 0.0))], [DOF.UX, DOF.UY]).fix([mesh.closest_node((b, 0.0, 0.0))], [DOF.UY])
    load = LoadCase()
    for nodes, force in ((top, (sign, 0, 0)), (bottom, (-sign, 0, 0)), (right, (0, sign, 0)), (left, (0, -sign, 0))):
        load.add_line_load(nodes, force)
    factor = LinearBucklingRunner(mesh, bcs, load, n_modes=1).execute().get_results().critical_load_factor
    return float(factor) * b ** 2 * 12.0 * (1.0 - nu ** 2) / (SHEAR_COEFFICIENT * np.pi ** 2 * E * t ** 3)


def shear_panels():
    return dict(n=PANEL_MESHES, tension=[shear_panel("tri3_dkt", n, "tension") for n in PANEL_MESHES],
                compression=[shear_panel("tri3_dkt", n, "compression") for n in PANEL_MESHES],
                dkq=[shear_panel("quad4_dkq", n, "tension") for n in PANEL_MESHES])


def label(r):
    return f"{r['element']} h = {r['h']}" + (f", {r['cut']}" if r["cut"] else "")


def report(results):
    ref = results["runs"][0]
    print(f"\n{'model':<28}{'DOFs':>7}{'flap':>8}{'edge':>8}{'twist':>8}{'gravity':>9}   frequencies / Quad8")
    for r in results["runs"]:
        flap, edge, twist = (100 * (r[c][k] / ref[c][k] - 1) for c, k in (("aero", 1), ("aero", 0), ("aero", 2)))
        gravity = 100 * (r["gravity"][0] / ref["gravity"][0] - 1)
        f = np.array(r["frequencies_hz"]) / ref["frequencies_hz"]
        print(f"{label(r):<28}{r['n_dof']:7d}{flap:+7.2f}%{edge:+7.2f}%{twist:+7.2f}%{gravity:+8.2f}%   {np.round(f, 3)}")
    print(f"\n{'model':<28}{'lowest':>8}{'skin':>8}{'web':>8}{'searched to':>13}")
    for r in results["runs"]:
        b = r["buckling"]
        print(f"{label(r):<28}{b['lowest']:8.3f}" + "".join(
            f"{b[w]['factor']:8.3f}" if w in b else f"{'-':>8}" for w in ("skin", "web")) + f"{b['searched_to']:13.3f}")

    p = results["shear_panel"]
    print("\nshear panel, buckling load / closed form" + f"\n{'n':>4}{'cuts along tension':>21}{'along compression':>20}{'DKQ':>9}")
    for row in zip(p["n"], p["tension"], p["compression"], p["dkq"]):
        print("{:4d}{:21.3f}{:20.3f}{:9.3f}".format(*row))


def figure(results):
    runs = results["runs"]
    ref = runs[0]
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.6), layout="constrained")
    dkt = [r for r in runs if r["element"] == "DKT" and r["cut"] == "shorter"]
    dkq = [r for r in runs if r["element"] == "DKQ"]
    ax = axes[0]
    for i, (name, case, k) in enumerate((("flap, aero", "aero", 1), ("twist, aero", "aero", 2),
                                         ("edge, gravity", "gravity", 0))):
        for rows, style in ((dkt, "o-"), (dkq, "s:")):
            ax.semilogx([r["n_dof"] for r in rows], [100 * (r[case][k] / ref[case][k] - 1) for r in rows], style,
                        color=SERIES[i], mfc=None if style == "o-" else "none", label=name if style == "o-" else None)
    ax.plot([], [], "s:", color=REFERENCE, mfc="none", label="DKQ on the same nodes")
    ax.axhline(0.0, color=REFERENCE, lw=0.8)
    ax.set(xlabel="degrees of freedom", ylabel="difference from curved Quad8 (%)", title="Tip motion")
    ax.legend(fontsize=8)

    ax = axes[1]
    modes = np.arange(1, N_FREQUENCIES + 1)
    for i, r in enumerate(dkt):
        ax.plot(modes, 100 * (np.array(r["frequencies_hz"]) / ref["frequencies_hz"] - 1), "o-", color=SERIES[i],
                label=f"DKT, h = {r['h']} m")
    for i, r in enumerate(dkq):
        ax.plot(modes, 100 * (np.array(r["frequencies_hz"]) / ref["frequencies_hz"] - 1), "s:", color=SERIES[i],
                mfc="none", label=f"DKQ, h = {r['h']} m")
    ax.axhline(0.0, color=REFERENCE, lw=0.8)
    ax.set(xlabel="mode", ylabel="difference from curved Quad8 (%)", title="Natural frequencies")
    ax.legend(fontsize=8)

    ax = axes[2]
    for i, cut in enumerate(("shorter", "first", "second", "alternating")):
        rows = [r for r in runs if r["cut"] == cut]
        for wall, style, fill in (("skin", "-", None), ("web", ":", "none")):
            found = [(r["n_dof"], r["buckling"][wall]["factor"]) for r in rows if wall in r["buckling"]]
            ax.semilogx(*zip(*found), "o" + style, color=SERIES[i], mfc=fill, label=f"{cut} diagonal" if wall == "skin" else None)
    ax.plot([], [], "o-", color=REFERENCE, label="skin mode")
    ax.plot([], [], "o:", color=REFERENCE, mfc="none", label="web mode")
    ax.axhline(ref["buckling"]["skin"]["factor"], color=REFERENCE, lw=1.0, ls="--", label="curved Quad8, skin mode")
    ax.set(xlabel="degrees of freedom", ylabel="factor on the ULS load", title="DKT buckling factors")
    ax.legend(fontsize=7.5)
    save(fig, __file__, "blade_dkt_triangles.png")


def main():
    warnings.simplefilter("ignore")
    start = time.perf_counter()
    path = HERE / "results.json"
    if "--replot" in sys.argv:
        results = json.loads(path.read_text(encoding="utf-8"))
    else:
        results = dict(example="48_blade_dkt_triangles", units="mm, degrees, Hz", runs=[])
        for spec in RUNS:
            r = run(*spec)
            results["runs"].append(r)
            print(f"  {label(r)}: {r['n_dof']} DOFs, {r['seconds']:.0f} s", flush=True)
        results["shear_panel"] = shear_panels()
        path.write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")
    report(results)
    figure(results)
    print(f"\n({time.perf_counter() - start:.0f} s)")


if __name__ == "__main__":
    main()
