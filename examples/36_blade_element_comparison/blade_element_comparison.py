"""The Example 29 blade on three shell formulations, against CalculiX (plan v2 D3).

The blade, laminates and loads are Example 29's (10 m, NACA 0030 to 0015, box spar
with carbon caps and two glass webs; aero, gravity, rotation and ULS = 1.35 aero +
1.1 gravity + 1.0 rotation), with the tip left open so that every model has the same
structure (the spline blade has no tip closure). Four models, all clamped at the root:

- curved Quad8/Tri6 on the kernel's curved second-order mesh, Reissner-Mindlin (FSDT),
  h = 0.2 m: the reference;
- the same mesh through CalculiX (S8R/S6, expanded to bricks with the plies inside);
- flat DKQ/DKT facets on the kernel's linear mesh, Kirchhoff-Love (CLPT), at two sizes;
- the spline blade: one isogeometric Kirchhoff-Love patch per kernel partition
  (``KernelBladeShell``), 20 spans along x 0.1 m across.

The spline blade takes the same loads: the aero tractions of each span bay of the
reference blade, gravity and the centrifugal load as the laminate's mass per area
times the acceleration at each point.

Reported per model and case: DOFs, run time, tip motion of the spar box (the mean of
its four corners) and its twist, the ULS fibre stress in the carbon of both caps along
the span, and the ULS linear buckling factors where the element has a geometric
stiffness (not the spline blade). CalculiX must be on the PATH as ``ccx``; without it
that column is left out.
"""

import shutil
import sys
import time
import warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "29_full_blade_loading"))
sys.path.insert(0, str(HERE.parent / "32_full_blade_calculix"))
sys.path.insert(0, str(HERE.parent / "34_isogeometric_blade"))

import numpy as np

import implicit_geometry_kernel.mesh as kernel_mesh
from _shared.plotting import SERIES, TEXT_SECONDARY, plt, save
from full_blade_calculix import carbon_fibre_stress
from full_blade_loading import ULS, load_cases
from isogeometric_blade import box_motion, corners, geometry, laminates
from laminate_constitutive_model import CLPTModel, FSDTModel
from shell_fem import AnalysisModel, BladeBuilder, CalculiXKernelAdapter, LoadCase, NativePythonKernelAdapter
from shell_fem.pre_processing.load_library.blade_loads import clamp_root, span_bays
from shell_fem.processing.isogeometric import KernelBladeShell

L = 10.0
CASES = ("aero", "gravity", "rotation", "ULS")
ZS = np.linspace(0.0, L, 11)
STRESS_Z = np.linspace(0.5, 9.5, 19)
CAPS = ("spar_cap_suction_surface", "spar_cap_pressure_surface")
N_MODES = 2
QUAD8_H = 0.2
DKQ_H = (0.1, 0.05)
LADDER_H = (0.035, 0.025)  # finer DKQ meshes for the buckling factor alone (--buckling-ladder)
SPLINE = (20, 0.1)  # knot spans along the span, span length across
WORK_DIR = HERE / "calculix_run"


def fe_blade(h, kirchhoff=False):
    geo = geometry()
    mesh = kernel_mesh.shell_mesh(geo, h=h)
    if not kirchhoff:
        mesh = kernel_mesh.quadratic_shell_mesh(mesh, geo)
    builder = BladeBuilder.from_shell_mesh(mesh, geo, exclude=("tip_closure",), kirchhoff=kirchhoff)
    return builder.build(laminates(), CLPTModel() if kirchhoff else FSDTModel())


def cases_for(b):
    by_name = {c.name: c for c in load_cases(b)}
    by_name["ULS"] = LoadCase.combine(ULS.terms(by_name), name="ULS")
    return by_name


def cap_elements(b, shell):
    """Per cap and STRESS_Z: the FE element of that cap nearest the cap's centre line."""
    out = {}
    for name in CAPS:
        patch = shell.patch(name)
        ids = list(b.elements(name))
        cents = np.array([np.asarray(b.mesh.element(e).centroid) for e in ids])
        picks = []
        for z in STRESS_Z:
            p = patch.surface.derivatives(0.5, z / L)["x"]
            picks.append(ids[int(np.argmin(np.linalg.norm(cents - p, axis=1)))])
        out[name] = picks
    return out


def fe_tip_rows(b, geo, displacements):
    xyz = {n: np.asarray(b.mesh.node_coordinates(n)) for n in b.mesh.node_ids}
    ids = np.array(list(xyz))
    pts = np.array([xyz[n] for n in ids])
    rows = []
    for z in ZS:
        c = corners(geo, z)
        nodes = [int(ids[np.argmin(np.linalg.norm(pts - q, axis=1))]) for q in c]
        rows.append(box_motion(np.array([xyz[n] for n in nodes]), np.array([displacements[n][:3] for n in nodes])))
    return rows


def run_fe(label, b, adapter, caps_for, geo):
    bcs = clamp_root(b)
    cases = cases_for(b)
    monitor = tuple(e for name in CAPS for e in caps_for[name])
    out = {"label": label, "dofs": b.mesh.n_dof, "time": 0.0, "motion": {}, "stress": {}, "buckling": None}
    for name in CASES:
        model = AnalysisModel(b.mesh, bcs, cases[name], title=f"blade_{name}",
                              monitor_elements=monitor if name == "ULS" else (),
                              buckling_modes=N_MODES if name == "ULS" else 0)
        t0 = time.perf_counter()
        result = adapter.run(model)
        out["time"] += time.perf_counter() - t0
        if not result.ok:
            raise RuntimeError(f"{label}, {name}: {result.message}")
        out["motion"][name] = fe_tip_rows(b, geo, result.displacements)
        if name == "ULS":
            out["stress"] = {c: np.array([carbon_fibre_stress(b, result, e) for e in caps_for[c]]) for c in CAPS}
            out["buckling"] = list(result.buckling_factors)
    print(f"  {label}: {out['dofs']} DOFs, {out['time']:.0f} s", flush=True)
    return out


def spline_loads(shell, ref_blade, case):
    """The reference blade's load case as area loads on every patch of the spline blade."""
    bays = span_bays(ref_blade, "skin")
    bay_of = {}
    for k, bay in enumerate(bays):
        for e in bay.element_ids:
            bay_of[e] = k
    tractions = []  # (z0, z1, function or vector)
    for t in case.tractions:
        ks = {bay_of[e] for e in t.element_ids} if t.element_ids is not None else set(range(len(bays)))
        z0, z1 = min(bays[k].z0 for k in ks), max(bays[k].z1 for k in ks)
        tractions.append((z0, z1, t.traction))
    shell.clear_loads()

    def aero(x):
        total = np.zeros(3)
        for z0, z1, f in tractions:
            if z0 <= x[2] < z1 or (x[2] == z1 == L):
                total += np.asarray(f(x) if callable(f) else f, float)
        return total

    if tractions:
        shell.add_traction(aero, kinds=("skin", "cap"))
    for name, patch in zip(shell.names, shell.patches):
        rho_h = shell.laminates[name].areal_density()
        for body in case.body_loads:
            patch.add_area_load(rho_h * np.asarray(body.acceleration, float))
        for c in case.centrifugal_loads:
            axis = np.asarray(c.axis, float) / np.linalg.norm(c.axis)
            origin = np.asarray(c.origin, float)

            def centrifugal(x, w=c.omega, a=axis, o=origin, m=rho_h, f=c.factor):
                r = np.asarray(x, float) - o
                return m * f * w * w * (r - (r @ a) * a)

            patch.add_area_load(centrifugal)
    return shell


def fibre_stress_spline(shell, sol, name, z):
    k = shell.names.index(name)
    lam = shell.laminates[name]
    N, M, _ = sol.resultants(k, 0.5, z / L)
    e = np.linalg.solve(shell.patches[k].abd, np.concatenate([N, M]))
    bounds = [zb for zb, p in zip(lam.ply_bounds(), lam.plies) if "T300" in p.material.name]
    lo, hi = min(b[0] for b in bounds), max(b[1] for b in bounds)
    q = next(p for p in lam.plies if "T300" in p.material.name).material.elastic.reduced_stiffness()
    zz = np.linspace(lo, hi, 9)
    return float(np.mean([q[0] @ (e[:3] + zi * e[3:]) for zi in zz]))


def run_spline(geo, ref_blade):
    along, h = SPLINE
    t0 = time.perf_counter()
    shell = KernelBladeShell(geo, laminates(), np.linspace(0.0, L, 21), along, h).clamp_root()
    cases = cases_for(ref_blade)
    out = {"label": f"spline blade p = 3, {along} x {h} m (Kirchhoff-Love)", "dofs": shell.n_dof,
           "motion": {}, "stress": {}, "buckling": None}
    for name in CASES:
        sol = spline_loads(shell, ref_blade, cases[name]).solve()
        rows = []
        for z in ZS:
            c = corners(geo, z)
            u = []
            for p in c:
                k, s = min(((float(np.linalg.norm(q.surface.derivatives(s, z / L)["x"] - p)), k, s)
                            for k, q in enumerate(shell.patches) for s in (0.0, 1.0)))[1:]
                u.append(sol.displacement(k, s, z / L))
            rows.append(box_motion(c, np.array(u)))
        out["motion"][name] = rows
        if name == "ULS":
            out["stress"] = {c: np.array([fibre_stress_spline(shell, sol, c, z) for z in STRESS_Z]) for c in CAPS}
    out["time"] = time.perf_counter() - t0
    print(f"  {out['label']}: {out['dofs']} DOFs, {out['time']:.0f} s", flush=True)
    return out, shell


def report(models):
    ref = models[0]
    print(f"\n{'model':<52}{'DOFs':>8}{'time':>7}")
    for m in models:
        print(f"{m['label']:<52}{m['dofs']:8d}{m['time']:6.0f}s")
    for name in CASES:
        print(f"\n{name}: tip of the spar box{'':<20}{'flap v (mm)':>14}{'edge u (mm)':>14}{'twist (deg)':>14}")
        for m in models:
            (u, tw), (ur, twr) = m["motion"][name][-1], ref["motion"][name][-1]
            print(f"  {m['label']:<52}{1e3 * u[1]:8.2f}{100 * (u[1] / ur[1] - 1):+5.1f}%"
                  f"{1e3 * u[0]:8.2f}{100 * (u[0] / ur[0] - 1):+5.1f}%{np.degrees(tw):9.4f}{100 * (tw / twr - 1):+5.1f}%")
    print("\nULS carbon fibre stress (MPa) in the caps, peak along the span and largest difference from the reference")
    for m in models:
        cells = []
        for c in CAPS:
            s, r = m["stress"][c], ref["stress"][c]
            k = int(np.argmax(np.abs(r)))
            cells.append(f"{s[k] / 1e6:8.1f} ({100 * np.abs(s - r).max() / np.abs(r).max():4.1f}%)")
        print(f"  {m['label']:<52}" + "".join(cells))
    print("\nULS linear buckling load factors")
    for m in models:
        if m["buckling"]:
            print(f"  {m['label']:<52}" + "".join(f"{v:8.3f}" for v in m["buckling"]))


def figure(models):
    fig, axes = plt.subplots(1, 4, figsize=(16.0, 4.0), layout="constrained")
    panels = ((0, lambda r: 1e3 * r[0][1], "ULS flapwise deflection", "spar-box v (mm)"),
              (1, lambda r: 1e3 * r[0][0], "ULS edgewise deflection", "spar-box u (mm)"),
              (2, lambda r: np.degrees(r[1]), "ULS twist", "spar-box twist (degrees)"))
    styles = [dict(color=TEXT_SECONDARY, marker="o", mfc="none", ls="none", ms=6)]
    styles += [dict(color=SERIES[i], ls=ls) for i, ls in zip(range(4), ("--", "-", ":", "-."))]
    for k, value, title, ylabel in panels:
        ax = axes[k]
        for m, st in zip(models, styles):
            ax.plot(ZS, [value(r) for r in m["motion"]["ULS"]], label=m["label"], **st)
        ax.set_title(title, loc="left")
        ax.set_xlabel("span z (m)")
        ax.set_ylabel(ylabel)
    axes[0].legend(fontsize=7)
    ax = axes[3]
    for m, st in zip(models, styles):
        ax.plot(STRESS_Z, m["stress"][CAPS[0]] / 1e6, **st)
    ax.set_title("ULS fibre stress, suction cap", loc="left")
    ax.set_xlabel("span z (m)")
    ax.set_ylabel("σ11 in the carbon (MPa)")
    save(fig, __file__, "blade_element_comparison.png")


def buckling_ladder():
    """ULS buckling factors of flat DKQ on the finer meshes of ``LADDER_H`` (17 minutes, 265,000 DOFs at the end)."""
    print(f"{'h (m)':>8}{'DOFs':>10}{'lambda 1':>10}{'lambda 2':>10}{'time':>8}")
    for h in LADDER_H:
        t0 = time.perf_counter()
        b = fe_blade(h, kirchhoff=True)
        model = AnalysisModel(b.mesh, clamp_root(b), cases_for(b)["ULS"], title="blade_ULS", buckling_modes=N_MODES)
        result = NativePythonKernelAdapter().run(model)
        if not result.ok:
            raise RuntimeError(f"h = {h}: {result.message}")
        l1, l2 = result.buckling_factors[:2]
        print(f"{h:8.3f}{b.mesh.n_dof:10d}{l1:10.3f}{l2:10.3f}{time.perf_counter() - t0:7.0f}s", flush=True)


def main():
    warnings.simplefilter("ignore")
    if "--buckling-ladder" in sys.argv:
        buckling_ladder()
        return
    geo = geometry()
    t0 = time.perf_counter()
    ref_blade = fe_blade(QUAD8_H)
    spline, shell = run_spline(geo, ref_blade)
    models = [run_fe(f"curved Quad8/Tri6, h = {QUAD8_H} m (FSDT)", ref_blade, NativePythonKernelAdapter(),
                     cap_elements(ref_blade, shell), geo)]
    if shutil.which("ccx"):
        models.append(run_fe("CalculiX S8R/S6, same mesh", ref_blade,
                             CalculiXKernelAdapter(work_dir=WORK_DIR, timeout=7200.0, threads=1),
                             cap_elements(ref_blade, shell), geo))
    else:
        print("CalculiX (ccx) is not on the PATH; leaving it out.")
    for h in DKQ_H:
        b = fe_blade(h, kirchhoff=True)
        models.append(run_fe(f"flat DKQ/DKT, h = {h} m (CLPT)", b, NativePythonKernelAdapter(),
                             cap_elements(b, shell), geo))
    models.append(spline)
    report(models)
    figure(models)
    print(f"\n({time.perf_counter() - t0:.0f} s)")


if __name__ == "__main__":
    main()
