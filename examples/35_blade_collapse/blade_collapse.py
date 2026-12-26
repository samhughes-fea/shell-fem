"""Blade collapse: the Example 29 blade under its ultimate load, past linear buckling to collapse.

Linear buckling of the ULS combination of Example 29 gives a load factor of 1.58. That
is the bifurcation of a perfect blade on a linear prebuckling path. A real blade has
imperfections and bends nonlinearly before it buckles, so it collapses at a lower
factor. This example traces the ULS load to collapse:

1. ULS (1.35 aero + 1.1 gravity + 1.0 rotation) as one dead load: the consistent nodal
   forces of the native elements, held in direction as the blade deflects (the
   centrifugal load is computed once, on the undeformed blade);
2. linear buckling of that load (``LinearBucklingRunner``) for the first mode;
3. an imperfection in the shape of that mode, of 0.1, 0.5 and 1 times the 3 mm skin
   thickness (``ModalImperfection``), and the perfect blade;
4. ``ArcLengthRunner`` from zero load through the first limit point (the collapse load
   factor) on Example 29's curved Quad8/Tri6 mesh, and at 0.5 t on two mesh ladders:
   three levels of Example 30's systematic ladder, which refines the whole blade but
   leaves the shear webs 2, 3 and 4 elements deep, and the convergence study proper, a
   web-refined ladder whose webs are 4, 6 and 9 elements deep (kernel sub-partition
   lines along each web) with square elements on them through 0.7 to 2.1 m span;
5. CalculiX ``*STATIC, NLGEOM`` on the imperfect Example 29 and k = 1.5 meshes under load control
   (``python blade_collapse.py ccx``), compared on tip deflection, on the distortion of
   the shear webs and on the load factor.

The collapse is shear-web buckling at 1.1 to 1.6 m span: each section's motion minus
its best rigid motion (``SectionDistortion``) is tracked on the web nodes.

Results are cached in ``runs/`` (one JSON file per run), so ``python blade_collapse.py
figure`` redraws without solving again. ``python blade_collapse.py`` runs everything;
the README records the run times.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "29_full_blade_loading"))

import numpy as np
from implicit_geometry_kernel.structure import SubPartition

from _shared.plotting import REFERENCE, SERIES, TEXT_SECONDARY, plt, save
from full_blade_loading import L, ULS, blade, load_cases
from shell_fem import (AnalysisModel, ArcLengthRunner, LinearBucklingRunner, LoadCase, ModalImperfection)
from shell_fem.pre_processing.load_library.blade_loads import clamp_root
from shell_fem.processing.static.operations.assembly import AssembleLoadVector
from shell_fem.simulation_runner.backends.calculix import CalculiXDeckWriter

HERE = Path(__file__).resolve().parent
RUNS = HERE / "runs"
SKIN = 0.003  # skin laminate thickness (m): the imperfection unit
AMPLITUDES = (0.0, 0.1, 0.5, 1.0)  # times SKIN; 0 is the perfect blade
# Example 29's mesh (h = 0.2 m); three levels of Example 30's curved Quad8 ladder (the kernel's
# partition mesh refined by k), which refine systematically where shell_mesh(h) does not, but
# leave the shear webs only 2, 3 and 4 elements deep; and the web-refined ladder, whose webs
# are 4, 6 and 9 elements deep (ratio 1.5), with square elements on them through the
# collapse zone and the skin at h = 0.133 m
WEB_DEPTH = 0.24  # depth of the deeper shear web at 1.3 m span (m), where the webs buckle
WEB_ZONE = (0.7, 2.1)  # span (m) meshed at the web element size
WEB_GROWTH = 1.3  # bay growth ratio from the web zone out to the skin's h
MESHES = {"ex29": {"h": 0.2},
          "k1": {"h": 0.2, "n_bays": 50, "method": "partition"},
          "k1.5": {"h": 0.2 / 1.5, "n_bays": 75, "method": "partition"},
          "k2.25": {"h": 0.2 / 2.25, "n_bays": 112, "method": "partition"},
          "w4": {"h": 0.2 / 1.5, "n_web": 4, "method": "partition"},
          "w6": {"h": 0.2 / 1.5, "n_web": 6, "method": "partition"},
          "w9": {"h": 0.2 / 1.5, "n_web": 9, "method": "partition"}}
K_LADDER = ("k1", "k1.5", "k2.25")  # refines the whole blade; kept as the record of the unconverged study
LADDER = ("w4", "w6", "w9")  # the convergence study
LADDER_AMPLITUDE = 0.5  # the amplitude run on the ladder
LADDER_STEP = 0.08  # the ladder's first (and largest) step, in load factor
STEP = 0.25  # the amplitude sweep's
CCX_AMPLITUDE = 0.5
CCX_MESHES = ("ex29", "k1.5")
CCX_LOAD = 1.6  # CalculiX ramps ULS from 0 to this factor
COLOURS = {0.0: REFERENCE, 0.1: SERIES[0], 0.5: SERIES[1], 1.0: SERIES[2]}


def uls_cases(b):
    """ULS as the combined load case (for CalculiX) and as dead nodal loads (for the native solvers)."""
    cases = {c.name: c for c in load_cases(b)}
    combined = LoadCase.combine(ULS.terms(cases), name="ULS")
    F = AssembleLoadVector(b.mesh).run(combined)
    dead = LoadCase("ULS (dead nodal loads)")
    for n in b.mesh.node_ids:
        for d in range(6):
            value = F[b.mesh.dof_index(n, d)]
            if value != 0.0:
                dead.add_nodal_load(n, d, float(value))
    return combined, dead


def tip_flap(b, mesh, positions):
    """Mean flapwise (y) translation of the tip section from current node positions."""
    tip = b.section_nodes(float(b.span_positions[-1]))
    rows = [mesh.node_ids.index(n) for n in tip]
    original = np.array([b.mesh.node_coordinates(n) for n in tip])
    return float(np.mean(positions[rows, 1] - original[:, 1]))


class SectionDistortion:
    """Largest distortion of any cross-section: node motion left after the section's best rigid motion.

    A blade that bends and twists moves each section almost rigidly; a buckle in a skin
    panel or a web distorts it. For each mesh section the six rigid-body components are
    fitted to the node translations by least squares and the largest residual is the
    distortion. Nodes are grouped on the perfect mesh. Sections nearer the root than
    ``z_min`` are left out: the clamp distorts them, differently in CalculiX (whose root
    holds the expanded brick nodes) than in the native model.
    """

    def __init__(self, b, mesh, z_min=0.5):
        self.sections = []
        row = {n: i for i, n in enumerate(mesh.node_ids)}
        for z in b.span_positions[1:]:
            if z < z_min:
                continue
            rows = np.array([row[n] for n in b.section_nodes(float(z))])
            if rows.size < 6:
                continue
            X = np.array([b.mesh.node_coordinates(n) for n in b.section_nodes(float(z))])
            p = X - X.mean(axis=0)
            A = np.zeros((3 * len(rows), 6))
            for j, q in enumerate(p):
                A[3 * j : 3 * j + 3, :3] = np.eye(3)
                A[3 * j : 3 * j + 3, 3:] = [[0.0, q[2], -q[1]], [-q[2], 0.0, q[0]], [q[1], -q[0], 0.0]]
            self.sections.append((float(z), rows, X, (A, np.linalg.pinv(A))))

    def residual(self, U):
        """Per section: (z, node rows, residual translations (n, 3)) of the translations ``U`` (n_nodes, 3)."""
        out = []
        for z, rows, _, (A, A_inv) in self.sections:
            u = U[rows].ravel()
            out.append((z, rows, (u - A @ (A_inv @ u)).reshape(-1, 3)))
        return out

    def largest(self, U, only=None):
        """(distortion, (x, y, z) where it is largest), over the node rows in ``only`` if given."""
        best = (0.0, (0.0, 0.0, 0.0))
        for (z, rows, r), (_, _, X, _) in zip(self.residual(U), self.sections):
            m = np.linalg.norm(r, axis=1)
            if only is not None:
                m = np.where([i in only for i in rows], m, 0.0)
            k = int(np.argmax(m))
            if m[k] > best[0]:
                best = (float(m[k]), tuple(float(v) for v in X[k]))
        return best


def web_rows(b, mesh):
    """Rows (in ``mesh.node_ids`` order) of the nodes on the shear webs."""
    nodes = {n for e in b.element_sets["webs"] for n in b.mesh.element(e).node_ids}
    return {i for i, n in enumerate(mesh.node_ids) if n in nodes}


def web_stations(h: float, bay: float, zone=WEB_ZONE, growth: float = WEB_GROWTH) -> list[float]:
    """Span stations: bays of ``bay`` through ``zone``, growing by ``growth`` to ``h`` on either side."""
    za, zb = zone
    inner = list(np.linspace(za, zb, int(round((zb - za) / bay)) + 1))

    def grow(start, sign, end):
        out, z, d = [], start, bay
        while True:
            d = min(d * growth, h)
            if sign * (end - z) <= 1.5 * d:
                break
            z += sign * d
            out.append(z)
        last = out[-1] if out else start
        n = max(1, int(round(abs(end - last) / h)))
        return out + list(np.linspace(last, end, n + 1)[1:])

    zs = grow(za, -1.0, 0.0)[::-1] + inner + grow(zb, 1.0, L)
    return sorted({round(float(z), 9) for z in zs})


def web_lines(n_web: int):
    """Kernel sub-partitions whose edges cut each shear web into ``n_web`` strips along the span.

    Only their edges matter (they become mesh lines); the laminates are assigned by
    surface, so the band thickness is never used.
    """
    return [SubPartition(name=f"web_line_{w}_{i}", host=f"shear_web_{w}", t_range=(0.0, i / n_web), thickness=0.002)
            for w in (0, 1) for i in range(1, n_web)]


def mesh_options(mesh: str, curved: bool = True) -> dict:
    """``blade(...)`` keyword arguments for one of ``MESHES``."""
    options = dict(MESHES[mesh], curved=curved)
    n_bays = options.pop("n_bays", None)
    if n_bays is not None:
        options["zs"] = list(np.linspace(0.0, L, n_bays + 1))
    n_web = options.pop("n_web", None)
    if n_web is not None:
        options["zs"] = web_stations(options["h"], WEB_DEPTH / n_web)
        options["sub_partitions"] = web_lines(n_web)
    return options


def build(mesh: str):
    """The blade on one of ``MESHES``, its two skins run on to a common trailing edge.

    The stored runs (five hours) and the CalculiX comparison are on this ``pinch`` edge;
    the README gives the collapse load on Example 29's bonded one.
    """
    return blade(trailing_edge="pinch", **mesh_options(mesh))


def run_native(mesh_name: str, amplitude: float, first_step: float = STEP):
    """Linear buckling and the arc-length path to collapse on one mesh; cached as JSON.

    The arc is capped at the first step's, which gives ``first_step`` of the load; a
    smaller one checks that the limit point does not depend on the step size (cached
    under its own name).
    """
    suffix = "" if first_step == STEP else f"_step{first_step:g}"
    path = RUNS / f"native_{mesh_name}_a{amplitude:g}{suffix}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    warnings.simplefilter("ignore")
    t0 = time.perf_counter()
    b = build(mesh_name)
    h = mesh_name
    bcs = clamp_root(b)
    _, dead = uls_cases(b)
    buckling = LinearBucklingRunner(b.mesh, bcs, dead, n_modes=1).execute().get_results()
    t_buckling = time.perf_counter() - t0
    imperfection = (ModalImperfection(buckling.modes[:1], amplitude=amplitude, thickness=SKIN)
                    if amplitude > 0.0 else None)

    distortion = SectionDistortion(b, b.mesh)
    webs = web_rows(b, b.mesh)
    X0 = None
    record = {"web_distortion": [0.0], "web_distortion_at": [(0.0, 0.0, 0.0)]}

    def progress(k, step):
        nonlocal X0
        if X0 is None:
            X0 = step.positions - step.displacements[b.mesh.standard_dof_indices()[:, :3]]
        d, where = distortion.largest(step.positions - X0, only=webs)
        record["web_distortion"].append(d)
        record["web_distortion_at"].append(where)
        print(f"    {h}, a = {amplitude:g} t: step {k:3d}, load factor {step.load_factor:.4f}, "
              f"{step.iterations} iterations, largest web distortion {1e3 * d:.1f} mm at "
              f"({where[0]:.2f}, {where[1]:.2f}, {where[2]:.2f})", flush=True)

    t1 = time.perf_counter()
    results = ArcLengthRunner(b.mesh, bcs, dead, initial_load_factor=first_step, max_arc=1.0, max_load_factor=2.5,
                              stop_after_limits=1, max_steps=120, imperfection=imperfection,
                              on_step=progress).execute().get_results()
    t_path = time.perf_counter() - t1
    mesh = results.mesh
    flap = [0.0] + [tip_flap(b, mesh, s.positions) for s in results.steps]
    # the collapse mode: the section distortion of the step at the limit point, on the webs
    limit = next((c for c in results.critical_points if c.kind == "limit"), None)
    peak_step = results.steps[limit.step - 1] if limit is not None else results.final
    X_now = mesh.coordinates_array()
    web_map = []
    for z, rows, r in distortion.residual(peak_step.positions - X_now):
        for i, ri in zip(rows, r):
            if i in webs:
                web_map.append([*b.mesh.coordinates_array()[i].tolist(), *ri.tolist()])
    out = {
        "mesh": mesh_name, "amplitude": amplitude, "first_step": first_step, "n_dof": b.mesh.n_dof, "n_elements": b.mesh.n_elements,
        "linear_buckling": float(buckling.critical_load_factor),
        "collapse": None if limit is None else limit.load_factor,
        "critical_points": [{"kind": c.kind, "load_factor": c.load_factor, "step": c.step}
                            for c in results.critical_points],
        "stop_reason": results.stop_reason,
        "load_factors": [0.0] + [float(x) for x in results.load_factors],
        "tip_flap": flap,
        "iterations": [s.iterations for s in results.steps],
        "imperfection": None if results.imperfection is None else results.imperfection.summary(),
        "time_buckling": t_buckling, "time_path": t_path,
        "web_map": web_map,
        **record,
        "tip_nodes": b.section_nodes(float(b.span_positions[-1])),
    }
    if imperfection is not None:
        out["offsets"] = {str(n): results.imperfection.offsets[i].tolist() for i, n in enumerate(mesh.node_ids)}
    RUNS.mkdir(exist_ok=True)
    path.write_text(json.dumps(out), encoding="utf-8")
    return out


def _dat_blocks(dat: Path):
    """(time, {node: u}) for every displacement block of a CalculiX .dat file."""
    blocks = []
    current = None
    head = re.compile(r"displacements.*time\s+([-+0-9.Ee]+)")
    for raw in dat.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        m = head.search(line.lower())
        if m:
            current = {}
            blocks.append((float(m.group(1)), current))
            continue
        tokens = line.split()
        if current is not None and len(tokens) == 4:
            try:
                current[int(tokens[0])] = np.array([float(t) for t in tokens[1:]])
            except ValueError:
                current = None
        elif tokens and current is not None and not tokens[0].lstrip("-").replace(".", "").isdigit():
            current = None
    return blocks


def run_calculix(mesh_name: str = "ex29", amplitude: float = CCX_AMPLITUDE):
    """CalculiX NLGEOM under load control on the imperfect mesh; cached as JSON."""
    path = RUNS / f"calculix_{mesh_name}_a{amplitude:g}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    ccx = shutil.which("ccx")
    if ccx is None:
        print("ccx not found on PATH: skipping the CalculiX comparison")
        return None
    warnings.simplefilter("ignore")
    b = build(mesh_name)
    bcs = clamp_root(b)
    combined, dead = uls_cases(b)
    buckling = LinearBucklingRunner(b.mesh, bcs, dead, n_modes=1).execute().get_results()
    perturbed, record = ModalImperfection(buckling.modes[:1], amplitude=amplitude, thickness=SKIN).apply(b.mesh)
    model = AnalysisModel(perturbed, bcs, combined.scaled(CCX_LOAD), title=f"collapse_{mesh_name}_a{amplitude:g}".replace(".", "_"))
    work = HERE / "calculix_run" / model.title
    deck = CalculiXDeckWriter().write(model, work, model.title)
    text = deck.path.read_text(encoding="utf-8")
    text = text.replace("*STEP\n*STATIC\n", "*STEP, NLGEOM, INC=400\n*STATIC\n0.05, 1.0, 1e-5, 0.05\n", 1)
    # CalculiX expands each shell into a brick and ties a node with a prescribed rotation to its
    # brick nodes with a nonlinear rigid-body knot; under NLGEOM those knots at the root leave a
    # force residual of a few per cent that no iteration removes. Holding the translations of
    # every expanded node at the root clamps it as well, so the rotation lines are dropped.
    text = "\n".join(line for line in text.split("\n")
                     if not re.fullmatch(r"\d+, [456], [456], [-+0-9.eE]+", line))
    deck.path.write_text(text, encoding="utf-8")
    env = {**os.environ, "OMP_NUM_THREADS": "1", "CCX_NPROC_EQUATION_SOLVER": "1"}
    t0 = time.perf_counter()
    completed = subprocess.run([ccx, model.title], cwd=work, env=env, capture_output=True, text=True)
    runtime = time.perf_counter() - t0
    out = {"mesh": mesh_name, "amplitude": amplitude, "runtime": runtime, "returncode": completed.returncode,
           "stdout_tail": completed.stdout.splitlines()[-8:]}
    out.update(_calculix_path(b, work / f"{model.title}.dat"))
    RUNS.mkdir(exist_ok=True)
    path.write_text(json.dumps(out), encoding="utf-8")
    return out


def _calculix_path(b, dat: Path):
    """Load factors, tip flap and largest section distortion of every converged CalculiX increment."""
    tip = b.section_nodes(float(b.span_positions[-1]))
    distortion = SectionDistortion(b, b.mesh)
    webs = web_rows(b, b.mesh)
    out = {"load_factors": [0.0], "tip_flap": [0.0], "web_distortion": [0.0], "web_distortion_at": [(0.0, 0.0, 0.0)]}
    for t, u in _dat_blocks(dat):
        if not all(n in u for n in b.mesh.node_ids):
            continue
        U = np.array([u[n] for n in b.mesh.node_ids])
        d, where = distortion.largest(U, only=webs)
        out["load_factors"].append(t * CCX_LOAD)
        out["tip_flap"].append(float(np.mean([u[n][1] for n in tip])))
        out["web_distortion"].append(d)
        out["web_distortion_at"].append(where)
    return out


def _with_distortion(ccx):
    """Add the distortion history to a CalculiX result cached before it was recorded."""
    if "web_distortion" in ccx:
        return ccx
    title = f"collapse_{ccx['mesh']}_a{ccx['amplitude']:g}".replace(".", "_")
    dat = HERE / "calculix_run" / title / f"{title}.dat"
    if dat.exists():
        warnings.simplefilter("ignore")
        ccx.update(_calculix_path(build(ccx["mesh"]), dat))
        (RUNS / f"calculix_{ccx['mesh']}_a{ccx['amplitude']:g}.json").write_text(json.dumps(ccx), encoding="utf-8")
    return ccx


def _rising(r):
    """The load path up to its first limit point."""
    lam = np.array(r["load_factors"])
    falling = np.flatnonzero(np.diff(lam) <= 0.0)
    stop = int(falling[0]) + 1 if falling.size else len(lam)
    return lam[:stop], stop


def report(native, ccx):
    print(f"\n{'mesh':>6}{'DOF':>8}{'imperfection':>14}{'step':>6}{'linear':>9}{'collapse':>10}{'knock-down':>12}"
          f"{'steps':>7}{'iterations':>12}{'run time':>10}")
    for r in native:
        collapse = r["collapse"]
        print(f"{r['mesh']:>6}{r['n_dof']:8d}{r['amplitude']:11.1f} t{_step(r):6.2f}{r['linear_buckling']:9.3f}"
              + (f"{collapse:10.3f}{collapse / r['linear_buckling']:12.3f}" if collapse else f"{'-':>10}{'-':>12}")
              + f"{len(r['iterations']):7d}{sum(r['iterations']):12d}{r['time_path'] / 60:9.1f}m")
    ladder = {r["mesh"]: r for r in native if r["amplitude"] == LADDER_AMPLITUDE and _step(r) == LADDER_STEP}
    for levels in (K_LADDER, LADDER):
        if all(m in ladder and ladder[m]["collapse"] for m in levels):
            f3, f2, f1 = (ladder[m]["collapse"] for m in levels)  # coarse to fine
            order, extrapolated, gci = convergence(f3, f2, f1)
            print(f"collapse at a = {LADDER_AMPLITUDE:g} t on the ladder ({', '.join(levels)}): {f3:.3f}, {f2:.3f}, "
                  f"{f1:.3f}; the two finest differ by {100 * (f2 / f1 - 1):.1f}%; observed order {order:.2f}, "
                  f"extrapolated {extrapolated:.3f}, GCI of the finest {100 * gci:.2f}%")
    for c in ccx:
        same = [r for r in native if r["amplitude"] == c["amplitude"]]
        by_mesh = {r["mesh"]: r for r in sorted(same, key=lambda r: -_step(r))}  # the smallest step wins
        _compare(c, by_mesh)


def convergence(f3, f2, f1, r=1.5, max_order=2.0):
    """Observed order, Richardson extrapolation and GCI (safety factor 1.25) of three levels, coarse to fine.

    The order used for the extrapolation and the GCI is capped at ``max_order``: an
    observed order far above the element's (the web ladder's 6.8) says the finest two
    levels agree closely, not that the error falls that fast, and would shrink the GCI
    to nothing.
    """
    order = float(np.log((f3 - f2) / (f2 - f1)) / np.log(r))
    p = min(order, max_order)
    correction = (f2 - f1) / (r**p - 1.0)
    return order, f1 - correction, 1.25 * abs(correction) / f1


def _step(r):
    return r.get("first_step", STEP)


def _compare(ccx, by_mesh):
    ref = by_mesh.get(ccx["mesh"])
    lam_c = np.array(ccx["load_factors"])
    print(f"\nCalculiX NLGEOM on {ccx['mesh']}, a = {ccx['amplitude']:g} t, load control to {CCX_LOAD} x ULS: "
          f"{len(lam_c) - 1} increments, last converged load factor {lam_c[-1]:.3f}, {ccx['runtime'] / 60:.1f} min")
    if ref is None:
        return
    lam_n, stop = _rising(ref)
    for lam in (0.5, 1.0, 1.2, 1.36, ref["collapse"] or lam_n[-1]):
        if lam > lam_c[-1] or lam > lam_n[-1]:
            continue
        row = []
        for key, scale in (("tip_flap", 1e3), ("web_distortion", 1e3)):
            if key in ref and key in ccx:
                a = scale * np.interp(lam, lam_n, np.array(ref[key])[:stop])
                c = scale * np.interp(lam, lam_c, ccx[key])
                row.append(f"{key.replace('_', ' ')} native {a:6.1f} mm, CalculiX {c:6.1f} mm ({100 * (a / c - 1):+.0f}%)")
        print(f"  {lam:5.3f} x ULS: " + "; ".join(row))
    if ref["collapse"]:
        state = ("reaches" if lam_c[-1] >= CCX_LOAD - 1e-9 else "stops converging at")
        print(f"  collapse: native {ref['collapse']:.3f}; CalculiX {state} {lam_c[-1]:.3f} "
              f"({100 * (lam_c[-1] / ref['collapse'] - 1):+.1f}%)")


def figure(native, ccx):
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 9.0), layout="constrained")
    sweep = [r for r in native if r["mesh"] == "ex29" and _step(r) == STEP]
    def levels(names):
        return [next(r for r in native if r["mesh"] == m and r["amplitude"] == LADDER_AMPLITUDE
                     and _step(r) == LADDER_STEP) for m in names]

    ladder, k_ladder = levels(LADDER), levels(K_LADDER)
    mesh_colour = {"ex29": SERIES[0], LADDER[0]: SERIES[1], LADDER[1]: SERIES[2], LADDER[2]: SERIES[3],
                   K_LADDER[0]: SERIES[4], K_LADDER[1]: SERIES[5], K_LADDER[2]: SERIES[6]}

    ax = axes[0, 0]
    for r in sweep:
        label = "perfect" if r["amplitude"] == 0.0 else f"{r['amplitude']:g} t"
        ax.plot(1e3 * np.array(r["tip_flap"]), r["load_factors"], "-o", ms=3, color=COLOURS[r["amplitude"]],
                label=label)
    for c in ccx:
        if c["mesh"] == "ex29":
            ax.plot(1e3 * np.array(c["tip_flap"]), c["load_factors"], "s", ms=4, mfc="none", color=TEXT_SECONDARY,
                    label=f"CalculiX NLGEOM, {c['amplitude']:g} t")
    lin = sweep[0]["linear_buckling"]
    ax.axhline(lin, color=TEXT_SECONDARY, lw=0.8, ls=":")
    ax.text(0.02, lin, " linear buckling", va="bottom", fontsize=8, color=TEXT_SECONDARY,
            transform=ax.get_yaxis_transform())
    ax.set_xlabel("tip flapwise deflection (mm)")
    ax.set_ylabel("load factor on ULS")
    ax.set_title("Load path to collapse, Example 29 mesh", loc="left")
    ax.legend(fontsize=8)

    ax = axes[0, 1]
    rows = [r for r in sweep if r["collapse"]]
    ax.plot([r["amplitude"] for r in rows], [r["collapse"] / r["linear_buckling"] for r in rows], "-o",
            color=SERIES[0], label="Example 29 mesh (54k DOF)")
    for r in ladder:
        ax.plot([r["amplitude"]], [r["collapse"] / r["linear_buckling"]], "s", color=mesh_colour[r["mesh"]],
                label=f"web ladder {r['mesh']} ({r['n_dof'] / 1e3:.0f}k DOF)")
    ax.set_xlabel("imperfection amplitude / skin thickness")
    ax.set_ylabel("collapse / linear buckling factor")
    ax.set_title("Knock-down", loc="left")
    ax.legend(fontsize=8)

    ax = axes[1, 0]
    for rows, colour, name in ((k_ladder, SERIES[4], "k ladder (whole blade)"), (ladder, SERIES[1], "web ladder")):
        dof = np.array([r["n_dof"] for r in rows])
        ax.plot(dof / 1e3, [r["collapse"] for r in rows], "-o", color=colour,
                label=f"collapse, {LADDER_AMPLITUDE:g} t, {name}")
    dof = np.array([r["n_dof"] for r in ladder])
    ax.plot(dof / 1e3, [r["linear_buckling"] for r in ladder], "--o", color=TEXT_SECONDARY, label="linear buckling")
    extrapolated = convergence(*(r["collapse"] for r in ladder))[1]
    ax.axhline(extrapolated, color=SERIES[1], lw=0.8, ls=":")
    ax.text(0.98, extrapolated, f"extrapolated {extrapolated:.3f} ", ha="right", va="top", fontsize=8,
            color=SERIES[1], transform=ax.get_yaxis_transform())
    ex29 = next(r for r in native if r["mesh"] == "ex29" and r["amplitude"] == LADDER_AMPLITUDE
                and _step(r) == LADDER_STEP)
    ax.plot([ex29["n_dof"] / 1e3], [ex29["collapse"]], "D", color=SERIES[0], label="collapse, Example 29 mesh")
    for c in ccx:
        n = next((r["n_dof"] for r in native if r["mesh"] == c["mesh"]), None)
        if n is not None:
            ax.plot([n / 1e3], [c["load_factors"][-1]], "^", mfc="none", color=TEXT_SECONDARY,
                    label="CalculiX, last converged load" if c is ccx[0] else None)
    ax.set_xlabel("degrees of freedom (thousands)")
    ax.set_ylabel("load factor on ULS")
    ax.set_title("Mesh convergence", loc="left")
    ax.legend(fontsize=8)

    ax = axes[1, 1]
    ccx_partners = [r for r in k_ladder if r["mesh"] in CCX_MESHES]  # the k-ladder meshes CalculiX ran
    for r in ladder + ccx_partners + [ex29]:
        if "web_distortion" in r:
            ax.plot(1e3 * np.array(r["web_distortion"]), r["load_factors"], "-", color=mesh_colour[r["mesh"]],
                    label=f"native, {r['mesh']}")
    for c in ccx:
        if "web_distortion" in c:
            ax.plot(1e3 * np.array(c["web_distortion"]), c["load_factors"], "s", ms=4, mfc="none",
                    color=mesh_colour[c["mesh"]], label=f"CalculiX, {c['mesh']}")
    ax.set_xlim(0.0, 40.0)
    ax.set_xlabel("largest shear-web distortion (mm)")
    ax.set_ylabel("load factor on ULS")
    ax.set_title(f"Shear-web buckling, {LADDER_AMPLITUDE:g} t", loc="left")
    ax.legend(fontsize=8)
    save(fig, __file__, "blade_collapse.png")


def _cached(pattern):
    return [json.loads(p.read_text(encoding="utf-8")) for p in sorted(RUNS.glob(pattern))]


def main(part: str = "all"):
    if part in ("all", "native"):
        for amplitude in AMPLITUDES:
            run_native("ex29", amplitude)
        for mesh in ("ex29",) + K_LADDER + LADDER:
            run_native(mesh, LADDER_AMPLITUDE, first_step=LADDER_STEP)
    if part in ("all", "ccx"):
        for mesh in CCX_MESHES:
            run_calculix(mesh)
    native = _cached("native_*.json")
    ccx = [_with_distortion(c) for c in _cached("calculix_*.json")]
    order = {m: i for i, m in enumerate(MESHES)}
    native.sort(key=lambda r: (order[r["mesh"]], r["amplitude"], -_step(r)))
    ccx.sort(key=lambda c: order[c["mesh"]])
    if native:
        report(native, ccx)
        figure(native, ccx)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "all")
