"""Spinning and prestressed structures: natural frequencies, whirl and Campbell diagrams (reference case R8).

The problems live in ``shell_fem.verification.rotating_benchmarks``:

* a thin ring spinning about its axis: each pair of bending waves splits into a forward
  and a backward one, against the closed form (Bryan's split);
* a slender strip turning about its root, flapping and lagging, against the rotating beam;
* a flexible strip coned out of the plane of rotation, which straightens it: modes about the
  mesh and about the deformed shape, against a beam with unlimited rotations;
* a square cantilever plate at two setting angles, against CalculiX, and a thin one that
  untwists as it spins, again about the mesh and about the deformed shape;
* a cylinder clamped at one end spinning about its axis, against CalculiX;
* R8, a 4 m aluminium box: spinning about its long axis, through the speeds at which it
  diverges; turning like a blade; and at rest under an axial load. Two meshes.

CalculiX must be on the PATH as ``ccx`` for its columns; without it the saved ones are
kept. Writes results.json (every number of the README, V9 and V12) and
figures/spinning_structures.png. ``--replot`` redraws from results.json without solving.
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.plotting import REFERENCE, SERIES, plt, save
from laminate_constitutive_model import FSDTModel
from shell_fem import BoundaryConditions, CylindricalPanelBuilder, campbell_diagram
from shell_fem.verification import rotating_benchmarks as rb
from shell_fem.verification.shell_benchmarks import isotropic_laminate

HERE = Path(__file__).resolve().parent
RING_SPEEDS = (0.0, 100.0, 200.0, 300.0, 400.0)
STRIP_SPEEDS = (0.0, 2.0, 4.0, 6.0, 8.0, 12.0)
PLATE_SPEEDS = (0.0, 1.0, 2.0)
PLATE_ANGLES = (0.0, 45.0)
CONE_ANGLE, CONED_SPEEDS = 30.0, (0.0, 2.0, 4.0, 6.0, 8.0)
THIN, THIN_SPEEDS = 0.005, (0.0, 1.0, 2.0, 3.0, 4.0, 6.0)
STEADY_STATES = ("linear", "nonlinear")
CYLINDER = dict(radius=0.5, length=1.0, thickness=0.02)
CYLINDER_SPEEDS = (0.0, 100.0, 200.0)
BOX_FORCES = (-4.0e5, 0.0, 4.0e5)
BLADE_SPEEDS = (0.0, 50.0, 100.0)


def calculix(mesh, clamped, thickness, omega, axis, count):
    """CalculiX's frequencies (rad/s): S8R shells, a static step with CENTRIF, then *FREQUENCY and
    *COMPLEX FREQUENCY, CORIOLIS about it."""
    lines = ["*NODE, NSET=NALL"]
    lines += ["%d,%.12g,%.12g,%.12g" % (k, *mesh.node_coordinates(k)) for k in mesh.node_ids]
    lines += ["*ELEMENT, TYPE=S8R, ELSET=EALL"]
    lines += [",".join(str(v) for v in (e.element_id, *e.node_ids)) for e in mesh.elements]
    lines += ["*NSET, NSET=ROOT"] + [f"{k}," for k in clamped]
    lines += ["*BOUNDARY", "ROOT,1,6", "*MATERIAL, NAME=AL", "*ELASTIC", f"{rb.E_AL:g},{rb.NU_AL:g}",
              "*DENSITY", f"{rb.RHO_AL:g}", "*SHELL SECTION, ELSET=EALL, MATERIAL=AL", f"{thickness:g}"]
    if omega:
        spin = ["*DLOAD", "EALL,CENTRIF,%.12g,0,0,0,%.12g,%.12g,%.12g" % (omega ** 2, *axis)]
        lines += ["*STEP, NLGEOM", "*STATIC", *spin, "*END STEP",
                  "*STEP, PERTURBATION", "*FREQUENCY, STORAGE=YES", str(count), *spin, "*END STEP",
                  "*STEP, PERTURBATION", "*COMPLEX FREQUENCY, CORIOLIS", str(count), *spin, "*END STEP"]
    else:
        lines += ["*STEP", "*FREQUENCY", str(count), "*END STEP"]
    with tempfile.TemporaryDirectory() as folder:
        (Path(folder) / "job.inp").write_text("\n".join(lines) + "\n", encoding="utf-8")
        run = subprocess.run(["ccx", "-i", "job"], cwd=folder, capture_output=True, text=True,
                             env=dict(os.environ, OMP_NUM_THREADS="1"))
        data = (Path(folder) / "job.dat").read_text(encoding="utf-8")
    if "*ERROR" in run.stdout:
        raise RuntimeError(run.stdout[-1000:])
    table = data[data.rindex("E I G E N V A L U E   O U T P U T"):]  # the last step's
    values = []
    for line in table.splitlines()[1:]:
        fields = line.split()
        if "P A R T" in line or "E F F E C" in line:
            break
        if fields and fields[0].isdigit():
            values.append(float(fields[1] if omega else fields[2]))
    return values


def cylinder_model():
    c = CYLINDER
    named = CylindricalPanelBuilder(c["radius"], c["length"], 6, 24, 0.0, 360.0, element="quad8_curved").build_named(
        isotropic_laminate(rb.E_AL, rb.NU_AL, c["thickness"], density=rb.RHO_AL), FSDTModel())
    return named, BoundaryConditions().clamp(named.nodes("x0"))


def modes_dict(diagram):
    return dict(speeds=diagram.spin_rates.tolist(), frequencies=diagram.angular_frequencies_rad_s.tolist(),
                growth=diagram.growth_rates.tolist(), whirl=np.round(diagram.whirl, 6).tolist(),
                negative_stiffness=[r.negative_stiffness for r in diagram])


def solve(saved):
    has_ccx = shutil.which("ccx") is not None
    if not has_ccx:
        print("CalculiX (ccx) is not on the PATH; its saved values are kept.")
    results = dict(example="46_spinning_structures", units="rad/s unless a parameter")

    ring = [rb.spinning_ring(w) for w in RING_SPEEDS]
    results["ring"] = dict(speeds=RING_SPEEDS, waves=[2, 3, 4], computed=[c.tolist() for c, _ in ring],
                           reference=[r.tolist() for _, r in ring],
                           bryan=[[rb.bryan_frequencies(n, w) for n in (2, 3, 4)] for w in RING_SPEEDS])
    print("ring: worst error", max(np.abs(c / r - 1.0).max() for c, r in ring))

    results["strip"] = {}
    for plane in ("flap", "lag"):
        runs = [rb.rotating_strip(s, plane) for s in STRIP_SPEEDS]
        results["strip"][plane] = dict(speeds=STRIP_SPEEDS, computed=[c.tolist() for c, _ in runs],
                                       reference=[r.tolist() for _, r in runs])
        print("strip", plane, ": worst error", max(np.abs(c / r - 1.0).max() for c, r in runs))

    reference = [rb.coned_beam_parameters(s, CONE_ANGLE) for s in CONED_SPEEDS]
    results["coned"] = dict(angle=CONE_ANGLE, speeds=CONED_SPEEDS, reference=[f.tolist() for f, _ in reference],
                            tip_reference=[t for _, t in reference])
    for state in STEADY_STATES:
        runs = [rb.coned_strip(s, CONE_ANGLE, state) for s in CONED_SPEEDS]
        results["coned"][state] = dict(computed=[f.tolist() for f, _ in runs], tip=[t for _, t in runs])
        print(f"coned strip, {state} steady state: worst error",
              max(np.abs(f / r - 1.0).max() for (f, _), (r, _) in zip(runs, reference)))

    results["plate"] = {}
    named, _ = rb.plate_model()
    for angle in PLATE_ANGLES:
        diagram, scale = rb.rotating_plate(PLATE_SPEEDS, angle), rb.plate_time_scale()
        ours = diagram.angular_frequencies_rad_s * scale
        ccx = ([[f * scale for f in calculix(named.mesh, named.nodes("left"), rb.PLATE["thickness"], s / scale,
                                             rb.plate_axis(angle), 5)] for s in PLATE_SPEEDS] if has_ccx
               else saved["plate"][f"{angle:g}"]["calculix"])
        results["plate"][f"{angle:g}"] = dict(speeds=PLATE_SPEEDS, computed=ours.tolist(), calculix=ccx)
        print(f"plate at {angle:g} deg over CalculiX:\n", np.round(ours / np.array(ccx), 4))

    named, scale = rb.plate_model(thickness=THIN)[0], rb.plate_time_scale(THIN)
    ccx = ([[f * scale for f in calculix(named.mesh, named.nodes("left"), THIN, s / scale, rb.plate_axis(45.0), 5)]
            for s in THIN_SPEEDS] if has_ccx else saved["thin_plate"]["calculix"])
    results["thin_plate"] = dict(thickness=THIN, angle=45.0, speeds=THIN_SPEEDS, calculix=ccx)
    for state in STEADY_STATES:
        ours = rb.rotating_plate(THIN_SPEEDS, 45.0, thickness=THIN, steady_state=state).angular_frequencies_rad_s * scale
        results["thin_plate"][state] = ours.tolist()
        print(f"thin plate at 45 deg over CalculiX, {state} steady state:\n", np.round(ours / np.array(ccx), 4))

    named, bcs = cylinder_model()
    diagram = campbell_diagram(named.mesh, bcs, CYLINDER_SPEEDS, axis=(1.0, 0.0, 0.0), n_modes=6)
    ccx = ([calculix(named.mesh, named.nodes("x0"), CYLINDER["thickness"], s, (1.0, 0.0, 0.0), 8)[:6]
            for s in CYLINDER_SPEEDS] if has_ccx else saved["cylinder"]["calculix"])
    results["cylinder"] = dict(modes_dict(diagram), calculix=ccx, **{f"model_{k}": v for k, v in CYLINDER.items()})
    print("cylinder over CalculiX:\n", np.round(diagram.angular_frequencies_rad_s / np.array(ccx), 4))

    box = dict(length=rb.BOX_LENGTH, meshes={})
    for n in (2, 4):
        first, second = rb.spinning_box([0.0], n=n, n_modes=2)[0].angular_frequencies_rad_s
        speeds = ([0.25 * first * k for k in range(4)] + [0.9 * first] + np.linspace(first, second, 6)[1:-1].tolist()
                  + [1.05 * second, 1.2 * second, 1.35 * second, 1.5 * second]) if n == 2 else \
            [0.0, 0.5 * first, 0.5 * (first + second), 1.35 * second]
        spun = rb.spinning_box(speeds, n=n)
        tension = [rb.box_under_tension(f, n=n) for f in BOX_FORCES]
        box["meshes"][str(n)] = dict(
            n_dof=int(tension[0].modes.shape[0]), spinning=modes_dict(spun),
            theory=[[[z.real, z.imag] for z in rb.whirl_frequencies(first, second, w)] for w in speeds],
            blade=modes_dict(rb.box_blade_modes(BLADE_SPEEDS, n=n)),
            tension=dict(forces=BOX_FORCES, frequencies=[t.angular_frequencies_rad_s.tolist() for t in tension]))
        m = box["meshes"][str(n)]
        for s, f, g, w, t in zip(speeds, m["spinning"]["frequencies"], m["spinning"]["growth"], m["spinning"]["whirl"],
                                 m["theory"]):
            print(f"box n={n} at {s:7.2f}: {np.round(f[:2], 3)} growth {g[0]:.3f} whirl {np.round(w[:2], 3)} "
                  f"theory {np.round(t, 3).tolist()}")
        print("  as a blade", np.round(m["blade"]["frequencies"], 2).tolist())
        print("  under load", np.round(m["tension"]["frequencies"], 2).tolist(), flush=True)
    results["box"] = box
    return results


def figure(results):
    fig, axes = plt.subplots(3, 2, figsize=(12.0, 13.5))

    ax, ring = axes[0, 0], results["ring"]
    fine = np.linspace(0.0, RING_SPEEDS[-1], 81)
    for i, n in enumerate(ring["waves"]):
        exact = np.array([rb.ring_frequencies(n, w) for w in fine])
        computed = np.array(ring["computed"])[:, i]
        for j, (name, marker) in enumerate((("forward", "o"), ("backward", "^"))):
            ax.plot(fine, exact[:, j], "-", color=SERIES[i], lw=1.2)
            ax.plot(ring["speeds"], computed[:, j], marker, color=SERIES[i], mfc="none" if j else None,
                    label=f"n = {n}, {name}")
    ax.set(xlabel="spin rate (rad/s)", ylabel="frequency in the spinning frame (rad/s)",
           title="Spinning ring: shell (markers), closed form (lines)")
    ax.legend(fontsize=8)

    ax = axes[0, 1]
    fine = np.linspace(0.0, STRIP_SPEEDS[-1], 61)
    for i, plane in enumerate(("flap", "lag")):
        s = results["strip"][plane]
        exact = np.array([rb.rotating_beam_parameters(w, plane, count=2) for w in fine])
        ax.plot(fine, exact, "-", color=SERIES[i], lw=1.2)
        for k in range(2):
            ax.plot(s["speeds"], np.array(s["computed"])[:, k], "o", color=SERIES[i],
                    label=f"{plane}" if k == 0 else None)
    ax.plot(fine, fine, "--", color=REFERENCE, lw=1.0, label="once per turn")
    ax.set(xlabel=r"spin rate $\Omega L^2 \sqrt{\rho A / EI}$", ylabel=r"frequency $\omega L^2 \sqrt{\rho A / EI}$",
           title="Rotating strip: shell (markers), beam (lines)")
    ax.legend(fontsize=8)

    ax, c = axes[1, 0], results["coned"]
    fine = np.linspace(0.0, CONED_SPEEDS[-1], 41)
    exact = np.array([rb.coned_beam_parameters(s, c["angle"])[0] for s in fine])
    ax.plot(fine, exact[:, 0], "-", color=REFERENCE, lw=1.2, label="beam, unlimited rotations")
    for i, (state, name) in enumerate(zip(STEADY_STATES, ("about the mesh", "about the deformed shape"))):
        ax.plot(c["speeds"], np.array(c[state]["computed"])[:, 0], "^o"[i], color=SERIES[1 - i], label=name)
    ax.set(xlabel=r"spin rate $\Omega L^2 \sqrt{\rho A / EI}$", ylabel=r"frequency $\omega L^2 \sqrt{\rho A / EI}$",
           title="Strip coned by 30°: first flap mode")
    ax.legend(fontsize=8)

    ax, p = axes[1, 1], results["thin_plate"]
    ax.plot(p["speeds"], np.array(p["calculix"])[:, :3], "s", color=REFERENCE, mfc="none", ms=9)
    for i, state in enumerate(STEADY_STATES):
        ax.plot(p["speeds"], np.array(p[state])[:, :3], "^o"[i], color=SERIES[1 - i], ms=5)
        ax.plot([], [], "^o"[i], color=SERIES[1 - i], label=("about the mesh", "about the deformed shape")[i])
    ax.plot([], [], "s", color=REFERENCE, mfc="none", ms=9, label="CalculiX, NLGEOM")
    ax.set(xlabel=r"spin rate $\Omega a^2 \sqrt{\rho h / D}$", ylabel=r"frequency $\omega a^2 \sqrt{\rho h / D}$",
           title="Thin plate at 45°: first three modes")
    ax.legend(fontsize=8)

    ax, c = axes[2, 0], results["cylinder"]
    ax.plot(c["speeds"], np.array(c["calculix"]), "s", color=REFERENCE, mfc="none", ms=9)
    ax.plot(c["speeds"], np.array(c["frequencies"]), "o", color=SERIES[0], ms=4)
    ax.plot([], [], "o", color=SERIES[0], ms=4, label="shell-fem")
    ax.plot([], [], "s", color=REFERENCE, mfc="none", ms=9, label="CalculiX")
    ax.set(xlabel="spin rate (rad/s)", ylabel="frequency in the spinning frame (rad/s)",
           title="Clamped cylinder: first six modes against CalculiX")
    ax.legend(fontsize=8)

    ax, box = axes[2, 1], results["box"]["meshes"]["2"]
    s = box["spinning"]
    first, second = s["frequencies"][0][:2]
    fine = np.linspace(0.0, s["speeds"][-1], 301)
    exact = np.array([rb.whirl_frequencies(first, second, w) for w in fine])
    ax.axvspan(first, second, color=REFERENCE, alpha=0.12, lw=0)
    ax.annotate("diverges", xy=(0.5 * (first + second), 20.0), ha="center", fontsize=9)
    ax.plot(fine, exact.real, "-", color=REFERENCE, lw=1.2)
    ax.plot(s["speeds"], np.array(s["frequencies"])[:, :2], "o", color=SERIES[0])
    ax.plot([], [], "o", color=SERIES[0], label="shell")
    ax.plot([], [], "-", color=REFERENCE, lw=1.2, label="two coupled oscillators")
    ax.set(xlabel="spin rate (rad/s)", ylabel="frequency in the spinning frame (rad/s)",
           title="R8 box spinning about its long axis: first two modes")
    ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    save(fig, __file__, "spinning_structures.png")


def main():
    warnings.simplefilter("ignore")
    start = time.perf_counter()
    path = HERE / "results.json"
    saved = json.loads(path.read_text(encoding="utf-8")) if path.exists() else None
    if "--replot" in sys.argv:
        results = saved
    else:
        results = solve(saved)
        path.write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")
    figure(results)
    print(f"({time.perf_counter() - start:.0f} s)")


if __name__ == "__main__":
    main()
