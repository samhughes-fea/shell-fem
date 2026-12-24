"""Reference case R1 for the section model: short cantilever boxes under gravity, rotation and pressure.

A rectangular aluminium box (0.4 x 0.2 m, 8 mm walls, 1.2 m long), clamped at the root
and open at the tip, on Quad8 shells. The cases live in
``shell_fem.verification.section_reference_cases``:

* gravity across the box: tip deflection against the Timoshenko cantilever;
* rotation about an axis through the root: tip extension against the rotating bar;
* internal pressure: the bulge of the wide wall, which has no closed form;
* a circular tube under internal pressure: radial growth against p R^2 / (E t).

Each box case runs on three meshes (2, 4 and 8 elements across the height) for its
observed order and grid convergence index. Writes results.json (every number of the
README and of V12) and figures/section_reference_boxes.png. ``--replot`` redraws from
results.json without solving.
"""

import json
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.plotting import REFERENCE, SERIES, plt, save
from shell_fem import LoadCase
from shell_fem.verification import section_reference_cases as rc

HERE = Path(__file__).resolve().parent
MESHES = (2, 4, 8)
FINE = 4            # the mesh of the profiles
CASES = {"box_gravity": "Gravity: tip deflection (m)", "box_centrifugal": "Rotation at 20 rad/s: tip extension (m)",
         "box_pressure": "Pressure of 10 kPa: bulge of the wide wall (m)"}


def profiles():
    """Corner motion along the span (gravity, rotation) and the wide wall's shape at mid-span (pressure)."""
    blade = rc.box_blade("quad8", FINE)
    L, b, h = rc.BOX["length"], rc.BOX["width"] / 2.0, rc.BOX["height"] / 2.0
    z = [float(v) for v in blade.span_positions]
    gravity = rc._run(blade, LoadCase("gravity").add_body_load((0.0, -rc.GRAVITY, 0.0)))
    rotation = rc._run(blade, LoadCase("rotation").add_centrifugal(20.0, origin=(0.0, 0.0, 0.0), axis=(0.0, 1.0, 0.0)))
    pressure = rc._run(blade, LoadCase("pressure").add_pressure(1.0e4))
    mesh = blade.mesh
    top = sorted((k for k in mesh.node_ids
                  if abs(mesh.node_coordinates(k)[2] - L / 2.0) < 1e-9 and abs(mesh.node_coordinates(k)[1] - h) < 1e-9),
                 key=lambda k: mesh.node_coordinates(k)[0])
    corner = rc.corner_translation(blade, pressure, L / 2.0)[1]
    return dict(z=z,
                gravity=[float(-rc.corner_translation(blade, gravity, v)[1]) for v in z],
                gravity_mean=[float(-t[1]) for t in gravity.deflection.translation],
                rotation=[float(rc.corner_translation(blade, rotation, v)[2]) for v in z],
                wall_x=[float(mesh.node_coordinates(k)[0]) for k in top],
                wall_bulge=[float(pressure.solution.node_displacement(k)[1] - corner) for k in top],
                half_width=b)


def solve():
    results = dict(example="40_section_reference_boxes", box=dict(rc.BOX),
                   material=dict(E=rc.E, nu=rc.NU, density=rc.RHO), element="quad8", cases={})
    for case in CASES:
        runs = [rc.PROBLEMS[case]("quad8", n) for n in MESHES]
        gci = rc.box_convergence(case, ns=tuple(reversed(MESHES)))
        results["cases"][case] = dict(
            n=list(MESHES), dofs=[r.n_dof for r in runs], values=[r.value for r in runs], reference=runs[0].reference,
            order=gci.order, extrapolated=gci.extrapolated, gci=gci.gci, asymptotic=bool(gci.in_asymptotic_range()))
        print(f"{case:<16}" + "".join(f"{r.value:14.6e}" for r in runs)
              + f"   reference {runs[0].reference:.6e}   fine/reference {runs[-1].ratio:.4f}"
              f"   order {gci.order:.2f}   GCI {100 * gci.gci:.4f}%")
    tube = rc.tube_pressure()
    results["cases"]["tube_pressure"] = dict(n=[tube.n], dofs=[tube.n_dof], values=[tube.value], reference=tube.reference)
    print(f"{'tube_pressure':<16}{tube.value:14.6e}   reference {tube.reference:.6e}   ratio {tube.ratio:.4f}")
    long_box = rc.box_gravity("quad8", 2, length=4.8)
    no_poisson = rc.box_centrifugal("quad8", 2, poisson=0.0)
    results["limits"] = dict(gravity_long_box_ratio=long_box.ratio, centrifugal_no_poisson_ratio=no_poisson.ratio)
    print(f"gravity at L = 12 b: {long_box.ratio:.4f} of Timoshenko; rotation at nu = 0: {no_poisson.ratio:.6f} of the bar")
    results["profiles"] = profiles()
    return results


def figure(results):
    p = results["profiles"]
    z = np.array(p["z"])
    L = results["box"]["length"]
    s = rc.BoxSection(results["box"]["width"], results["box"]["height"], results["box"]["thickness"])
    q = rc.RHO * s.area * rc.GRAVITY
    G = rc.E / (2.0 * (1.0 + rc.NU))
    zz = np.linspace(0.0, L, 101)
    beam = (q / (24.0 * rc.E * s.second_moment_x) * (zz ** 4 - 4.0 * L * zz ** 3 + 6.0 * L ** 2 * zz ** 2)
            + q / (G * s.shear_area_y) * (L * zz - zz ** 2 / 2.0))
    bar = rc.RHO * 20.0 ** 2 / rc.E * (L ** 2 * zz / 2.0 - zz ** 3 / 6.0)
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 3.8))
    ax = axes[0]
    ax.plot(zz, 1e6 * beam, "--", color=REFERENCE, label="Timoshenko beam")
    ax.plot(z, 1e6 * np.array(p["gravity"]), "o-", color=SERIES[0], label="Shell, corners")
    ax.plot(z, 1e6 * np.array(p["gravity_mean"]), "s-", color=SERIES[1], ms=4, label="Shell, mean of the section")
    ax.set(xlabel="z (m)", ylabel="deflection (µm)", title="Gravity")
    ax.legend(frameon=False)
    ax = axes[1]
    ax.plot(zz, 1e6 * bar, "--", color=REFERENCE, label="Rotating bar")
    ax.plot(z, 1e6 * np.array(p["rotation"]), "o-", color=SERIES[0], label="Shell, corners")
    ax.set(xlabel="z (m)", ylabel="extension (µm)", title="Rotation, 20 rad/s")
    ax.legend(frameon=False)
    ax = axes[2]
    ax.plot(p["wall_x"], 1e3 * np.array(p["wall_bulge"]), "o-", color=SERIES[0])
    ax.set(xlabel="x across the wide wall (m)", ylabel="bulge relative to the corners (mm)",
           title="Internal pressure, 10 kPa, mid-span")
    fig.tight_layout()
    save(fig, __file__, "section_reference_boxes.png")


def main():
    warnings.simplefilter("ignore")
    start = time.perf_counter()
    path = HERE / "results.json"
    if "--replot" in sys.argv:
        results = json.loads(path.read_text(encoding="utf-8"))
    else:
        results = solve()
        path.write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")
    figure(results)
    print(f"({time.perf_counter() - start:.0f} s)")


if __name__ == "__main__":
    main()
