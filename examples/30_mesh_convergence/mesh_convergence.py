"""Mesh convergence: the ASME grid convergence index of full-blade results.

The blade and loads are those of example 29 (a 10 m NACA blade from the kernel's shell
mesh under aero, gravity and rotation, and ULS = 1.35 aero + 1.1 gravity + 1.0 rotation).
It is meshed on two ladders of refined kernel meshes:

- flat Quad4 facets on the kernel's linear partition mesh: level k has 50k span bays and
  an edge of at most 0.2/k m across each partition (``shell_mesh(h=0.2 / k, zs=...)``),
  k = 1.5^n from 1 to 81/16;
- curved Quad8 on the kernel's curved second-order mesh (``quadratic_shell_mesh``) of its
  partition mesh: level k has 50k span bays and an edge of at most 0.2/k m across each
  partition (``shell_mesh(h=0.2 / k, zs=...)``), k = 1.5^n.

``blade_convergence_study`` solves ULS on each and reports, for the tip flap and
edge deflection, the tip twist, the root bending moments and the ULS buckling load factor,
the observed order of convergence, the Richardson extrapolated value and the GCI of the
finest mesh (Celik et al. 2008).

A tube ladder checks the procedure against beam theory first: its GCI band on the tip
twist holds m L^2 / (2 G J).
"""

import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "29_full_blade_loading"))

import numpy as np

from _shared.plotting import SERIES, TEXT_SECONDARY, plt, save
from full_blade_loading import L as L_BLADE
from full_blade_loading import ULS, blade, load_cases
from shell_fem import LoadCase
from shell_fem.pre_processing.load_library.blade_loads import add_sectional_force, add_sectional_torque
from shell_fem.simulation_runner.convergence import blade_convergence_study
from shell_fem.verification.blade_benchmarks import E, L, NU, R, T, tube_blade

LEVELS = (1.0, 3 / 2, 9 / 4, 27 / 8, 81 / 16)
CURVED_LEVELS = (4 / 9, 2 / 3, 1.0, 3 / 2, 9 / 4)
LADDERS = (("Quad4", SERIES[0], "o"), ("curved Quad8", SERIES[2], "s"))
TRACKED = (("tip_flap", "tip flap deflection (mm)", 1e3), ("tip_twist", "tip twist (degrees)", np.degrees(1.0)),
           ("buckling", "ULS buckling load factor", 1.0))


def span_stations(k):
    """The 50k + 1 span stations of level ``k`` (fixed, so every element shrinks by the same ratio)."""
    return list(np.linspace(0.0, L_BLADE, int(round(50 * k)) + 1))


def kernel_blade(k):
    """Level ``k`` of the Quad4 ladder: flat facets on the kernel's linear partition mesh."""
    return blade(h=0.2 / k, zs=span_stations(k), curved=False)


def curved_blade(k):
    """Level ``k`` of the curved Quad8 ladder: the kernel's curved mesh of its partition mesh."""
    return blade(h=0.2 / k, zs=span_stations(k))


def tube_study():
    m = 1000.0

    def loads(b):
        return [add_sectional_torque(add_sectional_force(LoadCase("c"), b, lambda z: (0.0, 1000.0, 0.0)), b,
                                     lambda z: m)]

    results = blade_convergence_study(lambda n: tube_blade("quad4", 2 * n, 2 * n), loads, "c", [4, 6, 9, 13],
                                      atol={"tip_edge": 1e-9, "root_My": 1e-3}).execute().get_results()
    GJ = 2.0 * np.pi * R ** 3 * T * E / (2.0 * (1.0 + NU))
    return results, m * L ** 2 / (2.0 * GJ)


def main():
    warnings.simplefilter("ignore")
    tube, exact = tube_study()
    g = tube.gci("tip_twist")
    print("tube, Quad4, tip twist under a uniform torque per span (beam theory "
          f"{exact:.6e} rad):")
    print(f"  fine {g.fine:.6e}  extrapolated {g.extrapolated:.6e}  p = {g.order:.2f}  GCI {100 * g.gci:.2f} %  "
          f"band [{g.band[0]:.6e}, {g.band[1]:.6e}]")

    ladders = {}
    for (name, _, _), build, levels in zip(LADDERS, (kernel_blade, curved_blade), (LEVELS, CURVED_LEVELS)):
        study = blade_convergence_study(build, load_cases, "ULS", levels, combinations=[ULS], buckling_modes=1)
        results = ladders[name] = study.execute().get_results()
        print(f"\nkernel blade, {name}, ULS:")
        print(results.table())
        n = len(results)
        for q in results.quantities:
            g, g2 = results.gci(q), results.gci(q, range(n - 4, n - 1))
            print(f"  {q:<10} p {g2.order:6.2f} -> {g.order:6.2f}   asymptotic ratio {g.asymptotic_ratio:8.4f}"
                  f"   reliable: {results.reliable(q)}")
    print("(GCI over the three finest meshes; * oscillatory convergence; ? not reliable: no positive order fits,")
    print(" or the order of the finest triple differs from the next by more than 30 %)")

    fig, axes = plt.subplots(2, 3, figsize=(13.0, 7.6))
    for col, (q, label, scale) in enumerate(TRACKED):
        short = label.split(" (")[0]
        top, bottom = axes[0, col], axes[1, col]
        titles = []
        for name, colour, marker in LADDERS:
            results = ladders[name]
            h, g, ok = results.h, results.gci(q), results.reliable(q)
            top.plot(h, scale * results.values(q), marker + "-", color=colour, label=f"{name} ladder")
            if ok:
                top.axhline(scale * g.extrapolated, color=colour, ls="--", lw=0.9)
                lo, hi = sorted((scale * g.band[0], scale * g.band[1]))
                top.errorbar([h[-1]], [scale * g.fine], yerr=[[scale * g.fine - lo], [hi - scale * g.fine]],
                             fmt="none", ecolor=colour, capsize=4, lw=1.6)
                error = np.abs(results.values(q) - g.extrapolated) / abs(g.extrapolated)
                keep = error > 0.0
                bottom.loglog(h[keep], error[keep], marker + "-", color=colour, label=f"{name}, p = {g.order:.2g}")
                titles.append(f"{name} GCI {100 * g.gci:.2g} %")
            else:   # no limit to measure from: show the change from each mesh to the next
                v = results.values(q)
                bottom.semilogx(h[1:], np.abs(v[1:] - v[:-1]) / abs(v[-1]), marker + ":", color=colour,
                                label=f"{name}: change from the next coarser mesh")
                titles.append(f"{name} not asymptotic")
        top.set_title(f"{short[0].upper() + short[1:]}\n" + ", ".join(titles), fontsize=9)
        top.set_xlabel("element size h (m)")
        top.set_ylabel(label)
        bottom.set_title(f"Distance from the extrapolated {short}", fontsize=9)
        bottom.set_xlabel("element size h (m)")
        bottom.set_ylabel("relative difference")
        bottom.legend(fontsize=7)
    axes[0, 0].legend(fontsize=8)
    fig.text(0.01, 0.005, "Dashed: Richardson extrapolation; bars: GCI of the finest mesh. "
             + "; ".join(f"{name} {ladders[name].levels[0].n_dof} to {ladders[name].levels[-1].n_dof} DOFs"
                         for name, _, _ in LADDERS)
             + ". Example 29 blade and loads, ULS combination.", fontsize=8, color=TEXT_SECONDARY)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    save(fig, __file__, "mesh_convergence.png")


if __name__ == "__main__":
    main()
