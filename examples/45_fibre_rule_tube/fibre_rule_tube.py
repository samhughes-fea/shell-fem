"""Reference case R6 for the section model: a tube whose tape's fibre angle follows a geodesic rule.

A tube of circular section, clamped at the root and open at the tip (1 m diameter at the
root, 4 m long, 4 mm glass [0/90]s wall), with a 2 mm carbon tape over the middle of its
suction half laid as a geodesic from mid-span at 15 degrees. The geometry kernel
evaluates the rule per element (``ShellMesh.layer_angles``, kernel decision 0051) and
the element takes the angle through ``build_layered``'s ``angles=``. The cases live in
``shell_fem.verification.fibre_rule_cases``:

* the untaped cylinder: extension and twist against the thin tube's closed forms;
* the taped cylinder: a geodesic is a helix, so the rule must equal the constant angle;
* the taped cone (tip 0.6 m): each element's angle against Clairaut's relation, and the
  tube's extension and twist over three meshes, with the constant-angle tape beside it.

Needs a kernel with fibre rules (v0.9.16 or later). Writes results.json and
figures/fibre_rule_tube.png. ``--replot`` redraws from results.json without solving.
"""

import json
import sys
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.plotting import REFERENCE, SERIES, plt, save
from shell_fem.verification import fibre_rule_cases as fc

HERE = Path(__file__).resolve().parent
HS = (0.3, 0.2, 0.1)    # kernel element sizes, coarse to fine (the kernel's h does not refine monotonically)
CONE = 0.6
QUANTITIES = ("axial_extension", "axial_twist", "torque_twist")


def solve():
    results = dict(example="45_fibre_rule_tube", tube=dict(fc.TUBE), tape=dict(fc.TAPE), loads=dict(fc.LOADS),
                   element="quad8_curved")
    closed = fc.bare_tube_closed_form()
    bare = fc.tape_tube_case(1.0, HS[-1], tape=False)
    results["bare_cylinder"] = dict(h=HS[-1], dofs=bare.n_dof, values=bare.as_dict(), closed_form=closed)
    print(f"bare cylinder: extension {bare.axial_extension:.6e} / {closed['axial_extension']:.6e}, "
          f"twist {bare.torque_twist:.6e} / {closed['torque_twist']:.6e}")
    rule, const = fc.tape_tube_case(1.0, HS[1]), fc.tape_tube_case(1.0, HS[1], rule=False)
    diff = max(abs(getattr(rule, q) / getattr(const, q) - 1.0) for q in QUANTITIES)
    results["cylinder"] = dict(h=HS[1], dofs=rule.n_dof, rule=rule.as_dict(), constant=const.as_dict(),
                               max_relative_difference=diff)
    print(f"cylinder: rule against constant angle, largest relative difference {diff:.2e}")
    z, a, c = fc.tape_angles(CONE, HS[-1])
    results["cone_angles"] = dict(h=HS[-1], z=z.tolist(), kernel=a.tolist(), clairaut=c.tolist(),
                                  max_error_deg=float(np.abs(a - c).max()))
    print(f"cone: {len(z)} taped elements, angle {a.min():.3f} to {a.max():.3f} deg, "
          f"largest difference from Clairaut {np.abs(a - c).max():.4f} deg")
    runs = [fc.tape_tube_case(CONE, h) for h in HS]
    const = fc.tape_tube_case(CONE, HS[-1], rule=False)
    cone = dict(h=list(HS), dofs=[r.n_dof for r in runs], elements=[r.n_elements for r in runs], size=[r.size for r in runs], constant_fine=const.as_dict(), quantities={})
    for q in QUANTITIES:
        gci = fc.tape_tube_convergence(q, CONE, answers=list(reversed(runs)))
        cone["quantities"][q] = dict(values=[getattr(r, q) for r in runs], order=gci.order,
                                     extrapolated=gci.extrapolated, gci=gci.gci,
                                     asymptotic=bool(gci.in_asymptotic_range()),
                                     rule_over_constant=getattr(runs[-1], q) / getattr(const, q))
        print(f"cone {q:<16}" + "".join(f"{getattr(r, q):14.6e}" for r in runs)
              + f"   order {gci.order:.2f}   GCI {100 * gci.gci:.4f}%"
              f"   rule/constant {getattr(runs[-1], q) / getattr(const, q):.4f}")
    results["cone"] = cone
    return results


def figure(results):
    ca = results["cone_angles"]
    z, a, c = (np.array(ca[k]) for k in ("z", "kernel", "clairaut"))
    order = np.argsort(z)
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 3.8))
    ax = axes[0]
    ax.plot(z[order], c[order], "--", color=REFERENCE, label="Clairaut, r sin(a) = const")
    ax.plot(z, a, "o", color=SERIES[0], ms=3, label="Kernel, per element")
    ax.axhline(results["tape"]["angle"], color=SERIES[1], lw=1, label="Constant-angle tape")
    ax.set(xlabel="z (m)", ylabel="tape angle from the meridian (deg)", title=f"Tape angles follow Clairaut to {ca['max_error_deg']:.2f} deg")
    ax.legend(frameon=False)
    ax = axes[1]
    cone = results["cone"]
    for i, q in enumerate(QUANTITIES):
        v = np.array(cone["quantities"][q]["values"])
        ax.plot(cone["size"], 100.0 * (v / v[-1] - 1.0), "o-", color=SERIES[i], label=q.replace("_", " "))
    ax.set(xlabel="mean element size (m)", ylabel="difference from the finest mesh (%)",
           title="The cone's answers move under 0.04% with the mesh")
    ax.invert_xaxis()
    ax.legend(frameon=False)
    fig.tight_layout()
    save(fig, __file__, "fibre_rule_tube.png")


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
