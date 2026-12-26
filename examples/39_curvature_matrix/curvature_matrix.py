"""The curvature validation matrix: every MITC element and the isogeometric shell, flat to doubly curved.

Each element that OpenSG offers (MITC4+, MITC3+, MITC9 on 8 and 9 nodes, the untied
Tri6), built on shell-fem's curved director base, and the isogeometric Kirchhoff-Love
and Reissner-Mindlin patches run a simply supported plate (flat), the Scordelis-Lo roof and the pinched
cylinder (singly curved), and the pinched hemisphere and the hyperboloid with free and
clamped ends (doubly curved), at R/t = 10, 100 and 1000, on regular and distorted
meshes. The matrix lives in ``shell_fem.verification.curvature_matrix``. On flat
elements each MITC element is also set beside OpenSG's (V10), when OpenSG is installed.

Writes figures/curvature_matrix.png and results.json (every run, read by the V11 page
of the docs). ``--replot`` redraws from results.json without solving; ``--workers N``
sets the processes (default: all cores); ``--only KEY`` (or ``KEY,KEY``) reruns those elements against the
references saved in results.json and keeps every other run.
"""

import json
import os
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

# One process per core, so one maths thread each (NumPy reads these when it is first
# imported): the default, one per core in every process, takes about twice as long.
for _variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_variable, "1")

import numpy as np

from _shared.plotting import DIVERGING, plt, save
from shell_fem.verification import curvature_matrix as cm

HERE = Path(__file__).resolve().parent
PROBLEMS = [p for level in cm.CURVATURES.values() for p in level]
TITLES = {
    "simply_supported_plate": "SS plate",
    "scordelis_lo": "Scordelis-Lo",
    "pinched_cylinder": "Pinched cylinder",
    "pinched_hemisphere": "Pinched hemisphere",
    "hyperboloid_free": "Hyperboloid, free",
    "hyperboloid_clamped": "Hyperboloid, clamped",
}

# The flat element of the OpenSG check (V10): a distorted quad and a triangle, unsymmetric T300/5208.
QUAD = np.array([[0.0, 0.0, 0.0], [1.2, 0.1, 0.0], [0.9, 1.1, 0.0], [-0.1, 0.8, 0.0]])
TRI = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.2, 0.9, 0.0]])
OPENSG_NODES = {"mitc4p": QUAD, "mitc3p": TRI, "mitc9_9": "quad9", "mitc9_8": "quad8", "tri6_untied": "tri6"}


def _mid_sides(corners):
    n = len(corners)
    return np.vstack([corners] + [(corners[i] + corners[(i + 1) % n]) / 2 for i in range(n)])


def opensg_differences():
    """||K_shell-fem - K_OpenSG|| / ||K_OpenSG|| on one flat element per MITC element, or {} without OpenSG."""
    try:
        from shell_fem.verification.opensg_elements import opensg_element_stiffness, wall_law
        import opensg  # noqa: F401
    except ImportError:
        print("OpenSG is not installed: the flat element check (V10) is skipped")
        return {}
    from laminate_constitutive_model import FSDTModel, Laminate, create_default_library
    from shell_fem.pre_processing.element_library.shell import DEFAULT_ELEMENTS

    laminate = Laminate.from_angles(create_default_library().get("T300/5208"), [0, 45, -45, 90, 0, 30], 0.002)
    out = {}
    for key, nodes in OPENSG_NODES.items():
        item = cm.element(key)
        X = {"quad9": lambda: np.vstack([_mid_sides(QUAD), QUAD.mean(axis=0)]), "quad8": lambda: _mid_sides(QUAD),
             "tri6": lambda: _mid_sides(TRI)}[nodes]() if isinstance(nodes, str) else nodes
        cls = DEFAULT_ELEMENTS.resolve(len(X), item.element)
        el = cls(1, list(range(len(X))), X, laminate, FSDTModel(), drilling_factor=0.0, **dict(item.options))
        K_sf = el.stiffness_matrix()
        K_osg = opensg_element_stiffness(el.coordinates, wall_law(el), normal=el.frame[2])
        out[key] = float(np.linalg.norm(K_sf - K_osg) / np.linalg.norm(K_osg))
        print(f"OpenSG {item.label:<24} {out[key]:.1e}")
    return out


def _reference(args):
    return args, cm.reference(*args)


def _entry(args):
    key, problem, slenderness, mesh, level, references = args
    warnings.simplefilter("ignore")
    return asdict(cm.run_entry(cm.element(key), problem, slenderness, mesh, level, references))


def run_all(workers, elements=cm.ELEMENTS, references=None):
    theories = sorted({e.theory for e in cm.ELEMENTS})
    with ProcessPoolExecutor(workers) as pool:
        if references is None:
            jobs = [(p, s, th) for p in PROBLEMS for s in cm.SLENDERNESS for th in theories]
            references = dict(pool.map(_reference, jobs))
            print(f"{len(references)} references done", flush=True)
        tasks = [(e.key, p, s, m, lv, references) for e in elements for p in PROBLEMS for s in cm.SLENDERNESS
                 for m in cm.MESHES for lv in cm.LEVELS]
        runs = list(pool.map(_entry, tasks))
    gaps = {f"{p}@{s:g}": references[(p, s, cm.KIRCHHOFF_LOVE)] / references[(p, s, cm.REISSNER_MINDLIN)]
            for p in PROBLEMS for s in cm.SLENDERNESS}
    return runs, gaps, references


def figure(runs):
    """Fine-mesh ratio for every element (rows) and problem x R/t x mesh (columns)."""
    columns = [(p, s, m) for p in PROBLEMS for m in cm.MESHES for s in cm.SLENDERNESS]
    data = np.full((len(cm.ELEMENTS), len(columns)), np.nan)
    singular = np.zeros(data.shape, dtype=bool)
    for i, e in enumerate(cm.ELEMENTS):
        for j, (p, s, m) in enumerate(columns):
            run = next(r for r in runs if r["element"] == e.key and r["problem"] == p and r["slenderness"] == s
                       and r["mesh"] == m and r["level"] == "fine")
            data[i, j] = run["value"] / run["reference"]
            singular[i, j] = cm.MatrixEntry(**run).singular
    fig, ax = plt.subplots(figsize=(15.0, 4.6))
    image = ax.imshow(np.log10(np.clip(data, 1e-2, 1e2)), cmap=DIVERGING.reversed(), vmin=-0.31, vmax=0.31,
                      aspect="auto")
    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            v = data[i, j]
            label = (f"{v:.2f}" if v < 9.995 else f"{v:.0f}") + ("†" if singular[i, j] else "")
            ax.text(j, i, label, ha="center", va="center", fontsize=6.5,
                    color="white" if abs(np.log10(max(v, 1e-9))) > 0.2 else "black",
                    fontweight="bold" if abs(v - 1.0) > cm.TOLERANCE and not singular[i, j] else "normal")
    ax.set_yticks(range(len(cm.ELEMENTS)), [e.label for e in cm.ELEMENTS])
    ax.set_xticks(range(len(columns)), [f"{s:g}" for _, s, _ in columns], fontsize=7)
    ax.set_xlabel("R/t (a/t for the plate); each problem: regular mesh, then distorted")
    ax.grid(False)
    for k, p in enumerate(PROBLEMS):
        centre = k * 2 * len(cm.SLENDERNESS) + len(cm.SLENDERNESS) - 0.5
        ax.text(centre, -0.6, TITLES[p], ha="center", va="bottom", fontsize=9, fontweight="bold")
        ax.axvline(k * 2 * len(cm.SLENDERNESS) - 0.5, color="black", lw=1.5)
        ax.axvline(k * 2 * len(cm.SLENDERNESS) + len(cm.SLENDERNESS) - 0.5, color="black", lw=0.5, ls=":")
    for level, x in (("flat", 0), ("single curvature", 1), ("double curvature", 3)):
        ax.text(x * 2 * len(cm.SLENDERNESS) - 0.4, -1.05, level, ha="left", va="bottom", fontsize=9, style="italic")
    fig.colorbar(image, ax=ax, shrink=0.9, ticks=np.log10([0.5, 0.8, 1.0, 1.25, 2.0]),
                 label="computed / converged").ax.set_yticklabels(["≤ 0.5", "0.8", "1", "1.25", "≥ 2"])
    fig.suptitle("Fine mesh, computed over converged: bold cells miss by more than 5 %; "
                 "† no converged Reissner-Mindlin value (point load, R/t = 10)", x=0.01, ha="left",
                 fontsize=12, fontweight="bold", y=1.12)
    save(fig, __file__, "curvature_matrix.png")


def main():
    """Run the matrix; ``--replot`` redraws the figure from the saved results.json."""
    warnings.simplefilter("ignore")
    start = time.perf_counter()
    if "--replot" in sys.argv:
        results = json.loads((HERE / "results.json").read_text(encoding="utf-8"))
        runs = results["runs"]
    else:
        workers = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else os.cpu_count()
        if "--only" in sys.argv:
            keys = sys.argv[sys.argv.index("--only") + 1].split(",")
            old = json.loads((HERE / "results.json").read_text(encoding="utf-8"))
            references = {(r["problem"], r["slenderness"], r["theory"]): r["value"] for r in old["references_values"]}
            new, gaps, references = run_all(workers, [cm.element(key) for key in keys], references)
            runs = [r for r in old["runs"] if r["element"] not in keys] + new
            order = {e.key: i for i, e in enumerate(cm.ELEMENTS)}
            runs.sort(key=lambda r: order[r["element"]])
            opensg = old["opensg"]
        else:
            opensg = opensg_differences()
            runs, gaps, references = run_all(workers)
        entries = [cm.MatrixEntry(**r) for r in runs]
        coverage = {e.key: [c for c in cm.CURVATURES if cm.covers(entries, e.key, c)] for e in cm.ELEMENTS}
        for key, levels in coverage.items():
            print(f"{cm.element(key).label:<26} covers {', '.join(levels) or 'nothing'}")
        for problem in cm.check_claims(entries):
            print("CLAIM CONTRADICTED:", problem)
        results = dict(example="39_curvature_matrix", tolerance=cm.TOLERANCE,
                       elements=[dict(key=e.key, label=e.label, element=e.element, meshes=list(e.meshes),
                                      theory=e.theory, options=dict(e.options)) for e in cm.ELEMENTS],
                       references={th: dict(element=name, n=n) for th, (name, n) in cm.REFERENCES.items()},
                       singular={th: [list(x) for x in v] for th, v in cm.SINGULAR.items()},
                       opensg=opensg, theory_gap=gaps, coverage=coverage,
                       references_values=[dict(problem=p, slenderness=s, theory=th, value=v)
                                          for (p, s, th), v in references.items()],
                       runs=runs)
        (HERE / "results.json").write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")
    figure(runs)
    print(f"({time.perf_counter() - start:.0f} s)")


if __name__ == "__main__":
    main()
