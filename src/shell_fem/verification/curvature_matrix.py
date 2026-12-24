"""The curvature validation matrix: each shell element on flat, singly and doubly curved shells.

OpenSG's MITC elements are flat. shell-fem builds the same elements on a curved
director base, and adds isogeometric Kirchhoff-Love and Reissner-Mindlin shells, so each element should
work at three levels of curvature. This module runs that claim as a matrix:

==========  ===========================================  ==================================
curvature   problems                                     reference
==========  ===========================================  ==================================
flat        simply supported square plate, uniform       Navier series of the element's
            pressure (and, element by element, the       own theory (closed form); OpenSG's
            OpenSG stiffness: V10)                       element on the same nodes
single      Scordelis-Lo roof, pinched cylinder          converged solution
double      pinched hemisphere, hyperboloid with free    converged solution
            ends and with clamped ends
==========  ===========================================  ==================================

Each problem runs at R/t (a/t for the plate) = 10, 100 and 1000, on a regular mesh
and on a distorted one (interior nodes moved by up to 0.3 of an element; for the
isogeometric patch, the same shift of its parametrisation), at three densities, each
of about the same number of DOFs for every element (n = 8, 16, 32 for the linear
elements and the patch, 4, 8, 16 for the quadratic elements).

The converged solution is that of the element's own theory, because the two
theories part on thick shells under point loads (the pinched cylinder at R/t = 10
differs by 21%): a fine curved Quad8 (48 x 48) for the Reissner-Mindlin elements, as
in ``locking_sweep``, and a fine isogeometric patch (degree 4, 32 x 32 spans) for
Kirchhoff-Love. ``theory_gap`` records the difference between them.

An element *covers* a curvature when every fine-mesh entry of that curvature, at
every R/t and on both meshes, is within ``TOLERANCE`` of its reference.
``CLAIMS`` states what each element covers; the V manual checks the saved results
against it at every docs build, so a claim that the data no longer support fails the
build.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

from laminate_constitutive_model.laminate_kinematics import CLPTModel

from shell_fem.verification import shell_benchmarks as _sb

#: The problems at each level of curvature.
CURVATURES: Dict[str, Tuple[str, ...]] = {
    "flat": ("simply_supported_plate",),
    "single": ("scordelis_lo", "pinched_cylinder"),
    "double": ("pinched_hemisphere", "hyperboloid_free", "hyperboloid_clamped"),
}

#: R/t (a/t for the plate) of each run.
SLENDERNESS: Tuple[float, ...] = (10.0, 100.0, 1000.0)

#: Interior node shift of each mesh, as a fraction of an element.
MESHES: Dict[str, float] = {"regular": 0.0, "distorted": 0.3}

#: The three mesh densities of every element.
LEVELS: Tuple[str, ...] = ("coarse", "medium", "fine")

#: Largest error of computed over reference on the fine mesh for an element to cover a curvature.
TOLERANCE = 0.05

REISSNER_MINDLIN = "reissner_mindlin"
KIRCHHOFF_LOVE = "kirchhoff_love"

#: The (problem, R/t) pairs whose converged value does not exist in a theory, left out of the
#: coverage. Under a point load the Reissner-Mindlin deflection is singular (it grows as
#: log(1/h), about 3% per halving of the mesh on the thick pinched cylinder), so the
#: "converged" value is only that of the reference mesh.
SINGULAR: Dict[str, Tuple[Tuple[str, float], ...]] = {"reissner_mindlin": (("pinched_cylinder", 10.0),),
                                                     "kirchhoff_love": ()}

#: The converged solution of each theory, as (element, n).
REFERENCES: Dict[str, Tuple[str, int]] = {REISSNER_MINDLIN: ("quad8_curved", 48), KIRCHHOFF_LOVE: ("iga4", 32)}


@dataclass(frozen=True)
class MatrixElement:
    """One column of the matrix.

    Attributes
    ----------
    key : str
        Short name used in the saved results.
    label : str
        Name in tables.
    element : str
        Element name for the benchmark builders (``"iga3"`` for the isogeometric patch).
    meshes : tuple of int
        Coarse, medium and fine n (elements, or knot spans, along each edge): each
        density has about the same number of DOFs for every element.
    theory : str
        ``REISSNER_MINDLIN`` or ``KIRCHHOFF_LOVE``.
    options : dict
        Extra element options (``tying="none"`` for the untied Tri6).
    """

    key: str
    label: str
    element: str
    meshes: Tuple[int, int, int]
    theory: str = REISSNER_MINDLIN
    options: Mapping[str, object] = field(default_factory=dict)


#: Every MITC element OpenSG has, on shell-fem's curved director base, and the isogeometric shell.
ELEMENTS: Tuple[MatrixElement, ...] = (
    MatrixElement("mitc4p", "MITC4+", "quad4_mitc4p", (8, 16, 32)),
    MatrixElement("mitc3p", "MITC3+", "tri3_mitc3p", (8, 16, 32)),
    MatrixElement("mitc9_9", "MITC9, 9 nodes", "quad9_mitc9", (4, 8, 16)),
    MatrixElement("mitc9_8", "MITC9, 8 nodes", "quad8_mitc9", (4, 8, 16)),
    MatrixElement("tri6_tied", "Tri6, MITC6 tying", "tri6", (4, 8, 16)),
    MatrixElement("tri6_untied", "Tri6, untied", "tri6", (4, 8, 16), options={"tying": "none"}),
    MatrixElement("dkt", "DKT", "tri3_dkt", (8, 16, 32), theory=KIRCHHOFF_LOVE),
    MatrixElement("dkq", "DKQ", "quad4_dkq", (8, 16, 32), theory=KIRCHHOFF_LOVE),
    MatrixElement("iga3", "Isogeometric KL, p = 3", "iga3", (8, 16, 32), theory=KIRCHHOFF_LOVE),
    MatrixElement("iga3_rm", "Isogeometric RM, p = 3", "iga3_rm", (8, 16, 32)),
)

#: The curvatures each element covers (see the module docstring), checked at each docs build.
CLAIMS: Dict[str, Tuple[str, ...]] = {
    "mitc4p": ("flat", "double"),
    "mitc3p": ("flat", "double"),
    "mitc9_9": ("flat", "single", "double"),
    "mitc9_8": ("flat", "double"),
    "tri6_tied": ("flat", "double"),
    "tri6_untied": (),
    "dkt": ("flat", "double"),
    "dkq": ("flat", "single", "double"),
    "iga3": ("flat", "single", "double"),
    "iga3_rm": ("flat", "single", "double"),
}


def element(key: str) -> MatrixElement:
    """The matrix element of that key."""
    for e in ELEMENTS:
        if e.key == key:
            return e
    raise KeyError(f"No matrix element '{key}'. Available: {', '.join(e.key for e in ELEMENTS)}")


def curvature_of(problem: str) -> str:
    """The curvature level of a matrix problem."""
    for level, problems in CURVATURES.items():
        if problem in problems:
            return level
    raise KeyError(f"'{problem}' is not a matrix problem")


@dataclass(frozen=True)
class MatrixEntry:
    """One run: an element on one problem, slenderness, mesh and density.

    Attributes
    ----------
    element : str
        Key of the matrix element.
    problem : str
        Problem name (a key of ``shell_benchmarks.LOCKING_PROBLEMS``).
    curvature : str
        ``"flat"``, ``"single"`` or ``"double"``.
    slenderness : float
        R/t, or a/t for the plate.
    mesh : str
        ``"regular"`` or ``"distorted"``.
    level : str
        ``"coarse"``, ``"medium"`` or ``"fine"``.
    n, n_dof : int
        Mesh density and number of DOFs.
    value, reference : float
        Computed quantity and the converged (or closed-form) value of the element's theory.
    """

    element: str
    problem: str
    curvature: str
    slenderness: float
    mesh: str
    level: str
    n: int
    n_dof: int
    value: float
    reference: float

    @property
    def ratio(self) -> float:
        return self.value / self.reference

    @property
    def error(self) -> float:
        return abs(self.ratio - 1.0)

    @property
    def singular(self) -> bool:
        """The converged value does not exist in this element's theory (``SINGULAR``)."""
        return (self.problem, self.slenderness) in SINGULAR[element(self.element).theory]


def _build(problem: str):
    return _sb.LOCKING_PROBLEMS[problem]


@lru_cache(maxsize=None)
def reference(problem: str, slenderness: float, theory: str) -> float:
    """The converged value of a problem at that slenderness, in that theory.

    The plate has a closed form (Navier, CLPT or FSDT); the curved shells take a fine
    mesh of ``REFERENCES[theory]``.
    """
    build, radius = _build(problem)
    thickness = radius / slenderness
    if problem == "simply_supported_plate":
        kinematics = CLPTModel() if theory == KIRCHHOFF_LOVE else None
        return float(build("quad4", 1, kinematics=kinematics, thickness=thickness).reference)
    name, n = REFERENCES[theory]
    return float(build(name, n, thickness=thickness).value)


def theory_gap(problem: str, slenderness: float) -> float:
    """Kirchhoff-Love converged value over Reissner-Mindlin's."""
    return reference(problem, slenderness, KIRCHHOFF_LOVE) / reference(problem, slenderness, REISSNER_MINDLIN)


def run_entry(item: MatrixElement, problem: str, slenderness: float, mesh: str, level: str,
              references: Optional[Mapping[Tuple[str, float, str], float]] = None) -> MatrixEntry:
    """Solve one cell of the matrix.

    ``references`` maps (problem, slenderness, theory) to a converged value already
    computed (a parallel run computes each once); missing ones are computed here.
    """
    build, radius = _build(problem)
    n = item.meshes[LEVELS.index(level)]
    options = dict(item.options)
    if item.theory == KIRCHHOFF_LOVE and not item.element.startswith("iga"):
        options["kinematics"] = CLPTModel()   # the discrete Kirchhoff elements take the thin-plate section
    r = build(item.element, n, thickness=radius / slenderness, distortion=MESHES[mesh], **options)
    return MatrixEntry(item.key, problem, curvature_of(problem), float(slenderness), mesh, level, n, r.n_dof,
                       float(r.value), _reference(problem, float(slenderness), item.theory, references))


def _reference(problem: str, slenderness: float, theory: str,
               references: Optional[Mapping[Tuple[str, float, str], float]]) -> float:
    if references is not None and (problem, slenderness, theory) in references:
        return float(references[(problem, slenderness, theory)])
    return reference(problem, slenderness, theory)


def run_matrix(elements: Iterable[MatrixElement] = ELEMENTS, problems: Optional[Sequence[str]] = None,
               slenderness: Sequence[float] = SLENDERNESS, meshes: Sequence[str] = tuple(MESHES),
               levels: Optional[Sequence[str]] = None) -> List[MatrixEntry]:
    """Every element on every problem, slenderness, mesh and density (a few minutes in all)."""
    problems = problems or [p for level in CURVATURES.values() for p in level]
    levels = levels or LEVELS
    return [run_entry(e, p, s, m, lv) for e in elements for p in problems for s in slenderness for m in meshes
            for lv in levels]


def covers(entries: Iterable[MatrixEntry], key: str, curvature: str, tolerance: float = TOLERANCE) -> bool:
    """Whether every fine-mesh entry of that element and curvature (``SINGULAR`` ones aside) is within ``tolerance``."""
    chosen = [e for e in entries if e.element == key and e.curvature == curvature and e.level == "fine"
              and not e.singular]
    if not chosen:
        raise ValueError(f"no fine-mesh entries for {key} at curvature {curvature}")
    return all(e.error <= tolerance for e in chosen)


def check_claims(entries: Sequence[MatrixEntry], claims: Mapping[str, Sequence[str]] = CLAIMS,
                 tolerance: float = TOLERANCE) -> List[str]:
    """Every claim the entries contradict, both ways (a claimed curvature that fails, an unclaimed one that passes)."""
    problems = []
    for key, claimed in claims.items():
        for curvature in CURVATURES:
            if not any(e.element == key and e.curvature == curvature for e in entries):
                continue
            passed = covers(entries, key, curvature, tolerance)
            if passed and curvature not in claimed:
                problems.append(f"{key} covers {curvature} curvature but CLAIMS does not say so")
            if not passed and curvature in claimed:
                worst = max((e for e in entries if e.element == key and e.curvature == curvature
                             and e.level == "fine" and not e.singular), key=lambda e: e.error)
                problems.append(f"{key} claims {curvature} curvature but {worst.problem} at R/t = "
                                f"{worst.slenderness:g} ({worst.mesh}) reads {worst.ratio:.3f}")
    return problems


__all__ = ["CLAIMS", "CURVATURES", "ELEMENTS", "KIRCHHOFF_LOVE", "LEVELS", "MESHES", "MatrixElement", "MatrixEntry",
           "REFERENCES", "REISSNER_MINDLIN", "SINGULAR", "SLENDERNESS", "TOLERANCE", "check_claims", "covers",
           "curvature_of", "element", "reference", "run_entry", "run_matrix", "theory_gap"]
