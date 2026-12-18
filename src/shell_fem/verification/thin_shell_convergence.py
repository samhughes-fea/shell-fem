"""Why the linear MITC elements converge slowly on the thin pinched cylinder, and what fixes it.

The curvature matrix (:mod:`shell_fem.verification.curvature_matrix`) leaves MITC4+ and
MITC3+ short on the pinched cylinder at R/t = 1000 (0.90 and 0.87 on 32 x 32). This
module holds the study that says why:

* ``PUBLISHED`` are the normalised displacements Ko, Lee, Lee and Bathe (2017) print for
  MITC4+, MITC4 and MITC3+ on the pinched cylinder and the Scordelis-Lo roof at
  R/t = 100, and :func:`published_comparison` sets shell-fem's counterpart of each
  (``COUNTERPART``) beside them at the same density. Their roof is one quarter on
  N x N; shell-fem's benchmark meshes the whole roof, so its n is 2N. Their MITC4+
  carries the in-plane membrane improvement of Ko, Lee and Bathe (Comput. Struct. 192,
  2017) besides the tying against membrane locking (Comput. Struct. 182, 2017);
  shell-fem's ``quad4_mitc4p`` is the second alone, as OpenSG's is, and is the bilinear
  membrane on a flat quad. The structured meshes of both problems have flat quads, so
  the published MITC4+ is matched by ``quad4_curved`` with its default incompatible
  membrane, and the published MITC4 by the bilinear membrane.
* :func:`convergence_ladder` runs an element up a ladder of meshes against a converged
  value and :func:`observed_orders` gives the order of convergence between rungs.
  An element that locks stalls; one that is only short of resolution converges at
  its order.
* ``grading`` (:func:`shell_fem.verification.shell_benchmarks.pinched_cylinder`) draws
  the mesh toward the load. The load makes a dimple about sqrt(R t) wide, 9.5 against
  an element of 14.7 on a uniform 32 x 32 mesh at R/t = 1000.

Reference: Y. Ko, Y. Lee, P.-S. Lee and K.-J. Bathe, "Performance of the MITC3+ and
MITC4+ shell elements in widely-used benchmark problems", Comput. Struct. 193 (2017)
187-206 (tables 8 to 11).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from shell_fem.verification import shell_benchmarks as _sb

#: Converged deflection of the pinched cylinder at R/t = 1000 (t = 0.3), from the curved Quad8 on
#: 96 x 96, which the 9-node MITC9 on 64 x 64 matches within 0.1%.
THIN_CYLINDER_REFERENCE = 3.2347e-3

#: Normalised displacements of Ko, Lee, Lee and Bathe (2017) on regular meshes at R/t = 100,
#: by (problem, their element) and their N (elements along each edge of the model).
PUBLISHED: Dict[Tuple[str, str], Dict[int, float]] = {
    ("pinched_cylinder", "MITC4+"): {4: 0.3904, 8: 0.7548, 16: 0.9313, 32: 0.9878, 64: 1.005},
    ("pinched_cylinder", "MITC4"): {4: 0.3788, 8: 0.7469, 16: 0.9286, 32: 0.9871, 64: 1.005},
    ("pinched_cylinder", "MITC3+"): {4: 0.4074, 8: 0.7681, 16: 0.9308, 32: 0.9847, 64: 1.002},
    ("scordelis_lo", "MITC4+"): {4: 1.048, 8: 1.005, 16: 0.9973, 32: 0.9958, 64: 0.9960},
    ("scordelis_lo", "MITC4"): {4: 0.9432, 8: 0.9726, 16: 0.9886, 32: 0.9936, 64: 0.9955},
    ("scordelis_lo", "MITC3+"): {4: 0.6695, 8: 0.8577, 16: 0.9550, 32: 0.9851, 64: 0.9932},
}

#: shell-fem's element (name, options) for each published one on these flat-faceted meshes.
COUNTERPART: Dict[str, Tuple[str, Dict[str, str]]] = {
    "MITC4+": ("quad4_curved", {}),
    "MITC4": ("quad4_curved", {"membrane": "standard"}),
    "MITC3+": ("tri3_mitc3p", {}),
}

#: shell-fem's n over the published N. The roof benchmark here meshes the whole roof.
DENSITY: Dict[str, int] = {"pinched_cylinder": 1, "scordelis_lo": 2}


@dataclass(frozen=True)
class Rung:
    """One mesh of a ladder: n, the computed value and its ratio to the reference."""

    n: int
    value: float
    ratio: float


def convergence_ladder(element: str, ns: Sequence[int], thickness: float = 0.3,
                       reference: Optional[float] = None, **options) -> List[Rung]:
    """The pinched cylinder on each n of ``ns``, against ``reference``.

    ``thickness`` 0.3 is R/t = 1000, for which the default reference is
    ``THIN_CYLINDER_REFERENCE``; give ``reference`` for any other thickness.
    ``options`` go to the benchmark (``distortion``, ``grading``, element options).
    """
    if reference is None:
        if abs(thickness - 0.3) > 1e-12:
            raise ValueError("give the converged value for a thickness other than 0.3")
        reference = THIN_CYLINDER_REFERENCE
    rungs = []
    for n in ns:
        value = float(_sb.pinched_cylinder(element, int(n), thickness=thickness, **options).value)
        rungs.append(Rung(int(n), value, value / reference))
    return rungs


def observed_orders(rungs: Sequence[Rung]) -> List[float]:
    """Order of convergence of the error e = abs(1 - ratio) between successive rungs, log(e_a / e_b) / log(n_b / n_a)."""
    orders = []
    for a, b in zip(rungs[:-1], rungs[1:]):
        ea, eb = abs(1.0 - a.ratio), abs(1.0 - b.ratio)
        orders.append(float(np.log(ea / eb) / np.log(b.n / a.n)) if ea > 0.0 and eb > 0.0 else float("nan"))
    return orders


def published_comparison(problem: str, published_element: str, published_n: Sequence[int],
                         element: Optional[str] = None, **options) -> List[Tuple[int, float, float]]:
    """``(N, shell-fem's ratio, the published ratio)`` on the regular mesh at R/t = 100, at matched density.

    ``published_element`` is "MITC4+", "MITC4" or "MITC3+". shell-fem runs its
    ``COUNTERPART`` unless ``element`` (and its ``options``) names another, which is how
    ``quad4_mitc4p`` is set beside the published MITC4+.
    """
    table = PUBLISHED[(problem, published_element)]
    if element is None:
        element, defaults = COUNTERPART[published_element]
        options = {**defaults, **options}
    build = {"pinched_cylinder": _sb.pinched_cylinder, "scordelis_lo": _sb.scordelis_lo}[problem]
    return [(int(N), float(build(element, DENSITY[problem] * int(N), **options).ratio), float(table[int(N)]))
            for N in published_n]


__all__ = ["COUNTERPART", "DENSITY", "PUBLISHED", "Rung", "THIN_CYLINDER_REFERENCE", "convergence_ladder",
           "observed_orders", "published_comparison"]
