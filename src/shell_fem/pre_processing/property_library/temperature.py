"""Element properties at their operating temperature.

The laminate model gives temperature-dependent ply cards
(``TemperatureDependentMaterial``) and re-evaluates a laminate at one temperature
(``laminate_at_temperature``). Choosing that temperature per element needs the mesh
and the load case, so this step belongs here, not in the laminate model.
"""

from __future__ import annotations

from typing import Mapping

import numpy as np

from laminate_constitutive_model import (
    HygrothermalState,
    Laminate,
    TemperatureDependentMaterial,
    ThroughThicknessState,
    laminate_at_temperature,
)


def _mean_temperature(state: ThroughThicknessState, laminate: Laminate) -> float:
    """Mean temperature change through the thickness [K]."""
    if isinstance(state, HygrothermalState):
        return float(state.delta_temperature)
    total = 0.0
    for k, ply in enumerate(laminate.plies):
        even = np.asarray(state.ply_polynomials(laminate, k)[0])[::2]  # odd powers of zeta average to zero
        total += ply.thickness * float(np.sum(even / (2.0 * np.arange(len(even)) + 1.0)))
    return total / laminate.thickness


def apply_operating_temperature(mesh, load_case, tables: Mapping[str, TemperatureDependentMaterial],
                                reference_temperature: float) -> None:
    """Set each element's laminate to its plies' properties at the element's operating temperature.

    The operating temperature of an element is ``reference_temperature`` plus the mean
    temperature change through the thickness of its hygrothermal state in ``load_case``
    (``load_case.state_for(element_id)``). A gradient or a per-ply profile uses its
    mean: one property set per element. Plies whose material is not
    in ``tables`` (matched by name, without a ``[T=...]`` suffix) keep their card, so
    calling this again re-evaluates from the cards already set. The mesh is changed in
    place.

    Example::

        table = TemperatureDependentMaterial({20.0: room, 120.0: hot})
        loads = LoadCase().set_hygrothermal(HygrothermalState(50.0))
        apply_operating_temperature(mesh, loads, {"IM7": table}, reference_temperature=20.0)
    """
    reference = float(reference_temperature)
    for element in list(mesh.elements):
        temperature = reference + _mean_temperature(load_case.state_for(element.element_id), element.laminate)
        mesh.set_element_laminate(element.element_id, laminate_at_temperature(element.laminate, tables, temperature))


__all__ = ["apply_operating_temperature"]
