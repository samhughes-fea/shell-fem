"""Geometric imperfections seeded from linear buckling modes.

A real shell is never exactly the shape it was drawn as, and a geometrically
nonlinear solve of a perfect shell either stays on the trivial path past the
bifurcation or picks a branch by round-off. ``ModalImperfection`` moves the nodes of
a shell mesh by a weighted sum of linear buckling modes (Koiter's worst-case shape
for the first mode), scaled so that the largest node offset is a stated fraction of
the wall thickness:

    x_a = X_a + s * sum_k w_k phi_k(a),     s = amplitude * t / max_a |sum_k w_k phi_k(a)|

where ``phi_k(a)`` is the translation of node ``a`` in mode ``k``. The elements are
rebuilt on the moved nodes, so the imperfection is stress free. Elements that carry
nodal directors (the curved Quad8) have them turned by the same scaled mode
rotations.

The weights are given, or drawn from a seeded generator (a standard normal draw per
mode), so a perturbation is reproducible from its seed. ``Imperfection`` records the
modes, their load factors, the weights, the scale and the seed; the nonlinear runner
lists it in its results.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional, Sequence, Tuple

import numpy as np

from shell_fem.pre_processing.containers.mesh import FEAMesh
from shell_fem.processing.buckling.results.modes import BucklingMode
from shell_fem.processing.nonlinear.rotations import rotation_matrix


@dataclass(frozen=True)
class Imperfection:
    """A geometric imperfection applied to a mesh: what was added, and how large it is.

    ``modes`` are the buckling mode indices (1 is the lowest), ``load_factors`` their
    linear buckling factors and ``weights`` their weights before scaling. ``scale``
    multiplies the weighted sum of mode shapes; ``peak`` is the largest node offset
    (``amplitude * thickness``) at node ``peak_node``. ``offsets`` (n_nodes, 3) are the
    node translations in mesh node order.
    """

    modes: Tuple[int, ...]
    load_factors: Tuple[float, ...]
    weights: Tuple[float, ...]
    amplitude: float
    thickness: float
    scale: float
    peak: float
    peak_node: int
    seed: Optional[int]
    offsets: np.ndarray = field(repr=False, compare=False)

    def summary(self) -> dict:
        """The record as plain numbers, for results files and reports."""
        return {
            "modes": list(self.modes),
            "load_factors": list(self.load_factors),
            "weights": list(self.weights),
            "amplitude_over_thickness": self.amplitude,
            "thickness": self.thickness,
            "peak_offset": self.peak,
            "peak_node": self.peak_node,
            "seed": self.seed,
        }


class ModalImperfection:
    """Stage: perturb a shell mesh by a scaled sum of buckling modes.

    ``modes`` are ``BucklingMode`` objects from ``LinearBucklingRunner`` on the
    perfect mesh (same node ids). ``amplitude`` is the largest node offset as a
    fraction of ``thickness``. Without ``thickness`` the wall thickness is taken where
    the offset peaks (the thinnest laminate on the elements round that node), which
    for a skin panel buckle is the skin thickness. ``weights`` (one per mode) default
    to a standard normal draw from ``seed`` when a seed is given, and otherwise to
    one for every mode.

    >>> perturbed, record = ModalImperfection(buckling.modes[:1], amplitude=0.1).apply(mesh)
    """

    def __init__(self, modes: Sequence[BucklingMode], amplitude: float = 0.1, thickness: Optional[float] = None,
                 weights: Optional[Sequence[float]] = None, seed: Optional[int] = None):
        self.modes = list(modes)
        if not self.modes:
            raise ValueError("an imperfection needs at least one buckling mode")
        if amplitude < 0.0:
            raise ValueError("amplitude must not be negative")
        if thickness is not None and thickness <= 0.0:
            raise ValueError("thickness must be positive")
        self.amplitude = float(amplitude)
        self.thickness = None if thickness is None else float(thickness)
        self.seed = seed
        if weights is not None:
            w = np.asarray(weights, dtype=float).ravel()
            if w.size != len(self.modes):
                raise ValueError(f"{w.size} weights for {len(self.modes)} modes")
        elif seed is not None:
            w = np.random.default_rng(seed).standard_normal(len(self.modes))
        else:
            w = np.ones(len(self.modes))
        if not np.any(w):
            raise ValueError("the weights must not all be zero")
        self.weights = w

    def shape(self, mesh: FEAMesh) -> Tuple[np.ndarray, np.ndarray]:
        """Weighted sum of the mode shapes (before scaling): translations and rotations, (n_nodes, 3) each."""
        U = np.zeros(mesh.n_dof)
        for w, mode in zip(self.weights, self.modes):
            if mode.displacements.shape != (mesh.n_dof,):
                raise ValueError(f"mode {mode.index} does not belong to this mesh ({mode.displacements.size} DOFs, "
                                 f"mesh has {mesh.n_dof})")
            U = U + w * mode.displacements
        standard = mesh.standard_array(U)
        return standard[:, :3], standard[:, 3:6]

    def _thickness_at(self, mesh: FEAMesh, node_id: int) -> float:
        around = [e.laminate.thickness for e in mesh.elements if node_id in e.node_ids]
        if not around:
            raise ValueError(f"no element uses node {node_id}, so the wall thickness there is unknown")
        return float(min(around))

    def run(self, mesh: FEAMesh) -> Imperfection:
        """The imperfection this stage would add to ``mesh``, without changing it."""
        translations, _ = self.shape(mesh)
        size = np.linalg.norm(translations, axis=1)
        row = int(np.argmax(size))
        if size[row] == 0.0:
            raise ValueError("the weighted modes have no translation")
        node = mesh.node_ids[row]
        thickness = self.thickness if self.thickness is not None else self._thickness_at(mesh, node)
        peak = self.amplitude * thickness
        scale = peak / float(size[row])
        return Imperfection(
            modes=tuple(m.index for m in self.modes),
            load_factors=tuple(float(m.load_factor) for m in self.modes),
            weights=tuple(float(w) for w in self.weights),
            amplitude=self.amplitude,
            thickness=thickness,
            scale=scale,
            peak=peak,
            peak_node=node,
            seed=self.seed,
            offsets=scale * translations,
        )

    def apply(self, mesh: FEAMesh) -> Tuple[FEAMesh, Imperfection]:
        """A new mesh with the nodes moved and every element rebuilt on them, and the record."""
        record = self.run(mesh)
        _, rotations = self.shape(mesh)
        return perturbed_mesh(mesh, record.offsets, record.scale * rotations), record


def perturbed_mesh(mesh: FEAMesh, offsets: np.ndarray, rotations: Optional[np.ndarray] = None) -> FEAMesh:
    """A copy of ``mesh`` with node ``a`` moved by ``offsets[a]`` and its elements rebuilt there.

    ``offsets`` (n_nodes, 3) are in mesh node order. ``rotations`` (n_nodes, 3), small
    rotation vectors in the same order, turn the nodal directors of elements that were
    built with them. Only shell meshes are supported.
    """
    offsets = np.asarray(offsets, dtype=float)
    if offsets.shape != (mesh.n_nodes, 3):
        raise ValueError(f"offsets must be ({mesh.n_nodes}, 3), got {offsets.shape}")
    if mesh.has_solids:
        raise ValueError("imperfections are applied to shell meshes only; this mesh has layered solids")
    row = {n: i for i, n in enumerate(mesh.node_ids)}
    clone = mesh.copy()
    for n, i in row.items():
        clone._nodes[n] = mesh.node_coordinates(n) + offsets[i]
    for element in mesh.elements:
        rows = [row[n] for n in element.node_ids]
        options = element._options()
        directors = options.get("directors")
        if directors is not None and rotations is not None:
            options["directors"] = np.array([rotation_matrix(rotations[r]) @ d for r, d in zip(rows, directors)])
        rebuilt = type(element)(element.element_id, element.node_ids, element.coordinates + offsets[rows],
                                element.laminate, element.kinematics, **options)
        clone._elements[element.element_id] = rebuilt
    clone._layout = None
    return clone
