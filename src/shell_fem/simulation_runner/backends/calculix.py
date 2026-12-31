"""CalculiX kernel: composite S8R/S6 shell decks, ``ccx`` execution and ``.dat`` parsing."""

from __future__ import annotations

import os
import re
import shutil
import tempfile
import time
import warnings
from dataclasses import dataclass, field
from itertools import cycle
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from laminate_constitutive_model import HygrothermalState
from shell_fem.pre_processing import BoundaryConditions, FEAMesh, LoadCase
from shell_fem.processing import ThicknessProfile
from .base import (
    MATERIAL_COMPONENTS,
    AnalysisModel,
    FEAKernel,
    KernelResult,
    KernelStatus,
    ProcessRunner,
    UnsupportedFeatureError,
    program_version,
    normalised_shape,
)
from .decks import DeckCatalogue, equivalent_alphas, equivalent_nodal_forces, equivalent_thermal_load

# corner-pair edges that receive inserted mid-side nodes, per native topology
_MIDSIDE_EDGES = {"quad4": ((0, 1), (1, 2), (2, 3), (3, 0)), "tri3": ((0, 1), (1, 2), (2, 0))}
# ccx 2.21 crashes (segmentation fault) printing *EL PRINT stresses of composite shells
# with more layers than this; the deck writer merges identical neighbouring plies above it
MAX_PRINTED_LAYERS = 13
_CCX_TYPE = {"quad4": "S8R", "quad8": "S8R", "quad8_curved": "S8R", "tri3": "S6", "tri6": "S6"}


@dataclass
class CalculiXDeck:
    path: Path
    corner_nodes: List[int]
    midside_nodes: Dict[Tuple[int, int], int]
    layer_heights: Dict[int, np.ndarray]


@dataclass
class CalculiXSteps:
    """What the ``.dat`` file of a ``CalculiXDeckWriter.write_steps`` deck holds, in step order."""

    displacements: List[Dict[int, np.ndarray]] = field(default_factory=list)
    """Node translations of each load step, then of each mode, where they are printed."""
    reactions: List[np.ndarray] = field(default_factory=list)
    """Total force of the supports on the model in each static step. Load on a supported node itself is not in it."""
    mass: Optional[float] = None
    frequencies: List[float] = field(default_factory=list)
    """Natural frequencies, Hz."""
    buckling_factors: List[float] = field(default_factory=list)
    """Load factors of the last ``*BUCKLE`` step."""


class CalculiXDeckWriter:
    """Writes composite shell decks for CalculiX.

    CalculiX only accepts ``*SHELL SECTION, COMPOSITE`` on S8R/S6 elements, so every
    Quad4 is promoted to an S8R and every Tri3 to an S6 by inserting shared mid-side
    nodes; Quad8 (flat or curved) and Tri6 elements are written as S8R and S6 directly. Inserted mid-side nodes inherit a
    prescribed DOF when both corner nodes of the edge prescribe it (value = average).
    Each ply orientation is a rectangular system whose first two axes are the element's
    material axes (the projection of its ``material_axis``), rotated by the ply angle
    about the shell normal, so curved and rotated meshes keep the native fibre directions.
    Laminate offsets become ``OFFSET`` (fraction of the thickness, opposite sign).

    Materials are written with nu13 = nu23 = 0. Shell theory is in plane stress and never
    uses them, but CalculiX expands the shell into bricks and ties every node where
    neighbouring elements differ in thickness, offset or normal into a rigid knot, so the
    wall there cannot change thickness. With the material's own nu13 and nu23 that
    constraint stiffens the wall (a plate whose elements alternate in thickness by 0.01%
    deflects about half as much as it should); with zero the bricks are in plane stress
    whether or not a node is a knot.

    The rotations of a reference node (a node without an element) are the translations of a
    second node at the same place, because CalculiX gives rotations to shell nodes only. It
    ignores the rotations of shell nodes in ``*EQUATION``, so a constraint on them is refused.

    ``buckling_modes`` > 0 writes a ``*BUCKLE`` step for that many load factors in
    place of the ``*STATIC`` step: CalculiX solves the load case linearly, builds the
    stress stiffness of the expanded bricks from it and prints the factors (which
    multiply the whole load case) and the mode shapes.

    An offset wall that curves comes out too stiff in CalculiX by about t / 2R (thickness t,
    radius R): each element's bricks stand on its own normal, so they overlap where
    neighbours meet at an angle. A tube with its nodes on the outer face bends 1.7% less
    than the same shell-fem model at t / R = 0.03 and 7% less at 0.13.
    """

    def write(self, model: AnalysisModel, directory: Path, jobname: str, buckling_modes: int = 0) -> CalculiXDeck:
        mesh, loads = model.mesh, model.load_case
        temperature_load, state = equivalent_thermal_load(loads, mesh)
        lines, midside, layer_heights = self._model(
            mesh, model.boundary_conditions, model.title, state, monitor_elements=model.monitor_elements)
        if state is not None:
            lines += ["*INITIAL CONDITIONS, TYPE=TEMPERATURE", "NALL, 0."]
        lines += ["*STEP", "*STATIC"] if buckling_modes <= 0 else ["*STEP", "*BUCKLE", str(int(buckling_modes))]
        lines += self._loads(mesh, loads, self._rotation_nodes(mesh, midside))
        if state is not None:
            lines += ["*TEMPERATURE", f"NALL, {temperature_load:.12g}"]
        lines += ["*NODE PRINT, NSET=NALL", "U"]
        if model.monitor_elements and buckling_modes <= 0:
            lines += ["*EL PRINT, ELSET=EMON", "S"]
        lines.append("*END STEP")
        return CalculiXDeck(self._save(lines, directory, jobname), mesh.node_ids, midside, layer_heights)

    def write_steps(self, mesh: FEAMesh, bcs: BoundaryConditions, load_cases: Sequence[LoadCase], directory: Path,
                    jobname: str, *, frequency_modes: int = 0, buckling_modes: int = 0,
                    print_nodes: Sequence[int] = (), mode_print_nodes: Sequence[int] = ()) -> CalculiXDeck:
        """One deck with a step per load case, then a ``*FREQUENCY`` step if ``frequency_modes`` > 0.

        Each load case is a linear ``*STATIC`` step on its own (no load carries over), or with
        ``buckling_modes`` > 0 a ``*BUCKLE`` step for that many load factors. The ``.dat`` file gets
        the displacements of ``print_nodes`` in every load step and of ``mode_print_nodes`` in every
        mode, the total reaction of the supports in every static step and the mass in the first
        (``CalculiXResultReader.read_steps``).
        The ``.frd`` file gets all displacements. Identical neighbouring plies are merged into one
        layer: it changes nothing in the solution and CalculiX's cost grows with the layers.
        """
        for case in load_cases:
            if equivalent_thermal_load(case, mesh)[1] is not None:
                raise UnsupportedFeatureError(f"a deck of several steps takes no hygrothermal loads ('{case.name}')")
        lines, midside, layer_heights = self._model(mesh, bcs, jobname, None, merge=True)
        for name, ids in (("PRINTN", print_nodes), ("MODEN", mode_print_nodes)):
            if len(ids):
                lines += [f"*NSET, NSET={name}", *self._chunk(ids)]
        rotation = self._rotation_nodes(mesh, midside)
        supports = sorted({node for node, _ in self._expand_prescribed(bcs, midside)})
        if supports:
            lines += ["*NSET, NSET=SUPPORT", *self._chunk(supports)]
        for i, case in enumerate(load_cases):
            lines += [f"** load case {case.name}", "*STEP"]
            lines += ["*STATIC"] if buckling_modes <= 0 else ["*BUCKLE", str(int(buckling_modes))]
            lines += ["*CLOAD, OP=NEW", "*DLOAD, OP=NEW", *self._loads(mesh, case, rotation)]
            if buckling_modes <= 0 and supports:
                lines += ["*NODE PRINT, NSET=SUPPORT, TOTALS=ONLY", "RF"]
            if len(print_nodes):
                lines += ["*NODE PRINT, NSET=PRINTN", "U"]
            if buckling_modes <= 0 and i == 0:
                lines += ["*EL PRINT, ELSET=EALL, TOTALS=ONLY", "EMAS"]
            lines += ["*NODE FILE", "U", "*END STEP"]
        if frequency_modes > 0:
            lines += ["*STEP", "*FREQUENCY", str(int(frequency_modes))]
            if len(mode_print_nodes):
                lines += ["*NODE PRINT, NSET=MODEN", "U"]
            lines += ["*NODE FILE", "U", "*END STEP"]
        return CalculiXDeck(self._save(lines, directory, jobname), mesh.node_ids, midside, layer_heights)

    @staticmethod
    def _save(lines: Sequence[str], directory: Path, jobname: str) -> Path:
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        path = directory / f"{jobname}.inp"
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return path

    def _model(self, mesh: FEAMesh, bcs: BoundaryConditions, title: str, state: Optional[HygrothermalState], *,
               monitor_elements: Sequence[int] = (), merge: bool = False,
               ) -> Tuple[List[str], Dict[Tuple[int, int], int], Dict[int, np.ndarray]]:
        """The deck up to its first step: mesh, sections, supports and constraints. Returns the
        lines, the inserted mid-side nodes and each element's stress heights."""
        catalogue = DeckCatalogue(mesh)
        next_id = max(mesh.node_ids) + 1
        midside: Dict[Tuple[int, int], int] = {}
        coords: Dict[int, np.ndarray] = {n: mesh.node_coordinates(n) for n in mesh.node_ids}
        connectivity: Dict[str, Dict[int, List[int]]] = {"S8R": {}, "S6": {}}
        for element in mesh.elements:
            n = element.node_ids
            topo = element.TOPOLOGY
            if topo not in _CCX_TYPE:
                raise UnsupportedFeatureError(f"CalculiX decks do not support '{topo}' elements")
            if topo not in _MIDSIDE_EDGES:  # already quadratic: written directly
                connectivity[_CCX_TYPE[topo]][element.element_id] = list(n)
                continue
            mids = []
            for a, b in _MIDSIDE_EDGES[topo]:
                key = (min(n[a], n[b]), max(n[a], n[b]))
                if key not in midside:
                    midside[key] = next_id
                    coords[next_id] = 0.5 * (coords[n[a]] + coords[n[b]])
                    next_id += 1
                mids.append(midside[key])
            connectivity[_CCX_TYPE[topo]][element.element_id] = list(n) + mids

        lines: List[str] = [f"** {title} - written by shell_fem", "*HEADING", title]
        lines.append("*NODE, NSET=NALL")
        lines += [f"{nid}, {xyz[0]:.12g}, {xyz[1]:.12g}, {xyz[2]:.12g}" for nid, xyz in coords.items()]
        rotation = self._rotation_nodes(mesh, midside)
        if rotation:
            lines += ["** translations 1 to 3 of these nodes are the rotations of the reference nodes", "*NODE, NSET=NROT"]
            lines += [f"{twin}, " + ", ".join(f"{v:.12g}" for v in coords[node]) for node, twin in rotation.items()]
        for ccx_type, conn in connectivity.items():
            if conn:
                lines.append(f"*ELEMENT, TYPE={ccx_type}, ELSET=EALL")
                lines += [f"{eid}, " + ", ".join(str(v) for v in c) for eid, c in conn.items()]
        for name, laminate, axes, eids in catalogue.groups.values():
            lines.append(f"*ELSET, ELSET={name}")
            lines += self._chunk(eids)
        if monitor_elements:
            lines.append("*ELSET, ELSET=EMON")
            lines += self._chunk(monitor_elements)
        lines += self._springs(bcs, max(mesh.element_ids) + 1)

        for name, card in catalogue.materials.values():
            e = card.elastic
            lines.append(f"** material {name}: {card.name}")
            lines.append(f"*MATERIAL, NAME={name}")
            lines.append("*ELASTIC, TYPE=ENGINEERING CONSTANTS")
            # nu13 = nu23 = 0: plane stress in the expanded bricks (see the class docstring)
            lines.append(f"{e.E1:.10g}, {e.E2:.10g}, {e.E3:.10g}, {e.v12:.10g}, 0, 0, {e.G12:.10g}, {e.G13:.10g}")
            lines.append(f"{e.G23:.10g}, 0.")
            a1, a2, a3 = equivalent_alphas(card, state)
            if state is not None:
                lines.append("*EXPANSION, TYPE=ORTHO, ZERO=0.")
                lines.append(f"{a1:.10g}, {a2:.10g}, {a3:.10g}, 0.")
            if card.density > 0.0:
                lines += ["*DENSITY", f"{card.density:.10g}"]
        for (axes, angle), name in catalogue.orientations.items():
            a = ", ".join(f"{v:.10g}" for v in axes)
            lines += [f"*ORIENTATION, NAME={name}, SYSTEM=RECTANGULAR", a, f"3, {angle:.10g}"]

        layer_heights: Dict[int, np.ndarray] = {}
        sections: List[List[str]] = []
        for name, laminate, axes, eids in catalogue.groups.values():
            offset = 0.0 - laminate.offset / laminate.thickness
            layers = self._layers(laminate, merge)
            section = [f"*SHELL SECTION, ELSET={name}, COMPOSITE, OFFSET={offset:.10g}"]
            for (z_b, z_t), ply in layers:
                orientation = catalogue.orientations[(axes, ply.angle)]
                section.append(f"{z_t - z_b:.10g}, , {catalogue.material_name(ply.material)}, {orientation}")
            lines += section
            sections.append(section)
            if len(layers) > MAX_PRINTED_LAYERS and set(eids) & set(monitor_elements):
                raise UnsupportedFeatureError(
                    f"ccx cannot print stresses of a shell with {len(layers)} layers (at most {MAX_PRINTED_LAYERS})")
            heights = self._gauss2(layers)
            for eid in eids:
                layer_heights[eid] = heights
        lines += self._repeated_sections(catalogue, connectivity, sections)

        prescribed = self._expand_prescribed(bcs, midside)
        if prescribed:
            lines.append("*BOUNDARY")
            for (node, dof), value in sorted(prescribed.items()):
                node, dof = self._deck_dof(node, dof, rotation)
                lines.append(f"{node}, {dof + 1}, {dof + 1}, {value:.12g}")
        for c in bcs.constraints:
            if c.constant != 0.0:
                raise UnsupportedFeatureError("CalculiX *EQUATION constraints must be homogeneous")
            turned = [k for k in (c.slave, *(k for k, _ in c.masters)) if k[1] > 2 and k[0] not in rotation]
            if turned:
                raise UnsupportedFeatureError(
                    f"CalculiX ignores the rotations of shell nodes in *EQUATION constraints (node {turned[0][0]}); "
                    "tie translations only, as distributing_link and rigid_link(rotations=False) do")
            lines += ["*EQUATION", str(1 + len(c.masters))]
            terms = [(self._deck_dof(*k, rotation), coef)
                     for k, coef in [(c.slave, 1.0)] + [(k, -coef) for k, coef in c.masters]]
            fields = [f"{node}, {dof + 1}, {coef:.12g}" for (node, dof), coef in terms]
            lines += [", ".join(fields[k:k + 4]) for k in range(0, len(fields), 4)]  # ccx reads 16 entries a line

        return lines, midside, layer_heights

    @staticmethod
    def _rotation_nodes(mesh: FEAMesh, midside: Dict[Tuple[int, int], int]) -> Dict[int, int]:
        """A second node for each node without an element, to carry its rotations.

        CalculiX gives rotations to the nodes of shells and beams only. On a reference node
        it drops a moment, and the rotation terms of a link, without a word.
        """
        first = max([*mesh.node_ids, *midside.values()]) + 1
        return {node: first + k for k, node in enumerate(mesh.element_free_nodes())}

    @staticmethod
    def _deck_dof(node: int, dof: int, rotation: Dict[int, int]) -> Tuple[int, int]:
        """The deck's node and DOF for a DOF of the model (``_rotation_nodes``)."""
        return (rotation[node], dof - 3) if dof > 2 and node in rotation else (node, dof)

    @staticmethod
    def _warn_of_drilling_moments(mesh: FEAMesh, forces: Dict[int, np.ndarray]) -> None:
        """Warn when over 1% of the nodal moments acts about the wall normal, which ccx does not carry.

        Where walls meet at an angle the smallest normal part counts, since another wall can carry it.
        """
        moments = {n: vec[3:] for n, vec in forces.items() if np.any(vec[3:])}
        if not moments:
            return
        normal_part: Dict[int, float] = {}
        for element in mesh.elements:
            for (xi, eta), n in zip(element.NATURAL_NODES, element.node_ids):
                if n in moments:
                    part = abs(float(moments[n] @ element.point_frame(xi, eta)[2]))
                    normal_part[n] = min(part, normal_part.get(n, np.inf))
        total = sum(float(np.linalg.norm(m)) for m in moments.values())
        lost = sum(normal_part.values())
        if lost > 0.01 * total:
            warnings.warn(
                f"{100 * lost / total:.0f}% of the nodal moments act about the wall normal. CalculiX drops such a "
                "moment on a flat wall and misapplies it on a curved one; apply it as in-plane forces instead "
                "(bug log SO-017)", stacklevel=2)

    def _loads(self, mesh: FEAMesh, loads: LoadCase, rotation: Dict[int, int]) -> List[str]:
        """The load cards of one step, without temperatures."""
        lines: List[str] = []
        forces = equivalent_nodal_forces(mesh, loads, body_loads=False)
        self._warn_of_drilling_moments(mesh, forces)
        cloads = [(*self._deck_dof(n, d, rotation), v)
                  for n, vec in sorted(forces.items()) for d, v in enumerate(vec) if v != 0.0]
        if cloads:
            lines.append("*CLOAD")
            lines += [f"{n}, {d + 1}, {v:.12g}" for n, d, v in cloads]
        pressures = {e.element_id: loads.pressure_value(e) for e in mesh.elements if loads.has_pressure(e.element_id)}
        pressures = {e: p for e, p in pressures.items() if p != 0.0}
        if pressures:
            lines.append("*DLOAD")
            lines += [f"{e}, P, {p:.12g}" for e, p in pressures.items()]
        return lines + self._gravity(mesh, loads) + self._centrifugal(loads)

    @staticmethod
    def _layers(laminate, merge: bool = False) -> List[Tuple[Tuple[float, float], object]]:
        """The CalculiX layers of ``laminate``: its plies, or, with ``merge`` or above
        ``MAX_PRINTED_LAYERS`` plies, its plies with neighbours of the same material and angle merged.

        Merging changes nothing in the solution: CalculiX integrates each layer of the
        expanded brick with two points through the thickness, which is exact for one
        material and angle, so two identical neighbours integrate the same as one.
        """
        bounds = laminate.ply_bounds()
        layers = [((float(b), float(t)), ply) for (b, t), ply in zip(bounds, laminate.plies)]
        if not merge and len(layers) <= MAX_PRINTED_LAYERS:
            return layers
        merged: List[Tuple[Tuple[float, float], object]] = []
        for (z_b, z_t), ply in layers:
            if merged:
                (m_b, _), last = merged[-1]
                if last.material == ply.material and last.angle == ply.angle:
                    merged[-1] = ((m_b, z_t), last)
                    continue
            merged.append(((z_b, z_t), ply))
        return merged

    @staticmethod
    def _repeated_sections(catalogue: DeckCatalogue, connectivity: Dict[str, Dict[int, List[int]]],
                           sections: Sequence[List[str]]) -> List[str]:
        """Section cards to write a second time so that ccx reserves room for its own nodes.

        At a node, ccx expands each distinct section (laminate or normal) into 3 nodes, 3 more
        per layer of the thickest-stacked section of the whole model if it has several layers, and up to 3
        for the knot's equations. It reserves 64 nodes per element and 20 per layer of the
        element's own section, once per card (``gen3dnor.f`` and ``allocation.f`` of 2.21).
        A model whose sections change from element to element overruns that where most have
        fewer layers than the thickest, and stops with "increase nk_". Repeating a card
        sets the same section again and changes nothing but the room.
        """
        groups = list(catalogue.groups.values())
        counts = [len(section) - 1 for section in sections]
        most = max(counts, default=0)
        nodes = {eid: conn for elements in connectivity.values() for eid, conn in elements.items()}
        expansions = {(node, name): 6 + (3 * most if count > 1 else 0)
                      for (name, _, _, eids), count in zip(groups, counts) for eid in eids for node in nodes[eid]}
        room = [20 * count * len(eids) for (_, _, _, eids), count in zip(groups, counts)]
        short = sum(expansions.values()) + 2 * len({node for node, _ in expansions}) - sum(room) - 64 * len(nodes)
        repeated: List[str] = []
        for section, extra in cycle(list(zip(sections, room))):
            if short <= 0:
                return repeated
            repeated += section
            short -= extra
        return repeated

    @staticmethod
    def _gauss2(layers) -> np.ndarray:
        """Two Gauss heights per layer, bottom layer first (``gauss2_heights`` for merged layers)."""
        g = 0.5 / np.sqrt(3.0)
        return np.array([0.5 * (b + t) + s * g * (t - b) for (b, t), _ in layers for s in (-1.0, 1.0)])

    @staticmethod
    def _chunk(ids: Sequence[int], per_line: int = 16) -> List[str]:
        ids = list(ids)
        return [", ".join(str(i) for i in ids[k : k + per_line]) for k in range(0, len(ids), per_line)]

    @staticmethod
    def _springs(bcs: BoundaryConditions, first_id: int) -> List[str]:
        lines = []
        for k, ((node, dof), stiffness) in enumerate(sorted(bcs.springs.items())):
            if dof > 2:
                raise UnsupportedFeatureError("CalculiX SPRING1 elements support translational DOFs only")
            name = f"SPR{k + 1}"
            lines += [f"*ELEMENT, TYPE=SPRING1, ELSET={name}", f"{first_id + k}, {node}",
                      f"*SPRING, ELSET={name}", str(dof + 1), f"{stiffness:.12e}"]
        return lines

    @staticmethod
    def _gravity(mesh, loads) -> List[str]:
        """Body loads as ``GRAV`` distributed loads.

        CalculiX integrates them over the expanded (3D) elements, so laminate offsets
        and ply densities are taken into account, and no nodal moments are written
        (moments on shell nodes need mean-rotation MPCs, which ccx cannot cascade at
        kinked edges such as a sharp trailing edge).
        """
        lines: List[str] = []
        for body in loads.body_loads:
            a = np.asarray(body.acceleration, dtype=float)
            g = float(np.linalg.norm(a))
            if g == 0.0:
                continue
            card = f"GRAV, {g:.12g}, {a[0] / g:.12g}, {a[1] / g:.12g}, {a[2] / g:.12g}"
            lines.append("*DLOAD")
            if body.element_ids is None:
                lines.append(f"EALL, {card}")
            else:
                lines += [f"{eid}, {card}" for eid in sorted(body.element_ids)]
        return lines

    @staticmethod
    def _centrifugal(loads: LoadCase) -> List[str]:
        """Rotation as ``CENTRIF`` distributed loads, integrated over the expanded elements as gravity is."""
        if len(loads.centrifugal_loads) > 1:
            raise UnsupportedFeatureError("CalculiX decks take one centrifugal load per load case")
        lines: List[str] = []
        for load in loads.centrifugal_loads:
            if load.factor < 0.0:
                raise UnsupportedFeatureError("CalculiX decks take no centrifugal load with a negative factor: "
                                              "ccx solves it as no load")
            axis = np.asarray(load.axis, dtype=float) / np.linalg.norm(load.axis)
            numbers = (load.factor * load.omega**2, *load.origin, *axis)
            card = "CENTRIF, " + ", ".join(f"{v:.12g}" for v in numbers)
            lines.append("*DLOAD")
            lines += ([f"EALL, {card}"] if load.element_ids is None
                      else [f"{eid}, {card}" for eid in sorted(load.element_ids)])
        return lines

    @staticmethod
    def _expand_prescribed(bcs: BoundaryConditions, midside: Dict[Tuple[int, int], int]) -> Dict[Tuple[int, int], float]:
        numeric = bcs.numeric_prescribed()
        prescribed = dict(numeric)
        for (a, b), m in midside.items():
            for dof in range(6):
                if (a, dof) in numeric and (b, dof) in numeric:
                    prescribed[(m, dof)] = 0.5 * (numeric[(a, dof)] + numeric[(b, dof)])
        return prescribed


class CalculiXResultReader:
    """Parses ``*NODE PRINT`` displacements and ``*EL PRINT`` stresses from a ``.dat`` file."""

    _FLOAT = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
    _TABLE_HEADINGS = ("mode", "factor", "real", "(rad", "imaginary")  # between a table's title and its numbers

    def read(self, dat_path: Path) -> Tuple[Dict[int, np.ndarray], Dict[int, List[Tuple[int, np.ndarray]]]]:
        displacements: Dict[int, np.ndarray] = {}
        stresses: Dict[int, List[Tuple[int, np.ndarray]]] = {}
        section = None
        number = re.compile(self._FLOAT)
        for raw in dat_path.read_text(encoding="utf-8").splitlines():
            line = raw.strip()
            if not line:
                continue
            lower = line.lower()
            if lower.startswith("displacements"):
                section, displacements = "u", {}
                continue
            if lower.startswith("stresses"):
                section, stresses = "s", {}
                continue
            if lower[0].isalpha():
                section = None
                continue
            tokens = line.split()
            if section == "u" and len(tokens) >= 4:
                displacements[int(tokens[0])] = np.array([float(t) for t in tokens[1:4]])
            elif section == "s" and len(tokens) >= 8 and all(number.fullmatch(t) for t in tokens[:8]):
                eid, ip = int(tokens[0]), int(tokens[1])
                stresses.setdefault(eid, []).append((ip, np.array([float(t) for t in tokens[2:8]])))
        return displacements, stresses

    def read_buckling(self, dat_path: Path) -> Tuple[np.ndarray, List[Dict[int, np.ndarray]]]:
        """Buckling factors and, per mode, the node translations of a ``*BUCKLE`` step.

        The first displacement block of the step is the static reference solution;
        the blocks after the factor table are the modes, in order.
        """
        factors: List[float] = []
        blocks: List[Dict[int, np.ndarray]] = []
        section = None
        modes_started = False
        for raw in dat_path.read_text(encoding="utf-8").splitlines():
            line = raw.strip()
            if not line:
                continue
            lower = line.lower()
            if lower.startswith("b u c k l i n g"):
                section, modes_started = "f", True
                continue
            if lower.startswith("displacements"):
                section = "u" if modes_started else None
                if modes_started:
                    blocks.append({})
                continue
            if lower[0].isalpha():
                if not (section == "f" and lower.startswith(("mode", "factor"))):  # the table's header
                    section = None
                continue
            tokens = line.split()
            if section == "f" and len(tokens) == 2:
                factors.append(float(tokens[1]))
            elif section == "u" and len(tokens) >= 4:
                blocks[-1][int(tokens[0])] = np.array([float(v) for v in tokens[1:4]])
        return np.array(factors), blocks

    def read_steps(self, dat_path: Path) -> CalculiXSteps:
        """Every step of a ``CalculiXDeckWriter.write_steps`` deck."""
        out = CalculiXSteps()
        section = None
        for raw in dat_path.read_text(encoding="utf-8", errors="replace").splitlines():
            tokens = raw.split()
            if not tokens:
                continue
            if not re.fullmatch(self._FLOAT, tokens[0]):
                title = " ".join(tokens).lower()
                if title.startswith("displacements"):
                    section = "u"
                    out.displacements.append({})
                elif title.startswith("total force") and not out.frequencies:  # a mode's reactions have no scale
                    section = "rf"
                elif title.startswith("total mass for"):
                    section = "mass"
                elif title.startswith("e i g e n v a l u e o u t p u t"):
                    section, out.frequencies = "f", []
                elif title.startswith("b u c k l i n g f a c t o r"):
                    section, out.buckling_factors = "b", []
                elif not (section in ("f", "b") and title.startswith(self._TABLE_HEADINGS)):
                    section = None
                continue
            values = [float(t) if re.fullmatch(self._FLOAT, t) else np.nan for t in tokens]
            if section == "u" and len(values) == 4:
                out.displacements[-1][int(tokens[0])] = np.array(values[1:])
            elif section == "rf" and len(values) == 3:
                out.reactions.append(np.array(values))
            elif section == "mass":
                out.mass = values[0]
            elif section == "f" and len(values) == 5:
                out.frequencies.append(values[3])
            elif section == "b" and len(values) == 2:
                out.buckling_factors.append(values[1])
        return out

    @staticmethod
    def thickness_profile(element_id: int, rows: List[Tuple[int, np.ndarray]], heights: np.ndarray) -> ThicknessProfile:
        """Average the in-plane integration points of each layer level.

        CalculiX expands S8R into C3D20R (2x2x2 points per layer) and S6 into C3D15
        (wedge points per layer), numbering points layer by layer from the bottom, so
        point p (1-based) sits at level (p-1) // points_per_level. The result is in
        material axes (CalculiX reports layer stresses in each layer's orientation).
        """
        rows = sorted(rows, key=lambda r: r[0])
        n_levels = len(heights)
        per_level = max(1, len(rows) // max(n_levels, 1))
        levels = np.zeros((n_levels, 6))
        counts = np.zeros(n_levels)
        for ip, s in rows:
            level = (ip - 1) // per_level
            if level < n_levels:
                levels[level] += s
                counts[level] += 1
        if np.any(counts == 0):
            raise ValueError(f"Incomplete CalculiX integration point data for element {element_id}")
        levels /= counts[:, None]
        # For oriented composite layers ccx prints stresses in the layer (material) axes:
        # s11, s22, s33, s12, s13, s23 -> s11, s22, t12, t23, t13
        values = levels[:, [0, 1, 3, 5, 4]]
        return ThicknessProfile(element_id, heights, values, MATERIAL_COMPONENTS, "material", "calculix")


class CalculiXKernelAdapter(FEAKernel):
    name = "calculix"

    """Runs ``AnalysisModel`` through ``ccx``.

    Buckling (``model.buckling_modes``) runs as a second job, ``<jobname>_buckle``.
    ``threads`` sets ``OMP_NUM_THREADS`` and ``CCX_NPROC_EQUATION_SOLVER`` for ``ccx``
    (one by default). Keep it at one for large models: with several threads the SPOOLES
    solver of ccx 2.21 now and then returns a wrong solution that changes from run to
    run (on the 54k-DOF blade of example 32, a static tip deflection 7% off and
    spurious buckling factors near 1).
    """

    def __init__(
        self,
        executable: str = "ccx",
        work_dir: Optional[os.PathLike] = None,
        timeout: float = 600.0,
        writer: Optional[CalculiXDeckWriter] = None,
        reader: Optional[CalculiXResultReader] = None,
        runner: Optional[ProcessRunner] = None,
        threads: int = 1,
    ):
        self.executable = executable
        self.work_dir = Path(work_dir) if work_dir else None
        self.timeout = timeout
        self.writer = writer or CalculiXDeckWriter()
        self.reader = reader or CalculiXResultReader()
        self.runner = runner or ProcessRunner()
        self.threads = threads

    def executable_path(self) -> Optional[str]:
        return shutil.which(self.executable)

    def is_available(self) -> bool:
        return self.executable_path() is not None

    def _execute(self, model: AnalysisModel) -> KernelResult:
        directory = self.work_dir or Path(tempfile.mkdtemp(prefix="ccx_"))
        jobname = re.sub(r"[^A-Za-z0-9_]", "_", model.title) or "job"
        deck = self.writer.write(model, directory, jobname)
        files = {"deck": deck.path}
        if not self.is_available():
            return KernelResult(self.name, KernelStatus.SKIPPED, files=files,
                                message=f"'{self.executable}' not found on PATH; deck written to {deck.path}")
        start = time.perf_counter()
        completed = self.runner.run([self.executable_path(), jobname], directory, self.timeout, env=self._env())
        solve_time = time.perf_counter() - start
        dat = directory / f"{jobname}.dat"
        files.update({"dat": dat, "log": directory / f"{jobname}.sta"})
        if completed.returncode != 0 or not dat.exists() or "*ERROR" in (completed.stdout or ""):
            tail = "\n".join((completed.stdout or "").splitlines()[-15:])
            return KernelResult(self.name, KernelStatus.FAILED, files=files,
                                message=f"ccx exited with code {completed.returncode}:\n{tail}")
        version = program_version(completed.stdout or "")
        displacements, stresses = self.reader.read(dat)
        nodal = {}
        for nid in deck.corner_nodes:
            u = displacements.get(nid)
            if u is None:
                raise RuntimeError(f"CalculiX output has no displacement for node {nid}")
            nodal[nid] = np.concatenate([u, np.full(3, np.nan)])  # rotations are not printed
        profiles = {
            eid: {"material": self.reader.thickness_profile(eid, stresses[eid], deck.layer_heights[eid])}
            for eid in model.monitor_elements
            if eid in stresses
        }
        result = KernelResult(self.name, KernelStatus.SUCCESS, nodal, profiles, files=files,
                              info={"solve_time": solve_time,
                                    "n_nodes_s8r": len(deck.corner_nodes) + len(deck.midside_nodes)},
                              program_version=version)
        if model.buckling_modes > 0:
            self._buckling(model, directory, f"{jobname}_buckle", deck.corner_nodes, result)
        return result

    def _env(self) -> Dict[str, str]:
        threads = str(max(1, int(self.threads)))
        return {"OMP_NUM_THREADS": threads, "CCX_NPROC_EQUATION_SOLVER": threads}

    def _buckling(self, model: AnalysisModel, directory: Path, jobname: str, corner_nodes: Sequence[int],
                  result: KernelResult) -> None:
        deck = self.writer.write(model, directory, jobname, buckling_modes=model.buckling_modes)
        start = time.perf_counter()
        completed = self.runner.run([self.executable_path(), jobname], directory, self.timeout,
                                    env=self._env())
        dat = directory / f"{jobname}.dat"
        result.files.update({"buckling_deck": deck.path, "buckling_dat": dat})
        if completed.returncode != 0 or not dat.exists() or "*ERROR" in (completed.stdout or ""):
            tail = "\n".join((completed.stdout or "").splitlines()[-15:])
            result.status = KernelStatus.FAILED
            result.message = f"ccx buckling exited with code {completed.returncode}:\n{tail}"
            return
        factors, modes = self.reader.read_buckling(dat)
        result.info["buckling_solve_time"] = time.perf_counter() - start
        result.buckling_factors = factors
        result.buckling_shapes = [normalised_shape({n: m[n] for n in corner_nodes if n in m}) for m in modes]
