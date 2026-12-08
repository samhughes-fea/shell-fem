"""Structured result extraction at every fidelity level.

``ResultsExtractor`` turns a ``SolutionResult`` into plain NumPy arrays at five
result levels, plus the formulation operators cached beside them:

1. Gauss point  - generalised strains and section resultants N, M, Q at each
                  integration point; ply stresses and failure indices at any z.
2. Element      - Gauss-averaged resultants, strain energy split
                  (membrane / bending / membrane-bending coupling / enrichment /
                  shear / drilling) and the worst ply failure index.
3. Node         - displacements and reactions (exact nodal unknowns); resultants and
                  ply stresses extrapolated from the recovery points with each
                  element's own fit and averaged over the elements sharing each node.
4. Ply / z      - any of the above evaluated at a chosen ply position.
5. Global       - total strain energy and its split, external work, model mass,
                  applied and reaction force/moment resultants, equilibrium residual,
                  and peak values with their locations.
6. Formulation  - strain operators B, section matrices C_ee / C_ss, shape functions,
                  Jacobian and quadrature weight at the same recovery points.

"Gauss points" here are each element's recovery points (2x2 for Quad4 and Quad8,
three interior points for Tri3). For the bilinear Quad4 the element centroid is the
most accurate place to read moments; nodal stresses are smoothed for plotting. Section resultants are
mechanical: [N; M] = ABD [eps0; kappa] - [N_ht; M_ht] and Q = A_s gamma0.
All strains and resultants are in each element's local shell axes, which coincide
with global x, y for meshes in the xy-plane.
"""

from __future__ import annotations

import csv
from dataclasses import fields
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from laminate_constitutive_model.laminate_failure_criteria import FailureCriterion
from shell_fem.pre_processing.element_library.shell import ShellElement
from laminate_constitutive_model.laminate_hygrothermal import HygrothermalState
from shell_fem.pre_processing.load_library.load_case import LoadCase
from shell_fem.processing.static.results.containers import (
    PLY_POSITIONS, ElementField, FormulationField, GaussPointField, GlobalTotals, NodalField,
    PlyPointField, SolidPointField, SolutionResult,
)
from shell_fem.processing.static.results.stress_recovery import ExactStressRecoverer, StressRecoverer

RESULTS_CSV_SCHEMA = "shell-fem/results@1"


def extrapolation_matrix(points: Sequence[Tuple[float, float]]) -> np.ndarray:
    """(4, n_points) matrix mapping Gauss-point values to corner-node values.

    A bilinear field a + b xi + c eta + d xi eta is fitted to the point values in the
    least-squares sense and evaluated at the corners. For the 2x2 rule this is the
    classical exact extrapolation; for one point it returns the constant value.
    """
    P = np.array([[1.0, xi, eta, xi * eta] for xi, eta in points])
    corners = np.array([[1.0, x, e, x * e] for x, e in ((-1, -1), (1, -1), (1, 1), (-1, 1))])
    if len(points) < 4:
        return np.full((4, len(points)), 1.0 / len(points))
    return corners @ np.linalg.pinv(P)


class ResultsExtractor:
    """Builds result fields from a solved model. Fields are computed lazily and cached."""

    def __init__(
        self,
        solution: SolutionResult,
        load_case: Optional[LoadCase] = None,
        recoverer: Optional[StressRecoverer] = None,
        criterion: Optional[FailureCriterion] = None,
    ):
        self.solution = solution
        self.mesh = solution.mesh
        self.load_case = load_case or solution.load_case or LoadCase()
        self.recoverer = recoverer or ExactStressRecoverer(self.mesh.hygrothermal_engine)
        self.criterion = criterion
        self._gauss: Optional[GaussPointField] = None
        self._formulation: Optional[FormulationField] = None
        self._elements: Optional[ElementField] = None
        self._plies: Optional[PlyPointField] = None
        self._solid: Optional[SolidPointField] = None

    # ------------------------------------------------------------- helpers
    def _shell_ids(self) -> List[int]:
        return [e.element_id for e in self.mesh.shell_elements]

    def _state(self, element: ShellElement) -> HygrothermalState:
        return self.load_case.state_for(element.element_id)

    @staticmethod
    def ply_height(element: ShellElement, ply: int, position: str) -> Tuple[float, str]:
        """z coordinate and interface side for a ply position: 'bottom', 'mid', 'top' or a float in [0, 1]."""
        z_b, z_t = element.laminate.ply_bounds()[ply]
        if position == "bottom":
            return z_b, "above"
        if position == "top":
            return z_t, "below"
        if position == "mid":
            return 0.5 * (z_b + z_t), "above"
        fraction = float(position)
        if not 0.0 <= fraction <= 1.0:
            raise ValueError("ply position fraction must lie in [0, 1]")
        return z_b + fraction * (z_t - z_b), ("below" if fraction == 1.0 else "above")

    @staticmethod
    def _stack(values: List[np.ndarray]) -> np.ndarray:
        try:
            return np.stack(values)
        except ValueError:
            return np.array(values, dtype=object)

    # --------------------------------------------------------- Gauss level
    def gauss_points(self) -> GaussPointField:
        if self._gauss is not None:
            return self._gauss
        rows: Dict[str, list] = {k: [] for k in ("eid", "idx", "nat", "xyz", "w", "e", "k", "g", "N", "M", "Q")}
        for element in self.mesh.shell_elements:
            u = self.solution.element_displacements(element.element_id)
            state = self._state(element)
            for i, (xi, eta, w) in enumerate(element.gauss_points()):
                e, s = element.strain_state(u, xi, eta)
                eps0, kappa, gamma0 = e[:3], e[3:6], s[:2]
                N, M, Q = element.section_resultants(e, s, state)
                for key, value in zip(rows, (element.element_id, i, (xi, eta), element.global_coordinates(xi, eta), w, eps0, kappa, gamma0, N, M, Q)):
                    rows[key].append(value)
        a = {k: np.array(v) for k, v in rows.items()}
        self._gauss = GaussPointField(a["eid"], a["idx"], a["nat"], a["xyz"], a["w"], a["e"], a["k"], a["g"], a["N"], a["M"], a["Q"])
        return self._gauss

    def formulation(self) -> FormulationField:
        """Strain operators, section matrices, shape functions, Jacobian and weights.

        Same recovery points as ``gauss_points``. ``B_membrane``, ``B_bending`` and
        ``B_shear`` act on the global element displacement vector. ``C_ee`` and
        ``C_ss`` are the element's section constitutive matrices, stored at every
        point. ``weight`` is the raw quadrature weight; the area share stored on
        ``GaussPointField.weight`` is ``weight * detJ``.
        """
        if self._formulation is not None:
            return self._formulation
        rows: Dict[str, list] = {k: [] for k in (
            "eid", "idx", "nat", "xyz", "w", "detJ", "J", "ndof", "N", "Bm", "Bb", "Bs", "Cee", "Css",
        )}
        for element in self.mesh.shell_elements:
            C_ee = np.array(element.section.C_ee, copy=True)
            C_ss = np.array(element.section.C_ss, copy=True)
            for i, (xi, eta, w) in enumerate(element.recovery_rule()):
                J, detJ, _ = element.jacobian(xi, eta)
                N, _ = element.shape_functions(xi, eta)
                B_m, B_b, B_s = element.strain_operators(xi, eta)
                for key, value in zip(
                    rows,
                    (
                        element.element_id, i, (xi, eta), element.global_coordinates(xi, eta),
                        w, detJ, J, element.n_dof, N, B_m, B_b, B_s, C_ee, C_ss,
                    ),
                ):
                    rows[key].append(value)
        self._formulation = FormulationField(
            np.array(rows["eid"]), np.array(rows["idx"]), np.array(rows["nat"]), np.array(rows["xyz"]),
            np.array(rows["w"]), np.array(rows["detJ"]), self._stack(rows["J"]), np.array(rows["ndof"]),
            self._stack(rows["N"]), self._stack(rows["Bm"]), self._stack(rows["Bb"]), self._stack(rows["Bs"]),
            self._stack(rows["Cee"]), self._stack(rows["Css"]),
        )
        return self._formulation

    def ply_points(self, plies: Optional[Sequence[int]] = None, positions: Sequence = PLY_POSITIONS) -> PlyPointField:
        """Ply strains, stresses and (if a criterion was given) failure indices at every Gauss point.

        The default call (all plies at bottom, mid and top) is cached.
        """
        default = plies is None and tuple(positions) == PLY_POSITIONS
        if default and self._plies is not None:
            return self._plies
        field_ = self._ply_points(plies, positions)
        if default:
            self._plies = field_
        return field_

    def _ply_points(self, plies, positions) -> PlyPointField:
        out: Dict[str, list] = {k: [] for k in ("eid", "idx", "ply", "z", "xyz", "eg", "em", "emat", "sg", "sm", "tg", "tm", "fi", "mode", "sz")}
        for element in self.mesh.shell_elements:
            u = self.solution.element_displacements(element.element_id)
            state = self._state(element)
            ply_ids = range(element.laminate.n_plies) if plies is None else plies
            for i, (xi, eta, _) in enumerate(element.gauss_points()):
                xyz = element.global_coordinates(xi, eta)
                for k in ply_ids:
                    ply = element.laminate.plies[k]
                    for position in positions:
                        z, side = self.ply_height(element, k, position)
                        p = self.recoverer.recover(element, u, z, xi, eta, state, side)
                        if self.criterion is not None:
                            res = self.criterion.evaluate(p.material_stress_3d(), ply.material.strength)
                            fi, mode = res.index, res.mode.value
                        else:
                            fi, mode = np.nan, ""
                        for key, value in zip(
                            out,
                            (
                                element.element_id, i, k, z, xyz,
                                p.strain_total, p.strain_mechanical, ply.to_material_strain(p.strain_mechanical),
                                p.stress_global, p.stress_material, p.shear_global, p.shear_material, fi, mode,
                                p.normal_stress,
                            ),
                        ):
                            out[key].append(value)
        a = {k: np.array(v) for k, v in out.items()}
        return PlyPointField(
            a["eid"], a["idx"], a["ply"], a["z"], a["xyz"],
            a["eg"], a["em"], a["emat"], a["sg"], a["sm"], a["tg"], a["tm"], a["fi"], a["mode"],
            a["sz"].astype(float),
        )

    # ------------------------------------------------------- element level
    def elements(self) -> ElementField:
        if self._elements is not None:
            return self._elements
        gp = self.gauss_points()
        ids = [e.element_id for e in self.mesh.shell_elements]
        n = len(ids)
        res = {k: np.zeros((n, d)) for k, d in (("N", 3), ("M", 3), ("Q", 2), ("c", 3))}
        energy = {k: np.zeros(n) for k in ("membrane", "bending", "coupling", "enrichment", "shear", "drilling", "total")}
        area = np.zeros(n)
        fi = np.full(n, np.nan)
        crit = np.full(n, -1, dtype=int)
        for j, element in enumerate(self.mesh.shell_elements):
            mask = gp.element_ids == element.element_id
            w = gp.weight[mask]
            area[j] = w.sum()
            res["c"][j] = w @ gp.xyz[mask] / area[j]
            res["N"][j] = w @ gp.N[mask] / area[j]
            res["M"][j] = w @ gp.M[mask] / area[j]
            res["Q"][j] = w @ gp.Q[mask] / area[j]
            u = self.solution.element_displacements(element.element_id)
            for key, value in element.energy_split(u).items():
                energy[key][j] = value
            energy["total"][j] = element.strain_energy(u)
        if self.criterion is not None:
            pp = self.ply_points()
            for j, eid in enumerate(ids):
                mask = pp.element_ids == eid
                k = int(np.argmax(pp.failure_index[mask]))
                fi[j] = pp.failure_index[mask][k]
                crit[j] = pp.ply_index[mask][k]
        self._elements = ElementField(
            np.array(ids), res["c"], area, res["N"], res["M"], res["Q"],
            energy["membrane"], energy["bending"], energy["coupling"], energy["enrichment"], energy["shear"],
            energy["drilling"], energy["total"], fi, crit,
        )
        return self._elements

    # ---------------------------------------------------------- solid level
    def solid_points(self, positions: Sequence = PLY_POSITIONS) -> SolidPointField:
        """Ply stresses of every layered solid at its 2x2 in-plane Gauss points.

        ``positions`` are places through each ply: "bottom", "mid", "top" or a fraction
        in [0, 1]. The default call is cached.
        """
        default = tuple(positions) == PLY_POSITIONS
        if default and self._solid is not None:
            return self._solid
        g = 1.0 / np.sqrt(3.0)
        out: Dict[str, list] = {k: [] for k in ("eid", "ply", "nat", "xyz", "sg", "sm", "fi", "mode")}
        for element in self.mesh.solid_elements:
            u = self.solution.element_displacements(element.element_id)
            state = self._state(element)
            for k, (a, b) in enumerate(element.ply_zeta_bounds()):
                for position in positions:
                    f = {"bottom": 0.0, "mid": 0.5, "top": 1.0}.get(position, position)
                    zeta = a + float(f) * (b - a)
                    zeta = min(max(zeta, a + 1e-9), b - 1e-9)  # stay inside ply k
                    for xi, eta in ((-g, -g), (g, -g), (g, g), (-g, g)):
                        p = element.stress_at(u, xi, eta, zeta, state)
                        if self.criterion is not None:
                            res = self.criterion.evaluate(p.stress_material, element.laminate.plies[k].material.strength)
                            fi, mode = res.index, res.mode.value
                        else:
                            fi, mode = np.nan, ""
                        for key, value in zip(out, (element.element_id, k, (xi, eta, zeta), p.xyz, p.stress_global,
                                                    p.stress_material, fi, mode)):
                            out[key].append(value)
        a = {k: np.array(v) for k, v in out.items()}
        if not out["eid"]:
            a.update(nat=np.zeros((0, 3)), xyz=np.zeros((0, 3)), sg=np.zeros((0, 6)), sm=np.zeros((0, 6)))
        field_ = SolidPointField(a["eid"], a["ply"], a["nat"], a["xyz"], a["sg"], a["sm"], a["fi"], a["mode"])
        if default:
            self._solid = field_
        return field_

    # ---------------------------------------------------------- nodal level
    def _average_to_nodes(self, values_by_element: Dict[int, np.ndarray]) -> Tuple[np.ndarray, np.ndarray]:
        """values_by_element[eid] has shape (n_recovery, k); returns node-averaged (n_nodes, k) and counts."""
        node_ids = self.mesh.node_ids
        index = {n: i for i, n in enumerate(node_ids)}
        if not values_by_element:
            return np.zeros((len(node_ids), 8)), np.zeros(len(node_ids))
        width = next(iter(values_by_element.values())).shape[1]
        total = np.zeros((len(node_ids), width))
        count = np.zeros(len(node_ids))
        for element in self.mesh.shell_elements:
            corner_values = element.extrapolation_matrix() @ values_by_element[element.element_id]
            for local, nid in enumerate(element.node_ids):
                total[index[nid]] += corner_values[local]
                count[index[nid]] += 1
        return total / np.maximum(count, 1)[:, None], count

    def nodes(self) -> NodalField:
        gp = self.gauss_points()
        by_element = {
            eid: np.hstack([gp.N[gp.element_ids == eid], gp.M[gp.element_ids == eid], gp.Q[gp.element_ids == eid]])
            for eid in self._shell_ids()
        }
        averaged, count = self._average_to_nodes(by_element)
        sol = self.solution
        return NodalField(
            np.array(self.mesh.node_ids), self.mesh.coordinates_array(),
            sol.displacement_array(), sol.reaction_array(),
            averaged[:, :3], averaged[:, 3:6], averaged[:, 6:8], count.astype(int),
        )

    def nodal_ply_stress(self, ply: int, position="mid", frame: str = "material") -> Tuple[np.ndarray, np.ndarray]:
        """Ply stresses extrapolated to the nodes and averaged: returns (node_ids, (n, 5) array).

        Columns are [s11, s22, t12, t23, t13] in the material frame or
        [sx, sy, txy, t_yz, t_xz] in the global frame.
        """
        if frame not in ("material", "global"):
            raise ValueError("frame must be 'material' or 'global'")
        pp = self.ply_points(plies=[ply], positions=[position])
        planar = pp.stress_material if frame == "material" else pp.stress_global
        shear = pp.shear_material if frame == "material" else pp.shear_global
        values = np.hstack([planar, shear])
        by_element = {eid: values[pp.element_ids == eid] for eid in self._shell_ids()}
        averaged, _ = self._average_to_nodes(by_element)
        return np.array(self.mesh.node_ids), averaged

    # --------------------------------------------------------- global level
    def _resultant(self, vector: np.ndarray) -> np.ndarray:
        xyz = self.mesh.coordinates_array()
        v = self.mesh.standard_array(vector)
        force = v[:, :3].sum(axis=0)
        moment = (np.cross(xyz, v[:, :3]) + v[:, 3:]).sum(axis=0)
        return np.concatenate([force, moment])

    def totals(self) -> GlobalTotals:
        el = self.elements()
        split = {
            "membrane": float(el.energy_membrane.sum()),
            "bending": float(el.energy_bending.sum()),
            "coupling": float(el.energy_coupling.sum()),
            "enrichment": float(el.energy_enrichment.sum()),
            "shear": float(el.energy_shear.sum()),
            "drilling": float(el.energy_drilling.sum()),
        }
        applied = self._resultant(self.solution.load_vector)
        reaction = self._resultant(self.solution.reactions)
        forces = self.solution.load_array()[:, :3]
        scale = max(np.abs(forces).sum(), np.linalg.norm(reaction[:3]), 1e-300)
        length = max(np.ptp(self.mesh.coordinates_array(), axis=0).max(), 1e-300)
        imbalance = applied + reaction
        residual = float(np.hypot(np.linalg.norm(imbalance[:3]), np.linalg.norm(imbalance[3:]) / length) / scale)
        disp = self.solution.displacement_array()
        node_ids = self.mesh.node_ids
        peaks = {}
        for d, name in enumerate(("UX", "UY", "UZ", "RX", "RY", "RZ")):
            i = int(np.argmax(np.abs(disp[:, d])))
            peaks[name] = (float(disp[i, d]), node_ids[i])
        max_failure = None
        candidates = []
        if self.criterion is not None:
            for field_ in (self.ply_points(), self.solid_points()):
                if field_.failure_index.size:
                    i = int(np.argmax(field_.failure_index))
                    candidates.append((float(field_.failure_index[i]), int(field_.element_ids[i]),
                                       int(field_.ply_index[i]), str(field_.failure_mode[i])))
        if candidates:
            max_failure = max(candidates, key=lambda c: c[0])
        solid_energy = sum(e.strain_energy(self.solution.element_displacements(e.element_id))
                           for e in self.mesh.solid_elements)
        if self.mesh.has_solids:
            split["solid"] = float(solid_energy)
        mass = float(sum(e.laminate.areal_density() * e.area for e in self.mesh.elements))
        return GlobalTotals(
            strain_energy=float(el.energy_total.sum()) + float(solid_energy),
            energy_split=split,
            external_work=self.solution.external_work,
            mass=mass,
            applied_resultant=applied,
            reaction_resultant=reaction,
            equilibrium_residual=residual,
            max_displacement=peaks,
            max_failure=max_failure,
        )

    # ---------------------------------------------------------------- export
    @staticmethod
    def _write_table(path: Path, columns: Dict[str, np.ndarray]) -> Path:
        names, data = [], []
        for name, values in columns.items():
            values = np.asarray(values)
            if values.ndim == 1:
                names.append(name)
                data.append(values)
            else:
                for c in range(values.shape[1]):
                    names.append(f"{name}_{c}")
                    data.append(values[:, c])
        with path.open("w", newline="", encoding="utf-8") as handle:
            handle.write(f"# schema={RESULTS_CSV_SCHEMA}\n")
            writer = csv.writer(handle)
            writer.writerow(names)
            writer.writerows(zip(*data))
        return path

    @staticmethod
    def _csv_columns(obj) -> Dict[str, np.ndarray]:
        """Scalar and vector columns for CSV; skip object arrays and wide operator tensors."""
        columns = {}
        for item in fields(obj):
            values = np.asarray(getattr(obj, item.name))
            if values.dtype == object:
                continue
            if values.ndim > 2:
                if values.shape[1:] == (2, 2):
                    columns[item.name] = values.reshape(values.shape[0], 4)
                continue
            columns[item.name] = values
        return columns

    def to_csv(self, directory, include_plies: bool = True) -> Dict[str, Path]:
        """Write every level to CSV files in ``directory``; returns {level: path}."""
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        out = {}
        for level, obj in (
            ("gauss_points", self.gauss_points()),
            ("elements", self.elements()),
            ("nodes", self.nodes()),
            ("formulation", self.formulation()),
        ):
            out[level] = self._write_table(directory / f"{level}.csv", self._csv_columns(obj))
        if self.mesh.has_solids:
            sp = self.solid_points()
            out["solid_points"] = self._write_table(directory / "solid_points.csv", {f.name: getattr(sp, f.name) for f in fields(sp)})
        if include_plies:
            pp = self.ply_points()
            out["ply_points"] = self._write_table(directory / "ply_points.csv", {f.name: getattr(pp, f.name) for f in fields(pp)})
        t = self.totals()
        rows = [
            ("strain_energy", t.strain_energy),
            ("external_work", t.external_work),
            ("mass", t.mass),
            ("equilibrium_residual", t.equilibrium_residual),
        ]
        rows += [(f"energy_{k}", v) for k, v in t.energy_split.items()]
        rows += [(f"applied_{n}", v) for n, v in zip(("Fx", "Fy", "Fz", "Mx", "My", "Mz"), t.applied_resultant)]
        rows += [(f"reaction_{n}", v) for n, v in zip(("Fx", "Fy", "Fz", "Mx", "My", "Mz"), t.reaction_resultant)]
        rows += [(f"max_{k}", v[0]) for k, v in t.max_displacement.items()]
        path = directory / "totals.csv"
        with path.open("w", newline="", encoding="utf-8") as handle:
            handle.write(f"# schema={RESULTS_CSV_SCHEMA}\n")
            csv.writer(handle).writerows([("quantity", "value"), *rows])
        out["totals"] = path
        return out


def ply_stack_stress_strain(
    solution: SolutionResult,
    recoverer: Optional[StressRecoverer] = None,
    load_case: Optional[LoadCase] = None,
    criterion: Optional[FailureCriterion] = None,
    positions: Sequence = PLY_POSITIONS,
) -> PlyPointField:
    """Ply stress and strain through the full stack at every shell Gauss point.

    This is the through-thickness counterpart of ``outer_ply_stress_strain``, which
    only returns the two outer faces from CLPT. The default recoverer is constitutive
    (``ExactStressRecoverer``). Pass ``EquilibriumStressRecoverer(solution, load_case)``
    for interlaminar shear and σz from 3D equilibrium. Any kinematic model works,
    including ``RefinedZigZagModel(condensed=True)`` on the same 6-DOF mesh as FSDT.
    """
    return ResultsExtractor(
        solution, load_case=load_case, recoverer=recoverer, criterion=criterion
    ).ply_points(positions=positions)
