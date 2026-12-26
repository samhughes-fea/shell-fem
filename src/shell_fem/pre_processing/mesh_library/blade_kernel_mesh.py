"""Shell models of a blade from the geometry kernel's own shell mesh (``implicit_geometry_kernel.mesh``).

``KernelMeshBladeBuilder`` (made by ``BladeBuilder.from_shell_mesh``) takes a
``ShellMesh`` as it is, with no remeshing:

- skin and web quads become ``quad4`` elements on the kernel's nodes;
- from the kernel's curved second-order mesh (``QuadraticShellMesh``, from
  ``implicit_geometry_kernel.mesh.quadratic_shell_mesh``, kernel decision 0021),
  8-node quads become ``quad8_curved`` and 6-node triangles ``tri6`` elements,
  on the kernel's corner and mid-side nodes;
- rib and tip-closure triangles (kernel 0.9.3 and later) become ``tri3`` elements;
  a polygon of five or more nodes (earlier kernels) becomes a fan of ``tri3``
  elements about a node at its centroid, so its perimeter keeps the skin and web
  nodes it shares;
- normals are the kernel's: out of the section on the skin, towards the trailing
  edge on webs, along +z on ribs and the tip closure.

Each element carries the partition the kernel cut it from. ``build`` looks its laminate
up per layer by wall label, then the label before ``:``:
``{"skin_suction_surface:bay_0": ..., "shear_web_1": ..., "rib_2": ...}``. The last
resort, by kind (``{"skin": ..., "cap": ..., "web": ..., "rib": ...}``, and ``"skin"``
for the tip closure), is deprecated and removed in 0.4.0: name the labels, or bind the
kernel's layer keys through ``build_layered``. A value may
be a ``Laminate`` or a function of z returning one, evaluated at the element's owning
station (``ShellMesh.owner_z``): the one station the kernel takes its layers,
thickness and offset from, so a ply drop between two stations reaches all of them
together. Where a spar cap is bonded to the skin the element's layers are the cap
then the skin: their plies are stacked (cap inside) and the stack takes the offset
the kernel's layer intervals give (``implicit_geometry_kernel.mesh.layer_intervals``,
the stack's mid-plane at ``-eccentricity``), so it lies inside the skin mid-surface where
the nodes are. Skin, cap, rib and tip laminates must match the
mesh's layer thicknesses (within ``thickness_tol``).

``build_layered`` takes one function, ``laminate_for(keys, thicknesses, z)``, and
calls it with each element's own layer keys and thicknesses (innermost first, as
the kernel's layer extents give them) at the element's owning station; the stack it
returns is offset by the mesh eccentricity. Where the kernel reports fibre angles
(``layer_angles``, from a ply book's fibre rules) they are passed on as
``laminate_for(keys, thicknesses, z, angles=)``. A ply book binds there; shell-fem
never imports one.

``build_pcomp`` skips that lookup. It takes one :class:`PcompAssignment` per kernel
element: the plies already chosen for that partition, bottom to top, and
``offset = eccentricity / thickness`` of the full stack. The nodes stay where the
mesh put them. ``solve_kernel_pcomp`` (``simulation_runner.static.kernel_pcomp``)
runs the native static solver on that model.

Element sets: every region the kernel names (``spar_cap_suction_surface``,
``shear_web_0``, ``skin_pressure_surface:leading_edge``, ``rib_1:cell_0``, ...), every
partition and layer label, the label before ``:``, ``skin`` (skins, including the capped
parts), ``caps``, ``webs``, ``ribs``, ``tip_closure`` and ``all``. Node sets:
``root``, ``tip`` (the outermost station), one per web partition, and ``all``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Sequence, Tuple

import numpy as np

from laminate_constitutive_model.laminate_kinematics import KinematicModel
from laminate_constitutive_model.laminate_mechanics import Laminate, Ply

#: kernel surfaces flat in a plane of constant z (the kernel's rib and tip closure)
#: The span axis: the 0-degree reference where the kernel gives no axis tangent.
_SPAN_AXIS = (0.0, 0.0, 1.0)
_FLAT = ("rib", "tip_closure")


#: the kernel mesh surface of the trailing-edge bond (kernel decision 0030)
BOND = "trailing_edge_bond"


def _keys(surface: str, label: str, position: int, n_layers: int) -> Tuple[str, ...]:
    if surface == "tip_closure":
        return ("tip_closure", "skin")
    if surface == "skin":
        kind = "cap" if position < n_layers - 1 else "skin"
    else:
        kind = surface
    return tuple(dict.fromkeys((label, label.split(":")[0], kind)))


@dataclass(frozen=True)
class PcompAssignment:
    """One Nastran PCOMP on a kernel shell element.

    ``plies`` are bottom to top along the element normal, the PCOMP order.
    ``offset`` is how far the node surface sits above the laminate mid-plane,
    in units of the laminate thickness: 0 puts the nodes on the mid-plane.
    A spar cap whose nodes stay on the skin mid-surface uses
    ``eccentricity / thickness`` of the full stack (skin plus cap). The
    constitutive mid-plane is then ``-offset * thickness`` (inward when the
    fraction is positive and the normal points outward), and a Nastran deck
    writes ``Z0 = -(0.5 + offset) * thickness``.
    """

    plies: Tuple[Ply, ...]
    offset: float = 0.0
    name: str = ""

    def __post_init__(self) -> None:
        plies = tuple(self.plies)
        if not plies or not all(isinstance(p, Ply) for p in plies):
            raise TypeError("PcompAssignment.plies must be one or more Ply instances")
        if not np.isfinite(self.offset):
            raise ValueError("PcompAssignment.offset must be finite")
        object.__setattr__(self, "plies", plies)

    def laminate(self) -> Laminate:
        """The stack with its mid-plane at ``-offset * thickness``."""
        thickness = float(sum(p.thickness for p in self.plies))
        return Laminate(self.plies, self.name, offset=-float(self.offset) * thickness)


class KernelMeshBladeBuilder:
    """Shell model of a blade on the geometry kernel's ``ShellMesh``.

    Parameters
    ----------
    shell_mesh:
        An ``implicit_geometry_kernel.mesh.ShellMesh`` (``shell_mesh(geo, h=...)``), or
        its curved second-order version ``quadratic_shell_mesh(shell_mesh(geo, h=...), geo)``.
    geometry:
        The ``BladeGeometry`` it was meshed from (optional; kept on the result).
    material_axis:
        The 0-degree ply direction, projected onto each element. By default
        (``None``) it is the kernel's: the blade's reference axis tangent at the
        element's span position (``implicit_geometry_kernel.mesh.axis_directions``,
        kernel decision 0044), which is the axis the kernel's laminate frame E and its
        fibre-rule angles (``layer_angles``) are measured from. On a straight blade
        that is the span axis ``+z``; on a prebent or swept blade it follows the axis.
        Without ``geometry``, or on a kernel before the axis tangent (0.9.16 and
        earlier), it is ``+z``. A given direction is one fixed axis for the whole
        blade. Ribs and the tip closure are normal to the span axis; there the
        direction is the kernel's (``implicit_geometry_kernel.mesh.reference_frames``):
        the section's twisted chord from the leading edge to the trailing edge
        (kernel decision 0026; ``+x`` in kernels before it).
    exclude:
        Kernel surfaces to leave out of the model, e.g. ``("tip_closure",)`` for a
        segment whose tip is open, as in thin-walled beam benchmarks. Nodes only those
        elements use are left out too.
    kirchhoff:
        Take the linear mesh as Kirchhoff-Love discrete-Kirchhoff elements: quads as
        ``quad4_dkq`` and triangles (and polygon fans) as ``tri3_dkt``. They need
        ``CLPTModel()``. Refused on the curved second-order mesh.
    """

    def __init__(self, shell_mesh, geometry=None, material_axis=None, exclude=(), kirchhoff=False):
        if not len(shell_mesh.elements):
            raise ValueError("the shell mesh has no elements")
        exclude = tuple(exclude)
        unknown = set(exclude) - set(shell_mesh.surface)
        if unknown:
            raise ValueError(f"the shell mesh has no surface {', '.join(sorted(map(repr, unknown)))} to exclude")
        if set(shell_mesh.surface) <= set(exclude):
            raise ValueError("excluding every surface leaves no elements")
        self.shell_mesh = shell_mesh
        self.geometry = geometry
        self.material_axis = material_axis
        self.exclude = exclude
        self.kirchhoff = bool(kirchhoff)
        if self.kirchhoff and any(len(c) > 4 for c in shell_mesh.elements):
            raise ValueError("kirchhoff=True takes the kernel's linear shell mesh, not its curved second-order mesh")

    def build(self, laminates, kinematics: KinematicModel, thickness_tol: float = 0.01, **element_options):
        """The ``BladeMesh``. ``laminates`` maps labels, regions or kinds to laminates (or functions of z).

        Each element's layers take the laminates of their labels, which must be as thick
        as the layers within ``thickness_tol`` (a fraction; webs are not checked). The
        trailing-edge bond of a medial trailing edge (kernel decision 0030, surface
        ``"trailing_edge_bond"``) is the exception: its layers are the two sides' skin
        layers, suction side first, pressed into the section's thickness there, so each
        layer's laminate is scaled ply by ply to the layer's thickness the mesh gives.
        """
        sm = self.shell_mesh

        by_kind: Dict[str, None] = {}

        def laminate_of(keys: Sequence[str], z: float) -> Laminate:
            for k, key in enumerate(keys):
                if hasattr(laminates, "get") and key in laminates:
                    lam = laminates[key]
                    if k == len(keys) - 1 and len(keys) > 1:
                        by_kind[f"{keys[0]} -> {key}"] = None
                    break
            else:
                if isinstance(laminates, Laminate):
                    lam = laminates
                else:
                    raise KeyError(f"no laminate for '{keys[0]}' (tried {', '.join(map(repr, keys))})")
            if callable(lam) and not isinstance(lam, Laminate):
                lam = lam(z)
            return lam

        stacks: Dict[Tuple, Laminate] = {}

        def laminate_for(i: int, z: float) -> Laminate:
            surface, layers = sm.surface[i], tuple(sm.layers[i])
            if surface == BOND:
                return bond_laminate(layers, tuple(sm.layer_thicknesses[i]), z)
            parts = []
            for k, (label, t) in enumerate(zip(layers, sm.layer_thicknesses[i])):
                lam = laminate_of(_keys(surface, label, k, len(layers)), z)
                if surface != "web" and abs(lam.thickness - t) > thickness_tol * t:
                    raise ValueError(f"'{label}' is {t * 1e3:.4g} mm thick at z = {z:g} in the mesh "
                                     f"but its laminate is {lam.thickness * 1e3:.4g} mm")
                parts.append(lam)
            if len(parts) == 1:
                return parts[0]
            offset = parts[-1].offset + mid_planes[i]
            key = (tuple(id(p) for p in parts), round(offset, 15))
            if key not in stacks:
                stacks[key] = Laminate([ply for p in parts for ply in p.plies], "+".join(p.name for p in parts),
                                       offset=offset)
            return stacks[key]

        bonds: Dict[Tuple, Laminate] = {}

        def bond_laminate(layers: Tuple[str, ...], thicknesses: Tuple[float, ...], z: float) -> Laminate:
            # The trailing-edge bond (kernel decision 0030) is both sides' skin stacks pressed
            # into the section's thickness there: the kernel lists the suction stack's layers,
            # then the pressure stack's, each layer scaled so that they sum to the bond's
            # thickness. Each layer's laminate is scaled to its layer's thickness the same way.
            plies = []
            for label, t in zip(layers, thicknesses):
                lam = laminate_of(_keys("skin", label, len(layers) - 1, len(layers)), z)
                scale = t / lam.thickness
                plies += [Ply(p.material, p.thickness * scale, p.angle, name=p.name) for p in lam.plies]
            key = (layers, tuple(round(t, 15) for t in thicknesses), z)
            if key not in bonds:
                bonds[key] = Laminate(plies, BOND)
            return bonds[key]

        mid_planes = self._mid_planes()
        caps = [sm.surface[i] == "skin" and len(sm.layers[i]) > 1 for i in range(len(sm.elements))]
        blade = self._assemble(laminate_for, kinematics, caps, None, element_options)
        if by_kind:
            import warnings

            warnings.warn(
                "build() found laminates by wall kind ('skin', 'cap', 'web', 'rib') for "
                f"{', '.join(list(by_kind)[:4])}{' ...' if len(by_kind) > 4 else ''}. The label-to-kind fallback is "
                "deprecated and removed in shell-fem 0.4.0: name each wall label or region, or bind the kernel's "
                "layer keys with build_layered(laminate_for) (a ply book's PlyBook.laminate fits it) "
                "(docs/conventions/DEPRECATED.md).", DeprecationWarning, stacklevel=2)
        return blade

    def build_layered(self, laminate_for, kinematics: KinematicModel, thickness_tol=0.01, **element_options):
        """The ``BladeMesh`` from one laminate per element, made from the element's own layers.

        ``laminate_for(keys, thicknesses, z)`` is called once per kernel element with
        the element's layer keys and thicknesses as the mesh carries them, innermost
        first (``shell_mesh.layers[i]``, ``shell_mesh.layer_thicknesses[i]``; with
        kernel layer extents, ``apply_layer_extents``), and ``z`` of the element's
        owning station, which those layers belong to. It returns the element's whole stack as a ``Laminate``, bottom ply
        first (the kernel's innermost layer is the laminate's bottom). A ply book
        such as plybook's ``PlyBook.laminate`` fits as it is; this method never
        reads one. Elements with equal keys, thicknesses and ``z`` share one call.

        Where the mesh carries fibre angles (``shell_mesh.layer_angles``, kernel
        decision 0051: a ply book's fibre rules evaluated on the surface), the call is
        ``laminate_for(keys, thicknesses, z, angles=angles)``: one angle per layer in
        radians, counter-clockwise about the element normal from the kernel's laminate
        frame E's ``e1`` (the element's 0-degree axis here), NaN for a layer with no
        rule, where the ply book keeps its own angle. A mesh without angles is called
        as before, so a ``laminate_for`` without ``angles`` keeps working. shell-fem
        never evaluates a rule or converts an angle; the ply book binds it.

        The stack is placed by the mesh: its offset is the returned laminate's
        ``offset`` plus the stack mid-plane of the kernel's layer intervals
        (``-eccentricity``), so a capped skin's mid-plane lies inside the node surface by
        the kernel's eccentricity. Every element's
        laminate must be the sum of its layer thicknesses within ``thickness_tol``
        (a fraction); ``None`` skips the check. Skin elements with a nonzero
        eccentricity are in the ``caps`` set.
        """
        sm = self.shell_mesh
        calls: Dict[Tuple, Laminate] = {}
        stacks: Dict[Tuple, Laminate] = {}

        layer_angles = tuple(getattr(sm, "layer_angles", ()) or ())

        def laminate_at(i: int, z: float) -> Laminate:
            keys = tuple(sm.layers[i])
            thicknesses = tuple(float(t) for t in sm.layer_thicknesses[i])
            angles = tuple(float(a) for a in layer_angles[i]) if layer_angles else None
            # NaN never equals itself: key the cache on None where a layer has no angle
            call = (keys, thicknesses, z, None if angles is None else tuple(None if math.isnan(a) else a for a in angles))
            if call not in calls:
                if angles is None:
                    lam = laminate_for(keys, thicknesses, z)
                else:
                    if len(angles) != len(keys):
                        raise ValueError(f"the mesh gives {len(angles)} layer angles for the {len(keys)} layers "
                                         f"{', '.join(map(repr, keys))}")
                    lam = laminate_for(keys, thicknesses, z, angles=angles)
                if not isinstance(lam, Laminate):
                    raise TypeError(f"laminate_for returned {type(lam).__name__}, not a Laminate, for {keys}")
                total = sum(thicknesses)
                if thickness_tol is not None and abs(lam.thickness - total) > thickness_tol * total:
                    raise ValueError(f"layers {', '.join(map(repr, keys))} are {total * 1e3:.4g} mm thick at "
                                     f"z = {z:g} in the mesh but their laminate is {lam.thickness * 1e3:.4g} mm")
                calls[call] = lam
            lam = calls[call]
            if mid_planes[i] == 0.0:
                return lam
            offset = lam.offset + mid_planes[i]
            key = (id(lam), round(offset, 15))
            if key not in stacks:
                stacks[key] = Laminate(list(lam.plies), lam.name, offset=offset)
            return stacks[key]

        mid_planes = self._mid_planes()
        caps = [sm.surface[i] == "skin" and mid_planes[i] != 0.0 for i in range(len(sm.elements))]
        return self._assemble(laminate_at, kinematics, caps, None, element_options)

    def _mid_planes(self) -> np.ndarray:
        """Where each element's stack mid-plane lies along its normal, from the kernel's layer intervals.

        ``implicit_geometry_kernel.mesh.layer_intervals`` (kernel decision 0036) gives
        each layer's ``(n0, n1)`` through the wall; the stack's mid-plane is halfway
        between the innermost ``n0`` and the outermost ``n1`` (``-eccentricity``).
        """
        from implicit_geometry_kernel.mesh import layer_intervals

        sm = self.shell_mesh
        mesh = getattr(sm, "linear", sm)
        out = np.zeros(len(mesh.elements))
        for i, iv in enumerate(layer_intervals(mesh)):
            if len(iv):
                mid = 0.5 * (float(iv[0, 0]) + float(iv[-1, 1]))
                total = float(iv[-1, 1] - iv[0, 0])
                out[i] = 0.0 if abs(mid) <= 1e-12 * total else mid  # round-off of a centred stack
        return out

    def build_pcomp(self, assignments: Sequence[PcompAssignment], kinematics: KinematicModel,
                    material_axes=None, **element_options):
        """The ``BladeMesh`` from one PCOMP per kernel element.

        ``assignments`` follows ``shell_mesh.elements``. ``material_axes`` is one
        0-degree direction, or one direction per kernel element; each is projected
        onto the element. The assignment's ``offset`` is used as given: the kernel
        eccentricity is not applied a second time.
        """
        sm = self.shell_mesh
        assignments = tuple(assignments)
        if len(assignments) != len(sm.elements):
            raise ValueError(f"{len(assignments)} PCOMP assignments for {len(sm.elements)} kernel elements")
        if material_axes is not None:
            axes = np.asarray(material_axes, dtype=float)
            if axes.shape == (3,):
                material_axes = np.tile(axes, (len(assignments), 1))
            elif axes.shape != (len(assignments), 3):
                raise ValueError("material_axes must be one direction or one per kernel element")
            else:
                material_axes = axes

        def laminate_for(i: int, _z: float) -> Laminate:
            return assignments[i].laminate()

        caps = [sm.surface[i] == "skin" and assignments[i].offset != 0.0
                for i in range(len(sm.elements))]
        return self._assemble(laminate_for, kinematics, caps, material_axes, element_options)

    def _assemble(self, laminate_for, kinematics, caps, material_axes, element_options):
        from shell_fem.pre_processing.containers.mesh import FEAMesh
        from shell_fem.pre_processing.mesh_library.blade import BladeMesh


        sm = self.shell_mesh
        own_axes = material_axes is None and "material_axis" not in element_options
        flat_axes = self._flat_axes() if own_axes else {}
        kernel_axes = self._kernel_axes() if own_axes and self.material_axis is None else None
        xyz = np.asarray(sm.nodes, dtype=float)
        mesh = FEAMesh()
        for k, p in enumerate(xyz):
            mesh.add_node(k + 1, p)
        owner_z = self._owner_z(xyz)
        next_node = len(xyz) + 1
        elements: Dict[str, List[int]] = {}
        source: List[Tuple[int, ...]] = []
        eid = 1
        used = set()
        for i, conn in enumerate(sm.elements):
            if sm.surface[i] in self.exclude:
                source.append(())
                continue
            used.update(k + 1 for k in conn)
            pts = xyz[list(conn)]
            lam = laminate_for(i, float(owner_z[i]))
            surface = sm.surface[i]
            layers = tuple(sm.layers[i])
            region = sm.name[i]
            sets = [region, sm.partition[i]] + [v for label in layers for v in (label, label.split(":")[0])]
            sets.append({"skin": "skin", "web": "webs", "rib": "ribs"}.get(surface, surface))
            if caps[i]:
                sets.append("caps")
            sets = list(dict.fromkeys(sets))
            options = dict(element_options)
            if material_axes is None:
                default = self.material_axis if kernel_axes is None else kernel_axes[i]
                options.setdefault("material_axis", flat_axes.get(i, default))
            else:
                options["material_axis"] = material_axes[i]
            tri_options = {k: v for k, v in options.items() if k != "membrane"}
            quad4, tri3 = ("quad4_dkq", "tri3_dkt") if self.kirchhoff else ("quad4", "tri3")
            ids = [k + 1 for k in conn]
            if len(ids) == 4:
                new = [eid]
                mesh.add_element(eid, ids, lam, kinematics, element_type=quad4, **options)
                eid += 1
            elif len(ids) == 8:
                # the kernel's curved mesh: corners then mid-sides, the S8R order
                new = [eid]
                mesh.add_element(eid, ids, lam, kinematics, element_type="quad8_curved", **options)
                eid += 1
            elif len(ids) == 6:
                new = [eid]
                mesh.add_element(eid, ids, lam, kinematics, element_type="tri6", **tri_options)
                eid += 1
            elif len(ids) == 3:
                # kernel 0.9.3 meshes rib and tip cells as triangles: take them as they are
                new = [eid]
                mesh.add_element(eid, ids, lam, kinematics, element_type=tri3, **tri_options)
                eid += 1
            else:
                centre = next_node
                mesh.add_node(centre, pts.mean(axis=0))
                next_node += 1
                new = []
                for a, b in zip(ids, ids[1:] + ids[:1]):
                    mesh.add_element(eid, [centre, a, b], lam, kinematics, element_type=tri3, **tri_options)
                    new.append(eid)
                    eid += 1
            source.append(tuple(new))
            for name in sets:
                elements.setdefault(name, []).extend(new)

        unused = [k + 1 for k in range(len(xyz)) if k + 1 not in used]
        if unused:
            mesh.remove_nodes(unused)
        node_sets: Dict[str, List[int]] = {"all": mesh.node_ids}
        for i, surface in enumerate(sm.surface):
            if surface == "web" and source[i]:
                node_sets.setdefault(sm.partition[i], []).extend(k + 1 for k in sm.elements[i])
        node_sets = {k: list(dict.fromkeys(v)) for k, v in node_sets.items()}
        elements["all"] = mesh.element_ids
        stations = tuple(self.geometry.stations) if self.geometry is not None else ()
        blade = BladeMesh(mesh, node_sets, elements, stations, np.asarray(sm.stations, dtype=float),
                          geometry=self.geometry, shell_mesh=sm, source_elements=tuple(source))
        # root and tip are the kernel's first and last stations, read with its mesh probe
        span = blade.span_positions
        blade.node_sets["root"] = list(blade.section(float(span[0])).nodes)
        blade.node_sets["tip"] = list(blade.section(float(span[-1])).nodes)
        return blade

    def _owner_z(self, xyz: np.ndarray) -> np.ndarray:
        """The span station each kernel element's layers, thickness and eccentricity belong to.

        ``ShellMesh.owner_z``, the bay's root station for a skin or web element. The
        centroid is mid-bay, where a laminate that steps between the bay's stations can
        already be on the far side of the step (issue 46). A mesh without ``owner_z``
        gives the centroid.
        """
        sm = self.shell_mesh
        owner = getattr(getattr(sm, "linear", sm), "owner_z", ())
        if len(owner) == len(sm.elements):
            return np.asarray(owner, dtype=float)
        return np.array([xyz[list(conn), 2].mean() for conn in sm.elements])

    def _flat_axes(self) -> Dict[int, np.ndarray]:
        """The kernel's 0-degree direction on each rib and tip-closure element, by kernel element.

        The kernel's ``reference_frames`` projects the axis onto the element and falls
        back to the section's twisted chord where the axis is normal to it, as the span
        axis is on a rib. A
        direction field (``direction_at`` or a callable) is the caller's own rule and
        is left as it is.
        """
        axis = self.material_axis
        if callable(axis) or hasattr(axis, "direction_at"):
            return {}
        if axis is None:
            axis = _SPAN_AXIS
        from implicit_geometry_kernel.mesh import reference_frames

        sm = self.shell_mesh
        flat = dict.fromkeys(p for p, surface in zip(sm.partition, sm.surface)
                             if surface in _FLAT and surface not in self.exclude)
        out: Dict[int, np.ndarray] = {}
        for part in flat:
            rf = reference_frames(sm, self.geometry, partition=part, axis=tuple(np.asarray(axis, dtype=float)),
                                  at="centroids")
            for i, e1 in zip(rf.element, rf.frame[:, 0]):
                out[int(i)] = e1
        return out

    def _kernel_axes(self) -> np.ndarray:
        """The kernel's reference axis for the laminate frame E at each kernel element, ``(n, 3)``.

        The blade's reference axis tangent at the element's centroid ``z`` (kernel
        decision 0044); each element projects it onto its own surface, as the kernel
        does for E's ``e1``. ``+z`` with no geometry, or on a kernel without
        ``mesh.axis_directions``.
        """
        import implicit_geometry_kernel.mesh as kernel_mesh

        sm = self.shell_mesh
        xyz = np.asarray(sm.nodes, dtype=float)
        z = np.array([xyz[list(conn), 2].mean() for conn in sm.elements])
        directions = getattr(kernel_mesh, "axis_directions", None)
        if self.geometry is None or directions is None:
            return np.tile(_SPAN_AXIS, (len(z), 1))
        return np.asarray(directions(self.geometry, z), dtype=float)

    def __repr__(self) -> str:
        sm = self.shell_mesh
        return f"KernelMeshBladeBuilder({len(sm.elements)} kernel elements, {len(sm.stations)} stations)"


__all__ = ["KernelMeshBladeBuilder", "PcompAssignment"]
