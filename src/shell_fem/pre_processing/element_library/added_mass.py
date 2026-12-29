"""Added mass in water: a labelled strip-heave model on shells, or matrices on whole sections.

This is a potential-flow model, not a measured frequency in water. No still-water
frequency, hydrodynamic coefficient, or empirical factor is implied or fitted.

Labelled model
    ``strip_heave``: two-dimensional unbounded-fluid added mass of a flat plate
    (thin-airfoil heave), applied as a consistent mass on the local-normal
    translation only. In-plane translations, rotations, and enrichment amplitudes
    carry none. Layered solids are skipped: strip theory is a surface model.

Coefficient
    ``areal_density`` (kg/m**2) is the caller's: the added mass per unit span spread
    over the chord. For a flat plate ``m_a' = rho_fluid * pi * (chord / 2)**2`` and
    ``rho_A = m_a' / chord = rho_fluid * pi * chord / 4``; the suite's fluid-load tool
    computes ``m_a'``.

Deprecated input, removed in 0.4.0
    ``rho_fluid`` with ``chord`` computes that formula here, with a
    ``DeprecationWarning``.

Source
    Newman, J. N. (1977). *Marine Hydrodynamics*. MIT Press, Cambridge, MA.
    Two-dimensional added mass of a flat plate of chord ``c = 2b`` for motion
    normal to the plate is ``rho * pi * b**2`` per unit span (the circumscribed
    cylinder). Theodorsen, T. (1935). *General Theory of Aerodynamic Instability
    and the Mechanism of Flutter*, NACA Report 496: the apparent mass of a thin
    airfoil of semi-chord ``b`` is ``rho * pi * b**2`` per unit span.

On whole sections
    ``SectionAddedMass`` takes the added mass of a finite plate as matrices between
    positions along the span, from a flow solution outside shell-fem, and puts them
    on the motion of the section at each position.

The default is off: ``vibration_modes`` with no ``added_mass`` leaves the
structural mass unchanged, and no coefficient is filled in.

Public API
----------
STRIP_HEAVE_FORMULA, STRIP_HEAVE_SOURCE, StripHeaveAddedMass, SectionAddedMass,
strip_heave_added_mass_per_length, strip_heave_areal_density,
element_added_mass_matrix.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import Optional, Tuple

import numpy as np

from shell_fem.pre_processing.element_library.shell import ShellElement

STRIP_HEAVE_MODEL = "strip_heave"

STRIP_HEAVE_FORMULA = "rho_fluid * pi * (chord/2)**2"

STRIP_HEAVE_SOURCE = (
    "Newman, J. N. (1977). Marine Hydrodynamics. MIT Press. "
    "Two-dimensional added mass of a flat plate of chord c = 2b for motion "
    "normal to the plate is rho * pi * b**2 per unit span. "
    "Theodorsen, T. (1935). NACA Report 496: apparent mass of a thin airfoil "
    "of semi-chord b is rho * pi * b**2 per unit span."
)


def _deprecated(what: str, instead: str, stacklevel: int) -> None:
    warnings.warn(f"{what} is deprecated and will be removed in 0.4.0; {instead}",
                  DeprecationWarning, stacklevel=stacklevel + 1)


def strip_heave_added_mass_per_length(rho_fluid: float, chord: float) -> float:
    """Deprecated, removed in 0.4.0: compute the coefficient outside shell-fem.

    Heave added mass per unit span of a 2-D flat plate of chord ``chord``.

    ``m_a' = rho_fluid * pi * (chord / 2)**2``. ``rho_fluid`` and ``chord`` are
    supplied by the caller; this function does not choose seawater density or a
    blade chord.
    """
    _deprecated("strip_heave_added_mass_per_length",
                "compute rho_fluid * pi * (chord/2)**2 yourself or with the suite's fluid-load tool", 2)
    return _plate_mass(rho_fluid, chord)


def _plate_mass(rho_fluid: float, chord: float) -> float:
    rho = float(rho_fluid)
    c = float(chord)
    if rho < 0.0:
        raise ValueError(f"rho_fluid must be >= 0, got {rho_fluid!r}")
    if c < 0.0:
        raise ValueError(f"chord must be >= 0, got {chord!r}")
    return rho * np.pi * (c / 2.0) ** 2


def strip_heave_areal_density(rho_fluid: float, chord: float) -> float:
    """Deprecated, removed in 0.4.0: compute the coefficient outside shell-fem.

    Strip-heave added mass spread over the chord as a shell areal density.

    ``rho_A = m_a' / chord = rho_fluid * pi * chord / 4``. A rectangular panel
    of width ``chord`` and span ``L`` then carries total normal added mass
    ``m_a' * L``, matching the beam/strip formula.
    """
    _deprecated("strip_heave_areal_density",
                "compute rho_fluid * pi * chord / 4 yourself, or divide the fluid-load tool's "
                "added mass per length by the chord", 2)
    return _plate_areal_density(rho_fluid, chord)


def _plate_areal_density(rho_fluid: float, chord: float) -> float:
    c = float(chord)
    mass = _plate_mass(rho_fluid, c)
    return mass / c if c else 0.0


@dataclass(frozen=True)
class StripHeaveAddedMass:
    """Labelled strip-heave added mass: the mass per area on the local normal.

    Give ``areal_density`` (kg/m**2), the added mass per unit span over the chord.
    ``rho_fluid`` with ``chord`` is the deprecated way in, removed in 0.4.0: it sets
    ``areal_density`` from the Newman/Theodorsen plate formula, and only then is
    ``mass_per_length`` known. Neither is a measured still-water frequency.
    """

    rho_fluid: Optional[float] = None
    chord: Optional[float] = None
    model: str = STRIP_HEAVE_MODEL
    areal_density: Optional[float] = None

    def __post_init__(self):
        model = str(self.model).strip().lower()
        if model != STRIP_HEAVE_MODEL:
            raise ValueError(
                f"added-mass model must be {STRIP_HEAVE_MODEL!r} (the labelled strip-heave "
                f"plate formula); got {self.model!r}"
            )
        object.__setattr__(self, "model", model)
        if self.rho_fluid is None and self.chord is None:
            if self.areal_density is None:
                raise ValueError("added mass needs areal_density (kg/m**2); no coefficient is invented")
            density = float(self.areal_density)
            if not np.isfinite(density) or density < 0.0:
                raise ValueError(f"areal_density must be finite and >= 0, got {self.areal_density!r}")
            object.__setattr__(self, "areal_density", density)
            return
        if self.areal_density is not None:
            raise ValueError("give areal_density or rho_fluid and chord, not both")
        if self.rho_fluid is None or self.chord is None:
            raise ValueError("rho_fluid and chord go together; or give areal_density")
        _deprecated("added mass from rho_fluid and chord", "give areal_density", 3)
        rho, chord = float(self.rho_fluid), float(self.chord)
        object.__setattr__(self, "rho_fluid", rho)
        object.__setattr__(self, "chord", chord)
        object.__setattr__(self, "areal_density", _plate_areal_density(rho, chord))

    @property
    def mass_per_length(self) -> Optional[float]:
        """The plate's added mass per unit span (kg/m); None when ``areal_density`` was given."""
        if self.rho_fluid is None or self.chord is None:
            return None
        return _plate_mass(self.rho_fluid, self.chord)


@dataclass(frozen=True, eq=False)
class SectionAddedMass:
    """Added mass that acts on whole sections of a blade, as matrices between positions along its span.

    With ``w`` the mean displacement of the section normal to its chord and ``q`` its rotation
    about the mid-chord line, both at the ``n`` points ``midchord``, the water's kinetic energy
    is ``(dw @ heave_kg @ dw + dq @ pitch_kg_m2 @ dq) / 2`` in their rates. The caller's flow solution gives the
    matrices and their positions; shell-fem computes neither. ``edgewise_kg_m`` adds the water that a
    thick section moves along its chord; it is off unless given.

    The section at a point is the cut of every shell by the plane there, across the line of the
    points. ``w`` and ``q`` are the least-squares fit of a rigid motion to the cut's displacement
    along ``normal``, each part of a wall counting by its width along the chord: a web or side wall along
    the normal counts nothing, and the two skins of a closed section share the water. The displacement along
    the chord is the mean over the cut's length, taken to the mid-chord point with ``q``.

    Limits: a smooth outline at least five chords long, and sections that keep their shape. A
    plate that bends across its chord moves water that these two motions do not see.
    """

    midchord: np.ndarray
    """Mid-chord points in the mesh's axes (n, 3), along the span; the first to the last give the span direction."""
    normal: np.ndarray
    """Direction normal to the chord, one (3,) or one per point (n, 3). Its part along the span is dropped.
    Neighbouring points must have it to the same side of the chord. On a twisted blade give one per point."""
    heave_kg: np.ndarray
    """Added mass between points (n, n), symmetric, kg."""
    pitch_kg_m2: Optional[np.ndarray] = None
    """Added pitch inertia between points about the mid-chord line (n, n), symmetric, kg m**2. ``None``
    leaves it out, and twisting modes then read high: the water resists no twist."""
    edgewise_kg_m: Optional[np.ndarray] = None
    """Added mass per unit span along the chord, one value or one per point (n,), kg/m, from the section's own
    shape. It acts on the motion of the mid-chord point along the chord, from the first point to the last,
    linear between them, by strips: no flow round the tip, and no coupling with heave or pitch. ``None``
    leaves it out, and edgewise modes of a thick section then read high."""

    def __post_init__(self) -> None:
        points = np.array(self.midchord, dtype=float)
        if points.ndim != 2 or points.shape[1] != 3 or len(points) < 2 or not np.all(np.isfinite(points)):
            raise ValueError("midchord must hold at least two finite points (n, 3)")
        span = points[-1] - points[0]
        length = float(np.linalg.norm(span))
        if length == 0.0 or np.any(np.diff(points @ span) <= 0.0):
            raise ValueError("midchord points must advance along the span, from the first to the last")
        normal = np.array(self.normal, dtype=float)
        if normal.shape not in ((3,), points.shape) or not np.all(np.isfinite(normal)):
            raise ValueError(f"normal must be one direction (3,) or one per point {points.shape}")
        axis = span / length
        normal = np.broadcast_to(normal, points.shape)
        across = normal - np.outer(normal @ axis, axis)
        size = np.linalg.norm(across, axis=1)
        if np.any(size <= 1e-6 * np.linalg.norm(normal, axis=1)):
            raise ValueError("normal must not be zero or lie along the span")
        across = across / size[:, None]
        flipped = np.flatnonzero(np.einsum("ij,ij->i", across[:-1], across[1:]) < 0.0)
        if flipped.size:
            k = int(flipped[0])
            raise ValueError(f"normal points to opposite sides of the chord at midchord points {k} and {k + 1}, "
                             "which would cancel part of the added mass; keep all normals to one side")
        object.__setattr__(self, "midchord", points)
        object.__setattr__(self, "normal", across)
        object.__setattr__(self, "heave_kg", _added_mass_matrix("heave_kg", self.heave_kg, len(points)))
        if self.pitch_kg_m2 is not None:
            object.__setattr__(self, "pitch_kg_m2", _added_mass_matrix("pitch_kg_m2", self.pitch_kg_m2, len(points)))
        if self.edgewise_kg_m is not None:
            along = np.array(self.edgewise_kg_m, dtype=float)
            if along.shape not in ((), (len(points),)) or not np.all(np.isfinite(along)) or np.any(along < 0.0):
                raise ValueError(f"edgewise_kg_m must be finite and >= 0, one value or one per midchord point ({len(points)},)")
            object.__setattr__(self, "edgewise_kg_m", np.full(len(points), along) if along.ndim == 0 else along)

    @property
    def span_axis(self) -> np.ndarray:
        """Unit vector along the span."""
        span = self.midchord[-1] - self.midchord[0]
        return span / np.linalg.norm(span)

    def edgewise_kg(self) -> np.ndarray:
        """Added mass along the chord between points (n, n), kg: ``edgewise_kg_m`` integrated along the span."""
        n = len(self.midchord)
        matrix = np.zeros((n, n))
        if self.edgewise_kg_m is None:
            return matrix
        for k, length in enumerate(np.diff(self.midchord @ self.span_axis)):
            first, last = self.edgewise_kg_m[k: k + 2]
            matrix[k: k + 2, k: k + 2] += length / 12.0 * np.array(
                [[3.0 * first + last, first + last], [first + last, first + 3.0 * last]])
        return matrix


def _added_mass_matrix(name: str, values, n: int) -> np.ndarray:
    matrix = np.array(values, dtype=float)
    if matrix.shape != (n, n) or not np.all(np.isfinite(matrix)):
        raise ValueError(f"{name} must be finite with one row and column per midchord point ({n}, {n})")
    size = np.abs(matrix).max()
    if np.abs(matrix - matrix.T).max() > 1e-8 * size:
        raise ValueError(f"{name} must be symmetric")
    matrix = 0.5 * (matrix + matrix.T)
    if np.linalg.eigvalsh(matrix)[0] < -1e-8 * size:
        raise ValueError(f"{name} must not give any motion a negative kinetic energy")
    return matrix


SUBDIVISIONS = 4
"""Triangles along each side of an element that the cut of a section goes through."""


def _triangles(element: ShellElement) -> Tuple[np.ndarray, np.ndarray]:
    """Shape functions (p, nodes) at a lattice of points on the element, and the triangles (t, 3) between them."""
    m = SUBDIVISIONS
    square = len(element.NATURAL_NODES) and element.NATURAL_NODES.min() < 0.0
    index = {(i, j): k for k, (i, j) in enumerate(
        (i, j) for i in range(m + 1) for j in range(m + 1) if square or i + j <= m)}
    scale, shift = (2.0 / m, -1.0) if square else (1.0 / m, 0.0)
    N = np.array([element.shape_functions(scale * i + shift, scale * j + shift)[0] for i, j in index])
    corners = [((i, j), (i + 1, j), (i, j + 1)) for i in range(m) for j in range(m)]
    corners += [((i + 1, j), (i + 1, j + 1), (i, j + 1)) for i in range(m) for j in range(m)]
    return N, np.array([[index[c] for c in t] for t in corners if all(c in index for c in t)])


def section_motion_rows(mesh, model: SectionAddedMass) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Rows (n, n_dof) that read each section's normal displacement, its rotation and its displacement along the chord.

    A rigid motion of the section is read exactly, whatever its walls.
    """
    axis, points = model.span_axis, model.midchord
    dofs = mesh.standard_dof_indices()[:, :3]
    place = {node: i for i, node in enumerate(mesh.node_ids)}
    heave, pitch = np.zeros((len(points), mesh.n_dof)), np.zeros((len(points), mesh.n_dof))
    fit = np.zeros((len(points), 2, 2))
    load = np.zeros((len(points), 2, len(place)))
    edge = np.zeros((len(points), mesh.n_dof))
    walls = np.zeros(len(points))                   # length of the cut
    offset = np.zeros(len(points))                  # its first moment along the normal
    mean = np.zeros((len(points), len(place)))
    lattices: dict = {}
    chord = np.cross(model.normal, axis)  # so that a rotation q about the axis moves the wall by q * arm
    level = (points - points[0]) @ axis
    for element in mesh.elements:
        if not isinstance(element, ShellElement):
            continue
        kind = type(element)
        if kind not in lattices:
            lattices[kind] = _triangles(element)
        N, triangles = lattices[kind]
        xyz = N @ element.coordinates
        height = (xyz - points[0]) @ axis
        nodes = [place[node] for node in element.node_ids]
        for k in range(np.searchsorted(level, height.min()), np.searchsorted(level, height.max(), side="right")):
            above = height[triangles] >= level[k]
            for triangle in triangles[(above.any(axis=1)) & ~above.all(axis=1)]:
                ends = []
                for a, b in ((0, 1), (1, 2), (2, 0)):
                    p, q = triangle[a], triangle[b]
                    if (height[p] >= level[k]) != (height[q] >= level[k]):
                        f = (level[k] - height[p]) / (height[q] - height[p])
                        ends.append((1.0 - f) * N[p] + f * N[q])
                first, last = np.array(ends)
                ends_xyz = np.array([first, last]) @ element.coordinates - points[k]
                arms = ends_xyz @ chord[k]
                length = np.linalg.norm(ends_xyz[1] - ends_xyz[0])
                walls[k] += length
                offset[k] += 0.5 * length * (ends_xyz @ model.normal[k]).sum()
                mean[k, nodes] += 0.5 * length * (first + last)
                width = abs(arms[1] - arms[0])
                for s in (0.5 - 0.5 / np.sqrt(3.0), 0.5 + 0.5 / np.sqrt(3.0)):
                    basis = np.array([1.0, (1.0 - s) * arms[0] + s * arms[1]])
                    fit[k] += 0.5 * width * np.outer(basis, basis)
                    load[k][:, nodes] += 0.5 * width * np.outer(basis, (1.0 - s) * first + s * last)
    for k in range(len(points)):
        extent = fit[k, 0, 0]
        spread = fit[k, 1, 1] * extent - fit[k, 0, 1] ** 2
        if extent <= 0.0 or spread <= 1e-12 * extent ** 4:
            raise ValueError(f"no shell crosses the section at midchord point {k}, {points[k]}, or none has any width along its chord")
        along_normal = np.linalg.solve(fit[k], load[k])
        for rows, values in ((heave, along_normal[0]), (pitch, along_normal[1])):
            rows[k, dofs] = np.outer(values, model.normal[k])
        # a rotation q moves a wall at height b above the chord line by -q b along the chord
        edge[k, dofs] = np.outer(mean[k] / walls[k], chord[k])
        edge[k] += offset[k] / walls[k] * pitch[k]
    return heave, pitch, edge


def element_added_mass_matrix(element: ShellElement, model: StripHeaveAddedMass) -> np.ndarray:
    """Consistent ``M_a`` on local-normal translation from the labelled strip-heave density.

    ``M_a = T.T @ (∫ rho_A n^T n dA) @ T`` with ``n`` the row that gives the translation
    along the wall's normal, taken at each integration point on a curved element.
    """
    areal = model.areal_density
    assert areal is not None  # __post_init__ fills it
    M = np.zeros((element.n_dof, element.n_dof))
    for xi, eta, w in element.stiffness_rule():
        normal = element._field_rows(xi, eta)[0][2]
        _, detJ, _ = element.jacobian(xi, eta)
        M += np.outer(normal, normal) * (areal * w * detJ)
    M = 0.5 * (M + M.T)
    T = element.transformation
    return T.T @ M @ T
