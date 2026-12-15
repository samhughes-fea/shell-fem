"""Element-level cross-check of the shell elements against OpenSG's MITC shell elements.

OpenSG (Wenbin Yu's group, Purdue; https://github.com/wenbinyugroup/OpenSG) builds
the constitutive law of a beam, plate or solid from a structure genome meshed with
Reissner-Mindlin shell elements: MITC3+ triangles, MITC4+ quads, MITC9 quadratic quads
(8 and 9 nodes) and untied 6-node triangles. Its strain operator for one element maps
the nodal displacements and rotations to the wall strains

    [e11, e22, 2 e12, K11, K22, K12 + K21, 2 g13, 2 g23]

which, with the wall law [ABD, G], is the element stiffness of a flat shell finite
element. This module builds that stiffness from OpenSG's own operator functions and
sets it beside the stiffness of a shell-fem element on the same nodes with the same
wall law. Both use global displacements and global rotation vectors at each node,
u = u0 + z theta_y and v = v0 - z theta_x, so the two matrices are compared entry
for entry without any change of DOFs.

The comparison is local: one element, one wall law, nothing assembled. It checks the
strain-displacement operators, the tying and the integration, which a benchmark only
checks through the converged answer. Where the two elements use the same rule the
matrices agree to round-off; where they use different rules (shell-fem's Quad4 has
Wilson-Taylor incompatible membrane modes, OpenSG's Quad4 the MITC4+ membrane, for
example) the measured difference documents the gap. V10 records the table.

OpenSG's shell elements take one wall normal per element and no curvature terms, so
the check is for flat elements. Doubly curved shells, which shell-fem must also
model, are checked against benchmarks instead (V3).

Drilling: OpenSG ties the rotation about the normal to the in-plane rotation with
Lagrange multiplier rows, shell-fem with a penalty. Neither enters the wall strains of
a flat element, so the shell-fem element is built with ``drilling_factor=0`` and both
matrices have zero rows for the drilling rotation.

OpenSG is an optional dependency (``pip install "shell-fem[opensg]"``), and this module
calls its internal operator functions, which are not a public API: the extra pins the
version they were read from. Importing OpenSG turns on JAX's 64-bit mode.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, Optional, Sequence, Tuple

import numpy as np

#: OpenSG release whose internal operator functions this module calls.
OPENSG_VERSION = "2.4.0"

#: OpenSG's tying rule for each surface element, by node count.
OPENSG_RULES: Dict[int, str] = {3: "mitc3p", 4: "mitc4p", 6: "none", 8: "mitc9", 9: "mitc9"}

#: OpenSG's element names, by node count.
OPENSG_NAMES: Dict[int, str] = {3: "MITC3+", 4: "MITC4+", 6: "Tri6 (untied)", 8: "MITC9 (8 nodes)", 9: "MITC9"}


def _opensg():
    """OpenSG's operator functions, with JAX in 64-bit mode."""
    try:
        import jax
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise ImportError('The OpenSG cross-check needs OpenSG: pip install "shell-fem[opensg]"') from exc
    jax.config.update("jax_enable_x64", True)
    try:
        from opensg import sg_elements, sg_gamma
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise ImportError('The OpenSG cross-check needs OpenSG: pip install "shell-fem[opensg]"') from exc
    return jax.numpy, sg_elements, sg_gamma


#: shell-fem's transverse shear is [gamma_yz, gamma_xz] (laminate-constitutive-model's
#: order); OpenSG's is [2 g13, 2 g23].
_SHEAR_ORDER = [1, 0]


def wall_law(element) -> np.ndarray:
    """The 8 x 8 wall law [ABD, G] of a shell-fem element, in OpenSG's row order.

    Parameters
    ----------
    element : shell_fem.ShellElement
        An element with a classical (unenriched) section.

    Returns
    -------
    numpy.ndarray, shape (8, 8)
        [[A, B, 0], [B, D, 0], [0, 0, G]] against [e11, e22, 2e12, K11, K22, K12+K21, 2g13, 2g23];
        G is the section's shear block with its rows turned from [yz, xz] to [xz, yz].

    Raises
    ------
    ValueError
        The element's kinematics carries through-thickness enrichment.
    """
    section = element.section
    if section.C_ee.shape != (6, 6) or section.C_ss.shape != (2, 2):
        raise ValueError("The OpenSG cross-check needs a classical section (FSDT or CLPT), not an enriched one")
    C = np.zeros((8, 8))
    C[:6, :6] = section.C_ee
    C[6:, 6:] = section.C_ss[np.ix_(_SHEAR_ORDER, _SHEAR_ORDER)]
    return C


def opensg_element_stiffness(
    coordinates: np.ndarray,
    C: np.ndarray,
    material_axis: Sequence[float] = (1.0, 0.0, 0.0),
    normal: Optional[Sequence[float]] = None,
) -> np.ndarray:
    """Stiffness of OpenSG's shell element on the given nodes, in global DOFs.

    Parameters
    ----------
    coordinates : numpy.ndarray, shape (N, 3)
        Nodes in OpenSG's (and Gmsh's) order: corners counter-clockwise, then mid-sides,
        then the centre node of a 9-node quad. N is 3, 4, 6, 8 or 9.
    C : numpy.ndarray, shape (8, 8)
        Wall law [ABD, G] in the material frame (see ``wall_law``).
    material_axis : array_like, shape (3,)
        Direction projected on the element to give the material 1-axis, as shell-fem's
        ``material_axis`` and OpenSG's per-element orientation.
    normal : array_like, shape (3,), optional
        Wall normal; by default from the corner nodes, counter-clockwise.

    Returns
    -------
    numpy.ndarray
        Shape (6 N, 6 N), node by node [u, v, w, theta_x, theta_y, theta_z]; the MITC3+ bubble is condensed.
    """
    jnp, sg_elements, sg_gamma = _opensg()
    x = np.asarray(coordinates, dtype=float)
    nn = x.shape[0]
    if nn not in OPENSG_RULES:
        raise ValueError(f"OpenSG has no {nn}-node shell element; it has {sorted(OPENSG_RULES)}")
    entry = sg_elements.ELEMENTS[(2, nn)]
    xi, w = (np.asarray(a, dtype=float) for a in entry["shell_rule"])
    phi, dphi = sg_elements.shell_basis(nn, xi)
    if normal is None:
        n_vec = np.cross(x[1] - x[0], x[2] - x[0]) if nn in (3, 6) else np.cross(x[2] - x[0], x[3] - x[1])
    else:
        n_vec = np.asarray(normal, dtype=float)
    e3 = jnp.asarray(n_vec / np.linalg.norm(n_vec))
    perm = (0, 1, 2)
    xj, phij, dphij = jnp.asarray(x), jnp.asarray(phi), jnp.asarray(dphi)
    rule = entry["tying"]
    pts = sg_gamma._shell_points(xj, e3, phij, dphij, perm)
    turn = sg_gamma._shell_material_turn(pts, jnp.asarray(np.asarray(material_axis, dtype=float)), perm)
    B = sg_gamma._turn(turn, sg_gamma._shell_B(None, pts, xj, e3, phij, perm, rule))
    dA = pts[2] * jnp.asarray(w)
    bubble = sg_gamma._shell_bubble(rule, turn, pts, xj, e3, phij, perm)
    Cj = jnp.asarray(C)
    Bc = sg_gamma._condense(B, bubble, Cj, dA)
    K = np.asarray(jnp.einsum("qik,ij,qjl,q->kl", B, Cj, Bc, dA))
    return 0.5 * (K + K.T)


def _dofs(n_nodes: int, components: Tuple[int, ...]) -> list:
    return [6 * i + c for i in range(n_nodes) for c in components]


#: The DOF groups compared block by block, in-plane (u, v) and plate (w, theta_x, theta_y).
MEMBRANE_DOFS = (0, 1)
PLATE_DOFS = (2, 3, 4)


@dataclass(frozen=True)
class ElementComparison:
    """One shell-fem element against OpenSG's element on the same nodes and wall law.

    Attributes
    ----------
    shell_fem_element : str
        shell-fem element type.
    opensg_element : str
        OpenSG's element (its tying rule).
    difference : float
        ||K_sf - K_osg|| / ||K_osg||, Frobenius norm over the five non-drilling DOFs per node.
    membrane, plate, coupling : float
        The same norm of each block, divided by ||K_osg|| of that block (coupling: by
        the norm of the whole matrix, since it is zero for a symmetric laminate).
    zero_modes : tuple of int
        Zero-energy modes (shell-fem, OpenSG) with the drilling DOF left out; six for
        a sound flat element.
    patch_energies : dict
        Strain energy per area of each constant-strain state, shell-fem over OpenSG.
    """

    shell_fem_element: str
    opensg_element: str
    difference: float
    membrane: float
    plate: float
    coupling: float
    zero_modes: Tuple[int, int]
    patch_energies: Dict[str, float] = field(default_factory=dict)


#: The constant-strain states imposed on the nodes, as (u, v, w, theta_x, theta_y) of a
#: point (x, y); the curvature states are Kirchhoff's, theta_y = -w_x and theta_x = w_y.
PATCH_STATES = {
    "e11": lambda x, y: (x, 0.0, 0.0, 0.0, 0.0),
    "e22": lambda x, y: (0.0, y, 0.0, 0.0, 0.0),
    "2e12": lambda x, y: (y, 0.0, 0.0, 0.0, 0.0),
    "K11": lambda x, y: (0.0, 0.0, 0.5 * x * x, 0.0, -x),
    "K22": lambda x, y: (0.0, 0.0, 0.5 * y * y, y, 0.0),
    "K12": lambda x, y: (0.0, 0.0, x * y, x, -y),
    "2g13": lambda x, y: (0.0, 0.0, x, 0.0, 0.0),
    "2g23": lambda x, y: (0.0, 0.0, y, 0.0, 0.0),
}


def _zero_modes(K: np.ndarray, rtol: float = 1e-8) -> int:
    ev = np.linalg.eigvalsh(K)
    return int(np.sum(ev < rtol * ev.max()))


def compare_with_opensg(element, material_axis: Sequence[float] = (1.0, 0.0, 0.0)) -> ElementComparison:
    """Compare one flat shell-fem element with OpenSG's element on its nodes.

    Parameters
    ----------
    element : shell_fem.ShellElement
        Built with ``drilling_factor=0``, a classical section and its nodes in the
        global x-y plane (patch states are written in x, y).
    material_axis : array_like, shape (3,)
        The element's material axis (shell-fem's default is global x).

    Returns
    -------
    ElementComparison
    """
    if element.drilling_factor != 0.0:
        raise ValueError("Build the element with drilling_factor=0: OpenSG's drilling rows are constraints")
    X = np.asarray(element.coordinates, dtype=float)
    n = X.shape[0]
    C = wall_law(element)
    K_sf = element.stiffness_matrix()
    normal = getattr(element, "frame", None)
    K_osg = opensg_element_stiffness(X, C, material_axis=material_axis,
                                     normal=None if normal is None else normal[2])
    keep = _dofs(n, (0, 1, 2, 3, 4))
    m, p = _dofs(n, MEMBRANE_DOFS), _dofs(n, PLATE_DOFS)

    def rel(I, J, ref=None):
        ref = np.linalg.norm(K_osg[np.ix_(I, J)]) if ref is None else ref
        return float(np.linalg.norm(K_sf[np.ix_(I, J)] - K_osg[np.ix_(I, J)]) / ref)

    whole = np.linalg.norm(K_osg[np.ix_(keep, keep)])
    energies = {}
    for name, state in PATCH_STATES.items():
        u = np.zeros(6 * n)
        for i, (x, y, _) in enumerate(X):
            u[6 * i:6 * i + 5] = state(x, y)
        e_osg = u @ K_osg @ u
        energies[name] = float(u @ K_sf @ u / e_osg) if e_osg > 0 else float("nan")
    return ElementComparison(
        shell_fem_element=type(element).TOPOLOGY,
        opensg_element=OPENSG_NAMES[n],
        difference=rel(keep, keep),
        membrane=rel(m, m),
        plate=rel(p, p),
        coupling=rel(m, p, ref=whole),
        zero_modes=(_zero_modes(K_sf[np.ix_(keep, keep)]), _zero_modes(K_osg[np.ix_(keep, keep)])),
        patch_energies=energies,
    )
