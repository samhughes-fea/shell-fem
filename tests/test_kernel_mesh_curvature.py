"""The curved elements on the kernel's curved mesh carry the kernel's principal curvatures.

The kernel gives k1 <= k2 at each element of its shell mesh (``element_curvature``,
kernel decision 0017). ``quad8_curved`` takes its curvature from the positions of its
eight nodes alone, through the interpolated director. These tests check that the two
agree on the blade skin, for a singly curved skin (an untwisted prismatic blade, a
general cylinder) and a doubly curved one (the same section twisted along the span,
whose skin has negative Gaussian curvature), so the kernel's two curvature terms reach
the analysis.
"""

import numpy as np
import pytest

from _kernel_labels import by_label

import implicit_geometry_kernel.mesh as kernel_mesh
from laminate_constitutive_model import FSDTModel, Laminate
from shell_fem import BladeBuilder

pytestmark = pytest.mark.skipif(not hasattr(kernel_mesh, "quadratic_shell_mesh"),
                                reason="needs a kernel with quadratic_shell_mesh (kernel decision 0021)")


def _skin_curvatures(aluminium, twist):
    """Kernel (k1, k2) and element principal curvatures of every skin element, and the kernel kinds."""
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
    from implicit_geometry_kernel.mesh import element_curvature

    airfoil = Airfoil.naca4("0030")
    stations = [Station(0.0, 1.0, airfoil, pitch_axis=0.3, twist=twist),
                Station(1.0, 1.0, airfoil, pitch_axis=0.3, twist=0.0)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", 0.003, pitch_axis=0.3, spar_cap_thickness=0.003,
                        shear_web_thickness=0.003, web_positions=(0.18, 0.48), trailing_edge="pinch")
    mesh = kernel_mesh.quadratic_shell_mesh(kernel_mesh.shell_mesh(geo, h=0.1, method="partition"), geo)
    lam = Laminate.from_angles(aluminium, [0], 3e-3)
    blade = BladeBuilder.from_shell_mesh(mesh, geo).build(by_label(mesh, skin=lam, cap=lam, web=lam), FSDTModel())
    kernel = element_curvature(mesh, geo)
    k, e, kinds = [], [], []
    for i, eids in enumerate(blade.source_elements):
        if mesh.surface[i] != "skin" or mesh.element_type[i] != "quad8":
            continue
        k.append((kernel["k1"][i], kernel["k2"][i]))
        e.append(np.linalg.eigvalsh(blade.mesh.element(eids[0]).curvature()))
        kinds.append(kernel["kind"][i])
    k, e = np.array(k), np.array(e)
    if np.median(e[:, 1]) < 0.0:   # the element director points the other way from the kernel's patch normal
        e = np.sort(-e, axis=1)
    return k, e, set(kinds)


@pytest.fixture(scope="module")
def singly(aluminium):
    return _skin_curvatures(aluminium, twist=0.0)


@pytest.fixture(scope="module")
def doubly(aluminium):
    return _skin_curvatures(aluminium, twist=30.0)


def _relative_error(k, e):
    return np.abs(e - k).max(axis=1) / np.abs(k).max(axis=1)


def test_singly_curved_skin(singly):
    k, e, kinds = singly
    assert kinds == {"SINGLY"}
    # the chordwise curvature, from about 0.3 1/m on the flanks to 11 1/m at the nose
    assert np.abs(k[:, 1]).min() < 0.5 and np.abs(k[:, 1]).max() > 10.0
    error = _relative_error(k, e)
    assert np.median(error) < 0.03 and np.percentile(error, 90) < 0.08
    # no spanwise curvature: the element's minor curvature is small in absolute terms
    assert np.median(np.abs(e[:, 0])) < 0.02


def test_doubly_curved_skin(doubly):
    k, e, kinds = doubly
    assert kinds == {"DOUBLY"}
    error = _relative_error(k, e)
    assert np.median(error) < 0.03 and np.percentile(error, 90) < 0.08
    # the twist gives the skin a negative minor curvature that the element follows
    assert np.median(k[:, 0]) < -0.05
    assert np.corrcoef(k[:, 0], e[:, 0])[0, 1] > 0.95
    assert np.median(np.abs(e[:, 0] - k[:, 0])) < 0.2 * np.median(np.abs(k[:, 0]))
