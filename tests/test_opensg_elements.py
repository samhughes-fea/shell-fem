"""Element-level cross-check against OpenSG's MITC shell elements (V10).

Needs OpenSG (``pip install "shell-fem[opensg]"``), so it is marked ``external`` and
skipped without it. Each check builds OpenSG's element stiffness from its own operator
functions on the nodes of a shell-fem element, with that element's wall law.
"""

import warnings

import numpy as np
import pytest

from laminate_constitutive_model import FSDTModel, Laminate
from shell_fem.pre_processing.element_library.shell import DEFAULT_ELEMENTS
from shell_fem.verification.opensg_elements import wall_law

QUAD = np.array([[0.0, 0.0, 0.0], [1.2, 0.1, 0.0], [0.9, 1.1, 0.0], [-0.1, 0.8, 0.0]])
TRI = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.2, 0.9, 0.0]])
UNSYMMETRIC = [0, 45, -45, 90, 0, 30]


def _mid_sides(corners):
    n = len(corners)
    return np.vstack([corners] + [(corners[i] + corners[(i + 1) % n]) / 2 for i in range(n)])


def _element(name, X, laminate, **options):
    cls = DEFAULT_ELEMENTS.resolve(len(X), name)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return cls(1, list(range(len(X))), X, laminate, FSDTModel(), drilling_factor=0.0, **options)


@pytest.fixture(scope="module")
def unsymmetric(cfrp):
    return Laminate.from_angles(cfrp, UNSYMMETRIC, 0.002)


def test_wall_law_orders_transverse_shear_as_opensg(cfrp):
    """OpenSG's shear rows are [2g13, 2g23]; shell-fem's section is [yz, xz]."""
    el = _element("quad4", QUAD, Laminate.from_angles(cfrp, [0], 0.002))
    C = wall_law(el)
    assert C[6, 6] == pytest.approx(el.section.C_ss[1, 1])
    assert C[7, 7] == pytest.approx(el.section.C_ss[0, 0])
    assert C[6, 6] > C[7, 7]  # along the fibre (G13) is stiffer than across it (G23)


@pytest.mark.external
class TestAgainstOpenSG:
    @pytest.fixture(autouse=True)
    def _opensg(self):
        pytest.importorskip("opensg")

    def _matrices(self, element, **kwargs):
        from shell_fem.verification.opensg_elements import opensg_element_stiffness

        K_osg = opensg_element_stiffness(element.coordinates, wall_law(element), normal=element.frame[2], **kwargs)
        return element.stiffness_matrix(), K_osg

    def test_quad4_standard_membrane_is_mitc4_plus_on_a_flat_element(self, unsymmetric):
        """Bilinear membrane, MITC4 shear and bending equal OpenSG's MITC4+ to round-off."""
        el = _element("quad4", QUAD, unsymmetric, membrane="standard")
        K_sf, K_osg = self._matrices(el)
        assert np.linalg.norm(K_sf - K_osg) <= 1e-12 * np.linalg.norm(K_osg)

    def test_quad4_mitc4p_is_opensg_mitc4_plus_on_a_flat_element(self, unsymmetric):
        el = _element("quad4_mitc4p", QUAD, unsymmetric)
        K_sf, K_osg = self._matrices(el)
        assert np.linalg.norm(K_sf - K_osg) <= 1e-12 * np.linalg.norm(K_osg)

    def test_tri3_mitc3p_is_opensg_mitc3_plus_on_a_flat_element(self, unsymmetric):
        """Bubble, tying points A to F and the 7-point rule all as OpenSG's, after condensation."""
        el = _element("tri3_mitc3p", TRI, unsymmetric)
        K_sf, K_osg = self._matrices(el)
        assert np.linalg.norm(K_sf - K_osg) <= 1e-12 * np.linalg.norm(K_osg)

    @pytest.mark.parametrize("name, n", [("quad8_mitc9", 8), ("quad9_mitc9", 9), ("tri6", 6)])
    def test_mitc9_and_untied_tri6_are_opensg_on_a_flat_element(self, unsymmetric, name, n):
        corners = TRI if n == 6 else QUAD
        X = _mid_sides(corners)
        if n == 9:
            X = np.vstack([X, QUAD.mean(axis=0)])
        options = {"tying": "none"} if name == "tri6" else {}
        K_sf, K_osg = self._matrices(_element(name, X, unsymmetric, **options))
        assert np.linalg.norm(K_sf - K_osg) <= 1e-12 * np.linalg.norm(K_osg)

    def test_quad4_matches_in_any_orientation_and_material_axis(self, unsymmetric):
        a, b = 0.7, 0.4
        R = np.array([[1, 0, 0], [0, np.cos(a), -np.sin(a)], [0, np.sin(a), np.cos(a)]]) @ np.array(
            [[np.cos(b), -np.sin(b), 0], [np.sin(b), np.cos(b), 0], [0, 0, 1]]
        )
        axis = np.array([1.0, 0.5, 0.2])
        el = _element("quad4", QUAD @ R.T + [0.3, -1.0, 2.0], unsymmetric, membrane="standard", material_axis=axis)
        K_sf, K_osg = self._matrices(el, material_axis=axis)
        assert np.linalg.norm(K_sf - K_osg) <= 1e-12 * np.linalg.norm(K_osg)

    def test_quad4_default_differs_only_in_its_incompatible_membrane(self, cfrp):
        from shell_fem.verification.opensg_elements import compare_with_opensg

        lam = Laminate.from_angles(cfrp, [0, 45, -45, 90, 90, -45, 45, 0], 0.00125)
        r = compare_with_opensg(_element("quad4", QUAD, lam))
        assert r.plate < 1e-12
        assert 0.05 < r.membrane < 0.2  # QM6 modes against the MITC4+ membrane
        assert r.zero_modes == (6, 6)
        assert all(v == pytest.approx(1.0, rel=1e-10) for v in r.patch_energies.values())

    @pytest.mark.parametrize("name,X", [("tri3", TRI), ("tri6", _mid_sides(TRI))])
    def test_triangle_membranes_match(self, unsymmetric, name, X):
        """Tri3 (CST) and Tri6 membranes equal OpenSG's; the plate parts differ by design (V10)."""
        from shell_fem.verification.opensg_elements import compare_with_opensg

        r = compare_with_opensg(_element(name, X, unsymmetric))
        assert r.membrane < 1e-12
        assert r.plate > 0.05  # MITC3 against MITC3+, MITC6-type tying against untied

    def test_quad8_against_mitc9_is_within_a_few_percent(self, unsymmetric):
        """Selective reduced integration against MITC9 tying: same patch states, different matrices."""
        from shell_fem.verification.opensg_elements import compare_with_opensg

        r = compare_with_opensg(_element("quad8", _mid_sides(QUAD), unsymmetric))
        assert r.zero_modes == (6, 6)
        assert r.membrane < 0.05 and r.plate < 0.1
        for state in ("e11", "e22", "2e12", "2g13", "2g23"):
            assert r.patch_energies[state] == pytest.approx(1.0, rel=1e-10)

    def test_mitc3_plus_twisting_eigenvalue_scales_with_d_squared(self, cfrp):
        """OpenSG's MITC3+ keeps Lee, Lee and Bathe's d = 1e-4: the in-plane twisting mode of a
        single element is O(d^2) above zero (it vanishes at d = 0), not a seventh rigid mode."""
        from shell_fem.verification.opensg_elements import _opensg, opensg_element_stiffness

        _, _, sg_gamma = _opensg()
        el = _element("tri3", TRI, Laminate.from_angles(cfrp, [0], 0.01))
        keep = [6 * i + j for i in range(3) for j in range(5)]
        saved = sg_gamma._M3P_TIE
        values = []
        try:
            for d in (1e-4, 1e-3):
                sg_gamma._M3P_TIE = saved[:3] + (
                    (1 / 3 + d, 1 / 3 - 2 * d), (1 / 3 - 2 * d, 1 / 3 + d), (1 / 3 + d, 1 / 3 + d))
                ev = np.linalg.eigvalsh(opensg_element_stiffness(TRI, wall_law(el))[np.ix_(keep, keep)])
                assert np.all(ev[:6] < 1e-12 * ev.max())
                values.append(ev[6])
        finally:
            sg_gamma._M3P_TIE = saved
        assert values[1] / values[0] == pytest.approx(100.0, rel=0.02)
