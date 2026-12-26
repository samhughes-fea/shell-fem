"""``structured_mesh``: a closed mesh on a surface given as ``point(s, t)``."""

import numpy as np
import pytest

from laminate_constitutive_model import FSDTModel
from shell_fem import structured_mesh
from shell_fem.verification.shell_benchmarks import isotropic_laminate


def test_a_closed_tube_has_no_seam_and_named_ends():
    radius, length = 0.5, 2.0

    def point(s, t):
        return np.array([radius * np.cos(2 * np.pi * s), radius * np.sin(2 * np.pi * s), length * t])

    named = structured_mesh(8, 3, point, isotropic_laminate(70e9, 0.3, 0.01), FSDTModel(), "quad4",
                            ("", "", "root", "tip"), periodic_u=True)
    assert named.mesh.n_elements == 24
    assert named.mesh.n_nodes == 8 * 4
    assert len(named.nodes("root")) == len(named.nodes("tip")) == 8
    with pytest.raises(ValueError, match="at least 3"):
        structured_mesh(2, 3, point, isotropic_laminate(70e9, 0.3, 0.01), FSDTModel(), "quad4",
                        ("", "", "root", "tip"), periodic_u=True)


def test_the_private_name_still_works_with_a_warning():
    from shell_fem.pre_processing.mesh_library import builders

    with pytest.warns(DeprecationWarning, match="shell_fem.structured_mesh"):
        assert builders._structured is structured_mesh
