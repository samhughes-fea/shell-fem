"""The blade meshers that duplicate the kernel's shell mesh warn (kernel decision 0005)."""

import warnings

import pytest

from implicit_geometry_kernel import Airfoil, ShearWeb, SkinRegion, Station

from shell_fem import BladeBuilder


def _stations():
    foil = Airfoil.naca4("0018")
    return [Station(0.0, 1.0, foil), Station(2.0, 0.8, foil)]


def test_station_mesher_warns():
    regions = [SkinRegion("le", 0.0, 0.3), SkinRegion("cap", 0.3, 0.6), SkinRegion("te", 0.6, 1.0)]
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        with pytest.raises(DeprecationWarning, match="from_shell_mesh"):
            BladeBuilder(_stations(), regions, [ShearWeb("web", 0.3)], n_span=2)


def test_from_geometry_warns():
    from implicit_geometry_kernel import BladeGeometry

    geo = BladeGeometry(_stations(), "2D-F-LC-0R", 0.003, pivot_fraction=0.3)
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        with pytest.raises(DeprecationWarning, match="goes in 0.3.0"):
            BladeBuilder.from_geometry(geo, n_span=2)
