"""Added mass in water as a labelled strip-heave model on shells.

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

The default is off: ``vibration_modes`` with no ``added_mass`` leaves the
structural mass unchanged, and no coefficient is filled in.

Public API
----------
STRIP_HEAVE_FORMULA, STRIP_HEAVE_SOURCE, StripHeaveAddedMass,
strip_heave_added_mass_per_length, strip_heave_areal_density,
element_added_mass_matrix.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import Optional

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
