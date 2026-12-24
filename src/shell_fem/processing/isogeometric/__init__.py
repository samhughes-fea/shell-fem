"""Isogeometric shells, Kirchhoff-Love and Reissner-Mindlin: B-splines over an exact surface map."""

from shell_fem.processing.isogeometric.basis import BSplineBasis
from shell_fem.processing.isogeometric.blade import KernelBladeReissnerMindlinShell, KernelBladeShell
from shell_fem.processing.isogeometric.kirchhoff_love import KirchhoffLovePatch, KirchhoffLoveSolution
from shell_fem.processing.isogeometric.multipatch import (
    KirchhoffLoveShell,
    KirchhoffLoveShellSolution,
    ReissnerMindlinShell,
    ReissnerMindlinShellSolution,
    Seam,
)
from shell_fem.processing.isogeometric.reissner_mindlin import ReissnerMindlinPatch, ReissnerMindlinSolution
from shell_fem.processing.isogeometric.surface import KernelPatchSurface, ParametricSurface

__all__ = ["BSplineBasis", "KernelBladeReissnerMindlinShell", "KernelBladeShell", "KernelPatchSurface", "KirchhoffLovePatch", "KirchhoffLoveShell",
           "KirchhoffLoveShellSolution", "KirchhoffLoveSolution", "ParametricSurface", "ReissnerMindlinPatch",
           "ReissnerMindlinShell", "ReissnerMindlinShellSolution", "ReissnerMindlinSolution", "Seam"]
