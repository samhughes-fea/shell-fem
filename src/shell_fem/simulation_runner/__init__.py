"""Simulation runners: each sequences the processing stages of one analysis and owns its results.

static/              LinearStaticRunner, StructuralGlobalSolver, solve_kernel_pcomp
buckling/            linear_buckling and LinearBucklingRunner
blade/               BladeStaticRunner (load cases on a clamped blade, root loads, deflection)
convergence/         MeshConvergenceStudy and blade_convergence_study (a mesh ladder and its GCI)
nonlinear/           GeometricNonlinearRunner (Newton, load or displacement control)
vibration/           vibration_modes (the blade; a rotor is not assembled)
backends/            native, CalculiX and Nastran solver kernels
"""

from typing import TYPE_CHECKING

from shell_fem.simulation_runner.blade import BladeStaticRunner
from shell_fem.simulation_runner.buckling import (
    BucklingResult,
    LinearBucklingResults,
    LinearBucklingRunner,
    linear_buckling,
)
from shell_fem.simulation_runner.nonlinear import (
    ArcLengthResults,
    ArcLengthRunner,
    CriticalPoint,
    GeometricNonlinearRunner,
    NonlinearStaticResults,
)
from shell_fem.simulation_runner.static import (
    LinearStaticResults,
    LinearStaticRunner,
    PcompCaseResult,
    StaticDiagnostics,
    StructuralGlobalSolver,
    solve_kernel_pcomp,
)
from shell_fem.simulation_runner.vibration import (
    CampbellDiagram,
    RotatingModes,
    VibrationModes,
    campbell_diagram,
    rotating_modes,
    vibration_modes,
)

if TYPE_CHECKING:
    from shell_fem.simulation_runner.backends import (
        AnalysisModel,
        CalculiXDeckWriter,
        CalculiXKernelAdapter,
        CalculiXResultReader,
        FEAKernel,
        KernelRegistry,
        KernelResult,
        KernelStatus,
        NastranDeckWriter,
        NastranF06Reader,
        NastranFieldFormatter,
        NastranKernelAdapter,
        NativePythonKernelAdapter,
        ProcessRunner,
        UnsupportedFeatureError,
        create_kernel,
    )

# The solver backends load on first use: importing shell_fem never imports the
# external-program adapters (the shared standard's external-codes page).
_BACKENDS = frozenset({
    "AnalysisModel",
    "CalculiXDeckWriter",
    "CalculiXKernelAdapter",
    "CalculiXResultReader",
    "FEAKernel",
    "KernelRegistry",
    "KernelResult",
    "KernelStatus",
    "NastranDeckWriter",
    "NastranF06Reader",
    "NastranFieldFormatter",
    "NastranKernelAdapter",
    "NativePythonKernelAdapter",
    "ProcessRunner",
    "UnsupportedFeatureError",
    "create_kernel",
})


def __getattr__(name: str):
    """Load a backend name from ``backends`` on first use."""
    if name in _BACKENDS:
        from shell_fem.simulation_runner import backends

        value = getattr(backends, name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


__all__ = [
    "AnalysisModel",
    "ArcLengthResults",
    "ArcLengthRunner",
    "BladeStaticRunner",
    "BucklingResult",
    "CalculiXDeckWriter",
    "CalculiXKernelAdapter",
    "CalculiXResultReader",
    "CampbellDiagram",
    "CriticalPoint",
    "FEAKernel",
    "GeometricNonlinearRunner",
    "KernelRegistry",
    "KernelResult",
    "KernelStatus",
    "LinearBucklingResults",
    "LinearBucklingRunner",
    "LinearStaticResults",
    "LinearStaticRunner",
    "NastranDeckWriter",
    "NastranF06Reader",
    "NastranFieldFormatter",
    "NastranKernelAdapter",
    "NativePythonKernelAdapter",
    "NonlinearStaticResults",
    "PcompCaseResult",
    "ProcessRunner",
    "RotatingModes",
    "StaticDiagnostics",
    "StructuralGlobalSolver",
    "UnsupportedFeatureError",
    "VibrationModes",
    "campbell_diagram",
    "create_kernel",
    "linear_buckling",
    "rotating_modes",
    "solve_kernel_pcomp",
    "vibration_modes",
]
