"""shell_fem - layered shell and solid finite elements for composite structures.

Public API overview
-------------------
Elements        ShellElement: Quad4ShellElement (alias CompositePlateElement), Tri3ShellElement,
                Quad8ShellElement, CurvedQuad8ShellElement, CurvedQuad4ShellElement (MITC4),
                MITC4PlusShellElement (MITC4+), MITC3PlusShellElement (MITC3+),
                MITC9ShellElement and MITC9Quad8ShellElement (MITC9),
                Tri6ShellElement; DKTShellElement, DKQShellElement; ElementRegistry;
                isogeometric Kirchhoff-Love patch KirchhoffLovePatch and Reissner-Mindlin
                patch ReissnerMindlinPatch over ParametricSurface or KernelPatchSurface, joined patches KirchhoffLoveShell, KernelBladeShell;
                layered solids LayeredHex8Element, LayeredHex20Element (solid_block,
                couple_shell_to_solid)
Lay-up          Layup, PlyDefinition, PlyDrop, ReferenceDirection, AngleField, TabulatedDrape
Orientation     FixedDirection, CylindricalDirection, FieldDirection
Solution        FEAMesh, BoundaryConditions, LoadCase, LoadCombination; LinearStaticRunner
                (stages AssembleGlobalSystem, ConstrainGlobalSystem, ReduceConstrainedSystem,
                SolveReducedSystem, ReconstructGlobalField, ComputePrimaryResults);
                StructuralGlobalSolver (the earlier interface to the same stages)
Meshing         BladeBuilder.from_shell_mesh (shell models on the geometry kernel's
                shell mesh; PcompAssignment and solve_kernel_pcomp; needs the
                geometry kernel, the ``blade`` extra), RectangularPlateBuilder,
                CylindricalPanelBuilder, GmshPlateBuilder, GmshMeshImporter (optional gmsh)
Connections     add_reference_node, rigid_link (RBE2), distributing_link (RBE3)
Beam properties beam_section_properties: beam stiffness extracted from a shell model
                (Timoshenko 6 x 6 with all couplings, classical 4 x 4, optional
                Timoshenko-Vlasov 7 x 7 with EΓ; shear/tension centres),
                transform_beam_stiffness
Results         ResultsExtractor (Gauss point, element, node, ply, solid and global levels);
                deflection_profile (section translation, rotation and twist along one axis);
                outer_ply_stress_strain (CLPT stress and strain on the outer ply faces);
                ply_stack_stress_strain (exact or equilibrium recovery through every ply);
                LinearBucklingRunner (linear buckling under one reference load, dense or
                Lanczos eigen-solve, positive factors or both signs, BucklingMode shapes);
                linear_buckling (a call over that runner: positive factors, modes and
                per-element mode energy);
                GeometricNonlinearRunner (Newton with load or displacement control) and
                ArcLengthRunner (Crisfield arc length through limit points and snap-back);
                vibration_modes (natural frequencies and mass-normalised blade modes;
                optional labelled strip-heave added mass and static prestress);
                rotating_modes and campbell_diagram (a spinning structure: centrifugal
                prestress, spin softening, Coriolis, whirl);
                write_vtu, write_pvd, VTKExporter (ParaView output, per-ply cells)
Post-processing ExactStressRecoverer, EquilibriumStressRecoverer (sigma_z and interlaminar
                shear from 3D equilibrium)
Backends        NativePythonKernelAdapter, CalculiXKernelAdapter, NastranKernelAdapter
                (loaded on first use: the solver core never imports them)
Verification    StressDistributionVerifier, ModelChecker (pre-solve checks)

The ply and laminate behaviour (materials, Ply, Laminate, ABD, the kinematic
theories CLPTModel / FSDTModel / RefinedZigZagModel / LayerwiseModel, hygrothermal
states, failure criteria, PaganoPlate) is ``laminate_constitutive_model``: import its
names from there. Those this package used to pass on still work here with a
``DeprecationWarning`` until 0.4.0. ``apply_operating_temperature`` is shell-fem's own,
because it works on a mesh and a load case.
Package layout: ``pre_processing`` prepares the model (mesh, elements, properties,
loads), ``processing`` computes (one class per solve stage, one folder per analysis
type), ``simulation_runner`` sequences the stages and owns the results, and
``post_processing`` exports them. The 0.1 module paths (``shell_fem.laminate_*``,
``shell_fem.kernels``) were removed in 0.3.0.

Section theory (thin-wall sections, torsion, GBT) lives in
``anisotropic_section_model``; this package never imports it.
"""

from shell_fem.pre_processing.property_library.temperature import apply_operating_temperature  # shell-fem's own (needs the mesh and load case)
from shell_fem.verification.benchmark_stress import DistributionErrorStatistics, StressDistributionVerifier, ThicknessProfile
from shell_fem.processing.static.results.equilibrium import EquilibriumStressRecoverer, InterfaceCheck
from shell_fem.pre_processing.model_check import ModelChecker, ModelIssue, ModelReport
from shell_fem.pre_processing.element_library.shell import (
    DEFAULT_ELEMENTS,
    CompositePlateElement,
    ElementRegistry,
    Quad4ShellElement,
    Quad8ShellElement,
    ShellElement,
    Tri3ShellElement,
    shape_functions,
)
from shell_fem.pre_processing.mesh_library.builders import CylindricalPanelBuilder, NamedMesh, RectangularPlateBuilder
from shell_fem.pre_processing.property_library.orientation import CylindricalDirection, FieldDirection, FixedDirection
from shell_fem.pre_processing.mesh_library.gmsh import (
    CircularHole,
    GmshMesh,
    GmshMeshImporter,
    GmshPlateBuilder,
    GmshSession,
    GmshUnavailableError,
    UnsupportedMeshError,
)
from shell_fem.pre_processing.containers.mesh import DOF, EnrichedDOF, FEAMesh
from shell_fem.pre_processing.containers.boundary_conditions import BoundaryConditions, LinearConstraint
from shell_fem.pre_processing.load_library.load_case import (BodyLoad, CentrifugalLoad, LineLoad, LoadCase, LoadCombination,
                                                             SurfaceTraction)
from shell_fem.processing.static.operations import (
    AssembleGlobalSystem,
    AssembleLoadVector,
    ConstrainedSystem,
    ConstrainGlobalSystem,
    ConstraintEliminator,
    DenseLinearSolver,
    FactorisedSystem,
    GlobalAssembler,
    GlobalSystem,
    LinearSystemSolver,
    ReconstructGlobalField,
    ReduceConstrainedSystem,
    ReducedSystem,
    SingularStiffnessError,
    SolveReducedSystem,
    SparseLinearSolver,
)
from shell_fem.processing.static.results.compute_primary import ComputePrimaryResults, combine_solutions
from shell_fem.simulation_runner.static.linear_static_simulation import (
    LinearStaticResults,
    LinearStaticRunner,
    StaticDiagnostics,
    StructuralGlobalSolver,
)
from shell_fem.processing.static.results.containers import (
    ElementField,
    FormulationField,
    GaussPointField,
    GlobalTotals,
    NodalField,
    PlyPointField,
    SolidPointField,
    SolutionResult,
)
from shell_fem.processing.static.results.results_extractor import (
    RESULTS_CSV_SCHEMA,
    ResultsExtractor,
    extrapolation_matrix,
    ply_stack_stress_strain,
)
from shell_fem.processing.static.results.stress_recovery import ExactStressRecoverer, PointStressState, StressRecoverer
from shell_fem.processing.static.results.deflection import DeflectionProfile, deflection_profile
from shell_fem.processing.static.results.outer_ply import OuterPlyField, outer_ply_stress_strain
from shell_fem.pre_processing.element_library.curved_shell import (CurvedQuad4ShellElement, CurvedQuad8ShellElement,
                                                                  CurvedShellElement, MITC3PlusShellElement,
                                                                  MITC4PlusShellElement, MITC9Quad8ShellElement,
                                                                  MITC9ShellElement,
                                                                  Tri6ShellElement)
from shell_fem.pre_processing.element_library.kirchhoff_shell import DKQShellElement, DKTShellElement
from shell_fem.processing.isogeometric import (KernelBladeReissnerMindlinShell, KernelBladeShell,
                                               KernelPatchSurface, KirchhoffLovePatch, KirchhoffLoveShell,
                                               KirchhoffLoveSolution, ParametricSurface, ReissnerMindlinPatch,
                                               ReissnerMindlinShell, ReissnerMindlinShellSolution,
                                               ReissnerMindlinSolution)
from shell_fem.pre_processing.property_library.layup import AngleField, Layup, PlyDefinition, PlyDrop, ReferenceDirection, TabulatedDrape
from shell_fem.pre_processing.element_library.solid import (
    DEFAULT_SOLIDS,
    LayeredHex8Element,
    LayeredHex20Element,
    LayeredSolidElement,
    SolidPoint,
    SolidRegistry,
    couple_shell_to_solid,
    merge_coincident_nodes,
    solid_block,
)
from shell_fem.post_processing.vtk import VTKExporter, write_pvd, write_vtu
from shell_fem.pre_processing.mesh_library.blade import BladeBuilder, BladeMesh
from shell_fem.pre_processing.mesh_library.blade_section import BladeSection, SectionSegment
from shell_fem.post_processing.beam_section_properties import (
    BeamSectionProperties,
    beam_section_properties,
    transform_beam_stiffness,
)
from shell_fem.pre_processing.mesh_library.blade_kernel_mesh import PcompAssignment
from shell_fem.simulation_runner.static.kernel_pcomp import PcompCaseResult, solve_kernel_pcomp
from shell_fem.processing.buckling.eigen import SolveBucklingEigenproblem
from shell_fem.processing.buckling.results import BucklingMode, ComputeBucklingModes
from shell_fem.simulation_runner.buckling.buckling_simulation import BucklingResult, linear_buckling
from shell_fem.simulation_runner.buckling.linear_buckling_simulation import LinearBucklingResults, LinearBucklingRunner
from shell_fem.processing.nonlinear import (
    ArcLengthEquilibrium,
    AssembleFollowerPressure,
    AssembleTangentSystem,
    GeometricNonlinearityNotImplemented,
    GeometricNonlinearityScope,
    Imperfection,
    ModalImperfection,
    NewtonEquilibrium,
    NonlinearConvergenceError,
    geometric_nonlinearity_scope,
)
from shell_fem.simulation_runner.nonlinear import (
    ArcLengthResults,
    ArcLengthRunner,
    CriticalPoint,
    GeometricNonlinearRunner,
    NonlinearStaticResults,
)
from shell_fem.pre_processing.element_library.added_mass import (
    STRIP_HEAVE_FORMULA,
    STRIP_HEAVE_SOURCE,
    StripHeaveAddedMass,
    element_added_mass_matrix,
    strip_heave_added_mass_per_length,
    strip_heave_areal_density,
)
from shell_fem.processing.vibration.added_mass import AssembleAddedMassMatrix
from shell_fem.simulation_runner.vibration.rotating_simulation import (CampbellDiagram, RotatingModes, campbell_diagram,
                                                                       rotating_modes)
from shell_fem.simulation_runner.vibration.vibration_simulation import VibrationModes, vibration_modes
from shell_fem.pre_processing.element_library.connectors import add_reference_node, distributing_link, rigid_link

__version__ = "0.2.0"

import importlib as _importlib
import warnings as _warnings
from typing import TYPE_CHECKING as _TYPE_CHECKING

# The solver backends (native, CalculiX, Nastran) are re-exported here but loaded only
# when one is first used, so importing shell_fem never imports the external-program
# adapters (the shared standard's external-codes page).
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
if _TYPE_CHECKING:  # the same names, for type checkers and code scanning
    from .simulation_runner.backends import (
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


# laminate_constitutive_model's names, which this package used to pass on. They work
# here, with a warning, until 0.4.0 (docs/conventions/DEPRECATED.md).
__deprecated__ = [
    "AnisotropicProperties3D", "CLPTModel", "DampingProperties", "DelaminationOnsetCriterion",
    "DuplicateMaterialError", "EXPOSURE_CRITERIA", "ElasticMaterial3D", "ElasticProperties3D",
    "EngineeringConstants", "FIXED_SURFACES", "FSDTModel", "FailureCriterion", "FailureMode",
    "FailureResult", "FirstPlyFailure", "GRADIENT_CRITERIA", "GeneralizedSection", "HashinCriterion",
    "HygrothermalEngine", "HygrothermalProperties", "HygrothermalState", "KinematicModel", "Laminate",
    "LayerwiseModel", "LayerwiseThicknessMatrices", "MaterialCard", "MaterialLibrary",
    "MaterialNotFoundError", "MaterialRepository", "MaterialStrength", "MaximumStressCriterion",
    "NavierPlate", "PaganoPlate", "PaganoProfile", "Ply", "PlyProfile", "PlyStressStrain", "PuckCriterion",
    "PuckParameters", "RefinedZigZagModel", "SectionModel", "SectionStiffness", "StrengthProperties3D",
    "TemperatureDependentMaterial", "TheoryKinematics", "ThroughThicknessBasis", "ThroughThicknessProfile",
    "ThroughThicknessRecovery", "ThroughThicknessState", "TsaiHillCriterion", "TsaiWuCriterion",
    "abd_derivatives", "available_criteria", "available_section_models", "bending_constants",
    "bond_matrix_3d", "create_criterion", "create_default_library", "create_section_model",
    "equilibrium_shear_correction", "first_ply_failure", "free_resultant_derivatives", "hashin_exposure",
    "hashin_exposure_gradient", "integrate_abd", "interface_derivatives", "is_monoclinic_z",
    "is_orthotropic", "laminate_at_temperature", "laminate_compliance", "max_stress_exposure",
    "max_stress_exposure_gradient", "membrane_constants", "ply_axes_3d", "ply_exposure_gradients",
    "ply_exposures", "ply_stress_strain", "puck_exposure", "puck_exposure_gradient",
    "q_bar_from_invariants", "register_criterion", "register_section_model", "reuter_matrix",
    "rotate_stiffness_3d", "rotate_stiffness_3d_derivative", "rotate_stiffness_to_axes",
    "rotate_strain_3d_derivative", "shear_transformation", "solve_strains", "stiffness_invariants",
    "strain_rotation_3d", "strain_rotation_3d_derivative", "strain_transformation", "stress_rotation_3d",
    "stress_rotation_3d_derivative", "stress_transformation", "transform_reduced_stiffness",
    "transform_reduced_stiffness_derivative", "transform_shear_stiffness_derivative",
    "transverse_shear_derivatives", "tsai_wu_exposure", "tsai_wu_exposure_gradient",
]


def __getattr__(name: str):
    """Load a backend name from ``shell_fem.simulation_runner.backends`` on first use, and
    the deprecated re-exports (removed in 0.4.0): laminate_constitutive_model's names, and
    the geometry kernel's ``Airfoil`` and ``Station``."""
    if name in _BACKENDS:
        from shell_fem.simulation_runner import backends as _backends

        value = getattr(_backends, name)
        globals()[name] = value
        return value
    if name in __deprecated__:
        _warnings.warn(
            f"shell_fem.{name} is laminate_constitutive_model's and leaves shell_fem in 0.4.0; "
            f"use `from laminate_constitutive_model import {name}`",
            DeprecationWarning,
            stacklevel=2,
        )
        return getattr(_importlib.import_module("laminate_constitutive_model"), name)
    if name in ("Airfoil", "Station"):
        from shell_fem.pre_processing.mesh_library import blade as _blade

        return getattr(_blade, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


__all__ = [
    "AnalysisModel", "AngleField", "ArcLengthEquilibrium", "ArcLengthResults", "ArcLengthRunner",
    "AssembleAddedMassMatrix", "AssembleFollowerPressure", "AssembleGlobalSystem", "AssembleLoadVector",
    "AssembleTangentSystem", "BeamSectionProperties", "BladeBuilder", "BladeMesh", "BladeSection",
    "BodyLoad", "BoundaryConditions", "BucklingMode", "BucklingResult", "CalculiXDeckWriter",
    "CalculiXKernelAdapter", "CalculiXResultReader", "CampbellDiagram", "CentrifugalLoad", "CircularHole",
    "CompositePlateElement", "ComputeBucklingModes", "ComputePrimaryResults", "ConstrainGlobalSystem",
    "ConstrainedSystem", "ConstraintEliminator", "CriticalPoint", "CurvedQuad4ShellElement",
    "CurvedQuad8ShellElement", "CurvedShellElement", "CylindricalDirection", "CylindricalPanelBuilder",
    "DEFAULT_ELEMENTS", "DEFAULT_SOLIDS", "DKQShellElement", "DKTShellElement", "DOF", "DeflectionProfile",
    "DenseLinearSolver", "DistributionErrorStatistics", "ElementField", "ElementRegistry", "EnrichedDOF",
    "EquilibriumStressRecoverer", "ExactStressRecoverer", "FEAKernel", "FEAMesh", "FactorisedSystem",
    "FieldDirection", "FixedDirection", "FormulationField", "GaussPointField", "GeometricNonlinearRunner",
    "GeometricNonlinearityNotImplemented", "GeometricNonlinearityScope", "GlobalAssembler", "GlobalSystem",
    "GlobalTotals", "GmshMesh", "GmshMeshImporter", "GmshPlateBuilder", "GmshSession",
    "GmshUnavailableError", "Imperfection", "InterfaceCheck", "KernelBladeReissnerMindlinShell",
    "KernelBladeShell", "KernelPatchSurface", "KernelRegistry", "KernelResult", "KernelStatus",
    "KirchhoffLovePatch", "KirchhoffLoveShell", "KirchhoffLoveSolution", "LayeredHex20Element",
    "LayeredHex8Element", "LayeredSolidElement", "Layup", "LineLoad", "LinearBucklingResults",
    "LinearBucklingRunner", "LinearConstraint", "LinearStaticResults", "LinearStaticRunner",
    "LinearSystemSolver", "LoadCase", "LoadCombination", "MITC3PlusShellElement", "MITC4PlusShellElement",
    "MITC9Quad8ShellElement", "MITC9ShellElement", "ModalImperfection", "ModelChecker", "ModelIssue",
    "ModelReport", "NamedMesh", "NastranDeckWriter", "NastranF06Reader", "NastranFieldFormatter",
    "NastranKernelAdapter", "NativePythonKernelAdapter", "NewtonEquilibrium", "NodalField",
    "NonlinearConvergenceError", "NonlinearStaticResults", "OuterPlyField", "ParametricSurface",
    "PcompAssignment", "PcompCaseResult", "PlyDefinition", "PlyDrop", "PlyPointField", "PointStressState",
    "ProcessRunner", "Quad4ShellElement", "Quad8ShellElement", "RESULTS_CSV_SCHEMA",
    "ReconstructGlobalField", "RectangularPlateBuilder", "ReduceConstrainedSystem", "ReducedSystem",
    "ReferenceDirection", "ReissnerMindlinPatch", "ReissnerMindlinShell", "ReissnerMindlinShellSolution",
    "ReissnerMindlinSolution", "ResultsExtractor", "RotatingModes", "STRIP_HEAVE_FORMULA",
    "STRIP_HEAVE_SOURCE", "SectionSegment", "ShellElement", "SingularStiffnessError", "SolidPoint",
    "SolidPointField", "SolidRegistry", "SolutionResult", "SolveBucklingEigenproblem", "SolveReducedSystem",
    "SparseLinearSolver", "StaticDiagnostics", "StressDistributionVerifier", "StressRecoverer",
    "StripHeaveAddedMass", "StructuralGlobalSolver", "SurfaceTraction", "TabulatedDrape",
    "ThicknessProfile", "Tri3ShellElement", "Tri6ShellElement", "UnsupportedFeatureError",
    "UnsupportedMeshError", "VTKExporter", "VibrationModes", "add_reference_node",
    "apply_operating_temperature", "beam_section_properties", "campbell_diagram", "combine_solutions",
    "couple_shell_to_solid", "create_kernel", "deflection_profile", "distributing_link",
    "element_added_mass_matrix", "extrapolation_matrix", "geometric_nonlinearity_scope", "linear_buckling",
    "merge_coincident_nodes", "outer_ply_stress_strain", "ply_stack_stress_strain", "rigid_link",
    "rotating_modes", "shape_functions", "solid_block", "solve_kernel_pcomp",
    "strip_heave_added_mass_per_length", "strip_heave_areal_density", "transform_beam_stiffness",
    "vibration_modes", "write_pvd", "write_vtu",
]
