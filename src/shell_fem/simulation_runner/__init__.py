"""Simulation runners: each sequences the processing stages of one analysis and owns its results.

static/              LinearStaticRunner, StructuralGlobalSolver, solve_kernel_pcomp
buckling/            linear_buckling and LinearBucklingRunner
blade/               BladeStaticRunner (load cases on a clamped blade, root loads, deflection)
convergence/         MeshConvergenceStudy and blade_convergence_study (a mesh ladder and its GCI)
nonlinear/           GeometricNonlinearRunner (Newton, load or displacement control)
vibration/           vibration_modes (the blade; a rotor is not assembled)
backends/            native, CalculiX and Nastran solver kernels (deprecated, go in 0.4.0)
"""
