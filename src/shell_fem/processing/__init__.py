"""Processing: the computations, one folder per analysis type.

static/              solve stages (operations/) and result recovery (results/)
buckling/            geometric stiffness, buckling eigenproblem and modes (one set of stages)
nonlinear/           Newton equilibrium, corotational shells (follower pressure, arc-length: not yet)
vibration/           shell natural frequencies and mode shapes
diagnostics/         discretisation error: the ASME grid convergence index
stage_log.py         wall-clock reports on the blade.stage logger
"""
