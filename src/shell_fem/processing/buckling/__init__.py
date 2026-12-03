"""Linear buckling stages: geometric stiffness of a static prestress, the eigenproblem and the modes.

``geometric.AssembleGeometricStiffness``, ``eigen.SolveBucklingEigenproblem`` and
``results.ComputeBucklingModes`` are the stages; ``LinearBucklingRunner`` sequences them
and ``linear_buckling`` runs that runner. The load factors multiply the reference load.
"""
