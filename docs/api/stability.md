# Buckling, nonlinear and vibration

Linear buckling, the Newton solver with corotational shells, and natural frequencies [R7, R8].

## Linear buckling

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: LinearBucklingResults
   :members:

.. autoclass:: LinearBucklingRunner
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: BucklingResult
   :members:

.. autofunction:: linear_buckling

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: SolveBucklingEigenproblem
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: BucklingMode
   :members:

.. autoclass:: ComputeBucklingModes
   :members:

```

## Geometric nonlinearity

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: GeometricNonlinearRunner
   :members:

.. autoclass:: NonlinearStaticResults
   :members:

.. autoclass:: ArcLengthRunner
   :members:

.. autoclass:: ArcLengthResults
   :members:

.. autoclass:: CriticalPoint
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: AssembleFollowerPressure
   :members:

.. autoclass:: AssembleTangentSystem
   :members:

.. autoclass:: NewtonEquilibrium
   :members:

.. autoclass:: NonlinearConvergenceError
   :members:

.. autoclass:: ArcLengthEquilibrium
   :members:

.. autoclass:: shell_fem.processing.nonlinear.arc_length.ArcLengthIncrement
   :members:

.. autoclass:: shell_fem.processing.nonlinear.arc_length.TangentFactor
   :members:

.. autofunction:: shell_fem.processing.nonlinear.factor_tangent

.. autoclass:: ModalImperfection
   :members:

.. autoclass:: Imperfection
   :members:

.. autofunction:: shell_fem.processing.nonlinear.perturbed_mesh

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: GeometricNonlinearityNotImplemented
   :members:

.. autoclass:: GeometricNonlinearityScope
   :members:

.. autofunction:: geometric_nonlinearity_scope

.. autoclass:: shell_fem.simulation_runner.nonlinear.geometric_nonlinear_simulation.NonlinearStep
   :members:

.. autoclass:: shell_fem.processing.nonlinear.operations.NonlinearState
   :members:

.. autoclass:: shell_fem.processing.nonlinear.operations.NewtonIncrement
   :members:

.. autoclass:: shell_fem.processing.nonlinear.operations.FollowerLoad
   :members:

```

## Vibration

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: VibrationModes
   :members:

.. autofunction:: vibration_modes

.. autoclass:: RotatingModes
   :members:

.. autoclass:: CampbellDiagram
   :members:

.. autofunction:: rotating_modes

.. autofunction:: campbell_diagram

.. autoclass:: shell_fem.processing.vibration.rotating.RotatingSystem
   :members:

.. autoclass:: shell_fem.processing.vibration.rotating.AssembleRotatingSystem
   :members:

.. autoclass:: shell_fem.processing.vibration.rotating.DeformedRotatingSystem
   :members:

.. autofunction:: shell_fem.processing.vibration.rotating.gyroscopic_eigenpairs

.. autofunction:: shell_fem.processing.vibration.rotating.whirl_ratio

.. autoclass:: shell_fem.processing.vibration.operations.AssembleMassMatrix
   :members:

.. autofunction:: shell_fem.processing.vibration.operations.hrz_lumped

.. autofunction:: shell_fem.processing.vibration.operations.lumped_mass_matrix

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: AssembleAddedMassMatrix
   :members:

```
