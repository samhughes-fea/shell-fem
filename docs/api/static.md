# Linear statics

The stages of a linear static solve, their system states, the linear solvers and the runners that sequence them [R6].

## Runners

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: LinearStaticResults
   :members:

.. autoclass:: LinearStaticRunner
   :members:

.. autoclass:: StaticDiagnostics
   :members:

.. autoclass:: StructuralGlobalSolver
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autofunction:: solve_kernel_pcomp

.. autoclass:: PcompCaseResult
   :members:

```

### <span class="sf-badge sf-module">mod</span> `simulation_runner.blade.blade_static_simulation`

```{eval-rst}
.. automodule:: shell_fem.simulation_runner.blade.blade_static_simulation
   :members:
```

## Stages

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: AssembleGlobalSystem
   :members:

.. autoclass:: AssembleLoadVector
   :members:

.. autoclass:: GlobalAssembler
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: ConstrainGlobalSystem
   :members:

.. autoclass:: ConstraintEliminator
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: ReduceConstrainedSystem
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: SolveReducedSystem
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: ReconstructGlobalField
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: ComputePrimaryResults
   :members:

.. autofunction:: combine_solutions

```

## System states and linear solvers

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: ConstrainedSystem
   :members:

.. autoclass:: FactorisedSystem
   :members:

.. autoclass:: GlobalSystem
   :members:

.. autoclass:: ReducedSystem
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: DenseLinearSolver
   :members:

.. autoclass:: LinearSystemSolver
   :members:

.. autoclass:: SingularStiffnessError
   :members:

.. autoclass:: SparseLinearSolver
   :members:

```
