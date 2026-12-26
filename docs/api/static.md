# Linear statics

The runners of a linear static solve, its assembly and constraints, and the linear solvers [R6].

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

## Assembly, constraints and combinations

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: GlobalAssembler
   :members:

.. autoclass:: ConstraintEliminator
   :members:

.. autofunction:: combine_solutions

```

## Linear solvers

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
