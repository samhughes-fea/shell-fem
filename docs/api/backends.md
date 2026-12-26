# External solvers

The solver-kernel interface and the native, CalculiX and Nastran adapters with their deck writers and readers [U3].

## Interface

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: AnalysisModel
   :members:

.. autoclass:: FEAKernel
   :members:

.. autoclass:: KernelResult
   :members:

.. autoclass:: KernelStatus
   :members:

.. autoclass:: ProcessRunner
   :members:

.. autoclass:: UnsupportedFeatureError
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: KernelRegistry
   :members:

.. autofunction:: create_kernel

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: NativePythonKernelAdapter
   :members:

```

## CalculiX

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: CalculiXDeckWriter
   :members:

.. autoclass:: CalculiXKernelAdapter
   :members:

.. autoclass:: CalculiXResultReader
   :members:

.. autoclass:: shell_fem.simulation_runner.backends.CalculiXDeck
   :members:

.. autoclass:: shell_fem.simulation_runner.backends.CalculiXSteps
   :members:

```

## Nastran

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: NastranDeckWriter
   :members:

.. autoclass:: NastranF06Reader
   :members:

.. autoclass:: NastranFieldFormatter
   :members:

.. autoclass:: NastranKernelAdapter
   :members:

```
