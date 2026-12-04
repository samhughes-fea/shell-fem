# External solvers

The solver-kernel interface and the native, CalculiX and Nastran adapters with their deck writers and readers [U3].

```{warning}
Deprecated: these names warn and go in 0.4.0. Writing, running and reading other
solvers is out of scope for shell-fem ([SCOPE.md](../../SCOPE.md)); see
[DEPRECATED](https://github.com/samhughes-fea/shell-fem/blob/main/docs/conventions/DEPRECATED.md).
```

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
