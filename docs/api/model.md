# Model building

The mesh and its DOFs, supports and constraints, loads, lay-ups and material directions, meshers and pre-solve checks [U3].

## Mesh and supports

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: DOF
   :members:

.. autoclass:: EnrichedDOF
   :members:

.. autoclass:: FEAMesh
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: BoundaryConditions
   :members:

.. autoclass:: LinearConstraint
   :members:

```

## Loads

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: BodyLoad
   :members:

.. autoclass:: CentrifugalLoad
   :members:

.. autoclass:: LineLoad
   :members:

.. autoclass:: LoadCase
   :members:

.. autoclass:: LoadCombination
   :members:

.. autoclass:: SurfaceTraction
   :members:

```

### <span class="sf-badge sf-module">mod</span> `pre_processing.load_library.blade_loads`

```{eval-rst}
.. automodule:: shell_fem.pre_processing.load_library.blade_loads
   :members:
```

## Lay-ups and orientation

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: AngleField
   :members:

.. autoclass:: Layup
   :members:

.. autoclass:: PlyDefinition
   :members:

.. autoclass:: PlyDrop
   :members:

.. autoclass:: ReferenceDirection
   :members:

.. autoclass:: TabulatedDrape
   :members:

.. autofunction:: apply_operating_temperature

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: CylindricalDirection
   :members:

.. autoclass:: FieldDirection
   :members:

.. autoclass:: FixedDirection
   :members:

```

## Meshers

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: CylindricalPanelBuilder
   :members:

.. autoclass:: NamedMesh
   :members:

.. autoclass:: RectangularPlateBuilder
   :members:

.. autofunction:: structured_mesh

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: BladeBuilder
   :members:

.. autoclass:: BladeMesh
   :members:

.. autoclass:: BladeSection
   :members:

.. autoclass:: SectionSegment
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: PcompAssignment
   :members:

.. autoclass:: shell_fem.pre_processing.mesh_library.blade_kernel_mesh.KernelMeshBladeBuilder
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: CircularHole
   :members:

.. autoclass:: GmshMesh
   :members:

.. autoclass:: GmshMeshImporter
   :members:

.. autoclass:: GmshPlateBuilder
   :members:

.. autoclass:: GmshSession
   :members:

.. autoclass:: GmshUnavailableError
   :members:

.. autoclass:: UnsupportedMeshError
   :members:

```

## Model checks

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: ModelChecker
   :members:

.. autoclass:: ModelIssue
   :members:

.. autoclass:: ModelReport
   :members:

```
