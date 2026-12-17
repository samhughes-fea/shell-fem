# Elements

Shell elements of both formulations (Kirchhoff-Love and Mindlin-Reissner), the isogeometric Kirchhoff-Love and Reissner-Mindlin patches, layered solids, links and added mass [R2–R5].

## Shell elements

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: CompositePlateElement
   :members:

.. autodata:: DEFAULT_ELEMENTS
   :annotation:

.. autoclass:: ElementRegistry
   :members:

.. autoclass:: Quad4ShellElement
   :members:

.. autoclass:: Quad8ShellElement
   :members:

.. autoclass:: ShellElement
   :members:

.. autoclass:: Tri3ShellElement
   :members:

.. autofunction:: shape_functions

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: MITC4PlusShellElement
   :members:

.. autoclass:: MITC3PlusShellElement
   :members:

.. autoclass:: MITC9ShellElement
   :members:

.. autoclass:: MITC9Quad8ShellElement
   :members:

.. autoclass:: CurvedQuad4ShellElement
   :members:

.. autoclass:: CurvedQuad8ShellElement
   :members:

.. autoclass:: CurvedShellElement
   :members:

.. autoclass:: Tri6ShellElement
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: DKQShellElement
   :members:

.. autoclass:: DKTShellElement
   :members:

```

## Isogeometric patches

```{eval-rst}
.. py:module:: shell_fem.processing.isogeometric.surface

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: KirchhoffLovePatch
   :members:

.. autoclass:: KirchhoffLoveSolution
   :members:

.. autoclass:: ReissnerMindlinPatch
   :members:

.. autoclass:: ReissnerMindlinSolution
   :members:

.. autoclass:: KirchhoffLoveShell
   :members:

.. autoclass:: KernelBladeShell
   :members:

.. autoclass:: ReissnerMindlinShell
   :members:

.. autoclass:: ReissnerMindlinShellSolution
   :members:

.. autoclass:: KernelBladeReissnerMindlinShell
   :members:

.. autoclass:: shell_fem.processing.isogeometric.multipatch.Seam
   :members:

.. autoclass:: shell_fem.processing.isogeometric.multipatch.KirchhoffLoveShellSolution
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: KernelPatchSurface
   :members:

.. autoclass:: ParametricSurface
   :members:

```

## Layered solids

```{eval-rst}
.. currentmodule:: shell_fem

.. autodata:: DEFAULT_SOLIDS
   :annotation:

.. autoclass:: LayeredHex20Element
   :members:

.. autoclass:: LayeredHex8Element
   :members:

.. autoclass:: LayeredSolidElement
   :members:

.. autoclass:: SolidPoint
   :members:

.. autoclass:: SolidRegistry
   :members:

.. autofunction:: couple_shell_to_solid

.. autofunction:: merge_coincident_nodes

.. autofunction:: solid_block

```

## Links and added mass

```{eval-rst}
.. currentmodule:: shell_fem

.. autofunction:: add_reference_node

.. autofunction:: distributing_link

.. autofunction:: rigid_link

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: StripHeaveAddedMass
   :members:

.. autofunction:: element_added_mass_matrix

.. autofunction:: strip_heave_added_mass_per_length

.. autofunction:: strip_heave_areal_density

```
