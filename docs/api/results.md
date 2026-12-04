# Results and post-processing

Result containers, the results extractor, stress recovery through the thickness, ply failure, section loads, beam section properties and ParaView output [R9, R10].

## Result containers

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: ElementField
   :members:

.. autoclass:: FormulationField
   :members:

.. autoclass:: GaussPointField
   :members:

.. autoclass:: GlobalTotals
   :members:

.. autoclass:: NodalField
   :members:

.. autoclass:: PlyPointField
   :members:

.. autoclass:: SolidPointField
   :members:

.. autoclass:: SolutionResult
   :members:

```

## Extraction and stress recovery

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: ResultsExtractor
   :members:

.. autofunction:: extrapolation_matrix

.. autofunction:: ply_stack_stress_strain

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: ExactStressRecoverer
   :members:

.. autoclass:: PointStressState
   :members:

.. autoclass:: StressRecoverer
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: EquilibriumStressRecoverer
   :members:

.. autoclass:: InterfaceCheck
   :members:

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: OuterPlyField
   :members:

.. autofunction:: outer_ply_stress_strain

```

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: DeflectionProfile
   :members:

.. autofunction:: deflection_profile

```

### <span class="sf-badge sf-module">mod</span> `processing.static.results.ply_failure`

```{eval-rst}
.. automodule:: shell_fem.processing.static.results.ply_failure
   :members:
```

### <span class="sf-badge sf-module">mod</span> `processing.static.results.section_loads`

```{eval-rst}
.. automodule:: shell_fem.processing.static.results.section_loads
   :members:
```

## Beam section properties

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: BeamSectionProperties
   :members:

.. autofunction:: beam_section_properties

.. autofunction:: transform_beam_stiffness

```

## Output

```{eval-rst}
.. currentmodule:: shell_fem

.. autoclass:: VTKExporter
   :members:

.. autofunction:: write_pvd

.. autofunction:: write_vtu

```

### <span class="sf-badge sf-module">mod</span> `post_processing.plots`

```{eval-rst}
.. automodule:: shell_fem.post_processing.plots
   :members:
```
