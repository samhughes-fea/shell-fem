---
myst:
  html_meta:
    description: Layered shell and solid finite elements for composite structures, blades above all.
---

# shell-fem

<div class="sf-hero">
<p class="lead">Layered shell and solid finite elements for composite structures,
blades above all: Kirchhoff-Love and Mindlin-Reissner shells, layered solids, four
through-thickness theories, blade shell models with beam section properties, linear
statics, buckling and vibration, stress recovery through the thickness and failure,
and the same model run in CalculiX and Nastran for comparison.</p>
</div>

The documentation is four manuals, after the structure used by large open-source
engineering codes: **U** says how to use the package, **R** derives what it
computes, **V** shows the evidence that it computes it correctly, and **D** records
how it is developed. Pages are cited by key, for example [U3], and equations by
number, (R1.4).

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} U · Use
:link: u/index
:link-type: doc

Installation, a first model, the element library, materials, meshing, loads,
solvers, results, external solvers, the worked examples and the API reference.
:::

:::{grid-item-card} R · Reference theory
:link: r/index
:link-type: doc

Notation and bibliography, and the plan of the element, solver and recovery
derivations.
:::

:::{grid-item-card} V · Validation
:link: v/index
:link-type: doc

Every element and analysis against closed-form, series, 3D-elasticity and CalculiX
references.
:::

:::{grid-item-card} D · Development
:link: d/index
:link-type: doc

Architecture, workflow, testing, releases, the bug and feature logs, the tracker
and the roadmap.
:::

::::

```{toctree}
:hidden:
:maxdepth: 2

u/index
r/index
v/index
d/index
```
