---
myst:
  html_meta:
    description: Layered shell and solid finite elements for composite structures, blades above all.
---

# shell-fem

<div class="sf-hero">
<p class="lead">Layered shell and solid finite elements for composite structures,
blades above all: Kirchhoff-Love and Mindlin-Reissner shells in triangles and
quadrilaterals, flat and curved, an isogeometric Kirchhoff-Love patch, layered
solids, linear and geometrically nonlinear statics, buckling and vibration,
through-thickness stresses and ply failure, and full blade models built on the
geometry kernel's mesh, each checked against an independent reference.</p>
</div>

![A 10 m blade on the kernel's curved Quad8 mesh: loads, deflection, twist and the first buckling mode](../examples/29_full_blade_loading/figures/full_blade_loading.png)

```bash
pip install -r requirements/geometry.txt -r requirements/suite.txt   # the geometry kernel and the constitutive model
pip install -e .
```

## Start here

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} A first plate model
Install ([U1](u/U1_installation.md)), solve a laminated plate and read its ply
stresses ([U2](u/U2_tutorial.md)), then the conventions it relies on
([U4](u/U4_conventions.md)).
:::

:::{grid-item-card} A blade model
Build the shell model on the kernel's mesh, load it along the span and read root
loads, deflection, buckling and ply failure ([U3, blades](u/U3_how_to.md#build-a-blade-model)),
then see the evidence ([V6](v/V6_blades.md), [V7](v/V7_calculix.md)).
:::

:::{grid-item-card} Choosing an element
Compare every element in one table ([U8](u/U8_choosing_an_element.md)), read its
theory ([R2](r/R2_flat_shells.md)–[R5](r/R5_isogeometric.md)) and its benchmarks
([V3](v/V3_shell_obstacle_course.md)).
:::

:::{grid-item-card} Checking a result
How accurate is this mesh ([R11](r/R11_grid_convergence.md), [V8](v/V8_mesh_convergence.md)),
what the elements are tested against ([V](v/index.md)), and where they fall short
([U7](u/U7_limitations.md)).
:::

::::

## The four manuals

The documentation is four manuals, after the structure of large open-source
engineering codes: **U** says how to use the package, **R** derives what it computes,
**V** shows the evidence that it computes it correctly, and **D** records how it is
developed. Pages are cited by key, for example [R4], and equations by number, (R4.2).

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} U · Use
:link: u/index
:link-type: doc

Installation, a tutorial, how-to guides, the element chooser, conventions, the
example gallery and the API reference.
:::

:::{grid-item-card} R · Reference theory
:link: r/index
:link-type: doc

Shell kinematics, the flat, curved, discrete Kirchhoff and isogeometric elements,
the solvers, stress recovery, beam properties and the grid convergence index.
:::

:::{grid-item-card} V · Validation
:link: v/index
:link-type: doc

Patch tests, plates against Navier and Pagano, the shell obstacle course, buckling,
nonlinear benchmarks, blades, CalculiX and mesh convergence.
:::

:::{grid-item-card} D · Development
:link: d/index
:link-type: doc

Architecture, workflow, testing, releases, the bug and feature logs and the
roadmap.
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
