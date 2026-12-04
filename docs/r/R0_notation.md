# R0 · Notation and bibliography

The symbols the R documents use, with their units and where each is defined. The
sign and axis conventions are those of [U10](../u/U10_conventions.md).

## Notation

| Symbol | Meaning | Unit | Defined in |
|---|---|---|---|
| $1, 2, 3$ | Material axes: fibre, in-plane transverse, thickness | – | [U10](../u/U10_conventions.md) |
| $x, y, z$ | Element or global axes; $z$ through the thickness from the reference surface | m | [U10](../u/U10_conventions.md) |
| $u, v, w$ | Displacements along $x$, $y$, $z$ | m | [U10](../u/U10_conventions.md) |
| $\theta_x, \theta_y, \theta_z$ | Rotations about $x$, $y$, $z$; $u = u_0 + z\,\theta_y$, $v = v_0 - z\,\theta_x$ | rad | [U10](../u/U10_conventions.md) |
| $\boldsymbol{\sigma}$ | Stress in 3D Voigt order $[11, 22, 33, 23, 13, 12]$ | Pa | [U10](../u/U10_conventions.md) |
| $\gamma_{yz}, \gamma_{xz}$; $\gamma_{23}, \gamma_{13}$ | Transverse shear strains in element and material axes | – | [U10](../u/U10_conventions.md) |
| $\mathbf{Q}, \bar{\mathbf{Q}}$ | Ply stiffness in material and element axes | Pa | laminate-constitutive-model [R2] |
| $\mathbf{E}(z), \mathbf{G}(z)$ | Generalised section maps, $\boldsymbol\varepsilon(z) = \mathbf{E}(z)\,\mathbf{e}$, $\boldsymbol\gamma(z) = \mathbf{G}(z)\,\mathbf{s}$ | – | [U10](../u/U10_conventions.md#theory-notes) |
| $\mathbf{K}$; $\mathbf{f}$ | Global stiffness matrix; load vector | N/m; N | R6 (planned) |
| $\mathbf{T}, \mathbf{g}$ | Constraint map and offset, $\mathbf{U} = \mathbf{T}\,\mathbf{U}_r + \mathbf{g}$ | –; m | [U10](../u/U10_conventions.md#theory-notes) |

## Bibliography

The works the manuals cite.

```{bibliography}
:all:
```
