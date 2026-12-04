# R0 · Notation, abbreviations and bibliography

This document fixes the symbols, units and typographic rules used by every R document,
expands the abbreviations of all four manuals, and holds the bibliography. A symbol
defined here keeps its meaning everywhere; a document that needs a new symbol adds it
here in the same change.

## Conventions

1. **Units.** Any consistent set; the default material library is SI. Ply angles are
   given in degrees to every public function; angles in equations are radians.
2. **Vectors and matrices.** Bold lower case for column vectors ($\mathbf u$), bold
   upper case for matrices ($\mathbf K$). A bar marks a quantity in laminate axes,
   $\bar{\mathbf Q}$, as in the constitutive model.
3. **Indices.** Greek indices $\alpha, \beta \in \{1, 2\}$ run over the in-plane
   directions of the shell; a comma marks a derivative, $u_{,\alpha}$. Node numbers
   are $a, b$ and integration points $g$.
4. **Voigt order.** In-plane strains $[\varepsilon_x, \varepsilon_y, \gamma_{xy}]$ with
   engineering shear; transverse shear $[\gamma_{yz}, \gamma_{xz}]$
   ([U4](../u/U4_conventions.md)).
5. **Equations and figures** are numbered within their document and carry its key:
   (R3.4), Figure R3.1.
6. **Citations** are author and year, for example {cite:t}`batoz1980`; the entries
   are listed at the end of this document.

## Symbols

| Symbol | Meaning | Unit | Defined in |
|---|---|---|---|
| $x, y, z$ | Element (local) axes; $z$ along the shell normal from the reference surface | m | [R1](R1_shell_kinematics.md) |
| $\mathbf e_1, \mathbf e_2, \mathbf e_3$ | Local orthonormal frame; $\mathbf e_3$ the normal | – | R1, [R3](R3_curved_shells.md) |
| $u, v, w$ | Reference-surface displacements along $x, y, z$ | m | R1 |
| $\theta_x, \theta_y, \theta_z$ | Nodal rotations; $\theta_z$ the drilling rotation | rad | R1 |
| $\beta_x, \beta_y$ | Rotations of the normal, $\beta_x = \theta_y$, $\beta_y = -\theta_x$ | rad | (R1.1) |
| $\boldsymbol\varepsilon^0, \boldsymbol\kappa, \boldsymbol\gamma$ | Membrane strains, curvatures, transverse shear strains | –, 1/m, – | (R1.2) |
| $\mathbf e, \mathbf s$ | Generalised in-plane and shear strains of a section | – | (R1.4) |
| $\mathbf E(z), \mathbf G(z)$ | Through-thickness strain interpolation of a theory | – | (R1.4) |
| $\mathbf C_{ee}, \mathbf C_{ss}$ | Generalised section stiffness | N/m, N·m, ... | (R1.5) |
| $\mathbf A, \mathbf B, \mathbf D$ | Membrane, coupling and bending stiffness | N/m, N, N·m | constitutive model R3 |
| $\mathbf A_s$ | Transverse shear stiffness | N/m | (R1.6) |
| $N_a$ | Shape function of node $a$ | – | R2 |
| $\xi, \eta$ | Natural coordinates of an element | – | R2 |
| $\mathbf d$ | Shell director | – | R3 |
| $\mathbf a_\alpha, \mathbf a_3$ | Covariant base vectors and unit normal of a surface | m, – | [R5](R5_isogeometric.md) |
| $\mathbf K, \mathbf K_g, \mathbf K_T$ | Linear, geometric and tangent stiffness | N/m | [R6](R6_linear_statics.md)–[R8](R8_corotational.md) |
| $\mathbf T, \mathbf g, \mathbf q$ | Constraint map, prescribed part and independent DOFs, $\mathbf U = \mathbf T\mathbf q + \mathbf g$ | – | (R6.1) |
| $\lambda$ | Load factor | – | R7, R8 |
| $\mathbf R_r$ | Best-fit rotation of an element | – | (R8.1) |
| $h$ | Representative element size, or laminate thickness where stated | m | R11 |
| $p$; $r_{21}$ | Observed order; refinement ratio | – | (R11.2) |

## Abbreviations

| Abbreviation | Meaning |
|---|---|
| ABD | The membrane, coupling and bending stiffness matrices of a laminate |
| CLPT | Classical laminated plate theory (Kirchhoff-Love) |
| DKT, DKQ | Discrete Kirchhoff triangle and quadrilateral |
| DOF | Degree of freedom |
| EICR | Element-independent corotational formulation |
| FSDT | First-order shear deformation theory (Mindlin-Reissner) |
| GCI | Grid convergence index |
| IGA | Isogeometric analysis |
| KL, MR | Kirchhoff-Love, Mindlin-Reissner |
| MAC | Modal assurance criterion |
| MITC | Mixed interpolation of tensorial components (assumed strain) |
| QM6 | Incompatible-mode membrane of Taylor, Beresford and Wilson |
| RBE2, RBE3 | Rigid and distributing (interpolation) links |
| RZT | Refined zig-zag theory |
| S8R, S6 | CalculiX's 8-node reduced-integration and 6-node shells |
| SPR | Superconvergent patch recovery |
| ULS | Ultimate limit state (the factored load combination) |

## Bibliography

```{bibliography}
:all:
```
