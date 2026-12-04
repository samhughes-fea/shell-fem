# R4 · Discrete Kirchhoff shells: DKT and DKQ

## 1. Problem

A Kirchhoff-Love shell needs $C^1$ continuity of $w$, which simple polynomial elements
lack; a penalty on the shear of a $C^0$ element (R1.7) is only an approximation and
locks on curved quadratic elements. The discrete Kirchhoff elements interpolate the
rotations independently and impose the Kirchhoff constraint $\boldsymbol\gamma = \mathbf 0$
exactly at discrete points along the edges, so no shear energy remains.

## 2. Definitions and assumptions

1. **Rotations** $\beta_x = \theta_y$, $\beta_y = -\theta_x$ as in (R1.1).
2. **Edge $k$** runs from node $i$ to node $j$, of length $L$, with unit tangent
   $\mathbf s$ and in-plane normal $\mathbf n$; $\beta_s$ and $\beta_n$ are the rotation
   components along them.
3. **Assumption.** Kirchhoff-Love kinematics: the section is `CLPTModel()` (its A, B and
   D; its penalty shear is not used). Shear-deformable and enriched kinematics are
   refused.
4. **Membrane** and drilling are those of Tri3 (DKT) and of Quad4 with its incompatible
   modes (DKQ), from [R2](R2_flat_shells.md).

## 3. Derivation

The rotations are interpolated quadratically: corner values are the nodal rotations,
and one mid-side value per edge is eliminated by the Kirchhoff constraints along that
edge. Along an edge, $w$ is taken as a cubic Hermite polynomial in the corner values of
$w$ and $w_{,s} = -\beta_s$. Requiring the tangential shear $\gamma_{sz} = w_{,s} + \beta_s$
to vanish at the mid-side gives

\begin{equation*}
\beta_s^{\mathrm{mid}} = -\frac{3}{2L}\,(w_j - w_i) - \frac14\,(\beta_{s,i} + \beta_{s,j}),
\tag{R4.1}
\end{equation*}

and the normal rotation is taken to vary linearly along the edge,

\begin{equation*}
\beta_n^{\mathrm{mid}} = \tfrac12\,(\beta_{n,i} + \beta_{n,j}) .
\tag{R4.2}
\end{equation*}

Substituting (R4.1) and (R4.2) in the quadratic interpolation leaves the rotation field,
and so the curvature

\begin{equation*}
\boldsymbol\kappa = \left[\beta_{x,x},\ \beta_{y,y},\ \beta_{x,y} + \beta_{y,x}\right]^\mathsf{T},
\tag{R4.3}
\end{equation*}

a function of the corner $w$, $\theta_x$ and $\theta_y$ only. On the triangle
{cite:p}`batoz1980` the curvature is linear and a 3-point rule integrates the bending
stiffness exactly; the quadrilateral {cite:p}`batoz1982` uses the same construction on
its four edges with 2 × 2 Gauss points. The bending stiffness is
$\int_A \mathbf B_\kappa^\mathsf{T} \mathbf D\, \mathbf B_\kappa\, dA$, with the membrane
coupling $\mathbf B$ of unsymmetric laminates kept, and there is no shear term in (R1.8).

## 4. Algorithm

For each element: build the flat frame; for each edge, the coefficients of (R4.1) and
(R4.2); the curvature operator of (R4.3) at the integration points; assemble membrane,
coupling, bending and drilling stiffness.

## 5. Implementation

{py:class}`~shell_fem.DKTShellElement` (`"tri3_dkt"`) and {py:class}`~shell_fem.DKQShellElement` (`"quad4_dkq"`) in
`shell_fem.pre_processing.element_library.kirchhoff_shell`, sharing the
`_DiscreteKirchhoff` construction.

## 6. Limits

Flat facets. DKT's constant-strain membrane makes it weak on membrane-dominated shells
(Scordelis-Lo 0.86 at 16 × 16). The element carries no transverse shear resultant;
recover transverse shear stresses with `EquilibriumStressRecoverer`
([R9](R9_stress_recovery.md)).

## 7. Verification

The constant-curvature patch test (exact) and the rigid-body modes:
[V1](../v/V1_element_tests.md); the CLPT Navier plate: [V2](../v/V2_plates.md); the
obstacle course and buckling: [V3](../v/V3_shell_obstacle_course.md),
[V4](../v/V4_buckling.md).

## 8. References

{cite:t}`batoz1980`, {cite:t}`batoz1982`.
