# R5 · The isogeometric Kirchhoff-Love patch

## 1. Problem

The discrete Kirchhoff elements of [R4](R4_discrete_kirchhoff.md) are flat facets. On a
smooth surface given exactly by a map, a spline displacement of degree $p \ge 2$ is
$C^1$ already, so Kirchhoff-Love kinematics need neither rotations, penalties nor
discrete constraints, and the curvature of the surface enters exactly
{cite:p}`kiendl2009`.

## 2. Definitions and assumptions

1. **Surface map** $\mathbf x(s, t)$ over the parameter square, with base vectors
   $\mathbf a_\alpha = \mathbf x_{,\alpha}$, $j = |\mathbf a_1 \times \mathbf a_2|$, unit
   normal $\mathbf a_3 = \mathbf a_1 \times \mathbf a_2 / j$ and curvature coefficients
   $b_{\alpha\beta} = \mathbf x_{,\alpha\beta} \cdot \mathbf a_3$.
2. **Displacement** $\mathbf u(s, t)$ is a tensor-product B-spline of degree $p$
   ($C^{p-1}$) with three global components per control point.
3. **Assumption.** Thin shell: no transverse shear (CLPT); small strains and rotations.

## 3. Derivation

Linearising the change of the first fundamental form gives the membrane strains

\begin{equation*}
\varepsilon_{\alpha\beta} = \tfrac12 \left( \mathbf a_\alpha \cdot \mathbf u_{,\beta} + \mathbf a_\beta \cdot \mathbf u_{,\alpha} \right),
\tag{R5.1}
\end{equation*}

and linearising the change of $b_{\alpha\beta}$, signed so that a flat plate has
$\kappa = -w_{,xx}$ as in CLPT, gives the bending strains

\begin{equation*}
\kappa_{\alpha\beta} = -\left( \mathbf u_{,\alpha\beta} \cdot \mathbf a_3 + \frac1j \left[ \mathbf u_{,1} \cdot (\mathbf a_2 \times \mathbf w_{\alpha\beta}) + \mathbf u_{,2} \cdot (\mathbf w_{\alpha\beta} \times \mathbf a_1) \right] \right),\qquad
\mathbf w_{\alpha\beta} = \mathbf x_{,\alpha\beta} - b_{\alpha\beta}\,\mathbf a_3 .
\tag{R5.2}
\end{equation*}

Both tensors are taken to a local orthonormal frame ($\mathbf e_1$ the material axis
projected on the surface, $\mathbf e_3 = \mathbf a_3$) in engineering Voigt form and
loaded through the laminate's A, B and D, so unsymmetric laminates keep their coupling.

### 3.1 Membrane locking and the projected membrane

A displacement-based spline shell locks in membrane on thin curved shells at coarse
spans: its strains (R5.1) cannot vanish in inextensional bending. With
`membrane="projected"` (the default) the covariant membrane strains are
$L^2$-projected on reduced spline spaces, one degree lower in each direction the strain
differentiates,

\begin{equation*}
\varepsilon_{ss} \in S^{p-1,\,p},\qquad \varepsilon_{tt} \in S^{p,\,p-1},\qquad \varepsilon_{st} \in S^{p-1,\,p-1},
\tag{R5.3}
\end{equation*}

a B-bar method in the spirit of {cite:t}`bouclier2012`. It keeps exactly the rigid-body
modes and changes nothing on plates in bending.

### 3.2 Joining patches

Two patches meet along a seam with unit tangent $\boldsymbol\tau$. Where both edges carry
the same spline (same degree and knot spans along the edge, meeting point by point in
either direction), their control points are merged, so the displacement is continuous
exactly. With no rotation unknowns, the angle between the patches is held by a penalty on
the linearised rotation about the seam,

\begin{equation*}
\phi = \delta\mathbf a_3 \cdot \mathbf m = -(\mathbf a_3 \cdot \mathbf u_{,\alpha})(\mathbf a^\alpha \cdot \mathbf m),\qquad
\mathbf m = \boldsymbol\tau \times \mathbf a_3,\qquad
\Pi_p = \tfrac12\, \frac{\alpha D}{h} \int_{\text{seam}} (\phi_A - \phi_B)^2 \, dl ,
\tag{R5.4}
\end{equation*}

after {cite:t}`herrema2019`. For a rigid rotation $\boldsymbol\omega$, $\phi = \boldsymbol\omega
\cdot \boldsymbol\tau$ whichever way $\mathbf a_3$ points, so smooth seams, kinks and
T-junctions (a web on a skin seam, each edge coupled to the first) are treated alike.
$D$ is the larger diagonal bending stiffness of the two laminates and $h$ the smaller
knot-span length across the seam; $\alpha = 10^3$ by default, and results move by less than
0.1% between $10^2$ and $10^4$. A clamped edge is the same penalty against $\phi = 0$.

## 4. Algorithm

Evaluate the surface map and its derivatives at every quadrature point; the spline basis
and its first and second derivatives; (R5.1) or its projection (R5.3); (R5.2); integrate
the stiffness over the patch. Boundary conditions act on control points: the first row
of an edge carries its displacement and the first two rows its slope, so `fix` holds an
edge, `clamp` also holds its rotation by the penalty (R5.4) and `symmetry` imposes a
mirror plane. (Holding the whole second row, as `clamp` first did, also froze the
membrane strain over the first knot span and stiffened curved shells by O(h).) Joined
patches are assembled into one sparse system with the seam penalties.

## 5. Implementation

{py:class}`~shell_fem.KirchhoffLovePatch` and {py:class}`~shell_fem.KirchhoffLoveSolution` in
`shell_fem.processing.isogeometric.kirchhoff_love`; {py:class}`~shell_fem.ParametricSurface` and
{py:class}`~shell_fem.KernelPatchSurface` (the geometry kernel's partition patch) in
{py:mod}`shell_fem.processing.isogeometric.surface`; {py:class}`~shell_fem.KirchhoffLoveShell` and {py:class}`~shell_fem.processing.isogeometric.multipatch.Seam` in
`shell_fem.processing.isogeometric.multipatch`; {py:class}`~shell_fem.KernelBladeShell` (one patch per kernel
partition: skin runs, spar caps stacked at their eccentricity, webs) in
`shell_fem.processing.isogeometric.blade`.

## 6. Limits

Seams need matching splines along them. `KernelBladeShell` takes one laminate per
partition (no ply drops along the span), no ribs and no tip closure. The projection is
global over each patch, so each patch's stiffness is dense. Degree 2 still shows membrane locking on thin curved shells at
coarse spans; degree 3 is the default.

## 7. Verification

The Navier plate (exact at degree 3): [V2](../v/V2_plates.md); the obstacle course and
the locking sweep (`"iga3"`, `"iga4"`): [V3](../v/V3_shell_obstacle_course.md). Joined
patches: a plate split in two, a four-patch tube (bending and torsion against beam theory),
a kinked box against Bredt and a T-junction's rigid modes in
`tests/test_isogeometric_multipatch.py`; the blade against the curved Quad8 mesh in
[Example 34](../../examples/34_isogeometric_blade/): tip deflection within 0.1%, twist 1.4%
stiffer, which is the transverse shear Kirchhoff-Love leaves out, acting through the
offset spar caps. With the caps centred the gap is 0.14%, and with the transverse
shear stiffened 100 times in the Quad8 model it is 0.3%.

## 8. References

{cite:t}`kiendl2009`, {cite:t}`bouclier2012`, {cite:t}`herrema2019`.
