# R5 · The isogeometric patches: Kirchhoff-Love and Reissner-Mindlin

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

### 3.3 The Reissner-Mindlin patch

The Kirchhoff-Love patch has no transverse shear, which a thick wall, a sandwich or a
load path through offset spar caps needs (section 7). The Reissner-Mindlin patch
{cite:p}`benson2010` adds a rotation vector $\boldsymbol\theta$ at each control point, on
the same spline as $\mathbf u$. The director is the exact normal $\mathbf a_3$ of the
surface map at every quadrature point {cite:p}`dornisch2013`, and it turns by
$\mathbf d = \boldsymbol\theta \times \mathbf a_3$, so a point at height $z$ moves by
$\mathbf u + z\,\mathbf d$. The membrane strain is that of (R5.1); the bending and
transverse shear strains are

\begin{equation*}
\kappa_{\alpha\beta} = \tfrac12\left( \mathbf a_\alpha \cdot \mathbf d_{,\beta} + \mathbf a_\beta \cdot \mathbf d_{,\alpha}
 + \mathbf a_{3,\alpha} \cdot \mathbf u_{,\beta} + \mathbf a_{3,\beta} \cdot \mathbf u_{,\alpha} \right),\qquad
\gamma_\alpha = \mathbf a_\alpha \cdot \mathbf d + \mathbf a_3 \cdot \mathbf u_{,\alpha},
\tag{R5.5}
\end{equation*}

with $\mathbf d_{,\alpha} = \boldsymbol\theta_{,\alpha} \times \mathbf a_3 + \boldsymbol\theta \times \mathbf a_{3,\alpha}$
and $\mathbf a_{3,\alpha}$ from the second derivatives of the map. On a flat plate
$\kappa_{xx} = \theta_{y,x}$, which is $-w_{,xx}$ when the shear vanishes, the sign of
(R5.2). All three strains vanish for a rigid-body motion
($\mathbf u = \boldsymbol\omega \times \mathbf x + \mathbf c$, $\boldsymbol\theta = \boldsymbol\omega$)
on any surface. They are taken to the local frame of section 2 and loaded through the
laminate's first-order section: A, B, D and the transverse shear stiffness
([R1](R1_shell_kinematics.md)).

The rotation about the normal, $\boldsymbol\theta \cdot \mathbf a_3$, does not move the
director. As in the finite elements ([R2](R2_flat_shells.md)) a penalty of
`drilling_factor` times $A_{66}$ ties it to the in-plane rotation of the surface,
$\tfrac12(\mathbf e_2 \cdot \mathbf u_{,1} - \mathbf e_1 \cdot \mathbf u_{,2})$, which keeps
exactly the six rigid-body modes. Three global rotations, rather than two about local
axes, let patches that meet at a kink share their control points' rotations.

The pure displacement form locks twice on thin shells at coarse spans: in transverse
shear, because $\gamma_\alpha$ of (R5.5) cannot vanish in bending, and in membrane, as in
section 3.1. Both strains are therefore $L^2$-projected on reduced spline spaces
{cite:p}`bouclier2012,bouclier2013`, one degree lower in the direction each strain
differentiates: the membrane strains on the spaces of (R5.3) and the covariant shear
strains on

\begin{equation*}
\gamma_s \in S^{p-1,\,p},\qquad \gamma_t \in S^{p,\,p-1}.
\tag{R5.6}
\end{equation*}

The projection keeps exactly the six rigid-body modes at degrees 2 to 4, flat and
doubly curved, and each of the two is needed: at R/t = 1000 on 8 × 8 spans of degree 3
the pinched hemisphere reads 0.70 with neither, 0.93 with the membrane projected
alone, 0.74 with the shear alone and 0.99 with both. `shear="standard"` and
`membrane="standard"` give the displacement form of either strain. The projection is
global over the patch, so the stiffness is dense, as for the Kirchhoff-Love patch.
Its boundary conditions act on the first row of control points only: a clamp holds the
six unknowns, and a symmetry plane holds the displacement along its normal and the
rotations about the other two axes.

Reissner-Mindlin patches are joined more simply ({py:class}`~shell_fem.ReissnerMindlinShell`).
Each control point carries its rotation vector in global components, so merging the
control points of a matched seam makes the displacement and the rotation continuous
together: the angle between the patches is held exactly at smooth seams, kinks and
T-junctions, and (R5.4) and its penalty are not needed.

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
`shell_fem.processing.isogeometric.kirchhoff_love`; {py:class}`~shell_fem.ReissnerMindlinPatch` and
{py:class}`~shell_fem.ReissnerMindlinSolution` in `shell_fem.processing.isogeometric.reissner_mindlin`
(a subclass that shares the spline basis, the frame, the loads and the constraints); {py:class}`~shell_fem.ParametricSurface` and
{py:class}`~shell_fem.KernelPatchSurface` (the geometry kernel's partition patch) in
{py:mod}`shell_fem.processing.isogeometric.surface`; {py:class}`~shell_fem.KirchhoffLoveShell` and {py:class}`~shell_fem.processing.isogeometric.multipatch.Seam` in
`shell_fem.processing.isogeometric.multipatch`; {py:class}`~shell_fem.KernelBladeShell` (one patch per kernel
partition: skin runs, spar caps stacked at their eccentricity, webs) and its shear-deformable
counterpart {py:class}`~shell_fem.KernelBladeReissnerMindlinShell` in
`shell_fem.processing.isogeometric.blade`; {py:class}`~shell_fem.ReissnerMindlinShell` beside
`KirchhoffLoveShell` in `multipatch`.

## 6. Limits

Seams need matching splines along them. `KernelBladeShell` takes one laminate per
partition (no ply drops along the span), no ribs and no tip closure. The projection is
global over each patch, so each patch's stiffness is dense. Degree 2 still shows membrane locking on thin curved shells at
coarse spans; degree 3 is the default. On the
thin pinched cylinder (R/t = 1000) it reads 0.85 on 8 × 8 spans and 0.97 on 16 × 16.

## 7. Verification

The Navier plate (exact at degree 3): [V2](../v/V2_plates.md); the obstacle course and
the locking sweep (`"iga3"`, `"iga4"`): [V3](../v/V3_shell_obstacle_course.md). Joined
patches: a plate split in two, a four-patch tube (bending and torsion against beam theory),
a kinked box against Bredt and a T-junction's rigid modes in
`tests/test_isogeometric_multipatch.py`; the blade against the curved Quad8 mesh in
[Example 34](../../examples/34_isogeometric_blade/): tip deflection within 0.1%, twist 1.4%
stiffer, because FSDT walls relax where the offset spar caps meet the webs
([bug log SO-006](../d/D6_bug_log.md#so-006)). With the caps centred the gap is 0.14%, and with the transverse
shear stiffened 100 times in the Quad8 model it is 0.3%.

The Reissner-Mindlin patch (`"iga3_rm"`): six exact rigid-body modes on a doubly curved
patch, the FSDT Navier plate within $10^{-4}$ at a/t = 10 and 100 and $10^{-3}$ at 1000 on
16 × 16 spans (and within $10^{-3}$ at a/t = 1000 on 4 × 4), a Timoshenko cantilever
and its resultants, the obstacle course at 8 × 8 spans of degree 3 (Scordelis-Lo
0.996, pinched hemisphere 0.993, twisted beam 0.998 and 1.000) and the locking sweep
below in `tests/test_isogeometric_reissner_mindlin.py`. Joined Reissner-Mindlin patches
repeat the Kirchhoff-Love cases without a penalty (split plate, four-patch tube within
1% of Timoshenko beam theory, kinked box within 1% of Bredt, six rigid modes of a
T-junction) in `tests/test_isogeometric_reissner_mindlin_multipatch.py`, and the blade
of [Example 34](../../examples/34_isogeometric_blade/) twists within 0.3% of the curved
Quad8 mesh, against 1.5% for the Kirchhoff-Love blade.

| `"iga3_rm"`, computed over converged at R/t = 10 / 100 / 1000 | 8 × 8 spans | 16 × 16 spans |
|---|---|---|
| Pinched hemisphere | 0.995 / 0.997 / 0.991 | 0.998 / 0.998 / 0.998 |
| Pinched cylinder | 0.950 / 0.982 / 0.853 | 0.978 / 0.997 / 0.965 |
| Scordelis-Lo roof | 0.999 / 0.997 / 1.000 | 1.000 / 0.997 / 1.000 |

The reference is the 48 × 48 curved Quad8 of the [V3](../v/V3_shell_obstacle_course.md)
locking sweep; the thick pinched cylinder has no converged Reissner-Mindlin value
under its point load ([V11](../v/V11_curvature_matrix.md)).

## 8. References

{cite:t}`kiendl2009`, {cite:t}`bouclier2012`, {cite:t}`bouclier2013`, {cite:t}`herrema2019`, {cite:t}`benson2010`,
{cite:t}`dornisch2013`.
