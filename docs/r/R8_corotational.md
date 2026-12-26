# R8 · Geometric nonlinearity: corotational shells and Newton's method

## 1. Problem

Follow a shell through large displacements and rotations, with small strains, for every
element of the library without writing a nonlinear version of each. The
element-independent corotational (EICR) formulation of {cite:t}`rankin1986` and
{cite:t}`felippa2005` does this: each element keeps its linear stiffness and is carried
through the rigid part of its motion by a frame that follows it.

## 2. Definitions and assumptions

1. $\mathbf X_a$ and $\mathbf x_a$ are the undeformed and current positions of the nodes
   of one element; a tilde marks positions measured from the node centroid.
   $\mathbf R_a$ is the rotation matrix of node $a$.
2. Rotations are updated by spatial spins, $\mathbf R \leftarrow \exp(\mathbf S(\Delta\boldsymbol\theta))\,\mathbf R$,
   with $\mathbf S(\mathbf v)\mathbf w = \mathbf v \times \mathbf w$, so increments are in
   global axes like the linear rotation DOFs.
3. **Assumption.** Strains are small within each element; rotations and displacements
   are unlimited. Loads are dead: they keep their undeformed direction and size.

## 3. Derivation

### 3.1 The element frame and the deformational DOFs

The frame of the element is the best-fit rotation of its nodes,

\begin{equation*}
\mathbf R_r = \arg\min_{\mathbf R} \sum_a \left| \mathbf R^\mathsf{T} \tilde{\mathbf x}_a - \tilde{\mathbf X}_a \right|^2 ,
\tag{R8.1}
\end{equation*}

found by polar decomposition; it is independent of node numbering and works for curved
and quadratic elements. Removing it leaves the deformational translations and rotations

\begin{equation*}
\mathbf u_a' = \mathbf R_r^\mathsf{T} \tilde{\mathbf x}_a - \tilde{\mathbf X}_a,\qquad
\mathbf t_a' = \log\left(\mathbf R_r^\mathsf{T} \mathbf R_a\right),
\tag{R8.2}
\end{equation*}

on which the element's linear stiffness acts, $\mathbf f' = \mathbf K \mathbf d'$, with
$\mathbf d'$ stacking $[\mathbf u_a', \mathbf t_a']$.

### 3.2 Internal force and consistent tangent

The global internal force is

\begin{equation*}
\mathbf f = \mathbf P^\mathsf{T} \boldsymbol\Lambda \mathbf H^\mathsf{T} \mathbf f' ,
\tag{R8.3}
\end{equation*}

where $\boldsymbol\Lambda$ rotates each 3-vector by $\mathbf R_r$, $\mathbf H$ maps spins to
rotation-vector increments (identity on translations) and $\mathbf P$ is the projector
that removes the rigid motion from a displacement increment. Differentiating (R8.3)
gives the consistent tangent

\begin{equation*}
\mathbf K_T = \mathbf P^\mathsf{T} \boldsymbol\Lambda \mathbf H^\mathsf{T} \mathbf K \mathbf H \boldsymbol\Lambda^\mathsf{T} \mathbf P
- \mathbf P^\mathsf{T} \mathbf F_{nm} \mathbf G
+ \mathbf P^\mathsf{T} \boldsymbol\Lambda \mathbf L \boldsymbol\Lambda^\mathsf{T} \mathbf P
+ \frac{\partial \mathbf P^\mathsf{T}}{\partial \mathbf d}\,\mathbf g ,
\tag{R8.4}
\end{equation*}

the material part, the rotation of the element frame ($\mathbf G$ is the spin of the
best-fit frame per unit node motion), the variation of $\mathbf H$ under the nodal
moments, and the variation of the projector. $\mathbf K_T$ is not symmetric away from
equilibrium.

### 3.3 Second-order strains within quadratic elements

The frame removes the rotation of the element as a whole but not the rotation within it,
which a quadratic element bent into an arc reads as membrane strain. The in-plane
Green-Lagrange terms of the deformational translations are added,

\begin{equation*}
\varepsilon_{xx} \mathrel{+}= \tfrac12\,\mathbf u_{,x} \cdot \mathbf u_{,x},\qquad
\varepsilon_{yy} \mathrel{+}= \tfrac12\,\mathbf u_{,y} \cdot \mathbf u_{,y},\qquad
\gamma_{xy} \mathrel{+}= \mathbf u_{,x} \cdot \mathbf u_{,y} .
\tag{R8.5}
\end{equation*}

On a prestressed but undeformed element the tangent of (R8.5) is the geometric
stiffness of [R7](R7_linear_buckling.md), so Newton's tangent and linear buckling agree
at the start of a path. Tri3 and Quad4 go without (R8.5): they have no rotation within
them to correct, and the terms lock a bilinear membrane.

### 3.4 Newton's method

Each load increment is iterated to equilibrium on the constraint elimination of (R6.1),

\begin{equation*}
\mathbf T^\mathsf{T} \left( \lambda \mathbf F - \mathbf f_{\mathrm{int}}(\mathbf U) \right) = \mathbf 0,\qquad
\mathbf U = \mathbf T \mathbf q + \lambda \mathbf g ,
\tag{R8.6}
\end{equation*}

with the tangent (R8.4) assembled over all elements. Prescribed values scale with the
load factor, which gives displacement control.

### 3.5 Imperfections from buckling modes

A perfect shell stays on its fundamental path through a bifurcation, so a collapse
analysis starts from a slightly imperfect one. The imperfection is a weighted sum of
linear buckling modes $\boldsymbol\phi_k$ [R7](R7_linear_buckling.md), scaled so that
the largest node offset is a fraction $\alpha$ of the wall thickness $t$:

\begin{equation*}
\mathbf x_a = \mathbf X_a + s \sum_k w_k \boldsymbol\phi_k(a),\qquad
s = \frac{\alpha\, t}{\max_a \left| \sum_k w_k \boldsymbol\phi_k(a) \right|} .
\tag{R8.7}
\end{equation*}

The elements are rebuilt on the moved nodes, so the imperfection carries no stress;
nodal directors turn by the same scaled mode rotations. The weights are given or drawn
from a seeded normal generator, so a perturbation is reproducible. Without a stated
$t$, the thickness is the thinnest laminate round the node where the offset peaks.
For a first-mode imperfection of amplitude $w_0$ on a plate whose prebuckling state is
pure membrane, the deflection grows as $w / w_0 = 1/(1 - P/P_{cr})$ while membrane
stretching is small ({cite:t}`timoshenko1961`).

### 3.6 Arc length

Load control fails at a limit point, where $\mathbf K_T$ turns singular, and
displacement control fails where the controlled displacement turns back (snap-back).
The arc-length method makes $\lambda$ an unknown and bounds the size of each
increment instead ({cite:t}`crisfield1981`). On the reduced coordinates, with Crisfield's
cylindrical constraint,

\begin{equation*}
\mathbf r(\mathbf q, \lambda) = \mathbf T^\mathsf{T}\left(\lambda \mathbf F - \mathbf f_{\mathrm{int}}\right) = \mathbf 0,
\qquad
\Delta\mathbf q^\mathsf{T} \Delta\mathbf q = \Delta s^2 .
\tag{R8.8}
\end{equation*}

Each iteration solves the reduced tangent twice with one factorisation,
$\mathbf K_r \delta\mathbf q_r = \mathbf r$ and
$\mathbf K_r \delta\mathbf q_F = \mathbf p$ with
$\mathbf p = \mathbf T^\mathsf{T}(\mathbf F - \mathbf K_T \mathbf g)$ (prescribed values
scale with $\lambda$), and takes $\delta\lambda$ from the quadratic
$|\Delta\mathbf q + \delta\mathbf q_r + \delta\lambda\, \delta\mathbf q_F|^2 = \Delta s^2$,
choosing the root whose new increment turns least from the current one. The predictor
moves along $\delta\mathbf q_F$ with the sign of its projection on the previous
increment ({cite:t}`feng1995`), which follows snap-back as well as snap-through.

After each converged step the factorisation of $\mathbf K_r$ gives the sign of its
determinant and, when no off-diagonal pivot was taken, its number of negative pivots,
which for a symmetric tangent is its number of negative eigenvalues. A change between
two steps is a critical point: a limit point if $\lambda$ turns there (refined by a
parabola through three steps), a bifurcation otherwise (refined by interpolating the
eigenvalue of $\tfrac12(\mathbf K_r + \mathbf K_r^\mathsf{T})$ nearest zero between the two
steps).

### 3.7 Follower pressure

A pressure that acts along the current normal on the current area does work that
depends on the displacement. With the element surface interpolated from the current
node positions, $\mathbf x(\xi,\eta) = \sum_a N_a \mathbf x_a$, the nodal forces and
their derivative, the load stiffness, are

\begin{equation*}
\mathbf f_a = \int p\, N_a\, (\mathbf x_{,\xi} \times \mathbf x_{,\eta})\, d\xi\, d\eta,
\qquad
\mathbf K_{p,ab} = \frac{\partial \mathbf f_a}{\partial \mathbf x_b}
= \int p\, N_a \left( N_{b,\eta}\, \mathbf S(\mathbf x_{,\xi}) - N_{b,\xi}\, \mathbf S(\mathbf x_{,\eta}) \right) d\xi\, d\eta ,
\tag{R8.9}
\end{equation*}

with $\mathbf S(\mathbf v)$ the cross-product matrix. The residual becomes
$\mathbf T^\mathsf{T}(\lambda(\mathbf F + \mathbf f_p(\mathbf U)) - \mathbf f_{\mathrm{int}})$ and the
tangent $\mathbf K_T - \lambda \mathbf K_p$. $\mathbf K_p$ is not symmetric element by
element (it is for a closed surface or one with held edges, where the pressure is
conservative), so the solves use a general LU. A pressure field is evaluated at the
undeformed load points, so it moves with the material. On the undeformed mesh the
force equals the dead pressure's load for every element with an isoparametric surface;
the flat Quad8 integrates the dead pressure on its projected plane instead.

## 4. Algorithm

Step the load factor to each target; at each increment iterate (R8.6) with the
consistent tangent; on failure to converge in `max_iterations`, cut the increment back
(down to `min_increment` of the first step); after easy steps grow it again by 1.5.
Update positions additively and rotations by the exponential map.

Arc length: size the first arc so that the predictor gives `initial_load_factor`; step
with (R8.8); halve the arc after a failure, otherwise scale it by
$\sqrt{N_{\mathrm{target}}/N}$ (between 0.5 and 2) within `min_arc` and `max_arc` times
the first; stop at `max_steps`, a load-factor or displacement bound, or after
`stop_after_limits` turns in load.

## 5. Implementation

{py:class}`~shell_fem.GeometricNonlinearRunner` and {py:class}`~shell_fem.NonlinearStaticResults`; the stages {py:class}`~shell_fem.AssembleTangentSystem`
and {py:class}`~shell_fem.NewtonEquilibrium` in `shell_fem.processing.nonlinear.operations`; the
corotational kernel in `shell_fem.processing.nonlinear.corotational` (all elements of one
type evaluated together); finite rotations in `shell_fem.processing.nonlinear.rotations`. Imperfections:
{py:class}`~shell_fem.ModalImperfection` (a stage that returns the perturbed mesh and an
{py:class}`~shell_fem.Imperfection` record) in `shell_fem.processing.nonlinear.imperfections`;
the runner takes one as `imperfection=` and lists the record in its results. Arc length:
{py:class}`~shell_fem.ArcLengthRunner`, {py:class}`~shell_fem.ArcLengthResults` and
{py:class}`~shell_fem.CriticalPoint`, over the stage {py:class}`~shell_fem.ArcLengthEquilibrium`
in `shell_fem.processing.nonlinear.arc_length`. Follower pressure:
{py:class}`~shell_fem.AssembleFollowerPressure` (all elements of one type together),
switched on in either runner with `pressure="follower"`.

## 6. Limits

Loads are dead except a pressure under `pressure="follower"`, which acts on
translations only. Under load control the Newton runner stops at a limit point; the arc-length runner follows it. The negative
pivot count is the tangent's inertia only when SuperLU takes no off-diagonal pivot;
otherwise critical points come from the determinant sign alone. Hygrothermal and centrifugal
loads (except in {py:func}`~shell_fem.rotating_modes`), layered solids and enriched kinematics are refused with a clear error.

## 7. Verification

The tangent against finite differences, and five large-rotation benchmarks against
closed forms and published paths: [V5](../v/V5_nonlinear.md).

## 8. References

{cite:t}`rankin1986`, {cite:t}`felippa2005`, {cite:t}`crisfield1981`, {cite:t}`feng1995`,
{cite:t}`timoshenko1961`.
