# R12 · Free vibration, at rest, prestressed and spinning

## 1. Problem

Find the natural frequencies and mode shapes of a shell (or shell and solid) model
about its unloaded state, about a loaded one, or about steady rotation, on the supports a
static solve would use.

## 2. Definitions and assumptions

1. $\mathbf K_r$ is the reduced stiffness of (R6.2) and $\mathbf M_r = \mathbf T^\mathsf{T}
   \mathbf M \mathbf T$ the mass reduced on the same constraints.
2. Small vibration about a steady state found by a linear static solve. Its stresses
   enter through the geometric stiffness $\mathbf K_\sigma$ of [R7](R7_linear_buckling.md);
   its displacements do not move the mesh, except where §3 takes the steady state with
   large displacements.
3. Every element has a positive mass: shells through the density of their plies,
   layered solids through their plies' density on the three translations.

## 3. Derivation

**Inertia per unit area.** A shell's displacement at height $z$ is $\mathbf L(z)\,\mathbf d$
in its local DOFs $\mathbf d$ (the three translations, two rotations, drilling and any
enrichment amplitudes), so its kinetic energy per unit area is
$\tfrac12 \dot{\mathbf d}^\mathsf{T} \mathbf C \dot{\mathbf d}$ with

\begin{equation*}
\mathbf C = \int_{-t/2}^{t/2} \rho(z)\, \mathbf L(z)^\mathsf{T} \mathbf L(z)\, \mathrm dz .
\tag{R12.1}
\end{equation*}

$C_{11} = C_{22} = C_{33}$ is the areal density, $C_{44}$ and $C_{55}$ the rotary
inertia $\int \rho z^2\,\mathrm dz$, and the coupling terms vanish for a symmetric
laminate. The drilling rotation is given the sum of the two rotary inertias so that the
mass matrix is positive definite.

A curved element carries global DOFs, and the fibre at a node turns with that node's
director $\mathbf d_i$, as in its strains ([R3](R3_curved_shells.md)): the displacement is
$\sum_i N_i (\mathbf u_i + z\, \boldsymbol\theta_i \times \mathbf d_i)$. Its components in the
frame of the integration point take the place of $\mathbf L(z)\,\mathbf d$, and the drilling
rotation is the one about the normal there.

**Consistent mass.** With shape functions $N_i$ the element mass in local DOFs is

\begin{equation*}
\mathbf M_e = \int_A \mathbf N^\mathsf{T}\mathbf N \otimes \mathbf C \,\mathrm dA ,
\qquad (\mathbf M_e)_{ij} = \int_A N_i N_j\, \mathbf C \,\mathrm dA ,
\tag{R12.2}
\end{equation*}

turned to global axes by the element's transformation, $\mathbf T_e^\mathsf{T}\mathbf M_e\mathbf T_e$.

**Lumped mass.** The HRZ lumping {cite:p}`hinton1976` keeps the diagonal of (R12.2) and
scales it, one DOF kind $k$ at a time, so that the kind keeps its total:

\begin{equation*}
\bar M_{ii} = M_{ii}\, \frac{\sum_{a,b \in k} M_{ab}}{\sum_{a \in k} M_{aa}}, \qquad i \in k .
\tag{R12.3}
\end{equation*}

For a translation the numerator is the element's mass, so the lumped element carries
the same mass, and every term stays positive, also at the corner nodes of Quad8 and Tri6
where row sums go negative. Couplings between kinds are dropped.

**Eigenproblem.** Free harmonic motion $\mathbf u = \boldsymbol\phi\, e^{i\omega t}$ on the
reduced system gives

\begin{equation*}
\mathbf K_r\, \boldsymbol\phi = \omega^2\, \mathbf M_r\, \boldsymbol\phi ,
\tag{R12.4}
\end{equation*}

whose smallest $\omega^2$ are wanted. Each mode is scaled to $\boldsymbol\phi^\mathsf{T}
\mathbf M \boldsymbol\phi = 1$. With the rigid-body displacements $\mathbf r_j$ about the
origin, $\boldsymbol\phi^\mathsf{T}\mathbf M \mathbf r_j$ is the mode's participation in
direction $j$.

By the Rayleigh quotient, consistent mass gives an upper bound on each frequency of the
discrete model; lumped mass lowers the kinetic energy of short waves and usually gives
frequencies from below, which is what V9 shows.

### 3.1 About a loaded state

The second-order work of the prestress adds $\mathbf K_\sigma$ to the stiffness:

\begin{equation*}
(\mathbf K + \mathbf K_\sigma)_r\, \boldsymbol\phi = \omega^2\, \mathbf M_r\, \boldsymbol\phi .
\tag{R12.5}
\end{equation*}

Tension raises the frequencies. Compression lowers them, to zero at the load factor of
(R7.1).

### 3.2 In a spinning frame

The structure and its supports turn at the constant rate $\Omega$ about the unit vector
$\mathbf a$ through a fixed point. Seen from the frame that turns with it, a particle at
$\mathbf x$ from that point moves by $\mathbf u$ and has the velocity
$\dot{\mathbf u} + \Omega\, \mathbf a \times (\mathbf x + \mathbf u)$. With
$\mathbf W \mathbf v = \mathbf a \times \mathbf v$ the kinetic energy is

\begin{equation*}
\tfrac12 \int \rho \left( |\dot{\mathbf u}|^2
+ 2 \Omega\, \dot{\mathbf u} \cdot \mathbf W (\mathbf x + \mathbf u)
+ \Omega^2 |\mathbf W (\mathbf x + \mathbf u)|^2 \right) \mathrm dV ,
\end{equation*}

and Lagrange's equations give, besides the centrifugal load
$\rho \Omega^2 \mathbf W^\mathsf{T} \mathbf W \mathbf x$ of the steady state,

\begin{equation*}
\mathbf M \ddot{\mathbf u} + \Omega\, \mathbf G\, \dot{\mathbf u}
+ \left( \mathbf K + \mathbf K_{\sigma 0} + \Omega^2 (\mathbf K_{\sigma 1} - \mathbf S) \right) \mathbf u = \mathbf 0 .
\tag{R12.6}
\end{equation*}

$\mathbf K_{\sigma 1}$ is the geometric stiffness of the centrifugal load at 1 rad/s and
$\mathbf K_{\sigma 0}$ that of the loads that do not depend on the speed.

**Coriolis matrix.** $\mathbf G = 2 \int \rho\, \mathbf N^\mathsf{T} \mathbf W \mathbf N\, \mathrm dV$
is skew-symmetric. It is integrated through the thickness as (R12.1) is, with $\mathbf W$ between
the two factors, so rotary inertia and a laminate offset are in it. The drilling
rotation moves no mass and has no part in it.

**Spin softening.** $\mathbf S = \int \rho_A\, \mathbf N^\mathsf{T} \mathbf W^\mathsf{T} \mathbf W \mathbf N\, \mathrm dA$
acts on the mid-surface translations alone, with the areal density $\rho_A$ and the quadrature of the
centrifugal load: it is the rate at which that load grows as the structure moves
outwards. The match matters: turning a free body rigidly about the axis costs nothing,
and $\mathbf K_{\sigma 1} - \mathbf S$ gives that motion no stiffness only if both come from
the same load.

**Eigenproblem.** With $\mathbf u = \boldsymbol\phi\, e^{i \omega t}$, $\mathbf K_\Omega$ the bracket of
(R12.6) and $\mathbf v = \dot{\mathbf u}$, the problem is linear in $\omega$:

\begin{equation*}
\begin{bmatrix} \mathbf K_\Omega & \mathbf 0 \\ \mathbf 0 & \mathbf M \end{bmatrix} \mathbf x
= \omega\, \mathbf H\, \mathbf x , \qquad
\mathbf H = -i \begin{bmatrix} \Omega \mathbf G & \mathbf M \\ -\mathbf M & \mathbf 0 \end{bmatrix} , \qquad
\mathbf x = \begin{bmatrix} \boldsymbol\phi \\ i \omega \boldsymbol\phi \end{bmatrix} .
\tag{R12.7}
\end{equation*}

Both matrices are Hermitian. While $\mathbf K_\Omega$ is positive definite every
$\omega$ is therefore real, in pairs $\pm\omega$, and the structure is stable. Past a
critical speed or a buckling load it is not, and $\omega$ may be complex: a mode then
grows as $e^{-\operatorname{Im}(\omega) t}$, standing still if $\operatorname{Re}(\omega) = 0$
(divergence). Coriolis can also hold the structure stable there.

**Whirl.** The modes are complex: the points of the structure move on ellipses. The sense
of that motion about the axis is

\begin{equation*}
\chi = \frac{-i\, \boldsymbol\phi^\mathsf{H} \mathbf G \boldsymbol\phi}{2\, \boldsymbol\phi^\mathsf{H} \mathbf M \boldsymbol\phi} ,
\tag{R12.8}
\end{equation*}

1 where every point circles the axis the way the structure spins (forward), −1 the other
way (backward), 0 in a plane that holds the axis. To first order in $\Omega$ a frequency changes
by $-\chi \Omega$: forward modes are the slower ones seen from the structure.

**Two checks in closed form.** For a thin inextensible ring with $n$ waves, (R12.6) gives
$\omega = \sqrt{\omega_0^2 + \Omega^2 n^2 (n^2 - 1)^2 / (n^2 + 1)^2} \mp 2 n \Omega / (n^2 + 1)$,
Bryan's split {cite:p}`bryan1890` about a mean raised by the hoop tension. For a
shaft whose first bending frequencies at rest are $\omega_1$ and $\omega_2$ in its two planes,

\begin{equation*}
(\omega_1^2 - \Omega^2 - \omega^2)(\omega_2^2 - \Omega^2 - \omega^2) = 4 \Omega^2 \omega^2 ,
\tag{R12.9}
\end{equation*}

which has an imaginary root, a divergence, for $\Omega$ between $\omega_1$ and $\omega_2$.

**About the deformed shape.** (R12.6) holds the steady state's stresses, not its displacements
$\bar{\mathbf u}$. Where the rotation bends or untwists the structure, take $\bar{\mathbf u}$ from
the corotational equilibrium of [R8](R8_corotational.md) with the centrifugal load where the
structure has moved to:

\begin{equation*}
\mathbf f_\text{int}(\bar{\mathbf u}) = \mathbf f_0
+ \Omega^2 \left( \mathbf f_1 + \mathbf S\, \bar{\mathbf u} \right) ,
\tag{R12.10}
\end{equation*}

$\mathbf f_1$ being that load on the mesh at 1 rad/s and $\mathbf f_0$ the loads that do not
depend on the speed. $\mathbf S \bar{\mathbf u}$ is exact, since the load is linear in the position.
Small vibration about $\bar{\mathbf u}$ is (R12.6) with $\mathbf K + \mathbf K_\sigma$ replaced by the
symmetrised tangent $\partial \mathbf f_\text{int} / \partial \mathbf u$ at $\bar{\mathbf u}$. The element
matrices turn with the material: with $\mathbf R$ an element's best-fit rotation and
$\mathbf L$ that rotation on each of its translation and rotation triplets,

\begin{equation*}
\mathbf M_e = \mathbf L\, \mathbf M_e^0\, \mathbf L^\mathsf{T} , \qquad
\mathbf G_e(\mathbf a) = \mathbf L\, \mathbf G_e^0(\mathbf R^\mathsf{T} \mathbf a)\, \mathbf L^\mathsf{T} .
\tag{R12.11}
\end{equation*}

$\mathbf S$ acts on translations alone and the areal density goes with the material, so it does not
change.

**Added mass on whole sections.** A flow solution gives the water's kinetic energy for the motion of
a blade as a whole, as matrices $\mathbf A_w$ and $\mathbf A_q$ between points along its mid-chord line.
At each point the section is the cut of the shells by the plane across the span. With $\mathbf n$ the normal to the
chord and $a$ the distance from the point along the chord, its mean displacement $w$ and
rotation $q$ are the rigid motion closest to the cut's,

\begin{equation*}
\min_{w,\,q} \int \left( \mathbf n \cdot \mathbf u - w - a\, q \right)^2 |\mathrm d a| ,
\qquad
\mathbf M_a = \mathbf B_w^\mathsf{T} \mathbf A_w \mathbf B_w + \mathbf B_q^\mathsf{T} \mathbf A_q \mathbf B_q ,
\tag{R12.12}
\end{equation*}

with $\mathbf B_w$ and $\mathbf B_q$ the rows that read $w$ and $q$ off the nodes. Each part of a wall counts by its
width along the chord, so webs and side walls count nothing and the two skins of a closed section share
the water. A rigid motion is read exactly. $\mathbf M_a$ couples every node with every other, so it is kept
as the product in (R12.12) and applied to a vector at a time.

A thick section also moves water along its chord. With an added mass per unit span $m_e$ for that motion, an option, the
mass gains

\begin{equation*}
\mathbf B_v^\mathsf{T} \mathbf A_v \mathbf B_v , \qquad
(\mathbf A_v)_{ij} = \int m_e N_i N_j \,\mathrm dz , \qquad
v = \frac{\oint \mathbf c \cdot \mathbf u \,\mathrm ds}{\oint \mathrm ds} + \bar h\, q ,
\tag{R12.13}
\end{equation*}

where $\mathbf c$ is the unit vector along the chord, $s$ runs over all walls of the cut, webs included, $\bar h$ is their mean
height above the chord line and $N_i$ are linear between the points. The term in $q$ takes the mean to the mid-chord point, so a
rigid motion is again read exactly.

## 4. Algorithm

Assemble $\mathbf K$ and $\mathbf M$ (consistent or lumped), add the strip-heave added
mass when one is passed, reduce both on the constraints, solve (R12.4) densely below 800
independent DOFs (or without SciPy) and by shift-invert Lanczos above, mass-normalise and
expand the modes with (R6.1), then compute participation and per-element modal strain
energy. About a loaded state, add $\mathbf K_\sigma$ of the given static solution first and
stop if the sum has a negative eigenvalue (counted from the pivots of a symmetric
elimination).

For a spinning structure: solve the static problem for the centrifugal load at 1 rad/s and
for the steady loads on one factorisation; assemble the matrices of (R12.6) once and
reduce them; at each speed form $\mathbf K_\Omega$ and find the eigenvalues of (R12.7)
nearest a shift $\sigma$ (0 by default) from those of its shift-inverted operator, densely
below 400 independent DOFs and by Arnoldi iteration above. Each application costs one solve with
$\mathbf K_\Omega + i \sigma \Omega \mathbf G - \sigma^2 \mathbf M$, since the second block row of (R12.7) eliminates $\mathbf v$.

With `steady_state="nonlinear"`: solve (R12.10) by Newton's method at each speed, starting
from the last speed's solution and halving the step in $\Omega^2$ if it does not converge; then assemble
the tangent and (R12.11) at that state and find the eigenvalues as above. Each speed costs a nonlinear
solve and an assembly.

## 5. Implementation

{py:func}`~shell_fem.vibration_modes`, returning {py:class}`~shell_fem.VibrationModes`;
the stages `AssembleMassMatrix` (with `matrix="lumped"` for (R12.3), `hrz_lumped`) and
`SolveVibrationEigenproblem` in `processing.vibration`. `vibration_modes(prestress=)` for
(R12.5) and `vibration_modes(added_mass=)` with {py:class}`~shell_fem.SectionAddedMass` for (R12.12) and (R12.13). {py:func}`~shell_fem.rotating_modes` and {py:func}`~shell_fem.campbell_diagram` for
(R12.6) to (R12.8), returning {py:class}`~shell_fem.RotatingModes`; the stages
`AssembleRotatingSystem`, `DeformedRotatingSystem` for (R12.10) and (R12.11), and `gyroscopic_eigenpairs` in `processing.vibration.rotating`, on the elements'
`gyroscopic_matrix` and `spin_softening_matrix`.

## 6. Limits

No damping; the strip-heave added mass is a strip theory with no end or free-surface
effects. Lumped mass drops the offset coupling of an unsymmetric laminate.

**One density cannot serve both heave and pitch.** With $b$ the half chord, unit heave of a flat
plate gives the potential jump $2\sqrt{b^2 - x^2}$ and unit pitch rate gives $x\sqrt{b^2 - x^2}$, so the
water's exact two-dimensional coefficients per unit span are $\rho\pi b^2$ and $\rho\pi b^4/8$. A mass
$\mu(x)$ across the chord has the pitch inertia $\int \mu x^2\,\mathrm dx$:

| Mass across the chord | Heave mass | Pitch inertia | Over the exact value |
|---|---|---|---|
| Even, $\mu = \rho\pi b/2$ (this model) | $\rho\pi b^2$ | $\rho\pi b^4/3$ | 8/3 |
| As the heave pressure, $\mu = 2\rho\sqrt{b^2 - x^2}$ | $\rho\pi b^2$ | $\rho\pi b^4/4$ | 2 |

Following the heave pressure is therefore not enough: twist needs a term of its own, or a pressure
that couples the points of the chord. With the even density, 3/8 of it gives the exact pitch inertia, for the
twisting modes only. Every shell carries the density, so a closed section, whose two skins share
the water, takes half of it on each. A tapered blade would need a value per element. These limits are kept in
[issue 220](https://github.com/samhughes-fea/shell-fem/issues/220); V9 measures them.

**The added mass on whole sections (R12.12) sees two motions of a section.** It is for smooth outlines at least
five chords long whose sections keep their shape. A plate that bends across its chord, or a skin panel that
vibrates on its own, moves water that it leaves out, so those modes read high. It is as good as the
matrices it is given: a flat plate's pitch inertia is too large for a thick section. An
ellipse of thickness ratio $\tau$ has $(1 - \tau^2)^2$ of it, and a circle none.

**The edgewise term (R12.13) is a strip theory.** It leaves out the flow round the tip and, for a section that is not
symmetric, the coupling of edgewise motion with heave and pitch. It covers the span from the first point to the last, so points that
stop short of the tip leave some water out.

By default the steady state is linear: the structure vibrates about the shape of its mesh. A thin
plate set at an angle to the plane of rotation untwists enough to matter (V9), and so would a very
flexible blade: use `steady_state="nonlinear"` there. That one has the limits of
[R8](R8_corotational.md): no hygrothermal loads, small strains within each element, and
constraints that hold the nodes at zero. In the linear one the
geometric stiffness is that of the membrane resultants only. In both the
centrifugal load and the spin softening act at the reference surface, so the moment of a
laminate offset is left out of both. A spinning model takes shells only, about one fixed axis
through supports that turn with it: no shaft, bearings or stationary supports.

## 7. Verification

Plates and a cylinder against {cite:t}`leissa1969`, {cite:t}`leissa1973plates`, the
Navier series and Sanders' shell equations; a spinning ring, rotating beams, a spinning
box and CalculiX for the spinning frame: [V9](../v/V9_vibration.md).

## 8. References

{cite:t}`hinton1976` for the lumping; {cite:t}`bryan1890` for the ring; the reference frequencies are cited in V9.
