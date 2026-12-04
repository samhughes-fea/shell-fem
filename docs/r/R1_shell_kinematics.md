# R1 · Shell kinematics and generalised sections

## 1. Problem

The package offers four through-thickness theories (CLPT, FSDT, refined zig-zag and
layerwise) on every Mindlin-Reissner element. Rather than one element per theory,
each theory is written as a generalised section: a rule that maps a small set of
generalised strains of the reference surface to the strain at every height. This
document derives that form and the element stiffness built on it.

## 2. Definitions and assumptions

1. **Frame.** Each integration point has a local orthonormal frame
   $(\mathbf e_1, \mathbf e_2, \mathbf e_3)$, with $\mathbf e_3$ the shell normal and
   $\mathbf e_1$ the material axis projected on the shell. $x, y$ are measured along
   $\mathbf e_1, \mathbf e_2$ and $z$ along $\mathbf e_3$ from the reference surface.
2. **DOFs.** Every node carries $[u, v, w, \theta_x, \theta_y, \theta_z]$: three
   translations and three rotations, in global axes. Enriched theories add their
   amplitudes ([U4](../u/U4_conventions.md)).
3. **Assumption A1.** The normal stays straight (FSDT and CLPT) or follows a
   prescribed piecewise shape (RZT, layerwise); $w$ does not vary through the
   thickness, so there is no transverse normal strain.
4. **Assumption A2.** Strains and rotations are small (R8 lifts the rotation limit).
   Each ply is linear elastic and perfectly bonded.

## 3. Derivation

### 3.1 Displacements and strains

With the sign convention of the package, the rotations of the normal are
$\beta_x = \theta_y$ and $\beta_y = -\theta_x$, and the first-order displacement field is

\begin{equation*}
u(z) = u_0 + z\,\beta_x,\qquad v(z) = v_0 + z\,\beta_y,\qquad w(z) = w_0 .
\tag{R1.1}
\end{equation*}

Differentiating (R1.1) gives the membrane strains, curvatures and transverse shear strains

\begin{equation*}
\boldsymbol\varepsilon^0 = \begin{bmatrix} u_{0,x} \\ v_{0,y} \\ u_{0,y} + v_{0,x} \end{bmatrix},\quad
\boldsymbol\kappa = \begin{bmatrix} \beta_{x,x} \\ \beta_{y,y} \\ \beta_{x,y} + \beta_{y,x} \end{bmatrix},\quad
\boldsymbol\gamma = \begin{bmatrix} w_{,y} + \beta_y \\ w_{,x} + \beta_x \end{bmatrix},
\tag{R1.2}
\end{equation*}

so the in-plane strain at height $z$ is

\begin{equation*}
\boldsymbol\varepsilon(z) = \boldsymbol\varepsilon^0 + z\,\boldsymbol\kappa .
\tag{R1.3}
\end{equation*}

### 3.2 Generalised sections

Every theory is written in the same form,

\begin{equation*}
\boldsymbol\varepsilon(z) = \mathbf E(z)\,\mathbf e,\qquad \boldsymbol\gamma(z) = \mathbf G(z)\,\mathbf s ,
\tag{R1.4}
\end{equation*}

where $\mathbf e$ and $\mathbf s$ are the generalised in-plane and shear strains and
$\mathbf E(z)$, $\mathbf G(z)$ their interpolation through the thickness. For FSDT and
CLPT, $\mathbf e = [\boldsymbol\varepsilon^0; \boldsymbol\kappa]$,
$\mathbf E = [\mathbf I \;\; z\mathbf I]$ by (R1.3), $\mathbf s = \boldsymbol\gamma$ and
$\mathbf G = \mathbf I$. The refined zig-zag theory of {cite:t}`tessler2010` adds
$\phi(z)\boldsymbol\psi$ to (R1.1), with the zig-zag function $\phi$ built from the ply
shear moduli and the amplitudes $\boldsymbol\psi$ as extra nodal DOFs, which appends
$\boldsymbol\psi$ and its gradients to $\mathbf e$ and $\mathbf s$. The layerwise
theory does the same with one in-plane displacement per interface, optionally with
sub-layers inside each ply. Both have a condensed form, `condensed=True`, that removes
the extra DOFs and leaves a six-DOF section on the same mesh as FSDT: the refined
zig-zag ties $\boldsymbol\psi$ to the mean shear (shear stiffness $A_s = hG$), and the
layerwise model condenses its interface displacements out. They are the six-DOF
siblings, not substitutes for independent $\boldsymbol\psi$ on a thick cross-ply.

Substituting (R1.4) in the strain energy of the stack and integrating through the
thickness ply by ply gives

\begin{equation*}
U = \frac12 \int_A \left( \mathbf e^\mathsf{T} \mathbf C_{ee}\,\mathbf e + \mathbf s^\mathsf{T} \mathbf C_{ss}\,\mathbf s \right) dA,\qquad
\mathbf C_{ee} = \int_h \mathbf E^\mathsf{T} \bar{\mathbf Q}\,\mathbf E\,dz,\quad
\mathbf C_{ss} = \int_h \mathbf G^\mathsf{T} \bar{\mathbf Q}_s\,\mathbf G\,dz .
\tag{R1.5}
\end{equation*}

For FSDT, (R1.5) gives the ABD matrix and the shear stiffness

\begin{equation*}
\mathbf C_{ee} = \begin{bmatrix} \mathbf A & \mathbf B \\ \mathbf B & \mathbf D \end{bmatrix},\qquad
\mathbf C_{ss} = \mathbf A_s = k \sum_k \bar{\mathbf Q}_{s,k} h_k,\quad k = \tfrac56 .
\tag{R1.6}
\end{equation*}

CLPT has no shear energy. On the C0 elements of R2 and R3 its constraint
$\boldsymbol\gamma = \mathbf 0$ is imposed by a penalty,

\begin{equation*}
\mathbf A_s^{\mathrm{CLPT}} = 1000 \sum_k \bar{\mathbf Q}_{s,k} h_k ,
\tag{R1.7}
\end{equation*}

an approximation whose error is of the order of the ratio of shear to penalty
compliance; the discrete Kirchhoff elements of [R4](R4_discrete_kirchhoff.md) impose
it exactly instead.

### 3.3 Element stiffness

With shape functions interpolating the nodal DOFs, $\mathbf e = \mathbf B_e \mathbf u$
and $\mathbf s = \mathbf B_s \mathbf u$, and (R1.5) gives the element stiffness

\begin{equation*}
\mathbf K = \int_A \left( \mathbf B_e^\mathsf{T} \mathbf C_{ee} \mathbf B_e + \mathbf B_s^\mathsf{T} \mathbf C_{ss} \mathbf B_s \right) dA + \mathbf K_d .
\tag{R1.8}
\end{equation*}

The rotation $\theta_z$ about the normal has no stiffness in (R1.5). A drilling penalty
ties it to the in-plane rotation of the membrane,

\begin{equation*}
U_d = \frac12 \int_A k_d \left( \theta_z - \tfrac12 (v_{,x} - u_{,y}) \right)^2 dA,\qquad k_d = 10^{-3} A_{66},
\tag{R1.9}
\end{equation*}

which gives $\mathbf K_d$ in (R1.8) and removes the singularity of a flat mesh without
stiffening it measurably.

## 4. Algorithm

For each element: build the local frame at each integration point; evaluate
$\mathbf B_e$ and $\mathbf B_s$ (R2–R3 say how each element does); take the section
matrices $\mathbf C_{ee}$, $\mathbf C_{ss}$ from the kinematic model; integrate (R1.8)
with the element's rules; rotate from local to global DOFs.

## 5. Implementation

{py:class}`~shell_fem.ShellElement` (`shell_fem.pre_processing.element_library.shell`) owns the frame, the
section, the operators ({py:meth}`~shell_fem.ShellElement.strain_operators`, {py:meth}`~shell_fem.ShellElement.bending_B`, {py:meth}`~shell_fem.ShellElement.shear_B`, {py:meth}`~shell_fem.ShellElement.drilling_B`) and
{py:meth}`~shell_fem.ShellElement.stiffness_matrix`; the subclasses give the interpolation. The section matrices come
from the constitutive model's kinematic models (`FSDTModel`, `CLPTModel`,
`RefinedZigZagModel`, `LayerwiseModel`).

## 6. Limits

No transverse normal strain (A1): $\sigma_z$ comes from [R9](R9_stress_recovery.md) or
from layered solids. The penalty (R1.7) is not a Kirchhoff-Love element, and on curved
quadratic elements it locks ([U8](../u/U8_choosing_an_element.md)).

## 7. Verification

Six rigid-body modes and the patch tests: [V1](../v/V1_element_tests.md). Each theory
against Navier and Pagano: [V2](../v/V2_plates.md).

## 8. References

{cite:t}`tessler2010` for the refined zig-zag theory; the section integrals are those of
the constitutive model.
