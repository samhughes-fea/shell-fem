# R9 · Stress recovery through the thickness

## 1. Problem

The shell gives generalised strains of its reference surface. A ply check needs the
stress in every ply in fibre axes, and a delamination check needs the transverse shear
and normal stresses, which the shell kinematics leave out or make discontinuous.

## 2. Definitions and assumptions

1. $\mathbf e$ and $\mathbf s$ are the generalised strains of (R1.4) at a sampling point.
2. $\boldsymbol\varepsilon^{ht}(z)$ is the free hygrothermal strain of the ply at $z$, from a
   state linear through the laminate or from a polynomial in each ply (temperature,
   moisture and eigenstrain).
3. **Assumption.** For equilibrium recovery, the hygrothermal state is constant within
   each element.

## 3. Derivation

### 3.1 Constitutive (exact) recovery

From (R1.4), the in-plane stress of ply $k$ at height $z$ is

\begin{equation*}
\boldsymbol\sigma_{xy}(z) = \bar{\mathbf Q}_k \left( \mathbf E(z)\,\mathbf e - \boldsymbol\varepsilon^{ht}(z) \right),
\tag{R9.1}
\end{equation*}

and is rotated to fibre axes for the failure criteria. The transverse shear stress is
$\bar{\mathbf Q}_{s,k} \mathbf G(z) \mathbf s$ for the enriched theories and otherwise
follows the kinematic model's profile (parabolic for CLPT and FSDT).

### 3.2 Equilibrium recovery

Integrating the 3D equilibrium equations through the thickness from the bottom face
$z_b$ recovers the transverse stresses from the in-plane stress gradients,

\begin{equation*}
\tau_{xz}(z) = -\int_{z_b}^{z} \left( \sigma_{x,x} + \tau_{xy,y} \right) dz',\qquad
\tau_{yz}(z) = -\int_{z_b}^{z} \left( \tau_{xy,x} + \sigma_{y,y} \right) dz',
\tag{R9.2}
\end{equation*}

\begin{equation*}
\sigma_z(z) = \sigma_z(z_b) - \int_{z_b}^{z} \left( \tau_{xz,x} + \tau_{yz,y} \right) dz' .
\tag{R9.3}
\end{equation*}

With (R9.1), the gradients follow from the derivatives of $\mathbf e$. A low-order
element has no usable second derivatives of its own, so the strains are smoothed to the
nodes by superconvergent patch recovery {cite:p}`zienkiewicz1992`, differentiated with
the shape functions, smoothed again and differentiated a second time. The profiles are
exact polynomials in $z$ (quadratic shear, cubic normal stress per ply), continuous
across every interface. The face conditions close (R9.2)–(R9.3): zero shear traction on
both faces and $\sigma_z$ equal to the applied pressure on the loaded face; the small
residual left at the far face is removed by a linear correction through the thickness.

## 4. Algorithm

Exact: evaluate (R9.1) at the requested points. Equilibrium: smooth and differentiate
the strains twice; integrate (R9.2)–(R9.3) analytically through each ply; correct to the
face conditions; check each interface against a delamination criterion.

## 5. Implementation

{py:class}`~shell_fem.ExactStressRecoverer` (`processing.static.results.stress_recovery`),
{py:class}`~shell_fem.EquilibriumStressRecoverer` and {py:class}`~shell_fem.InterfaceCheck` (`processing.static.results.equilibrium`),
{py:func}`~shell_fem.ply_stack_stress_strain` and {py:class}`~shell_fem.ResultsExtractor`.

## 6. Limits

Equilibrium recovery is least accurate right at supports and free edges, where it falls
back on the element shear force, and ignores hygrothermal gradients within an element.

## 7. Verification

Against Pagano's exact solution, and against a hand solution for a temperature per ply:
[V2](../v/V2_plates.md).

## 8. References

{cite:t}`zienkiewicz1992`.
