# R12 · Free vibration

## 1. Problem

Find the natural frequencies and mode shapes of a shell (or shell and solid) model
about its unloaded state, on the supports a static solve would use.

## 2. Definitions and assumptions

1. $\mathbf K_r$ is the reduced stiffness of (R6.2) and $\mathbf M_r = \mathbf T^\mathsf{T}
   \mathbf M \mathbf T$ the mass reduced on the same constraints.
2. Small vibration about the unloaded state: no prestress enters, so the frequencies of
   a loaded or spinning structure need its geometric stiffness added by the caller.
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

## 4. Algorithm

Assemble $\mathbf K$ and $\mathbf M$ (consistent or lumped), add the strip-heave added
mass when one is passed, reduce both on the constraints, solve (R12.4) densely below 800
independent DOFs (or without SciPy) and by shift-invert Lanczos above, mass-normalise and
expand the modes with (R6.1), then compute participation and per-element modal strain
energy.

## 5. Implementation

{py:func}`~shell_fem.vibration_modes`, returning {py:class}`~shell_fem.VibrationModes`;
the stages `AssembleMassMatrix` (with `matrix="lumped"` for (R12.3), `hrz_lumped`) and
`SolveVibrationEigenproblem` in `processing.vibration`.

## 6. Limits

No prestress or spin softening; no damping; the strip-heave added mass is a strip
theory with no end or free-surface effects. Lumped mass drops the offset coupling of an
unsymmetric laminate.

## 7. Verification

Plates and a cylinder against {cite:t}`leissa1969`, {cite:t}`leissa1973plates`, the
Navier series and Sanders' shell equations: [V9](../v/V9_vibration.md).

## 8. References

{cite:t}`hinton1976` for the lumping; the reference frequencies are cited in V9.
