# R10 · Beam section properties from a shell model

## 1. Problem

Read the stiffness of a blade section as a beam (the classical 4 × 4, the Timoshenko
6 × 6 with its couplings and the Timoshenko-Vlasov 7 × 7 with warping), and its shear,
tension and mass centres, from a shell model of a prismatic segment, as a reference for
thin-wall section models.

## 2. Definitions and assumptions

1. The beam axis is $z$; the beam strains are
   $\boldsymbol\epsilon = [\gamma_x, \gamma_y, \varepsilon, \kappa_x, \kappa_y, \kappa_z]$ and the
   section forces $\mathbf f = [F_x, F_y, N, M_x, M_y, M_z]$, in the BeamDyn / windIO order,
   about a reference point.
2. $\gamma_x = u_x' - \theta_y$ and $\gamma_y = u_y' + \theta_x$.
3. **Assumption.** The segment is prismatic over the measuring range, long enough for the
   end effects of warping restraint to die out before the middle fifth.

## 3. Derivation

The section obeys $\mathbf f = \mathbf K_6\,\boldsymbol\epsilon$. The segment is clamped at
the root and loaded through a rigid tip section; two distributing links measure the mean
section translation and rotation at the ends of the measuring range $[z_1, z_2]$, and
their differences give the beam strains. Axial force and moments are constant along a
cantilever, so each gives one column of the compliance directly,

\begin{equation*}
\mathbf K_6^{-1}\,\mathbf f_j = \boldsymbol\epsilon_j ,
\tag{R10.1}
\end{equation*}

for unit load $j$. A tip shear force adds a bending moment that varies along the span;
its bending strain is subtracted, and the shear strain is the slope of the axis minus the
section rotation, averaged over the range. The 4 × 4 is (R10.1) with the shear forces
free. The section rotation of a Timoshenko beam is a definition, since shear warps the
section: the default takes the axial-stiffness-weighted least-squares rotation, the one
that does work with the bending moment. With `warping=True` the bimoment and the warping
stiffness $E\Gamma$ are fitted from the twist along the segment, giving the 7 × 7.

## 4. Algorithm

Build the links; solve six unit load cases on one factorisation; measure the strains
over the range; assemble and invert the compliance; locate the shear and tension centres
from the couplings; integrate the mass.

## 5. Implementation

{py:func}`~shell_fem.beam_section_properties`, {py:class}`~shell_fem.BeamSectionProperties` and {py:func}`~shell_fem.transform_beam_stiffness` in
`shell_fem.post_processing.beam_section_properties`.

## 6. Limits

About 8 chords of prismatic segment for uncoupled layups and 12 for bend-twist coupled
caps. With no ribs the measured GJ includes some section distortion; `end_ribs=0.2` holds
the end fifths rigid in their plane and gives the Saint-Venant GJ. The shear stiffness
depends on the chosen section rotation ([U7](../u/U7_limitations.md)).

## 7. Verification

A thin tube against closed-form EA, EI and GJ, and the IEA 15 MW blade against PreComp
and the published data: [V6](../v/V6_blades.md).

## 8. References

The 6 × 6 convention is that of the windIO ontology; no further reference.
