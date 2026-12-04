# U10 · Conventions

| Item | Convention |
|---|---|
| Units | Any consistent set. The default material library is SI (Pa, m, 1/K). |
| Material axes | 1 = fibre, 2 = in-plane transverse, 3 = thickness. 3D Voigt order is [11, 22, 33, 23, 13, 12]. |
| Ply angle | Degrees, counter-clockwise about the element normal from the element's material axis (by default global X projected onto the element plane; set with `material_axis`). |
| Stacking | Plies are listed bottom to top. z is measured from the reference surface, which is the mid-plane unless the laminate has an `offset`. |
| DOFs | Six per node: [u, v, w, θx, θy, θz], with u = u0 + z·θy and v = v0 − z·θx. Full RZT adds 2 zig-zag amplitudes per node and layerwise 2 per internal interface; fix them with `EnrichedDOF.X / Y / ALL`. |
| Shear vectors | [γyz, γxz] in global axes and [γ23, γ13] in material axes, so Q_s = diag(G23, G13). |
| Pressure | Positive pressure acts along the element normal (counter-clockwise node order). |
| Blade axes | z is the span, x the chord (leading to trailing edge) and y the thickness, with the pitch axis at x = 0. |
| Beam stiffness | The 6 × 6 is in the BeamDyn / windIO order [Fx, Fy, N, Mx, My, Mz], about the reference point, with γx = u_x′ − θy and γy = u_y′ + θx. |

## Theory notes

- **Q̄ transform.** `Q̄ = T⁻¹ Q R T R⁻¹`, where R is the Reuter matrix. The tests check it
  against the Tsai–Pagano invariant form at every angle.
- **Generalised sections.** Every theory is written as ε(z) = E(z)·e and γ(z) = G(z)·s,
  with section matrices ∫EᵀQ̄E dz and ∫GᵀQ̄sG dz, so all theories share one element
  formulation.
- **Constraints.** Fixed DOFs, skew supports and multi-point constraints
  u_s = Σ c_i u_i + c0 are eliminated with U = T U_r + g. A free rigid-body mode raises
  `SingularStiffnessError`, detected from the factorisation pivots.
