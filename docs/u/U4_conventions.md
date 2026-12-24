# U4 · Conventions, defaults and errors

## Conventions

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

## Defaults

| Setting | Default | Where to change it |
|---|---|---|
| Shell element of the mesh builders and Gmsh | `"quad8_curved"` (`FEAMesh.rectangular_plate` is a Quad4 helper) | `element=` |
| Material 0° axis | global x projected onto the element; along the span for blade models; on the kernel's mesh, the kernel's reference axis tangent (its laminate frame E), which is the span axis on a straight blade | `material_axis=` |
| Drilling stiffness | 0.001 of the membrane shear stiffness | `drilling_factor=` |
| Transverse shear correction (FSDT) | $k = 5/6$ | the constitutive model's `FSDTModel` |
| CLPT shear penalty on C0 elements | $1000 \sum_k \bar{\mathbf Q}_{s,k} h_k$ | the constitutive model's `CLPTModel` |
| Curved Quad8 integration | `"selective"`: membrane and shear 2 × 2, bending and drilling 3 × 3 | `integration=` |
| Tri6 membrane | `"mitc"` (tied, MITC6) | `membrane="standard"` |
| Curved MITC4 membrane | incompatible modes | `membrane="standard"` |
| Linear solver | sparse (SciPy) when installed, otherwise dense Cholesky | `linear_solver=` |
| Eigensolver | dense below 800 independent DOFs or without SciPy, Lanczos above | `method=`, `dense_limit=` |
| Buckling load factors | positive only | `signs="both"` |
| Newton solver | 10 equal steps to 1.0, tolerance 1e-6, at most 25 iterations a step, cut back to 0.001 of the first step | `n_steps=`, `load_factors=`, `tolerance=`, `max_iterations=`, `min_increment=` |
| Second-order membrane strains (nonlinear) | on for the quadratic elements, off for Tri3 and Quad4 | `second_order=` |
| Isogeometric patch | degree 3, membrane projected (B-bar) | `degree=`, `membrane=` |
| GCI safety factor | 1.25 | `safety_factor=` |

## Errors and warnings

| Raised | When |
|---|---|
| `SingularStiffnessError` | The constrained stiffness cannot be factorised: a free rigid-body mode or a mechanism. Check the supports. |
| `NonlinearConvergenceError` | A load increment cannot be brought to equilibrium even after cutting it back to `min_increment`; often a limit point under load control. Use displacement control. |
| `UnsupportedFeatureError` | An external solver deck cannot express a feature of the model (for example per-element moisture in Nastran). |
| `GmshUnavailableError` | The optional `gmsh` package is missing or cannot load. |
| `UnsupportedMeshError` | A Gmsh mesh holds cells other than Tri3, Tri6, Quad4 and Quad8. |
| `ValueError` | Inputs that cannot be right: a Kirchhoff-Love element given shear-deformable kinematics, a load with the wrong number of components, a zero rotation axis. |
| `UserWarning` | A flat element is warped (its nodes sit off its mean plane); refine, or use a curved element. |
