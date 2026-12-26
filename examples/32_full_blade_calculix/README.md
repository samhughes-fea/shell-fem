# 32 · The full blade against CalculiX

The full blade of [Example 29](../29_full_blade_loading/), through the native solver
and through CalculiX, for every load case: deflection, twist, every node's
displacement, spar-cap fibre stress and the ULS linear buckling factors and modes.
[Example 25](../25_blade_calculix_crosscheck/) does the same for statics on a blade
segment; this one covers the whole blade on the kernel's curved mesh, and buckling.

![Flapwise and edgewise deflection and twist along the span for every load case, native lines against CalculiX circles; ULS spar-cap fibre stress along the span; and the first ULS buckling mode on the suction side from each solver](figures/full_blade_calculix.png)

## The model

| Item | Value |
|---|---|
| Blade | Example 29: 10 m, NACA 0030 to 0015, chord 1.0 m to 0.4 m, twist 10° to 0, box spar (carbon caps, two glass webs) and a tip closure |
| Mesh | The geometry kernel's curved second-order mesh at h = 0.2 m: 3144 curved Quad8 and Tri6 elements, 9017 nodes, 54,102 DOFs |
| Support | Root clamped |
| Loads | aero (flapwise force, edgewise drag, nose-down pitching moment per unit span), gravity (edgewise), rotation (2 rad/s), and ULS = 1.35 aero + 1.1 gravity + 1.0 rotation as one load case |
| CalculiX | The same mesh node for node, as S8R and S6 composite shells, which CalculiX expands into C3D20R and C3D15 bricks with the plies inside |

```bash
apt install calculix-ccx    # ccx on the PATH
python examples/32_full_blade_calculix/full_blade_calculix.py
```

Without `ccx` the script says so and stops. It takes about four minutes.

## How it is run

Each case is one `AnalysisModel`. The ULS model also asks for the four lowest buckling
modes, and monitors one spar-cap element per 0.2 m of span on each side for ply
stresses:

```python
model = AnalysisModel(b.mesh, clamp_root(b), uls, title="full_blade_ULS",
                      monitor_elements=caps, buckling_modes=4)
native = NativePythonKernelAdapter().run(model)     # LinearBucklingRunner for the modes
ccx = CalculiXKernelAdapter(work_dir=...).run(model)  # a *STATIC job, then a *BUCKLE job
native.buckling_factors, ccx.buckling_factors, ccx.buckling_shapes[0]
```

The aero tractions go to CalculiX as the consistent nodal forces of the native
elements, and gravity and rotation as `GRAV` and `CENTRIF`, which CalculiX integrates
over the bricks. Deflection and twist come from the node translations of each mesh section
(the mean, and the least-squares rotation about the span axis), because CalculiX does not
print shell rotations. Mode shapes are compared by the modal assurance criterion (MAC)
of the node translations.

## Results

| Case | Tip flap, native / CalculiX (mm) | Tip edge (mm) | Tip twist (°) | Flapwise, every node |
|---|---|---|---|---|
| aero | 251.3 / 252.7 (−0.6%) | 11.67 / 11.75 (−0.7%) | −0.268 / −0.268 (0.2%) | 0.6% |
| gravity | −1.82 / −1.82 | −10.59 / −10.59 (0.0%) | 0.001 / 0.001 | 0.2% |
| rotation | −0.01 / −0.01 | −0.01 / −0.01 | ~0 | 1.7% |
| ULS | 337.3 / 339.2 (−0.6%) | 4.10 / 4.20 (−2.6%) | −0.362 / −0.361 (0.2%) | 0.6% |

The flapwise node error is the largest difference in any node's flapwise translation,
over its peak. Rotation alone barely moves the blade (centrifugal force along the span,
10 µm at the tip), so its relative differences mean nothing.

| ULS | native | CalculiX | difference |
|---|---|---|---|
| Spar-cap fibre stress at the root, suction / pressure (MPa) | −140.3 / 135.1 | −140.9 / 135.3 | 0.4% / 0.2% |
| Largest difference along either cap | | | 0.4% of the peak |
| Buckling factor, mode 1 | 1.582 | 1.569 | 0.8% (MAC 0.999) |
| Buckling factor, mode 2 | 1.595 | 1.583 | 0.8% (MAC 0.998) |
| Buckling factor, mode 3 | 1.734 | 1.722 | 0.7% (MAC 0.998) |
| Buckling factor, mode 4 | 1.753 | 1.741 | 0.7% (MAC 0.998) |

The two solvers agree within 1% in flapwise deflection, twist, cap stress and every
buckling factor, and find the same modes: the suction-side spar cap buckles between
z = 0.5 and 1.5 m. CalculiX is about 1% more flexible throughout, the same direction as
in Example 25. Its bricks carry the ply offsets of the caps in 3D, and they have no shear
correction factor. The edgewise deflection under ULS (4 mm) is the difference of the drag
and gravity, which nearly cancel, so its 2.6% is 0.1 mm.

- **Top row:** flapwise and edgewise deflection and twist along the span for every
  case; the CalculiX circles sit on the native lines.
- **Bottom left:** fibre stress in the carbon of both caps under ULS, the mean over the
  carbon plies of one cap element per 0.2 m of span.
- **Bottom middle and right:** the first ULS buckling mode on the suction side, native
  and CalculiX (z up to 4 m), normalised to the same sign.

## What the check found

- **ccx 2.21 crashes printing stresses of thick laminates.** `*EL PRINT` of a composite
  shell with more than 13 layers ends in a segmentation fault (the spar caps here have
  22 plies). The deck writer now merges neighbouring plies of the same material and angle
  when a laminate has more than 13. That changes nothing in the solution, because
  CalculiX integrates each layer with two points through the thickness, which is exact
  for one material and angle. A laminate that still has more than 13 layers after
  merging is refused (`UnsupportedFeatureError`) only when its stresses are requested.
- **Multithreaded ccx 2.21 is unreliable on this model.** With `OMP_NUM_THREADS=4`, some
  runs of the same deck returned a static tip deflection 7% off, or buckling factors near
  1 with local modes, and the results changed from run to run. One thread gives the same
  answer every time. `CalculiXKernelAdapter` now passes its `threads` (one by default)
  to `ccx` as `OMP_NUM_THREADS` and `CCX_NPROC_EQUATION_SOLVER` for each run, instead of
  setting them for the whole Python process.

## Things to try

- Compare other load combinations, or ask for more modes with `buckling_modes`.
- Monitor web or skin elements by adding them to `monitor_elements`.
- Run `blade(h=0.1)` for a finer mesh (about four times the DOFs).
