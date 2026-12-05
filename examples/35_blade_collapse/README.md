# 35 · Blade collapse

The blade of [Example 29](../29_full_blade_loading/) under its ultimate load (ULS), traced
past linear buckling to collapse with `ArcLengthRunner`, from an imperfection seeded by
the first buckling mode (`ModalImperfection`), and compared with CalculiX `*STATIC,
NLGEOM`.

![Load paths on the Example 29 mesh, knock-down against imperfection amplitude, the collapse load on a mesh ladder, and the growth of the shear-web buckle against the load](figures/blade_collapse.png)

## The model

| Item | Value |
|---|---|
| Blade | Example 29: 10 m, NACA 0030 to 0015, box spar (carbon caps, two glass webs), root clamped |
| Load | ULS: 1.35 aero + 1.1 gravity + 1.0 rotation, as consistent nodal forces held in direction (dead) |
| Imperfection | the first linear buckling mode (suction skin near the leading edge, z ≈ 0.85 m), scaled to 0.1, 0.5 and 1 times the 3 mm skin; and the perfect blade |
| Meshes | Example 29's (kernel `shell_mesh(h=0.2)`, 54k DOF); and three levels of Example 30's partition ladder, k = 1, 1.5, 2.25 (27k, 46k, 81k DOF), curved Quad8/Tri6 throughout |
| Path | Crisfield arc length; the first limit point is the collapse load factor |
| CalculiX | 2.21, S8R, `*STATIC, NLGEOM`, load control to 1.6 × ULS, one thread, on the Example 29 and k = 1.5 meshes |

```bash
python examples/35_blade_collapse/blade_collapse.py          # everything: about 2.5 hours on one core
python examples/35_blade_collapse/blade_collapse.py figure   # redraw from runs/
```

Each run is cached as JSON in `runs/`. The run times below are on one core of a cloud
container, wall clock for the arc-length path (linear buckling adds 40 s to 2 min).

## Results

| Mesh | DOF | Imperfection | First step | Collapse | / linear (1.585) | Steps | Run time |
|---|---|---|---|---|---|---|---|
| Example 29 | 54,132 | perfect | 0.25 | 1.539 | 0.971 | 9 | 12 min |
| Example 29 | 54,132 | 0.1 t | 0.25 | 1.513 | 0.955 | 9 | 12 min |
| Example 29 | 54,132 | 0.5 t | 0.25 | 1.484 | 0.937 | 8 | 9 min |
| Example 29 | 54,132 | 0.5 t | 0.08 | 1.487 | 0.938 | 24 | 17 min |
| Example 29 | 54,132 | 1 t | 0.25 | 1.482 | 0.935 | 9 | 19 min |
| ladder k = 1 | 27,432 | 0.5 t | 0.08 | 1.566 | 0.956 (of 1.638) | 24 | 5 min |
| ladder k = 1.5 | 46,338 | 0.5 t | 0.08 | 1.369 | 0.863 (of 1.587) | 21 | 8 min |
| ladder k = 2.25 | 81,192 | 0.5 t | 0.08 | 1.309 | 0.829 (of 1.580) | 19 | 25 min |
| ladder, extrapolated | | 0.5 t | | **1.283** | **0.81** | | |

- **The blade collapses by buckling of the shear webs**, at 1.1 to 1.6 m span, not in
  the suction-skin mode of linear buckling. The most likely cause is the crushing of
  the section as the blade bends (the flattening of a bent tube), a prebuckling effect
  that linear buckling about the undeformed state leaves out. The largest web
  distortion is first in the front web and moves to the rear web (x ≈ 0.16 m) at 1.3
  to 1.4 × ULS, in both programs.
- **The collapse load is not converged on Example 29's mesh.** Its webs are two Quad8
  elements deep. On the ladder the collapse load falls from 1.566 to 1.369 to 1.309
  while linear buckling has settled at 1.58. The two finest levels differ by 4.6%, so
  the plan's 3% between two meshes is **not met**. The three levels converge at order
  2.9; Richardson extrapolation gives 1.283, with a GCI of 2.5% on the finest mesh. The
  next level (k = 3.4, about 180k DOF) was not run: k = 2.25 already took 6 GB.
- **Imperfections matter less than the mesh.** On Example 29's mesh 0.1 t takes 1.7%
  off the perfect blade's collapse load and 0.5 t and 1 t 3.6%; the knock-down saturates
  because the collapse mode is not the imperfection's mode.
- **Step size moves the limit by 0.2 to 1.9%**: halving the first step (0.25 to 0.08)
  raises the collapse load by 0.2% on Example 29's mesh, 0.2% at k = 1, 1.2% at k = 1.5
  and 1.9% at k = 2.25. The ladder uses the small steps.

### Against CalculiX

| Mesh | Tip flap at 1.0 × ULS: native / CalculiX | At 1.2 × ULS | Collapse: native | CalculiX |
|---|---|---|---|---|
| Example 29 | 339.7 / 343.8 mm (−1.2%) | 416.2 / 422.1 mm (−1.4%) | 1.487 | none up to 1.600 (+7.6%) |
| k = 1.5 | 339.6 / 343.8 mm (−1.2%) | 416.3 / 424.1 mm (−1.8%) | 1.369 | stops converging at 1.431 (+4.5%) |

- **Displacements agree within 2%** up to 1.2 × ULS on both meshes.
- **On the k = 1.5 mesh the load factors agree within 5%** (CalculiX's last converged
  increment, 1.431, against the native limit, 1.369; under load control CalculiX cannot
  pass a limit point, so it cuts the increment back to its minimum there).
- **On Example 29's mesh CalculiX does not collapse by 1.6 × ULS**, 7.6% above the
  native limit. Its web buckle grows more slowly (8.9 mm against 12.6 mm at 1.36 × ULS).
  The likely reason is that with only two elements through the web depth the two
  formulations (S8R expanded to C3D20R bricks against corotational Quad8) differ most
  in how stiffly they bend the buckling web; one level up the ladder they come within
  5%. This is not proven.

## How CalculiX is run

`CalculiXDeckWriter` writes the linear deck; the example edits it to `*STEP, NLGEOM,
INC=400` with `*STATIC` increments of 0.05 (minimum 1e-5) and runs `ccx` with
`OMP_NUM_THREADS=1` (multithreaded ccx gives wrong results on this model). CalculiX
expands each shell into a brick and ties a node with a prescribed rotation to its brick
nodes with a nonlinear knot. Under NLGEOM those knots at the root leave a force residual
of about 3% that no iteration removes, and every run cuts back to failure. The root
rotation lines are therefore dropped: holding the translations of every expanded node
clamps the root anyway.

## Limits

- The collapse load is converged only to the GCI's 2.5% by extrapolation, not by a mesh
  pair within 3%; the absolute value on Example 29's mesh is 16% high.
- Loads are dead: the aerodynamic pressure does not follow the skin, and the centrifugal
  load is computed on the undeformed blade with no stiffening.
- The path stops at the first limit point; the post-collapse branch is not followed.
- `SectionDistortion` measures the web buckle as the motion left after each section's
  best rigid motion; sections within 0.5 m of the root are left out, because the clamp
  distorts them differently in the two programs.
