# 27 · The shell obstacle course

Before shell-fem is used on full blades, each of its five shell elements is checked
on the standard reference problems for shells. These are the MacNeal & Harder (1985)
set and the pinched cylinder of Belytschko et al. (1985), and each one has a
published answer. Together they test membrane and bending behaviour, curved
geometry, warped elements and locking.

![Computed over reference against degrees of freedom for every element and problem, and the twisted beam with flat elements](figures/shell_obstacle_course.png)

## The problems

| Problem | What it tests | Model | Reference |
|---|---|---|---|
| Scordelis-Lo roof | membrane-dominated curved shell | 80° barrel vault, R = 25, L = 50, t = 0.25, E = 4.32e8, ν = 0, self-weight 90 per unit area, rigid end diaphragms; full model, n × n | vertical deflection at mid free edge 0.3024 |
| Pinched cylinder | inextensional bending; membrane locking | R = 300, L = 600, t = 3, E = 3e6, ν = 0.3, rigid end diaphragms, two opposite unit loads; one octant with symmetry, n × n | deflection under the load 1.8248e-5 |
| Pinched hemisphere | inextensional bending, large rigid rotations, double curvature | R = 10, t = 0.04, E = 6.825e7, ν = 0.3, 18° hole at the pole, loads of 2 alternating in and out round the equator; one quadrant, n × n | radial deflection under a load 0.094 |
| Twisted beam | warped elements | strip 12 × 1.1 × 0.32 twisted 90° root to tip, E = 29e6, ν = 0.22, clamped root, unit tip load in the tip plane or normal to it (through a distributing link); n along, n / 6 across | 5.424e-3 (in-plane), 1.754e-3 (out-of-plane) |

The problems are in `shell_fem.verification.shell_benchmarks`. Each one is a function
`problem(element, n, **element_options)` that returns the computed value, the
reference and their ratio:

```python
from shell_fem.verification.shell_benchmarks import pinched_cylinder, run_obstacle_course

pinched_cylinder("quad8_curved", 16).ratio          # 1.003
run_obstacle_course(meshes=(8, 16), elements=("quad4",), drilling_factor=0.1)
```

```bash
python examples/27_shell_obstacle_course/shell_obstacle_course.py
```

## Results (computed / reference)

| Problem | Element | 4 | 8 | 16 | 32 |
|---|---|---|---|---|---|
| Scordelis-Lo | Tri3 | 0.149 | 0.461 | 0.826 | 0.953 |
| | Quad4 | 1.375 | 1.046 | 1.007 | 1.000 |
| | Quad8 | 1.181 | 1.013 | 1.002 | 1.006 |
| | Tri6 | 0.805 | 0.977 | 0.995 | 0.997 |
| | **Curved Quad8** | 0.989 | 1.003 | 0.999 | 0.999 |
| | Curved Quad4 (MITC4) | 1.409 | 1.051 | 1.006 | 0.998 |
| Pinched cylinder | Tri3 | 0.134 | 0.484 | 0.813 | 0.953 |
| | Quad4 | 0.388 | 0.754 | 0.932 | 0.990 |
| | Quad8 | 0.649 | 0.935 | 1.001 | 1.013 |
| | Tri6 | 0.728 | 0.926 | 0.991 | 1.008 |
| | **Curved Quad8** | 0.898 | 0.979 | 1.003 | 1.011 |
| | Curved Quad4 (MITC4) | 0.392 | 0.757 | 0.933 | 0.990 |
| Pinched hemisphere | Tri3 | 0.050 | 0.340 | 0.839 | 0.970 |
| | Quad4 | 0.985 | 0.988 | 0.991 | 0.994 |
| | Quad8 | 0.246 | 0.663 | 0.965 | 0.998 |
| | Tri6 | 0.953 | 0.979 | 0.992 | 0.995 |
| | **Curved Quad8** | 0.809 | 0.992 | 0.997 | 0.997 |
| | Curved Quad4 (MITC4) | 1.017 | 0.996 | 0.992 | 0.994 |
| Twisted beam, in-plane | Tri3 | 0.971 | 1.001 | 1.066 | 1.188 |
| | Quad4 | 1.244 | 1.298 | 1.313 | 1.320 |
| | Quad8 | 1.950 | 2.457 | 2.391 | 2.465 |
| | Tri6 | 0.993 | 0.997 | 0.998 | 0.999 |
| | **Curved Quad8** | 0.989 | 0.996 | 0.998 | 0.999 |
| | Curved Quad4 (MITC4) | 0.979 | 0.995 | 0.997 | 0.998 |
| Twisted beam, out-of-plane | Tri3 | 0.678 | 0.794 | 0.927 | 1.108 |
| | Quad4 | 1.317 | 1.272 | 1.264 | 1.261 |
| | Quad8 | 2.431 | 2.539 | 2.241 | 2.209 |
| | Tri6 | 0.992 | 0.998 | 0.999 | 1.000 |
| | **Curved Quad8** | 0.992 | 0.997 | 0.999 | 1.000 |
| | Curved Quad4 (MITC4) | 0.899 | 0.975 | 0.993 | 0.998 |

## Reading the results

1. **The curved Quad8 (the default element) and the curved Tri6 pass every
   problem.** The curved Quad8 is within 1 % on every problem at n = 8 to 16,
   and Tri6, with its MITC6-type membrane and shear tying, is within 1 % at
   n = 16 and within 8 % from n = 8. Both converge on all five problems.
   On the pinched cylinder both settle about 1 % above 1.8248e-5. That value is
   the commonly quoted shallow-shell answer: deep-shell analyses converge
   slightly higher.

2. **Flat elements on singly curved shells.** On the cylinder and the roof, the
   flat elements are planar, because a quadrilateral on a cylinder is flat. They
   converge as expected: Quad8 by n = 16, and Quad4 more slowly on the pinched
   cylinder, which is bending dominated. Quad4 is the best element on the
   hemisphere at every mesh, as MITC4-type quads usually are. Tri3, with its
   constant-strain membrane, needs the finest meshes.

3. **Warped flat elements needed a fix.** A flat element works on its nodes
   projected onto a mean plane. On a warped element (the twisted beam, or a
   doubly curved blade skin), a rigid rotation then moved the projected points
   differently from the nodes, so the element strained under rigid-body motion.
   Before this change, a single warped Quad4 failed the rigid-body test by a
   residual of 1e-2. The element now ties each projected point to its node with
   a rigid offset along the normal (MacNeal's warping correction,
   `warping_correction=True` by default). Rigid-body motion is then exact
   (residual 1e-17), and flat elements on flat meshes are unchanged bit for bit.
   Without the correction, the twisted beam with flat quads is 40–55 % too
   stiff. The right-hand panel shows this.

4. **Flat elements on warped meshes also need drilling stiffness.** Neighbouring
   elements of the twisted strip lie at an angle to each other, so one element's
   bending rotation is its neighbour's drilling rotation (the rotation about the
   normal). The default drilling penalty (`drilling_factor=1e-3` of A66) is too
   soft for that. With the warping correction, the strip is about 30 % too
   flexible with Quad4 and more than twice too flexible with flat Quad8. With
   `drilling_factor=0.1` both are within 1.5 % (green bars). A stiffer penalty
   costs a little elsewhere: Quad4 on the hemisphere drops from 0.988 to 0.943
   at n = 8. So the default is unchanged here, and flat elements on warped
   blade surfaces should be run with a larger `drilling_factor`, or the curved
   elements used instead. Tri3 drifts upward on the twisted beam as the mesh is
   refined for the same reason.

## Locking test

A shell element locks when it grows too stiff as the shell thins: membrane or
shear strains that should vanish cannot, and they take energy from bending.
`locking_sweep` runs the three curved shells at R/t = 10, 100 and 1000 on an
8 × 8 mesh and divides each result by a 48 × 48 curved Quad8 at the same
thickness (that reference agrees with 32 × 32 and with Quad4 at 96 × 96 within
about 1% at R/t = 1000). A textbook element stays near 1 across the sweep.

![Computed over converged against R/t for every element](figures/locking_sweep.png)

| Problem | Element | R/t = 10 | 100 | 1000 |
| --- | --- | --- | --- | --- |
| Scordelis-Lo | Tri3 | 0.784 | 0.461 | 0.068 |
| | Quad4 | 0.989 | 1.047 | 1.228 |
| | Quad8 | 1.012 | 1.014 | 1.127 |
| | Tri6 | 0.997 | 0.979 | 0.850 |
| | **Curved Quad8** | 1.000 | 1.004 | 0.975 |
| | Curved Quad4 (MITC4) | 0.981 | 1.052 | 1.234 |
| | DKT (CLPT) | 0.779 | 0.697 | 0.758 |
| | DKQ (CLPT) | 0.973 | 1.049 | 1.293 |
| Pinched cylinder | Tri3 | 0.792 | 0.477 | 0.045 |
| | Quad4 | 0.865 | 0.744 | 0.382 |
| | Quad8 | 0.937 | 0.922 | 0.614 |
| | Tri6 | 0.908 | 0.914 | 0.628 |
| | **Curved Quad8** | 0.923 | 0.966 | 0.805 |
| | Curved Quad4 (MITC4) | 0.856 | 0.747 | 0.383 |
| | DKT (CLPT) | 0.779 | 0.851 | 0.460 |
| | DKQ (CLPT) | 0.806 | 0.948 | 0.626 |
| Pinched hemisphere | Tri3 | 0.935 | 0.728 | 0.033 |
| | Quad4 | 0.980 | 0.986 | 0.991 |
| | Quad8 | 1.100 | 0.930 | 0.144 |
| | Tri6 | 0.985 | 0.985 | 0.980 |
| | **Curved Quad8** | 0.992 | 0.999 | 0.963 |
| | Curved Quad4 (MITC4) | 0.968 | 0.994 | 0.999 |
| | DKT (CLPT) | 0.913 | 0.987 | 1.004 |
| | DKQ (CLPT) | 0.927 | 1.000 | 1.019 |

- **The curved Quad8 and Quad4 hold up best.** On the hemisphere both stay within
  4% of converged over the whole sweep. The curved Quad8 also holds on the roof.
- **Tri3 and the flat Quad8 lock.** On the thin hemisphere they reach 3% and 14%
  of the converged deflection on this mesh, and Tri3 loses most on every problem.
- **Tri6 no longer locks.** Its membrane strains are tied MITC6-style (covariant
  strains along each edge direction, linear over the element, tied at the edge
  Gauss points and to their element means). The thin hemisphere goes from 0.05 to
  0.98 and the thin roof from 0.30 to 0.85. The displacement-based membrane is still
  there as `membrane="standard"`, and locks as before.
- **The thin pinched cylinder is hard for every element on 8 × 8.** Its deflection
  is a local bending pattern under the load that a coarse mesh cannot resolve at
  R/t = 1000, so part of the drop is resolution, not locking. Quad4 (0.38) falls
  furthest; the curved Quad8 keeps 0.81.
- **Quad4 and flat Quad8 read flexible on the thin roof** (1.23 and 1.13). The
  curved MITC4, which has no kinks between facets and the stiffer drilling term of
  the curved elements, reads the same 1.23, so this is the coarse 8 × 8 mesh at
  R/t = 1000, not the facets: it reaches 1.033 at 16 × 16 and 1.006 at 32 × 32.
- **The curved MITC4 (`quad4_curved`) is the textbook Dvorkin-Bathe element**:
  the degenerated shell on bilinear geometry with nodal directors from the exact
  surface. It matches Quad4 on the roof and cylinder sweeps (both are MITC4 with
  incompatible membrane modes; MITC4's mild membrane locking on the thin cylinder
  shows in both, and it converges with the mesh: 0.72 at 16 × 16 and 0.92 at
  32 × 32 for R/t = 1000) and is within 3% on the hemisphere at every R/t. Its
  gain over Quad4 is the twisted beam, where the global-rotation drilling term
  removes Quad4's 26-31% excess flexibility.

- **The Kirchhoff-Love elements DKT and DKQ do not lock** on the hemisphere (1.00
  and 1.02 at R/t = 1000). At R/t = 10 they read 7–9% stiff because they leave out
  the transverse shear that a thick shell has; that is the theory, not locking.
  DKQ keeps 0.63 on the thin cylinder where Quad4 keeps 0.38.

New elements are held to this test before they merge.

## Isogeometric Kirchhoff-Love patch

`"iga3"` and `"iga4"` run each problem on one `KirchhoffLovePatch` (Kiendl et al. 2009):
a degree-3 or degree-4 B-spline displacement on n × n knot spans over the exact surface,
with no rotations, no transverse shear and no faceting, and its membrane strains
projected on reduced spline spaces (B-bar) against membrane locking. The DOF axis of the
figure counts 3 per control point.

| Problem | Degree | n = 4 | 8 | 16 | 32 |
| --- | --- | --- | --- | --- | --- |
| Scordelis-Lo | 3 | 0.995 | 0.994 | 0.994 | 0.994 |
| | 4 | 0.993 | 0.994 | 0.994 | 0.994 |
| Pinched cylinder | 3 | 0.675 | 0.937 | 0.988 | 0.999 |
| | 4 | 0.861 | 0.981 | 0.997 | 1.001 |
| Pinched hemisphere | 3 | 0.930 | 0.989 | 0.995 | 0.995 |
| | 4 | 0.978 | 0.994 | 0.995 | 0.995 |
| Twisted beam, in-plane | 3 | 0.989 | 0.992 | 0.994 | 0.995 |
| | 4 | 0.992 | 0.994 | 0.995 | 0.996 |
| Twisted beam, out-of-plane | 3 | 0.996 | 0.998 | 0.998 | 0.998 |
| | 4 | 0.998 | 0.998 | 0.998 | 0.998 |

- **The roof converges to 0.994**, which is the Kirchhoff-Love answer 0.3006 (Kiendl et
  al.) over the Reissner-Mindlin 0.3024 the course quotes: thin-shell theory has no
  transverse shear. The other problems settle at 0.995–1.00 for the same reason.
- **One patch carries the twisted beam** without warping or drilling terms: within 0.5%
  at 32 spans, where the flat Quad4 is 26–31% too flexible. The root is clamped by a
  rotation penalty; holding the second row of control points, as before, froze the
  membrane strain over the first span (out of plane, 0.958 at n = 4 against 0.996 now).
- **The locking test** (8 × 8 spans, R/t = 10, 100, 1000): degree 3 gives 0.991 / 0.995 /
  0.998 on the roof, 0.782 / 0.924 / 0.636 on the cylinder and 0.931 / 0.993 / 0.980 on
  the hemisphere; degree 4 gives 0.991 / 0.995 / 0.999, 0.786 / 0.968 / 0.788 and 0.932 /
  0.994 / 0.992. Without the projection (`membrane="standard"`) degree 3 locks at
  R/t = 1000: 0.585 on the roof, 0.122 on the cylinder and 0.723 on the hemisphere. The
  thin cylinder still wants finer spans (0.91 at 16, 1.00 at 32), as it does for every
  element here. R/t = 10 reads low against the Reissner-Mindlin reference because of the
  missing shear, as for DKT and DKQ.

## Kirchhoff-Love elements

DKT (`tri3_dkt`) and DKQ (`quad4_dkq`) run with `CLPTModel()`; every other element
uses FSDT. Ratios to the reference:

| Problem | Element | n = 4 | 8 | 16 | 32 |
| --- | --- | --- | --- | --- | --- |
| Scordelis-Lo | DKT | 0.947 | 0.696 | 0.862 | see the figure |
| | DKQ | 1.391 | 1.048 | 1.005 | |
| Pinched cylinder | DKT | 0.49 | 0.86 | 0.97 | |
| | DKQ | 0.652 | 0.961 | 1.018 | |
| Pinched hemisphere | DKT | 1.010 | 1.000 | 0.987 | 0.989 |
| | DKQ | 1.035 | 1.008 | 0.995 | 0.995 |
| Twisted beam, in-plane | DKT | 0.980 | 0.981 | 0.984 | 0.992 |
| | DKQ | 1.253 | 1.300 | 1.311 | 1.312 |
| Twisted beam, out-of-plane | DKT | 0.706 | 0.779 | 0.859 | 0.949 |
| | DKQ | 1.346 | 1.279 | 1.267 | 1.259 |

- DKQ follows Quad4 closely (they share the membrane) and is the better element on
  the pinched cylinder, where it converges from n = 8.
- DKT's constant-strain membrane makes it slow on the membrane-dominated roof.
- On the twisted beam DKQ is as flexible as Quad4, from the same soft default
  drilling penalty (item 4 above).

