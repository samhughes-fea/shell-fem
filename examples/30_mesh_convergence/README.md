# 30 · Mesh convergence

How much of a full-blade result is discretisation error? This example puts the Example 29
blade and loads on two ladders of five refined kernel meshes, one of flat Quad4 facets and
one of curved Quad8, and estimates the error of each result with the ASME grid
convergence index (GCI) of Celik et al. (2008), *J. Fluids Eng.* 130(7), 078001.

![Tip flap deflection, tip twist and ULS buckling load factor against element size on both ladders, with the Richardson extrapolation and the GCI of the finest mesh where the convergence is reliable; below, the distance of each mesh from the extrapolated value on log axes, or the change from each mesh to the next where no limit can be extrapolated](figures/mesh_convergence.png)

## The mesh ladders

The GCI assumes every element shrinks by the same ratio from one mesh to the next. The
kernel's edge-length option `shell_mesh(geometry, h=...)` doesn't refine that way on its
own: span bays may fall anywhere in [h/2, h], and on this blade h = 0.1 gives 156 span
stations and h = 0.07 gives 144. So each ladder fixes its span stations.

- **Quad4**: the kernel's linear mesh sized by counts. Level k has 10k span bays and 2k
  elements across every chordwise region (`blade(curved=False, n_span=10k + 1,
  n_chord=2k + 1)`), so the element count grows as k². This uses the kernel's ruled-strip
  mesher, the only one that takes counts.
- **Curved Quad8**: the kernel's curved second-order mesh of its partition mesh, the one
  Example 29 uses. Level k has 50k span bays and an edge of at most 0.2/k m across each
  partition (`blade(h=0.2 / k, zs=np.linspace(0, 10, 50k + 1), method="partition")`),
  with k = 1.5ⁿ from 4/9 to 9/4.

| Quad4 k | h (m) | DOFs | run (s) | | Quad8 k | h (m) | DOFs | run (s) |
|---|---|---|---|---|---|---|---|---|
| 2 | 0.151 | 4,332 | 11 | | 4/9 | 0.163 | 11,424 | 27 |
| 3 | 0.099 | 10,224 | 22 | | 2/3 | 0.134 | 16,902 | 70 |
| 4 | 0.076 | 17,490 | 39 | | 1 | 0.106 | 27,216 | 100 |
| 6 | 0.051 | 39,486 | 100 | | 3/2 | 0.082 | 46,050 | 150 |
| 8 | 0.038 | 70,296 | 169 | | 9/4 | 0.062 | 80,688 | 268 |

h is the representative size (A/N)^½ from `processing.diagnostics.mesh_size`. The Quad4
refinement ratios are 1.53, 1.30, 1.50 and 1.33. The partition mesher rounds its
chordwise counts per partition, so the Quad8 ratios are less even: 1.22, 1.27, 1.30 and
1.32, at or a little below the 1.3 that Celik et al. recommend.

```python
from shell_fem.simulation_runner.convergence import blade_convergence_study

study = blade_convergence_study(curved_blade, load_cases, "ULS", [4 / 9, 2 / 3, 1.0, 3 / 2, 9 / 4],
                                combinations=[ULS], buckling_modes=1)
results = study.execute().get_results()
results.gci("buckling").extrapolated, results.gci("buckling").gci, results.reliable("buckling")
```

## Results (ULS, GCI over the three finest meshes)

| Result | Quad4 finest | Quad4 extrapolated | Quad8 finest | Quad8 extrapolated | Quad8 spread over the ladder |
|---|---|---|---|---|---|
| tip flap deflection | 340.20 mm | not reliable | 337.12 mm | not reliable | 0.04 % |
| tip edge deflection | 7.123 mm | 7.114 mm (p 2.9, GCI 0.15 %) | 4.101 mm | not reliable | 0.3 % |
| tip twist | −0.3683° | not reliable | −0.3642° | not reliable | 0.6 % |
| root Mx | 103.71 kN m | 103.71 kN m | 103.71 kN m | not reliable | 0.04 % |
| ULS buckling load factor | 1.634 | 1.567 (p 2.0, GCI 5.1 %) | 1.580 | 1.579 (p 7.7, GCI 0.08 %) | — |

"Not reliable" means no positive order fits the finest triple, or the two finest triples
disagree on it. For the Quad8 ladder that's because those results hardly change: the
whole ladder, from 11k to 81k DOFs, lies within the spread in the last column, which is
the honest error bar.

- **The buckling factor is the result to watch, and the curved mesh gets it cheaply.**
  The two ladders agree on the limit (1.567 and 1.579, 0.8 % apart). The Quad4 meshes
  approach it from far above at second order: 4 % high on the finest (70k DOFs) and 12 %
  high on the Example 29 mesh of earlier versions (Quad4 at h = 0.1). The curved Quad8 is
  within 4 % at 27k DOFs and 0.5 % at 46k. The panel mode needs several elements
  across each half-wave, and flat facets need many more of them.
- **Deflection and twist barely move on the curved mesh.** The tip flap deflection
  changes by 0.04 % over the whole Quad8 ladder and the twist by 0.6 %.
- **The Quad4 ladder converges to a different edgewise deflection.** Its tip edge
  deflection converges cleanly (p = 2.9) to 7.11 mm, but the curved ladder gives 4.10 mm.
  The edge deflection at ULS is a small difference of two larger ones (1.35 × aero, about
  +11.7 mm, and 1.1 × gravity, about −10.6 mm), so 1 mm in the aero case is 30 % of it.
  A flat Quad4 mesh at h = 0.05 m on the partition mesher gives the curved answer
  (aero 11.77 mm against 11.67 mm; gravity −10.60 mm against −10.59 mm), and so do
  their section stiffnesses on a prismatic segment (within 0.2 %). So the difference
  comes from the ruled-strip mesh of the Quad4 ladder, not from the element. The most
  likely cause is that many of its corners lie off the partition mid-lines (kernel
  decision 0021), which this example doesn't check further. That ladder is kept here because it refines
  systematically. The tip flap deflection differs by 0.9 % between the ladders for the
  same reason.
- **Root loads hardly depend on the mesh.** The root reactions balance the applied
  loads exactly, and those only change through how each mesh's span bays sample the
  spanwise distributions.

## Is the procedure right?

`grid_convergence_index` recovers the order and the limit of φ = φ₀ + C hᵖ exactly, for
uniform and non-uniform refinement ratios (`tests/test_mesh_convergence.py`). On a tube
under a uniform torque per span (Quad4, four meshes from 64 to 676 elements), the
extrapolated tip twist is within 0.07 % of beam theory, mL²/(2GJ), and the GCI band of
the finest mesh contains it:

```
fine 2.404426e-04  extrapolated 2.366326e-04  p = 2.13  GCI 1.98 %
band [2.356801e-04, 2.452050e-04]   beam theory 2.364588e-04
```

## Reading a GCI

- `gci` is relative to the finest value, with a safety factor of 1.25 for three meshes
  and an observed order (use `order=`, `safety_factor=3` for a fixed formal order).
- `oscillatory` means the differences change sign between meshes. The estimate is
  weaker, and the table marks it with `*`.
- `reliable` asks that a positive order fit the finest triple and, with four or more
  meshes, that the finest two triples agree on p within 30 %.
- Results fixed by equilibrium or zero by symmetry report `converged` with a GCI of
  zero. `atol` sets what counts as no change for a result that is zero.

Run with `python examples/30_mesh_convergence/mesh_convergence.py` (about fifteen
minutes; needs implicit-geometry-kernel v0.9.6 or later for the curved mesh).
