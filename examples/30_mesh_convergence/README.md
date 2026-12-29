# 30 · Mesh convergence

How much of a full-blade result is discretisation error? This example puts the Example 29
blade and loads on two ladders of five refined kernel meshes, one of flat Quad4 facets and
one of curved Quad8, and estimates the error of each result with the ASME grid
convergence index (GCI) of Celik et al. (2008), *J. Fluids Eng.* 130(7), 078001.

![Tip flap deflection, tip twist and ULS buckling load factor against element size on both ladders, with the Richardson extrapolation and the GCI of the finest mesh where the convergence is reliable; below, the distance of each mesh from the extrapolated value on log axes, or the change from each mesh to the next where no limit can be extrapolated](figures/mesh_convergence.png)

## The mesh ladders

The GCI assumes every element shrinks by the same ratio from one mesh to the next. The
kernel's edge-length option `shell_mesh(geometry, h=...)` doesn't refine that way on its
own: rows are added wherever the blade needs one and element counts round the section snap.
On this blade (kernel v0.9.18) h = 0.2 gives 3046 elements on 101 span stations, and h = 0.15
only 2177 on 68. So each ladder fixes its span stations.

Both ladders use the kernel's partition mesher (its only shell mesher since v0.9.9, when
the ruled-strip mesher that sized by counts was removed). Level k has 50k span bays and an
edge of at most 0.2/k m across each partition (`blade(h=0.2 / k,
zs=np.linspace(0, 10, 50k + 1))`), with k = 1.5ⁿ.

- **Quad4**: flat facets on the linear mesh (`curved=False`), k from 1 to 81/16.
- **Curved Quad8**: the kernel's curved second-order mesh of the same partition mesh, the
  one Example 29 uses, k from 4/9 to 9/4.

| Quad4 k | h (m) | DOFs | run (s) | | Quad8 k | h (m) | DOFs | run (s) |
|---|---|---|---|---|---|---|---|---|
| 1 | 0.107 | 8,652 | 26 | | 4/9 | 0.162 | 11,586 | 20 |
| 3/2 | 0.085 | 13,794 | 42 | | 2/3 | 0.133 | 17,064 | 27 |
| 9/4 | 0.065 | 23,454 | 74 | | 1 | 0.107 | 26,562 | 65 |
| 27/8 | 0.049 | 42,966 | 198 | | 3/2 | 0.085 | 42,282 | 87 |
| 81/16 | 0.035 | 83,070 | 587 | | 9/4 | 0.065 | 71,682 | 216 |

h is the representative size (A/N)^½ from `processing.diagnostics.mesh_size`. The
partition mesher rounds its chordwise counts per partition, so the ratios are not quite
1.5: 1.26, 1.30, 1.35 and 1.38 on the Quad4 ladder and 1.21, 1.25, 1.26 and 1.30 on the
Quad8 one, where Celik et al. recommend at least 1.3. The meshes are kernel v0.9.18's.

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
| tip flap deflection | 338.03 mm | not reliable | 337.31 mm | not reliable | 0.05 % |
| tip edge deflection | 4.154 mm | not reliable | 4.066 mm | not reliable | 0.9 % |
| tip twist | −0.3707° | not reliable | −0.3617° | not reliable | 0.6 % |
| root Mx | 103.71 kN m | not reliable | 103.71 kN m | not reliable | 0.04 % |
| ULS buckling load factor | 1.622 | 1.598 (p 3.1, not reliable) | 1.577 | 1.576 (p 7.7, GCI 0.09 %) | — |

"Not reliable" means no positive order fits the finest triple, or the two finest triples
disagree on it by more than 30 %. For the Quad8 ladder that's because those results hardly
change: the whole ladder, from 12k to 72k DOFs, lies within the spread in the last column,
which is the honest error bar. On the Quad4 ladder the deflections settle only on the two
finest meshes, so the finest triple and the one before it disagree on the order.

- **The buckling factor is the result to watch, and the curved mesh gets it cheaply.**
  The flat Quad4 meshes approach the curved ladder's limit of 1.576 from far above: 21 %
  high at h = 0.1 and still 3.0 % high on the finest (83k DOFs). The curved Quad8 is
  within 4 % at 27k DOFs and 0.6 % at 42k. The panel mode needs several elements across
  each half-wave, and flat facets need many more of them.
- **Both ladders now agree on the deflections.** With both on the partition mesher, the
  finest Quad4 mesh is within 0.3 % of the curved ladder on tip flap deflection and 2.2 %
  on the small ULS edge deflection (4.15 mm against 4.07 mm; it is a difference of
  1.35 × aero, about +11.7 mm, and 1.1 × gravity, about −10.6 mm). The ruled-strip Quad4
  ladder used here before v0.9.9 converged to 7.11 mm instead, because many of its corners
  lay off the partition mid-lines (kernel decision 0021).
- **Flat Quad4 twists 2.5 % more than the curved mesh** on its finest level (−0.3707° against −0.3617°). That fits
  a known limit: flat facets are too soft in torsion where laminates are offset from the nodes, as the spar caps are here,
  and refining does not cure it. It was not isolated on this blade ([bug log
  SO-006](../../docs/d/D6_bug_log.md#so-006)).
- **Deflection and twist barely move on the curved mesh.** The tip flap deflection
  changes by 0.05 % over the whole Quad8 ladder and the twist by 0.6 %.
- **Root loads hardly depend on the mesh.** The root reactions balance the applied
  loads exactly, and those only change through how each mesh's span bays sample the
  spanwise distributions.

## Is the procedure right?

`grid_convergence_index` recovers the order and the limit of φ = φ₀ + C hᵖ exactly, for
uniform and mildly non-uniform refinement ratios (`tests/test_mesh_convergence.py`), but not
when the coarse ratio is above about the square of the fine one ([bug log
SO-008](../../docs/d/D6_bug_log.md#so-008)); the ladders here are well inside that. On a tube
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

Run with `python examples/30_mesh_convergence/mesh_convergence.py` (about eighteen
minutes; needs implicit-geometry-kernel v0.9.6 or later for the curved mesh).
