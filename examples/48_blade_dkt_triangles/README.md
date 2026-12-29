# 48 · A whole blade on DKT triangles

The blade of [Example 29](../29_full_blade_loading/) with every wall meshed in flat
Kirchhoff-Love triangles (`tri3_dkt`). Flap, twist and the first frequency agree with
curved Quad8 within 0.5 % on every mesh. In-plane bending is too stiff, by 5 % on the
coarse mesh and 1 % on the fine one. Buckling factors need care: with only two or three
elements across a shear web, they depend mostly on which way the triangles are cut.

## Repositories used

| Repository | Role | Version | What this example takes from it |
|---|---|---|---|
| [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) | input | v0.9.17 | The blade geometry and its linear and curved shell meshes |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.12.0 | The E-glass/epoxy and T300/5208 ply cards, the laminates and their ABD |

The reference is shell-fem's own curved Quad8 blade, which
[Example 36](../36_blade_element_comparison/) compares with CalculiX.

![Tip motion, natural frequencies and buckling factors of the DKT blade against curved Quad8](figures/blade_dkt_triangles.png)

## The model

The blade is 10 m long, NACA 0030 to 0015, with a box spar of carbon caps and two glass
webs, clamped at the root and open at the tip. Its skins run on to a pinched trailing edge,
as in Example 36; Example 29 itself now has the kernel's medial one. Loads are Example 29's; ULS is 1.35 aero +
1.1 gravity + 1.0 rotation. [Example 36](../36_blade_element_comparison/) runs it on DKQ
quads. Here `triangulated` cuts every quad of the kernel's linear mesh in two and hands
the result to the usual builder:

```python
mesh = triangulated(kernel_mesh.shell_mesh(geometry, h=0.1), "shorter")
blade = BladeBuilder.from_shell_mesh(mesh, geometry, exclude=("tip_closure",),
                                     kirchhoff=True).build(laminates(), CLPTModel())
```

Nodes, layers, labels and normals stay the kernel's, so DKT and DKQ on one mesh have the
same DOFs. Quads are cut along the shorter diagonal, along one fixed diagonal
(corners 1–3, `"first"`, or 2–4, `"second"`), or along each in turn down the span.

## Results

Difference from curved Quad8 (h = 0.2 m, 51,948 DOFs), cut along the shorter diagonal:

| Model | DOFs | Flap, aero | Twist, aero | Edge, aero | Edge, gravity | Frequencies 1–3 | Frequencies 4–6 |
|---|---|---|---|---|---|---|---|
| Curved Quad8 | 51,948 | 251.26 mm | −0.304° | 11.68 mm | −10.57 mm | 4.97, 6.51, 17.57 Hz | 23.27, 27.65, 28.79 Hz |
| DKT, h = 0.2 m | 16,968 | +0.0 % | −0.2 % | +5.4 % | −4.8 % | +0.1, +2.4, +0.8 % | +8.7, +3.6, +8.6 % |
| DKT, h = 0.1 m | 43,416 | +0.4 % | −0.3 % | +4.5 % | −2.1 % | −0.1, +1.1, +0.2 % | +2.8, +1.3, +2.7 % |
| DKT, h = 0.05 m | 91,332 | +0.1 % | −0.1 % | +1.8 % | −1.0 % | 0.0, +0.5, +0.1 % | +0.5, +0.6, +0.5 % |
| DKQ, h = 0.2 m | 16,968 | +1.1 % | −0.2 % | +2.8 % | +0.2 % | −0.5, −0.1, +0.2 % | +6.3, +0.6, +6.5 % |
| DKQ, h = 0.1 m | 43,416 | +0.8 % | −0.1 % | +2.1 % | +0.1 % | −0.3, 0.0, −0.1 % | +1.7, +0.1, +1.8 % |

ULS buckling factors. A mode counts as a web mode when it peaks at a node inside a web,
and otherwise as a skin mode; 30 modes are searched.

| Model | h (m) | Lowest | Skin | Web |
|---|---|---|---|---|
| Curved Quad8 | 0.2 | 1.581 | 1.581 | above 3.32 |
| DKQ | 0.2 | 1.792 | 1.792 | above 3.27 |
| DKQ | 0.1 | 1.769 | 1.769 | 2.449 |
| DKT, shorter diagonal | 0.2 | 2.002 | 2.002 | above 3.16 |
| DKT, shorter diagonal | 0.1 | **1.558** | 1.816 | 1.558 |
| DKT, shorter diagonal | 0.05 | 1.731 | 1.731 | 2.082 |
| DKT, first diagonal | 0.2 / 0.1 | 2.003 / 1.816 | 2.003 / 1.816 | above 3.18 / 2.729 |
| DKT, second diagonal | 0.2 / 0.1 | 1.300 / 1.511 | above 1.81 / 1.816 | 1.300 / 1.511 |
| DKT, alternating | 0.2 / 0.1 | 0.978 / 1.603 | above 2.00 / 2.348 | 0.978 / 1.603 |

A square simply supported plate in pure shear, buckling load over the closed form, shows
the cause:

| Elements across | DKT, cuts along the tension | DKT, cuts along the compression | DKQ |
|---|---|---|---|
| 2 | 0.42 | 460 | 286 |
| 3 | 0.68 | 362 | 2.41 |
| 4 | 0.81 | 311 | 1.57 |
| 8 | 0.954 | 1.41 | 1.11 |
| 16 | 0.988 | 1.08 | 1.03 |

What the numbers show:

- **Flap and twist are safe on any of these meshes.** They are within 0.5 % of Quad8
  whichever way the quads are cut, because the caps and the closed section carry them as
  membranes in nearly uniform strain.
- **In-plane bending is too stiff.** DKT bends like a thin plate, but its membrane is the
  constant-strain triangle. Gravity bends the blade edgewise, the walls bend in their own
  plane, and the tip moves 4.8, 2.1 and 1.0 % too little on the three meshes. DKQ on the
  same nodes is within 0.2 %. The edgewise frequency (mode 2) is high for the same reason.
- **The skin buckling factor falls towards Quad8's** from 2.00 to 1.82 to 1.73, the way DKQ's
  does (1.67 at h = 0.05 m in Example 36), and is still 9 % high at 91,332 DOFs.
- **The web factor says more about the cut than about the blade.** The webs are only two
  elements deep at h = 0.2 m, three at 0.1 m and six at 0.05 m. A shear buckle folds along the tension.
  Cuts that run that way let so coarse a mesh fold too easily (0.42 and 0.68 of the closed
  form); cuts across the folds hardly let it buckle. That is why the lowest factor of the
  h = 0.2 m blade is 0.98 or 2.00 on the same nodes.
- **The best-looking coarse answer is a coincidence.** DKT at h = 0.1 m gives 1.558,
  1.5 % from Quad8, but in the wrong place: a web mode that is too low has dropped below a skin
  mode that is too high. The finer mesh moves it to 1.731.
- **None of these meshes settles the web's own factor.** On the finest it is still rising on
  DKT (2.08), while DKQ comes from above (2.45 at h = 0.1 m). It is above the skin's.

**On kernel v0.9.18** the meshes are smaller at the same h (16,416, 22,020 and 55,416 DOFs)
and change their element count along the webs through skewed elements. Flap stays within
0.5 % of Quad8 on DKT, and twist within 1.3 % at h = 0.2 m, 2.4 % at 0.1 m and 0.1 % at
0.05 m. The web factors on coarse meshes are worse: DKQ at h = 0.2 m now has a false web
mode at 1.553, below its skin mode at 1.790, and DKT runs from 0.63 to 1.65 there. At
h = 0.05 m DKT gives 1.745, a skin mode, close to the table. The advice below holds.

**In practice:** use DKT for flap, twist and the lowest frequencies of a thin blade
when the mesh has to be triangles. For buckling prefer `quad8_curved` or `tri6`. If it
must be DKT, put at least 8 elements across every panel in shear, look at where the mode
is, and compare two cuts.

## Reading the figure

Left and middle: difference from curved Quad8, solid for DKT cut along the shorter
diagonal, dotted for DKQ on the same nodes. Right: DKT's lowest skin mode (filled) and web
mode (open) for the four cuts; the first and shorter diagonals share their skin values.
A missing point means no such mode among the 30 searched.

## Limits

- **The reference is another mesh of the same package**, with transverse shear (FSDT), which
  the Kirchhoff-Love elements leave out. Example 36 puts the difference at up to 0.4 % of the twist
  and compares the reference with CalculiX.
- **A mode is sorted by where it peaks.** Where skin and web buckle together the sorting is
  arbitrary; the alternating mesh's skin value at h = 0.1 m (2.348) is out of line with the
  other cuts (1.816) and should not be read as a skin factor.
- **Linear buckling only**, and the blade keeps Example 36's pinched trailing edge and open tip.

## Things to try

- Add `("DKT", "alternating", 0.05)` to `RUNS` and watch its web factor.
- Run `shear_panel("tri3_dkt", 32, "tension")` to see the two cuts close up.

References: J.-L. Batoz, K.-J. Bathe and L.-W. Ho, "A study of three-node triangular plate
bending elements", *Int. J. Numer. Meth. Engng* 15 (1980) 1771–1812; S. P. Timoshenko and
J. M. Gere, *Theory of Elastic Stability*, 2nd ed. (1961).

Run it with `python examples/48_blade_dkt_triangles/blade_dkt_triangles.py` (about 40
minutes on one core; `--replot` redraws the figure from `results.json`).
