# V7 · CalculiX comparisons

## Scope

Checks the solver against an independent, widely used code on the same meshes: a
laminated plate, a 20 m blade segment, and the full blade in statics and buckling.
CalculiX expands its composite shells (S8R, S6) into 20-node and 15-node bricks with
the plies inside, so it is a different formulation from the shells of
[R2](../r/R2_flat_shells.md) and [R3](../r/R3_curved_shells.md), and the comparison
tests the element, the laminate and the buckling solve of [R7](../r/R7_linear_buckling.md)
together.

## Method

The CalculiX backend ({py:class}`~shell_fem.CalculiXKernelAdapter`) writes the same mesh node
for node, with the same laminates, supports and loads, runs `ccx` and reads its results
back. CalculiX 2.21 is run with one thread: multithreaded runs of the 54k-DOF blade
gave wrong and varying results.

| Model | Mesh | Loads |
|---|---|---|
| Plate (example 07) | 200 mm $[0/45/-45/90/0/90]$ T300/5208, simply supported; 10 × 10 Quad4 against S8R | 1 kPa and a 50 K cool-down |
| Blade segment (example 25) | IEA 15 MW, r = 64.5 to 84.7 m; kernel Quad4 (4440) and curved Quad8 (1380) meshes | pressure, gravity, tip shear |
| Full blade (example 32) | 10 m blade of example 29; 3129 curved Quad8 and Tri6, 53,916 DOF | aero, gravity, rotation, ULS; linear buckling |

```{figure} ../../examples/32_full_blade_calculix/figures/full_blade_calculix.png
:width: 100%

**Figure V7.1.** The full blade against CalculiX. Drawn by
`examples/32_full_blade_calculix`.
```

## Results

| Model | Quantity | Difference |
|---|---|---|
| Plate | UX, UY, UZ | 0.49%, 0.58%, 1.12% of the peak |
| | $\sigma_{11}$, $\sigma_{22}$ at the centre element | 1.64%, 0.36% |
| Curved panel, curved Quad8 against S8R | displacement | within 0.2% |
| Blade segment, Quad4 | tip flap, edge, twist | 0.5%, 0.4%, 0.6% |
| Blade segment, curved Quad8 | tip flap, twist | 0.6%, 1.2% |
| | fibre stress in the suction cap | 5.7% of the peak |
| Full blade, ULS | tip flap 337.3 mm against 339.2 mm | 0.6% |
| | tip twist, fit to every node of the tip section | 0.5% |
| | spar-cap fibre stress at the root | 0.4% |
| Full blade, open tip (example 36), ULS | spar-box twist from its four corners, −0.4125° against −0.4030° | 2.3% |
| Full blade, buckling | modes 1–4, load factor 1.585 against 1.570 for mode 1 | 0.9–1.0% (MAC ≥ 0.997) |

## Findings

CalculiX is about 1% more flexible throughout, in the direction expected of a brick
expansion with reduced integration. The largest differences are local stresses, which
depend on where each code samples them.

CalculiX is stiffer in twist where the spar caps are offset from the skin: the spar-box
twist of the 10 m blade is 2.3% lower in CalculiX, with or without the tip closure, and
within 0.1% under pure torque once the caps are centred. CalculiX makes a rigid knot at
every node where a web meets a cap, and offsets with knots deform too stiffly; about
0.7% of the gap is the transverse shear that the native FSDT shells carry through the
offset. Example 32's tip twist agrees within 0.5% only because it fits a rotation to
every node of the tip section, which the tip closure holds rigid
([bug log EX-002](../d/D6_bug_log.md#ex-002)).

## Limits

The comparison needs a local CalculiX; the tests that run it are skipped without one.
CalculiX segfaults printing element results for composite shells with more than 13
layers; the writer merges identical neighbouring plies to stay under it.

## Recorded numbers

Public CI also checks the plate without CalculiX. `tests/golden/calculix_plate.json`
holds what CalculiX 2.21 printed for it (every node's translations and the centre
element's ply stresses), with the program version, the date, the command and the
SHA-256 of the deck the adapter wrote; only these numbers are kept, never CalculiX's own
files. `tests/test_recorded_references.py` compares the native solver with them (UX,
UY, UZ within 2 % of the peak; $\sigma_{11}$ and $\sigma_{22}$ within 3 %), fails if the
deck writer no longer writes the recorded deck, and, where `ccx` is installed, reruns
CalculiX and checks it reproduces the file. `scripts/record_calculix_reference.py` is
the only way the file changes (`golden-change`).

## The adapters

The CalculiX and Nastran adapters are this repository's local verification against
proven codes on the same model, kept here under the shared
[external-codes](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/verification_and_validation/external-codes.md)
rule: `ccx` and `nastran` are found on `PATH`, never bundled; each result carries the
program's version (`KernelResult.program_version`); a run that times out is killed with
every process it started; and importing `shell_fem` does not load them. An orchestrator
imports them rather than copying them.

The tests: `tests/test_kernels.py`, `tests/test_recorded_references.py`. The examples: `examples/07_calculix_crosscheck`,
`examples/25_blade_calculix_crosscheck`, `examples/32_full_blade_calculix`.
