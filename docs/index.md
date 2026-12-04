# shell-fem

`shell-fem` is a Python package of layered shell and solid finite elements for
composite structures, blades above all: wind and tidal turbine blades, helicopter
blades and aircraft wings, with sandwich and monolithic skins, spar caps and shear
webs, from thin plates to thick laminates. It is the high-fidelity reference model of
a small suite of packages:

| Package | Holds |
| --- | --- |
| [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) | Blade and section geometry and the blade shell mesh |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | Materials, plies, laminates, the kinematic theories and failure criteria (re-exported here) |
| **shell-fem** | Shell and solid elements, solvers, stress recovery, blade models, CalculiX and Nastran kernels |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | Thin-walled beam-section theory |
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | Beam solvers |

## What it does

- **Elements.** Kirchhoff-Love shells (DKT triangle, DKQ quad) and Mindlin-Reissner
  shells (flat and curved MITC4, curved Quad8, MITC3 triangle, MITC6 Tri6, flat Quad8),
  behind one `ShellElement` interface, plus layered Hex8 / Hex20 solids, RBE2 / RBE3
  links and springs. See the [element library](guide/elements.md).
- **Laminates.** 3D orthotropic plies, ply books with ply drops, and four kinematic
  theories: CLPT, FSDT, refined zig-zag and layerwise. See
  [materials and laminates](guide/materials.md).
- **Blade models.** Shell models built straight on the geometry kernel's lofted blade
  mesh, with beam section properties (6 × 6 and 7 × 7) extracted from the shell model.
  See [meshing and blade models](guide/meshing.md).
- **Analyses.** Linear statics with many load cases on one factorisation, linear
  buckling, natural frequencies, and mesh convergence studies with the ASME grid
  convergence index. See [solvers](guide/solvers.md).
- **Results.** Gauss point to global totals, through-thickness stresses including σz
  and interlaminar shear from 3D equilibrium, per-ply failure indices and ParaView
  output. See [results](guide/results.md).
- **External solvers.** The same model written to CalculiX and Nastran decks, run and
  read back for comparison. See [external solvers](guide/external-kernels.md).

Every element and solver is checked against closed-form, series, 3D-elasticity or
CalculiX references; the [verification](verification.md) page collects the results and
the [examples](examples/index.md) show each one worked through.

## Where to start

1. [Install the package](getting-started.md#install) and run the quick start.
2. Pick an element from the [element library](guide/elements.md).
3. Browse the [examples](examples/index.md), which each come with a script and figures.
4. Look up a class or function in the [API reference](api/index.md).
