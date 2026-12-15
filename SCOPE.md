# Scope

**Type: tool** ([repository types](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/repo-types.md)),
layer 4 of the suite: it imports implicit-geometry-kernel and
laminate-constitutive-model.

`shell-fem` is layered shell and solid finite elements for composite
structures, blades above all: the high-fidelity reference model of the suite.

## In scope

- Shell (Tri3, Quad4, Quad8, curved Quad8 / Tri6, curved MITC4, MITC4+, MITC3+ and MITC9) and layered solid (Hex8 /
  Hex20) elements, links, springs and supports.
- Building a full 3D blade model from the geometry kernel's lofted geometry and
  shell mesh, with the laminates a ply book tool hands in through laminate maps
  and callbacks; a mesh-level `Layup` for meshes that are not the kernel's.
- Loads, linear and geometrically nonlinear statics, buckling, mass.
- Stress recovery through the thickness and failure.
- Beam section properties extracted from the shell model, as a reference for the
  section model.
- Benchmarks and verification cases.

## Out of scope

| Topic | Where it belongs |
| --- | --- |
| Blade and section geometry, the shell mesh | [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) |
| Ply and laminate constitutive behaviour | [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) |
| Cross-section stiffness models | [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) |
| Beam solvers | [1d-fem](https://github.com/samhughes-fea/1d-fem) |
| Ply books: plies, materials, angles, stacking and drop rules | [plybook](https://github.com/samhughes-fea/plybook) (its laminates are handed in; shell-fem never imports it) |
| Design load cases of a standard: which cases run, their conditions and partial safety factors | the orchestrator, which hands each load case in |
