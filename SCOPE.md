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
- Beam section properties extracted from the shell model
  (`beam_section_properties`), only to check the section model, which is the single
  source of section properties at a station.
- Benchmarks and verification cases.

## Boundaries with the neighbours

shell-fem is the reference, not a source. Its results are compared with the section
model and the beam solver; they are never fed into them as inputs.

| Neighbour | shell-fem takes | shell-fem never does |
| --- | --- | --- |
| implicit-geometry-kernel | Blade geometry and shell meshes, linear and quadratic, with the curvature of the kernel's decision 0029 (hard rule 17) | Build its own blade geometry or work around a kernel gap |
| laminate-constitutive-model | Laminates and ply properties | Its own ply law |
| plybook (never imported) | Laminates through the laminate callback (`PlyBook.laminate` fits `blade_kernel_mesh.py`'s callback as it is), with the kernel's fibre angles passed on as `angles=` (kernel decision 0051) | Decide plies on kernel meshes, or evaluate a fibre rule; its own `Layup` is for meshes that are not the kernel's |
| bem | Nothing in the package: the caller hands in the added mass coefficient, or matrices along the span. Example 49 calls bem for it | Compute water loads |
| anisotropic-section-model, 1d-fem | Nothing: it never imports them (hard rule 16) | Feed its results into them as inputs; it only compares |

The reference cases the section model needs from shell-fem are listed in the
[roadmap](docs/d/D9_roadmap.md#reference-cases-for-the-section-model).

## Out of scope

| Topic | Where it belongs |
| --- | --- |
| Blade and section geometry, the shell mesh | [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) |
| Ply and laminate constitutive behaviour | [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) |
| Cross-section stiffness models | [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) |
| Beam solvers | [1d-fem](https://github.com/samhughes-fea/1d-fem) |
| Ply books: plies, materials, angles, stacking and drop rules | [plybook](https://github.com/samhughes-fea/plybook) (its laminates are handed in; shell-fem never imports it) |
| Design load cases of a standard: which cases run, their conditions and partial safety factors | the orchestrator, which hands each load case in |
