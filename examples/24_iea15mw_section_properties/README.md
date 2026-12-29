# 24 · IEA 15 MW blade: section properties against PreComp

Example 20 extracts beam properties from a shell model of an invented section.
This one checks them on a real blade. The IEA Wind 15 MW reference turbine
publishes its blade as a full layup, and its turbine models carry the beam
properties made from it. Six stations of that blade are rebuilt as shell models
and compared with PreComp, run on exactly the same sections, and with the
published data.

The numbers and figures are computed from private blade data, so none is committed
([G-0026](https://github.com/samhughes-fea/repository-guidelines/blob/main/decisions/G-0026-public-reference-designs-can-be-local.md)).
The script prints a table for each station and writes three figures to `figures/`
(git-ignored): the sections with their tension, shear and mass centres; EA, EI, GJ and mass
along the span; and the torsion check.

## The reference data

| Item | Value |
|---|---|
| Blade | IEA Wind 15 MW offshore reference turbine, 117 m blade ([IEAWindTask37/IEA-15-240-RWT](https://github.com/IEAWindTask37/IEA-15-240-RWT), `WT_Ontology/IEA-15-240-RWT.yaml`) |
| Stations | r = 4.0 m (root tube), 28.2 m (max chord, flatback), 44.3, 64.5, 84.7 and 104.8 m |
| Materials | Carbon UD spar caps, glass UD trailing-edge reinforcement, glass triax skins, glass biax webs, foam cores, gelcoat (the yaml's 2D orthotropic constants) |
| PreComp | WISDEM 4.2.8's Python port of NREL's PreComp |
| Published data | The `elastic_properties` 6 × 6 stiffness and mass data in the same yaml |

The NREL 5 MW blade was the other candidate. Its windIO file (in WISDEM's
examples) says its layup was changed for manufacturability and no longer
reproduces the published NREL 5 MW properties, so it cannot be checked like for
like. The IEA 15 MW file holds both the layup and the properties.

The blade's section data (airfoil points, sector boundaries on each surface,
laminae per sector, web positions, as PreComp sees them at six stations) are not
stored in this public repository. They live in the private blade data
catalogue as `iea15/derived/sections/precomp/precomp_sections.json`, made there by running WISDEM's
blade model on the yaml and re-running PreComp with zero twist so its properties
are in the chord frame. To run examples 24 and 25, clone that catalogue to
`private_data/` at the root of this repository (git-ignored) or set
`PRIVATE_DATA_DIR`; without it they print a notice and skip. The script's
output stays on your machine.

## The model

| Item | Value |
|---|---|
| Segment | Prismatic, 8 chords long, properties measured over the middle fifth; tip open |
| Mesh | The geometry kernel's curved 8-node mesh of the skin and web mid-surfaces (`quadratic_shell_mesh`), FSDT, 32 along the span, chordwise size 1.5% of the perimeter; the kernel's linear Quad4 mesh of the same partitions for the torsion comparison |
| Skins | Each PreComp sector is a kernel sub-partition (a stepped band whose edges are mesh lines; boundaries within 0.3% of the chord of a partition end dropped); every skin element takes its sector's laminate, laid from the outer mould line inward as PreComp has it |
| Webs | The kernel's webs at the PreComp web positions, between the skins' mid-surfaces |
| Trailing edge | The kernel's medial trailing edge (decision 0030): the profile keeps its blunt or flatback trailing edge, whose aft face is a `trailing_edge_closure` partition carrying PreComp's trailing-edge web laminate; where the section ends thinner than its plies, the `trailing_edge_bond` carries both sides' laminae pressed into its thickness |

```bash
python examples/24_iea15mw_section_properties/iea15mw_section_properties.py
```

It takes about 15 minutes on four cores (six curved-Quad8 and six Quad4 models).

## Walkthrough

1. **From PreComp sections to the kernel mesh.** `examples/_shared/iea15mw.py`
   reads a station and lofts it with the geometry kernel (`2D-F-LC-0R`, two webs,
   skin thickness the median sector thickness). PreComp places sectors by chord
   fraction on each surface separately, so each sector piece becomes a kernel
   `SubPartition` of its skin partition: the partition mesher puts a mesh line on every
   sector boundary, and `assign_sub_partitions` says which band each element is in.
   Every element then gets its sector's laminate with `build_pcomp`, offset so its
   outer face is on the mould line (`_shared/kernel_blade.py`). PreComp lists laminae
   from the outer surface inward; a `Laminate` runs from its bottom face (inside the
   section), so the order is reversed:

   ```python
   blade = build_segment(station, 8 * station["chord"], n_span=32, h_perimeter=0.015, element="quad8_curved")
   props = beam_section_properties(blade)
   ```

2. **Comparable numbers.** PreComp gives EA, the flap and edge stiffnesses and
   their coupling about the tension centre, GJ, and the tension, shear and mass
   centres. The shell model's 4 × 4 stiffness about the pitch axis is reduced to
   the tension centre the same way. The published 6 × 6 is Timoshenko (with
   shear), so its 4 × 4 compliance block is used (shear forces free, as in the
   shell extraction), and only frame-free numbers are compared: EA, the principal
   bending stiffnesses and GJ. Its axes turn out to be chord-aligned, so its
   shear centre is shown too.

3. **Torsion check.** A thick steel tube with a known GJ is meshed by the kernel on
   its mid-surface, with flat Quad4 and curved Quad8 shells.

## Results

What the comparison shows, in words:

- **Axial, flap bending, mass: slightly below PreComp, for a known reason.** PreComp
  takes each laminate's area as its mould-line length × thickness. The shell model,
  on the mid-surface, takes the mid-wall length, which is shorter by about π t
  around a closed section: a factor of 1 − t/2R on a tube.
- **Edge bending: on PreComp's outboard, below it on the flatbacks, where PreComp counts
  the trailing-edge web twice.** On the flatbacks PreComp runs its trailing-edge web over
  the whole height of the aft face while both skins already fill most or all of that face,
  so it counts the same material twice at the largest distance from the tension centre.
  An area integral that counts each piece of material once lies between the shell model
  and PreComp there, close to the shell model (anisotropic-section-model#436). Before the
  medial trailing edge, this example also closed the outboard trailing edges by bringing
  both surfaces together over the last 10% of the chord, which took most of the edgewise
  gap there (bug log EX-004).
- **Shear centre: follows the published data, not PreComp.** PreComp puts the shear centre
  on top of the tension centre at every station; the shell model puts it further forward,
  between the webs, as the published data does.
- **GJ: between PreComp and the published data, closer to the published.** PreComp's torsion
  comes from a simplified thin-wall shear-flow model, and published comparisons with
  finite-element section tools (VABS, BECAS) report its torsional stiffness and shear centre
  as its least reliable outputs.
- **The published data is not PreComp on this layup.** It was made with another tool or an
  earlier layup. It is a second reference here, not the like-for-like one.

### Torsion on the mid-surface mesh

The kernel meshes skins on their mid-surface, which keeps the torsional stiffness of
thick closed sections on flat and curved shells alike: on the thick tube the Quad4
mesh is within 0.5% of the exact GJ at every thickness up to t/R = 0.06, and curved
Quad8 within 0.15%. (Flat facets with the skin left on the outer surface and offset
inward lose up to 35% of it, which is why a mould-line mesh is not offered; see the
Limitations in the package README.) Walls thicker than the kernel's skin are still offset from the nodes here, so GJ is
somewhat low, most on flat Quad4 ([bug log SO-006](../../docs/d/D6_bug_log.md#so-006)).

## Things to try

- Add stations: edit `TARGETS` in private blade data's `iea15/derived/sections/precomp/make_precomp_sections.py`
  and rerun it (needs `pip install wisdem pyyaml`).
- Pass `element="quad4"` to `build_segment` for the kernel's linear mesh.
- Compare the flap-edge coupling `EI_flap_edge` with PreComp's `EI_flap_edge`
  in the JSON, both in the chord frame.
