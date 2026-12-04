# 24 · IEA 15 MW blade: section properties against PreComp

Example 20 extracts beam properties from a shell model of an invented section.
This one checks them on a real blade. The IEA Wind 15 MW reference turbine
publishes its blade as a full layup, and its turbine models carry the beam
properties made from it. Six stations of that blade are rebuilt as shell models
and compared with PreComp, run on exactly the same sections, and with the
published data.

![The six sections with their tension, shear and mass centres](figures/iea15mw_sections.png)

![EA, EI, GJ and mass along the span: shell model, PreComp and the published data](figures/iea15mw_properties.png)

![Torsion: a thick tube on the kernel's mid-surface mesh, and GJ of the blade](figures/iea15mw_torsion.png)

## The reference data

| Item | Value |
|---|---|
| Blade | IEA Wind 15 MW offshore reference turbine, 117 m blade ([IEAWindTask37/IEA-15-240-RWT](https://github.com/IEAWindSystems/IEA-15-240-RWT), `WT_Ontology/IEA-15-240-RWT.yaml`) |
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
stored in this public repository. They live in the private reference-blades
catalogue as `iea15/derived/sections/precomp/precomp_sections.json`, made there by running WISDEM's
blade model on the yaml and re-running PreComp with zero twist so its properties
are in the chord frame. To run examples 24 and 25, clone that catalogue to
`reference_blades/` at the root of this repository (git-ignored) or set
`REFERENCE_BLADES_DIR`; without it they print a notice and skip. The figures and
results below are committed as usual.

## The model

| Item | Value |
|---|---|
| Segment | Prismatic, 8 chords long, properties measured over the middle fifth; tip open |
| Mesh | The geometry kernel's curved 8-node mesh of the skin and web mid-surfaces (`quadratic_shell_mesh`), FSDT, 32 along the span, chordwise size 1.5% of the perimeter (2200–3200 elements); the kernel's linear Quad4 mesh of the same partitions for the torsion comparison |
| Skins | Each PreComp sector is a kernel sub-partition (a stepped band whose edges are mesh lines; boundaries within 0.3% of the chord of a partition end dropped); every skin element takes its sector's laminate, laid from the outer mould line inward as PreComp has it |
| Webs | The kernel's webs at the PreComp web positions, between the skins' mid-surfaces |
| Trailing edge | The kernel closes the skin mid-surfaces where they meet, so the flatback trailing-edge web is left out and the last 0.5–2.6% of the chord is not meshed (see Results) |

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
   bending stiffnesses and GJ. Its axes turn out to be chord-aligned (its tension
   centre matches PreComp's at every station), so its shear centre is shown too.

3. **Torsion check.** A thick steel tube with a known GJ is meshed by the kernel on
   its mid-surface, with flat Quad4 and curved Quad8 shells.

## Results

| Station r [m] | EA | EI flap | EI edge | GJ | mass | tension centre x/c | shear centre x/c (shell / PreComp / published) |
|---|---|---|---|---|---|---|---|
| 4.0 | 0.981 | 0.981 | 0.981 | 0.981 | 0.981 | 0.500 / 0.500 | 0.500 / 0.500 / 0.500 |
| 28.2 | 0.989 | 0.991 | 0.961 | 1.026 | 0.984 | 0.419 / 0.420 | 0.315 / 0.418 / 0.322 |
| 44.3 | 0.989 | 0.991 | 0.948 | 1.149 | 0.983 | 0.366 / 0.366 | 0.286 / 0.362 / 0.290 |
| 64.5 | 0.990 | 0.993 | 0.957 | 1.197 | 0.985 | 0.354 / 0.355 | 0.265 / 0.353 / 0.268 |
| 84.7 | 0.973 | 0.974 | 0.920 | 1.398 | 0.973 | 0.313 / 0.320 | 0.243 / 0.320 / 0.255 |
| 104.8 | 0.981 | 0.987 | 0.945 | 2.077 | 0.981 | 0.327 / 0.333 | 0.246 / 0.333 / 0.279 |

Stiffness and mass columns are shell model / PreComp.

- **Axial, flap bending, mass: 1–3% below PreComp, for known reasons.** PreComp
  takes each laminate's area as its mould-line length × thickness. The shell model,
  on the mid-surface, takes the mid-wall length, which is shorter by about π t
  around a closed section. At the root tube (t/R = 0.04) that is the
  1 − t/2R = 0.981 of the table, and there the shell model matches the published
  data exactly: EA 4.605e10 against 4.605e10, mass 3127 against 3127 kg/m, GJ
  8.757e10 against 8.749e10. Outboard the trailing edge adds to it (next point).
  The geometry, layup and materials are otherwise identical, so this checks the
  kernel section, the sector mapping, the laminate order and the stiffness
  extraction.
- **Edge bending: 4–8% below PreComp, from the trailing edge.** The geometry kernel
  meshes the skins on their mid-surfaces and closes them where they meet, so on a
  sharp trailing edge the last part of the chord, where the skins are thinner apart
  than the skin is thick, is not meshed: 0.5% of the chord at the flatback stations,
  2.6% at r = 84.7 m and 1.9% at r = 104.8 m. There the glass trailing-edge
  reinforcement sits at the largest distance from the tension centre, so edgewise
  stiffness loses most (0.920 at r = 84.7 m) and EA and mass 1–2%. At the flatback
  stations (r = 28.2 to 64.5 m) the kernel also has no trailing-edge web, so the
  flatback is pinched shut. The station mesher this example used before meshed to
  the mould-line trailing edge and closed flatbacks with a web, and agreed with
  PreComp in EI edge within 1.6%. A trailing-edge closure that keeps the full chord
  is a geometry kernel to-do.
- **Tension centre:** within 0.1% of the chord of PreComp inboard, and 0.6–0.7% further
  forward outboard, where the trailing edge is cut short.
- **Shear centre: follows the published data, not PreComp.** PreComp puts the
  shear centre on top of the tension centre at every station. The shell model
  puts it 7–10% of the chord further forward, between the webs, within 0.7% of
  the chord of the published value inboard and 1–3% outboard.
- **GJ: between PreComp and the published data, closer to the published.** At
  the root tube the shell model is within 0.1% of the published GJ and PreComp is
  2% over it. Outboard, PreComp falls below half of the published GJ while the
  shell model stays 3–19% below it (the cut trailing edge takes some of its
  closed-cell area outboard). PreComp's torsion comes from a simplified
  thin-wall shear-flow model, and published comparisons with finite-element
  section tools (VABS, BECAS) report its torsional stiffness and shear centre as
  its least reliable outputs, which is what this shows.
- **The published data is not PreComp on this layup.** Its EA is up to 10% below
  PreComp's on the current yaml, so it was made with another tool or an earlier
  layup. It is a second reference here, not the like-for-like one.

### Torsion on the mid-surface mesh

The kernel meshes skins on their mid-surface, which keeps the torsional stiffness of
thick closed sections on flat and curved shells alike: on the thick tube the Quad4
mesh is within 0.5% of the exact GJ at every thickness up to t/R = 0.06, and curved
Quad8 within 0.15%. (Flat facets with the skin left on the outer surface and offset
inward lose up to 35% of it, which is why a mould-line mesh is not offered; see the
Limitations in the package README.) On the blade the Quad4 model agrees with curved
Quad8 in GJ within 2.3% at every station.

## Things to try

- Add stations: edit `TARGETS` in reference-blades' `iea15/derived/sections/precomp/make_precomp_sections.py`
  and rerun it (needs `pip install wisdem pyyaml`).
- Pass `element="quad4"` to `build_segment` for the kernel's linear mesh.
- Compare the flap-edge coupling `EI_flap_edge` with PreComp's `EI_flap_edge`
  in the JSON, both in the chord frame.
