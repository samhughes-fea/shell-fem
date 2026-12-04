# post_processing

What a solved model is turned into. It may import every earlier stage; nothing
imports it.

| File | Holds |
|---|---|
| `vtk.py` | ParaView files (`write_vtu`, `write_pvd`), with one cell per ply |
| `beam_section_properties.py` | `beam_section_properties` and `transform_beam_stiffness`: 4 × 4, 6 × 6 and 7 × 7 beam stiffness from a shell segment |
| `plots.py` | fringe plots of element results (`surface_fringe`) |

- How to use them: [U3, write ParaView files](https://samhughes-fea.github.io/shell-fem/u/U3_how_to.html#write-paraview-files)
  and [extract beam section properties](https://samhughes-fea.github.io/shell-fem/u/U3_how_to.html#extract-beam-section-properties)
- Theory: [R10](https://samhughes-fea.github.io/shell-fem/r/R10_beam_properties.html)
