# Examples

Worked examples that exercise the package end to end, from a single plate
solve to blade structures. Examples 01–19 cover the laminate mechanics underneath;
20–25 are blade sections, spar caps and blade segments, with 24 and 25 validating
them on the IEA 15 MW published blade. (26, mid-surface meshing, was retired with the station mesher.) 27 checks every shell element on the
standard reference problems, 28 checks linear buckling against closed forms, and 33 checks
geometrically nonlinear statics against the Sze, Liu and Lo benchmarks. The beam-section examples (torsion beyond
Saint-Venant, Timoshenko and Vlasov section stiffness, bending and axial hierarchies, and
sections cut from the implicit geometry) are in
[anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model/tree/main/examples).
Each one lives in its own folder with
its script, the figures it produces and a README that walks through the model
and how to read the results.

| # | Example | What it shows | Main API |
|---|---|---|---|
| 01 | [Kinematic models vs thickness](01_kinematic_models/) | CLPT, FSDT, RZT and layerwise deflections from thin to thick plates, against Navier solutions | `FEAMesh`, kinematic models, `StructuralGlobalSolver` |
| 02 | [Through-thickness stresses](02_through_thickness_stresses/) | σx and τxz in a thick [0/90/0] plate for each theory against exact 3D elasticity, with equilibrium recovery and CalculiX | `ExactStressRecoverer`, `EquilibriumStressRecoverer` |
| 03 | [Result fidelity levels](03_result_fidelity/) | The same solution at Gauss points, elements, nodes and global totals, with convergence against Navier | `ResultsExtractor` |
| 04 | [Thermal warping](04_thermal_warping/) | Cure cool-down shapes of [0/90], [45/-45] and [0/90]s plates, against laminate theory | `HygrothermalState`, `HygrothermalEngine` |
| 05 | [Failure envelopes](https://github.com/samhughes-fea/laminate-constitutive-model/tree/main/examples/01_failure_envelopes/) (moved to laminate-constitutive-model) | Maximum stress, Tsai-Hill, Tsai-Wu and Hashin envelopes for a T300/5208 ply | failure criteria |
| 07 | [CalculiX cross-check](07_calculix_crosscheck/) | Native solver against CalculiX on the benchmark plate | kernels, `StressDistributionVerifier` |
| 08 | [Open hole with Gmsh](08_open_hole_gmsh/) | A graded Gmsh quad mesh around a hole; Kt of four laminates against Lekhnitskii | `GmshPlateBuilder`, `GmshMeshImporter` |
| 09 | [Sandwich panel](09_sandwich_panel/) | Foam-core sandwich: FSDT against RZT, layerwise and sandwich theory | `Ply`, `Laminate`, `MaterialCard` |
| 10 | [Bending-twist coupling](10_bending_twist_coupling/) | Tip twist of an off-axis cantilever against ply angle | clamped supports, `integrate_abd` |
| 11 | [Laminate failure envelope](11_laminate_failure_envelope/) | First-ply failure in N_x–N_y, with and without cure stress | `TsaiWuCriterion`, `HygrothermalState` |
| 12 | [Temperature gradient and moisture](12_temperature_gradient_and_moisture/) | Face-to-face temperature difference; moisture undoing cure warp | `HygrothermalState` gradients |
| 13 | [Stiffness polars](https://github.com/samhughes-fea/laminate-constitutive-model/tree/main/examples/02_stiffness_polars/) (moved to laminate-constitutive-model) | Ex, Gxy and νxy against direction for four stacks | `Laminate`, `integrate_abd` |
| 14 | [Ply-angle sweep](14_ply_angle_sweep/) | Best [±θ]2s angle for four load cases | failure criteria |
| 15 | [Solver scaling](15_solver_scaling/) | Runtime against DOFs for sparse, dense and CalculiX | `SparseLinearSolver`, `DenseLinearSolver` |
| 16 | [Material comparison](16_material_comparison/) | One plate in five library materials: stiffness, strength, mass | `create_default_library`, `ResultsExtractor` |
| 17 | [Pagano benchmark](17_pagano_benchmark/) | All four theories against the exact 3D solution; interlaminar shear and σz from equilibrium | `PaganoPlate`, `EquilibriumStressRecoverer` |
| 18 | [Element comparison](18_element_comparison/) | All five shell elements on the open hole, Kt error against DOFs | `Tri3ShellElement`, `Quad8ShellElement`, `GmshPlateBuilder(element=...)` |
| 19 | [Load combinations](19_load_combinations/) | Body, pressure-field, line and thermal cases on a propped cantilever, solved once and combined | `solve_many`, `LoadCombination`, `add_spring` |

### Blade structures

| # | Example | What it shows | Main API |
|---|---|---|---|
| 20 | [Blade beam properties](20_blade_beam_properties/) | Section stiffness and centres from a shell model; bend-twist coupling from off-axis caps, against thin-walled beam theory and PreComp | `BladeBuilder.from_shell_mesh`, `beam_section_properties` |
| 21 | [Spar cap ply drops](21_spar_cap_ply_drops/) | A tapered, twisted blade whose caps come from a ply book with ply drops, against a thin-walled beam; per-ply failure; ParaView output | `Layup`, `PlyDefinition`, `write_vtu` |
| 22 | [Ply drop in 3D](22_ply_drop_solid_detail/) | Interlaminar shear and peel at a cap ply drop from layered Hex20 solids inside a shell model; equilibrium checks and a mesh study of the corner singularity | `solid_block`, `merge_coincident_nodes`, `couple_shell_to_solid` |
| 23 | [Sandwich blade segment](23_blade_segment/) | Foam-cored panels, caps and webs under pressure, gravity and outboard loads; shell against beam | `distributing_link`, `beam_section_properties`, `write_vtu` |
| 24 | [IEA 15 MW section properties](24_iea15mw_section_properties/) | The published blade at six stations on the kernel mesh (PreComp sectors as sub-partitions) against PreComp and the published data; thick-tube torsion on the mid-surface mesh | `build_pcomp`, `beam_section_properties` |
| 25 | [CalculiX on a blade segment](25_blade_calculix_crosscheck/) | A 20 m IEA 15 MW segment under operating loads: deflection, twist and ply stresses against CalculiX S8R | `CalculiXKernelAdapter`, `AnalysisModel` |
| 27 | [Shell obstacle course](27_shell_obstacle_course/) | Every shell element on the standard reference problems (Scordelis-Lo roof, pinched cylinder and hemisphere, twisted beam); the warping correction and drilling stiffness of flat elements | `shell_fem.verification.shell_benchmarks` |
| 28 | [Linear buckling](28_linear_buckling/) | Every shell element against classical buckling loads: simply supported plates in compression (aluminium and cross-ply), shear and restrained heating, a cantilever column, a cylinder in axial compression | `LinearBucklingRunner`, `shell_fem.verification.buckling_benchmarks` |
| 29 | [Full-blade loading](29_full_blade_loading/) | A tapered, twisted 10 m NACA blade on the kernel's curved Quad8 shell mesh, clamped at the root under spanwise aero force and torque, gravity and rotation, and a ULS combination: root loads, deflection, twist and the ULS buckling mode | `BladeStaticRunner`, `blade_loads`, `shell_fem.verification.blade_benchmarks` |
| 30 | [Mesh convergence](30_mesh_convergence/) | The Example 29 blade on two ladders of five refined kernel meshes, flat Quad4 (4k to 70k DOFs) and curved Quad8 (11k to 81k DOFs): observed order, Richardson extrapolation and ASME GCI of tip deflection, twist, root loads and the ULS buckling factor; a tube ladder against beam theory | `blade_convergence_study`, `MeshConvergenceStudy`, `processing.diagnostics.grid_convergence_index` |
| 31 | [Ply failure](31_ply_failure/) | The Tsai-Wu index of every ply of the Example 29 blade under every load case and their envelope: span-chord maps of both surfaces, the section through the worst point, the worst index per region along the span and the governing ply | `BladeStaticRunner(failure_criterion=...)`, `ply_failure_field`, `failure_envelope`, `post_processing.plots` |
| 32 | [Full blade against CalculiX](32_full_blade_calculix/) | The Example 29 blade on its curved Quad8/Tri6 mesh through the native solver and CalculiX S8R/S6 for every load case: deflection, twist, nodal displacements, spar-cap fibre stress and the ULS linear buckling factors and modes | `CalculiXKernelAdapter`, `AnalysisModel(buckling_modes=...)` |
| 33 | [Geometric nonlinearity](33_geometric_nonlinearity/) | Newton with corotational shells on the Sze, Liu and Lo (2004) benchmarks: a cantilever rolled into a ring, a cantilever under a large end force, a slit annular plate, a pinched hemisphere and the snap-through of a hinged roof | `GeometricNonlinearRunner`, `shell_fem.verification.nonlinear_benchmarks` |
| 34 | [Isogeometric blade](34_isogeometric_blade/) | The Example 29 blade (open tip) as eight joined isogeometric Kirchhoff-Love patches on the kernel's partitions, against its curved Quad8/Tri6 mesh under flap, edge and torsion tractions | `KernelBladeShell`, `KirchhoffLoveShell` |
| 35 | [Blade collapse](35_blade_collapse/) | The Example 29 blade under ULS past linear buckling to collapse by arc length, from first-mode imperfections of 0.1 to 1 skin thickness, on a mesh ladder and against CalculiX NLGEOM | `ArcLengthRunner`, `ModalImperfection` |
| 36 | [Blade element comparison](36_blade_element_comparison/) | The Example 29 load cases (open tip) on curved Quad8 (FSDT), CalculiX, flat DKQ facets and the isogeometric spline blade: tip motion, twist, cap fibre stress, buckling, DOFs and run time | `BladeBuilder.from_shell_mesh(kirchhoff=True)`, `KernelBladeShell`, `CalculiXKernelAdapter` |
| 38 | [Free vibration](38_free_vibration/) | Every shell element's first six frequencies against Leissa's plates, a Navier [0/90]s plate and a Sanders cylinder, with consistent and HRZ-lumped mass and the convergence rate | `vibration_modes(mass=...)`, `verification.vibration_benchmarks` |
| 39 | [Curvature matrix](39_curvature_matrix/) | Every MITC element (MITC4+, MITC3+, MITC9 on 8 and 9 nodes, untied Tri6) and the isogeometric Kirchhoff-Love patch on flat, singly and doubly curved shells at R/t 10 to 1000, regular and distorted meshes, three densities; OpenSG on flat elements | `shell_fem.verification.curvature_matrix` |
| 40 | [Section reference boxes](40_section_reference_boxes/) | Reference case R1 for the section model: a short cantilever box under gravity, rotation and internal pressure, with grid convergence and beam theory; a pressurised tube | `shell_fem.verification.section_reference_cases` |
| 41 | [Section reference tubes](41_section_reference_tubes/) | Reference case R2 for the section model: a kernel elliptical tube, straight, pretwisted, curved and both, with aluminium and three laminated walls, under uniform forces and a Bredt torque | `shell_fem.verification.section_reference_cases` |
| 42 | [Section reference taper and core](42_section_reference_taper_core/) | Reference case R3 for the section model: the Example 41 tube tapering to half its chord, with an aluminium and a sandwich wall, against a beam integrated along the taper | `shell_fem.verification.section_reference_cases` |
| 43 | [Section reference hygrothermal](43_section_reference_hygrothermal/) | Reference case R4 for the section model: the Example 41 tube heated, wetted and under a gradient through the wall, against the walls' free strains | `shell_fem.verification.section_reference_cases` |
| 44 | [Section reference end effects](44_section_reference_end_effects/) | Reference case R5 for the section model: the Example 40 box's stress near its clamp under a tip force and a tip torque, and the wall bending at a two-ply drop | `shell_fem.verification.section_reference_cases` |
| 45 | [Fibre rule tube](45_fibre_rule_tube/) | Reference case R6 for the section model: a tube whose carbon tape follows a geodesic rule the kernel evaluates per element; Clairaut's angles, the cylinder against a constant angle, mesh convergence | `shell_fem.verification.fibre_rule_cases` |
| 46 | [Spinning structures](46_spinning_structures/) | Reference case R8 for the section model, and the checks of the spinning-frame modes: a spinning ring against the closed form, a rotating strip against beam theory, a coned strip and a thin plate about the shape the rotation gives them, a plate and a cylinder against CalculiX, and a box spinning about its long axis, turning like a blade and under an axial load | `rotating_modes`, `campbell_diagram`, `vibration_modes(prestress=...)` |
| 47 | [Ring buckling under external pressure](47_ring_pressure_buckling/) | A thin ring under follower and dead pressure on six elements against the closed forms (3, 4 and, held at three points, 36/11 EI/R³), then the path after buckling to contact against the elastica | `ArcLengthRunner(pressure="follower")`, `ModalImperfection` |
| 48 | [A whole blade on DKT triangles](48_blade_dkt_triangles/) | The Example 29 blade on `tri3_dkt` against curved Quad8 and DKQ: tip motion, frequencies and buckling on three meshes, and how the direction of the cuts changes shear buckling | `BladeBuilder.from_shell_mesh(kirchhoff=True)`, `CLPTModel` |
| 49 | [Vibration in water](49_vibration_in_water/) | The strip added mass on cantilever plates against measured frequencies and a potential-flow solution for spans of 1 to 10 chords, in bending and twist, and how to spread it over a closed box | `vibration_modes(added_mass=...)`, `StripHeaveAddedMass(areal_density=...)` |

Examples 01–27 are linear static analyses. Example 28 is linear buckling, example 33
geometrically nonlinear statics, examples 38 and 49 free vibration in air and in water, example 39 a matrix of
linear static benchmarks, examples 40 to 45 reference cases for the section model and example 46
vibration of spinning and prestressed structures. Each one compares its results with a
reference: a closed-form or series solution, exact 3D elasticity, laminate or
thin-walled beam theory, CalculiX, PreComp or published data.

## Running

From the repository root:

```bash
pip install -e ".[examples]"     # the package plus matplotlib and Gmsh
python examples/run_all.py       # every example, figures into each folder
python examples/03_result_fidelity/result_fidelity.py   # or one at a time
```

The scripts also run straight from a clone without installing, because they add
`src/` to the import path. Examples 08 and 18 need Gmsh. Examples 07, 25 and 32 need CalculiX on the `PATH`
as `ccx` (`apt install calculix-ccx`) and skip themselves without it. Examples 24 and 25
read the IEA 15 MW blade from the private blade data (clone it to
`private_data/`, git-ignored, or set `PRIVATE_DATA_DIR`) and skip themselves
without it; blade definitions, and the numbers and figures computed from them, are never
committed here. Example 02
adds a CalculiX overlay when `ccx` is present.

## Layout

```
examples/
├── README.md                   this index
├── run_all.py                  runs every example in order
├── _shared/
│   ├── plotting.py             plot style, colours, save(), simply_supported()
│   ├── analytical.py           Navier series solutions used as references
│   ├── membrane.py             one-element membrane cell for failure envelopes and sweeps
│   ├── iea15mw.py              IEA 15 MW blade stations as BladeBuilder regions and laminates
│   ├── private_data.py     finds the private blade data checkout
│   └── thin_wall.py            thin-walled beam reference for closed multi-cell sections (examples 20, 21)
└── NN_<name>/
    ├── README.md               walkthrough with the figures
    ├── <name>.py               the script
    ├── figures/*.png           output (committed, so the READMEs render on GitHub)
    └── vtk/                    ParaView files from the blade examples (not committed)
```

## Plot conventions

- Colours are fixed per kinematic model across every figure: CLPT blue, FSDT
  orange, RZT green, layerwise yellow.
- Analytical and external references are drawn in black: dashed or dotted lines
  for closed-form solutions, hollow circles for CalculiX.
- Each figure's title states the finding; the grey note under the figure lists
  the model data.
