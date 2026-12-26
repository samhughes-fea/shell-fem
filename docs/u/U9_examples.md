# U9 · Example gallery

Each example is a folder in [`examples/`](../../examples/) with a script, its figures
and a README that walks through the model and checks it against a reference. Run them
all with `python examples/run_all.py` after `pip install -e ".[examples]"`; examples
07, 25 and 32 need CalculiX, 08 and 18 need Gmsh, and 24 and 25 need the private
blade data and skip themselves without it. The cards link to each README
on GitHub.

## Plates and laminates

::::{grid} 1 2 3 3
:gutter: 2

:::{grid-item-card} 01 · Kinematic models vs plate thickness
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/01_kinematic_models
:img-top: ../../examples/01_kinematic_models/figures/kinematic_models_vs_thickness.png

CLPT, FSDT, RZT and layerwise from thin to thick plates, against Navier.
:::

:::{grid-item-card} 02 · Through-thickness stresses in a thick laminate
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/02_through_thickness_stresses
:img-top: ../../examples/02_through_thickness_stresses/figures/through_thickness_stresses.png

σx and τxz through a thick [0/90/0] plate for each theory, against exact 3D elasticity.
:::

:::{grid-item-card} 03 · Result fidelity: Gauss points, elements, nodes and totals
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/03_result_fidelity
:img-top: ../../examples/03_result_fidelity/figures/result_fidelity_convergence.png

One solution at Gauss points, elements, nodes and totals, converging to Navier.
:::

:::{grid-item-card} 04 · Thermal warping of unsymmetric laminates
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/04_thermal_warping
:img-top: ../../examples/04_thermal_warping/figures/thermal_warping.png

Cure cool-down shapes of unsymmetric laminates, against laminate theory.
:::

:::{grid-item-card} 09 · Sandwich panel with a foam core
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/09_sandwich_panel
:img-top: ../../examples/09_sandwich_panel/figures/sandwich_panel.png

A foam-core sandwich: FSDT against RZT, layerwise and sandwich theory.
:::

:::{grid-item-card} 10 · Bending-twist coupling in a cantilever
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/10_bending_twist_coupling
:img-top: ../../examples/10_bending_twist_coupling/figures/bending_twist_coupling.png

Tip twist of an off-axis cantilever against ply angle.
:::

:::{grid-item-card} 11 · Laminate first-ply failure envelopes and cure stress
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/11_laminate_failure_envelope
:img-top: ../../examples/11_laminate_failure_envelope/figures/laminate_failure_envelope.png

First-ply failure in N_x–N_y, with and without cure stress.
:::

:::{grid-item-card} 12 · Temperature gradients and moisture swelling
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/12_temperature_gradient_and_moisture
:img-top: ../../examples/12_temperature_gradient_and_moisture/figures/temperature_gradient_and_moisture.png

A face-to-face temperature difference; moisture undoing cure warp.
:::

:::{grid-item-card} 14 · Ply-angle sweep for laminate design
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/14_ply_angle_sweep
:img-top: ../../examples/14_ply_angle_sweep/figures/ply_angle_sweep.png

The best [±θ]2s angle for four load cases.
:::

:::{grid-item-card} 16 · Material comparison
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/16_material_comparison
:img-top: ../../examples/16_material_comparison/figures/material_comparison.png

One plate in five library materials: stiffness, strength, mass.
:::

:::{grid-item-card} 17 · Pagano benchmark: shell theories against exact 3D elasticity
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/17_pagano_benchmark
:img-top: ../../examples/17_pagano_benchmark/figures/pagano_benchmark.png

All four theories against Pagano; σz and interlaminar shear from equilibrium.
:::

:::{grid-item-card} 19 · Load cases and combinations
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/19_load_combinations
:img-top: ../../examples/19_load_combinations/figures/load_combinations.png

Body, pressure, line and thermal cases solved once and combined.
:::

::::

## Elements, meshing and solvers

::::{grid} 1 2 3 3
:gutter: 2

:::{grid-item-card} 08 · Open-hole tension meshed with Gmsh
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/08_open_hole_gmsh
:img-top: ../../examples/08_open_hole_gmsh/figures/open_hole_gmsh.png

A graded Gmsh mesh round a hole; Kt of four laminates against Lekhnitskii.
:::

:::{grid-item-card} 15 · Solver scaling
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/15_solver_scaling
:img-top: ../../examples/15_solver_scaling/figures/solver_scaling.png

Runtime against DOFs for the sparse, dense and CalculiX solvers.
:::

:::{grid-item-card} 18 · Every shell element on the open-hole plate
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/18_element_comparison
:img-top: ../../examples/18_element_comparison/figures/element_comparison.png

Every shell element on the open hole: Kt error against DOFs.
:::

:::{grid-item-card} 27 · The shell obstacle course
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/27_shell_obstacle_course
:img-top: ../../examples/27_shell_obstacle_course/figures/locking_sweep.png

Every element on Scordelis-Lo, the pinched cylinder and hemisphere and the twisted beam, and the locking sweep.
:::

:::{grid-item-card} 28 · Linear buckling
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/28_linear_buckling
:img-top: ../../examples/28_linear_buckling/figures/linear_buckling.png

Every element against classical buckling loads of plates, a column and a cylinder.
:::

:::{grid-item-card} 33 · Geometric nonlinearity
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/33_geometric_nonlinearity
:img-top: ../../examples/33_geometric_nonlinearity/figures/geometric_nonlinearity.png

Newton with corotational shells on five large-rotation benchmarks.
:::

:::{grid-item-card} 38 · Free vibration
:link: examples/38_free_vibration
:link-type: doc
:img-top: ../../examples/38_free_vibration/figures/free_vibration.png

Every element against Leissa's plate frequencies, a Navier laminate and a Sanders cylinder, consistent and lumped mass.
:::

:::{grid-item-card} 47 · Ring buckling under external pressure
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/47_ring_pressure_buckling
:img-top: ../../examples/47_ring_pressure_buckling/figures/ring_pressure_buckling.png

A ring under follower and dead pressure against closed forms, and after buckling against the elastica.
:::

:::{grid-item-card} 49 · Vibration in water
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/49_vibration_in_water
:img-top: ../../examples/49_vibration_in_water/figures/vibration_in_water.png

The strip added mass against measured plates and potential flow, in bending and twist, and on a closed box.
:::

::::

## Blades

::::{grid} 1 2 3 3
:gutter: 2

:::{grid-item-card} 20 · Blade beam properties and bend-twist tailoring
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/20_blade_beam_properties
:img-top: ../../examples/20_blade_beam_properties/figures/blade_beam_properties.png

Section stiffness and centres from a shell model; bend-twist coupling from off-axis caps.
:::

:::{grid-item-card} 21 · Spar cap ply drops from a ply book
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/21_spar_cap_ply_drops
:img-top: ../../examples/21_spar_cap_ply_drops/figures/spar_cap_ply_drops.png

Caps from a ply book with ply drops on a tapered, twisted blade.
:::

:::{grid-item-card} 22 · Interlaminar stresses at a spar-cap ply drop
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/22_ply_drop_solid_detail
:img-top: ../../examples/22_ply_drop_solid_detail/figures/ply_drop_solid_detail.png

Interlaminar shear and peel at a cap ply drop from layered solids.
:::

:::{grid-item-card} 23 · Sandwich blade segment, checked against a beam
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/23_blade_segment
:img-top: ../../examples/23_blade_segment/figures/blade_segment.png

A sandwich blade segment under pressure, gravity and outboard loads, against a beam.
:::

:::{grid-item-card} 24 · IEA 15 MW blade: section properties against PreComp
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/24_iea15mw_section_properties

The IEA 15 MW blade at six stations against PreComp and the published data.
:::

:::{grid-item-card} 29 · Full-blade loading
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/29_full_blade_loading
:img-top: ../../examples/29_full_blade_loading/figures/full_blade_loading.png

A 10 m blade on the curved mesh: root loads, deflection, twist and buckling.
:::

:::{grid-item-card} 30 · Mesh convergence
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/30_mesh_convergence
:img-top: ../../examples/30_mesh_convergence/figures/mesh_convergence.png

Two mesh ladders of the blade with the grid convergence index.
:::

:::{grid-item-card} 31 · Ply failure
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/31_ply_failure
:img-top: ../../examples/31_ply_failure/figures/ply_failure.png

The Tsai-Wu index of every ply of the blade under every load case.
:::

:::{grid-item-card} 35 · Blade collapse
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/35_blade_collapse
:img-top: ../../examples/35_blade_collapse/figures/blade_collapse.png

The blade under ULS past linear buckling to collapse, converged on a web-refined mesh ladder, and against CalculiX.
:::

:::{grid-item-card} 48 · A whole blade on DKT triangles
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/48_blade_dkt_triangles
:img-top: ../../examples/48_blade_dkt_triangles/figures/blade_dkt_triangles.png

The blade on flat Kirchhoff-Love triangles against curved Quad8: what agrees, and why buckling needs care.
:::

::::

## Cross-checks against CalculiX

::::{grid} 1 2 3 3
:gutter: 2

:::{grid-item-card} 07 · Cross-check against CalculiX
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/07_calculix_crosscheck
:img-top: ../../examples/07_calculix_crosscheck/figures/calculix_crosscheck.png

The native solver against CalculiX on the benchmark plate.
:::

:::{grid-item-card} 25 · CalculiX cross-check on a 20 m blade segment
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/25_blade_calculix_crosscheck

A 20 m IEA 15 MW segment against CalculiX S8R.
:::

:::{grid-item-card} 32 · The full blade against CalculiX
:link: https://github.com/samhughes-fea/shell-fem/tree/main/examples/32_full_blade_calculix
:img-top: ../../examples/32_full_blade_calculix/figures/full_blade_calculix.png

The full blade against CalculiX S8R/S6: deflection, twist, stress, buckling.
:::

::::

## Example summaries

Examples with a summary page on this site; the others link to their README.

```{toctree}
:maxdepth: 1

examples/38_free_vibration
```
