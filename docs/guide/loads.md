# Loads and supports

## Load cases

A `LoadCase` collects any mix of loads; its methods chain:

| Method | Load |
| --- | --- |
| `add_nodal_load(node, dof, value)` | a force or moment at a node |
| `add_pressure(p, element_ids=None)` | pressure along the element normal; `p` is a number or a function of position |
| `add_line_load(nodes, force_per_length)` | a distributed load along a line of nodes |
| `add_traction(t, element_ids=None)` | a surface traction vector |
| `add_body_load(acceleration, element_ids=None)` | gravity or any uniform acceleration |
| `add_centrifugal(omega, origin, axis)` | rotation about an axis |
| `set_hygrothermal(state, element_ids=None)` | temperature and moisture change |

```python
from shell_fem import LoadCase, LoadCombination

cases = [LoadCase("dead").add_body_load((0, 0, -9.81)),
         LoadCase("wind").add_pressure(lambda x: 800.0 * x[2]),
         LoadCase("tip").add_line_load(tip_nodes, (0.0, 0.0, -50.0))]
uls = LoadCombination("ULS", {"dead": 1.35, "wind": 1.5, "tip": 1.0})
```

Positive pressure acts along the element normal (counter-clockwise node order).
`LoadCombination` factors and sums named cases; a solve with several cases factorises the
stiffness once. See [Example 19](../examples/19_load_combinations/index.md).

## Blade loads

`shell_fem.pre_processing.load_library.blade_loads` turns spanwise distributions from an
aeroelastic code into shell loads, per span bay: `add_sectional_force`,
`add_sectional_torque` and `add_spanwise_pressure`, with `spanwise(z, values)` to
tabulate a distribution and `clamp_root(blade)` for the root support. See
[Example 29](../examples/29_full_blade_loading/index.md).

## Supports and constraints

```python
from shell_fem import DOF, BoundaryConditions, EnrichedDOF

bcs = BoundaryConditions()
bcs.fix(edge_nodes, [DOF.UZ])              # any DOFs, optionally to a prescribed value
bcs.clamp(root_nodes)                      # all six DOFs
bcs.fix_direction(edge_nodes, (1.0, 1.0, 0.0))   # skew support
bcs.add_spring([node], [DOF.UZ], 5e5)      # grounded spring
bcs.tie((slave, DOF.UX), (master, DOF.UX)) # equal DOFs
```

`add_constraint` gives a general multi-point constraint u_s = Σ c_i u_i + c0, and
`rigid_link` (RBE2) and `distributing_link` (RBE3) tie a reference node to a set of
nodes. All constraints are eliminated as U = T q + g. RZT and layerwise DOFs are fixed
with `EnrichedDOF.X`, `EnrichedDOF.Y` or `EnrichedDOF.ALL`. A free rigid-body mode raises
`SingularStiffnessError`.
