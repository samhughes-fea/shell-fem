# U9 · External solvers

The same model runs through pluggable solver kernels, so a native result can be checked
against a commercial or open-source solver:

```python
from shell_fem import AnalysisModel, CalculiXKernelAdapter, NativePythonKernelAdapter

model = AnalysisModel(mesh, bcs, loads)
native = NativePythonKernelAdapter().run(model)
ccx = CalculiXKernelAdapter(work_dir="runs/ccx").run(model)
```

`create_kernel("calculix")` builds a kernel by name from the `KernelRegistry`. If `ccx` or
`nastran` is not on the `PATH`, the kernel still writes its input deck and reports
`KernelStatus.SKIPPED`. Anything a deck cannot express raises `UnsupportedFeatureError`.
The decks describe the laminate, not the native kinematic model: each external solver
uses its own shell theory.

## CalculiX

Tested against ccx 2.21.

- CalculiX allows composite shell sections on S8R and S6 only, so each Quad4 is promoted
  to S8R and each Tri3 to S6 by adding shared mid-side nodes; Quad8 and curved Quad8 map
  to S8R and Tri6 to S6 directly.
- Each element group gets `*ORIENTATION` cards from its material axes and ply angles,
  `OFFSET` from the laminate offset, and springs become SPRING1 elements.
- CalculiX reports stresses in each layer's own axes, so profiles are compared in the
  material frame.
- Moisture loads become an equivalent expansion coefficient α + β·ΔC/ΔT, exact for
  uniform states.
- `AnalysisModel(buckling_modes=...)` runs a `*BUCKLE` step as well.

!!! warning "CalculiX 2.21"
    Run `ccx` single-threaded on large models: multithreaded runs of the 54k-DOF blade
    gave wrong and varying results. `*EL PRINT` of composite shells with more than 13
    layers can crash.

## Nastran

- Writes a fixed-field SOL 101 deck with GRID, CQUAD4 / CTRIA3 / CQUAD8, PCOMP (Z0 from
  the offset), MAT8, CORD2R material axes where needed, SPC1/SPC, MPC, CELAS2 springs,
  FORCE/MOMENT, PLOAD2 and TEMPD / TEMPP1 cards.
- Runs `nastran <job>.bdf batch=no scr=yes` and reads the displacement and
  layered-composite stress tables from the `.f06`.
- The parser is tested against MSC-format excerpts, but the adapter has not been run
  against a licensed Nastran install yet.

## Benchmark runner

```bash
shell-fem-benchmarks --n 10 --work-dir benchmark_runs
```

Builds a simply supported 200 mm square plate, `[0/45/-45/90/0/90]` in T300/5208, under
1 kPa pressure and a 50 K cool-down; runs the native, CalculiX and Nastran kernels;
compares the four native kinematic models; prints failure indices at the centre element;
and reports displacement and ply-stress error statistics of each external solver against
the native one.
