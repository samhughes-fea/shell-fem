# U1 · Installation

## Requirements

Python 3.11 or newer. NumPy and the constitutive model are required. The
constitutive model is not on PyPI yet: `requirements/suite.txt` pins it to the tag CI
tests against.

```bash
git clone https://github.com/samhughes-fea/shell-fem.git
cd shell-fem
pip install -r requirements/suite.txt
pip install -e .
```

Plates, panels, solids, Gmsh meshes and your own meshes need nothing more. Blade
shell models on the geometry kernel's shell mesh (`BladeBuilder.from_shell_mesh`,
`KernelPatchSurface`, `KernelBladeShell`) also need the kernel, the `blade` extra. It
is not on PyPI yet either, so install its pin, `requirements/geometry.txt`. It loads
the system GEOS library (`apt install libgeos-dev`, `brew install geos` or
`conda install geos`) and brings Shapely and Numba.

```bash
pip install -r requirements/geometry.txt
```

## Optional extras

| Extra | Adds | Needed for |
|---|---|---|
| `blade` | implicit-geometry-kernel (install `requirements/geometry.txt`) | blade shell models on the kernel's shell mesh |
| `sparse` | SciPy | the sparse solver and Lanczos eigensolver; without it the solver falls back to dense Cholesky |
| `gmsh` | Gmsh | `GmshPlateBuilder`, `GmshMeshImporter`; headless Linux also needs `libglu1-mesa` |
| `plots` | matplotlib | `shell_fem.post_processing.plots` |
| `examples` | SciPy, matplotlib, Gmsh | running `examples/` |
| `dev` | the above, pytest, build, twine | the checks in [D3](../d/D3_testing.md) |
| `docs` | Sphinx and its extensions, interrogate | building this site |

```bash
pip install -e ".[sparse]"
pip install -e ".[examples]"
```

External solvers are found on the `PATH`: `ccx` for CalculiX
(`apt install calculix-ccx`) and `nastran` for Nastran. Without them the adapters
still write their input decks and report the run as skipped.

## Check the install

```bash
python -c "import shell_fem; print(shell_fem.__version__)"
pytest -q
shell-fem-benchmarks --n 6 --work-dir benchmark_runs
```
