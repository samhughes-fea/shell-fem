# U1 · Installation

## Requirements

Python 3.11 or newer. NumPy is required. The package depends on the geometry kernel
and the constitutive model, which are not on PyPI yet: the repository pins both to
tags in `requirements/geometry.txt` and `requirements/suite.txt`, the same pins CI
tests against. The geometry kernel loads the system GEOS library
(`apt install libgeos-dev`, `brew install geos` or `conda install geos`) and brings
Shapely and Numba.

```bash
git clone https://github.com/samhughes-fea/shell-fem.git
cd shell-fem
pip install -r requirements/geometry.txt -r requirements/suite.txt
pip install -e .
```

## Optional extras

| Extra | Adds | Needed for |
|---|---|---|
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
