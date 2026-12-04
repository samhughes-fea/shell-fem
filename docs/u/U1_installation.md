# U1 · Installation

The package is not on PyPI yet. It depends on
[implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel)
and [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model),
so install those first from their tags, then this package from a clone. The geometry
kernel loads the system GEOS library (`apt install libgeos-dev`, `brew install geos` or
`conda install geos`).

```bash
pip install "implicit-geometry-kernel @ git+https://github.com/samhughes-fea/implicit-geometry-kernel@v0.9.7"
pip install "laminate-constitutive-model @ git+https://github.com/samhughes-fea/laminate-constitutive-model@v0.2.0"
git clone https://github.com/samhughes-fea/shell-fem.git
cd shell-fem
pip install -e .             # NumPy only (dense solver)
pip install -e ".[sparse]"   # + SciPy sparse solver
pip install -e ".[gmsh]"     # + Gmsh meshing
pip install -e ".[examples]" # + SciPy, matplotlib and Gmsh for the examples
pip install -e ".[dev]"      # everything above, plus pytest, build and twine
pip install -e ".[docs]"     # Sphinx and its extensions, to build this site
```

The tags above are the ones CI tests against (`requirements/geometry.txt` and
`requirements/suite.txt`). Python
3.11 or newer is needed. NumPy is required and the geometry kernel brings Shapely and
Numba. SciPy is optional: without it the solver falls back to dense Cholesky. Gmsh
needs `libglu1-mesa` on headless Linux machines, and the CalculiX comparisons need
`ccx` on the `PATH` (`apt install calculix-ccx`).

Check the install with the test suite or the benchmark runner:

```bash
pytest -q
shell-fem-benchmarks --n 6 --work-dir benchmark_runs
```

