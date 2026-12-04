# V · Validation

The V manual is the evidence that the package computes what the [R manual](../r/index.md)
says it does: each check compares a result with a closed form, a series solution,
exact 3D elasticity, an independent code (CalculiX) or published data, states the
agreement, and names the example or test that keeps it in CI.

## Documents

| Key | Title | Covers | Runs in |
|---|---|---|---|
| [V1](V1_verification.md) | Verification against independent references | Every element, buckling, vibration, stress recovery, solids, blade models and CalculiX cross-checks | CI (tests and examples) and the benchmark runner |

As each R document is written, the checks of its results move into a V document of
their own, with the tolerance CI asserts beside each measured error.

```{toctree}
:maxdepth: 1
:caption: V documents

V1_verification
```
