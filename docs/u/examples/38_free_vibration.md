# 38 · Free vibration

Every shell element finds the natural frequencies of plates and a cylinder: the
quadratic elements are within 0.35 % of the closed forms and Leissa's clamped plate at
16 × 16, and the Kirchhoff-Love elements within 0.9 % at 32 × 32. Lumped mass converges
from below, consistent mass from above. The full walkthrough is the example's
[README](../../../examples/38_free_vibration/README.md), and the script is
[`free_vibration.py`](../../../examples/38_free_vibration/free_vibration.py).

## Repositories used

| Repository | Role | Version | What this example takes from it |
|---|---|---|---|
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.8.0 | The isotropic and T300/5208 ply cards, the laminates and their ABD and inertia through the thickness |

```{figure} ../../../examples/38_free_vibration/figures/free_vibration.png
:width: 100%

Worst error of the first six frequencies against degrees of freedom for every element on
five problems, and consistent against lumped mass on the clamped plate.
```

## Result against the reference

Simply supported, clamped and cantilever square plates against {cite:t}`leissa1969`
and {cite:t}`leissa1973plates`, a [0/90]s plate against the Navier series, and a
cylinder against Sanders' shell equations. Worst error over the first six modes on the
finest mesh, consistent mass, written from the example's saved results at each build:

```{include} ../../v/measured/V9.md
```

The evidence page is [V9](../../v/V9_vibration.md) and the theory
[R12](../../r/R12_free_vibration.md).

```{figure} ../../../examples/38_free_vibration/figures/cantilever_modes.png
:width: 90%

The first six modes of the cantilever plate (Quad8, 16 × 16) against Leissa.
```
