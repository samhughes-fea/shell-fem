# V9 · Free vibration

## Scope

Checks the mass matrices and the eigenproblem of [R12](../r/R12_free_vibration.md) for
every shell element, with consistent and HRZ-lumped mass, against published and
closed-form natural frequencies of plates and a cylinder.

## Method

Each problem is a function `problem(element, n, mass=...)` in
{py:mod}`shell_fem.verification.vibration_benchmarks` that returns the first six
frequencies, their references and the ratios. Example 38 runs every element on three
meshes and saves every run in `examples/38_free_vibration/results.json`.

| Problem | Model | Reference |
|---|---|---|
| SS plate | square aluminium plate, a = 0.5 m, a/t = 100, hard simple support | $\omega = \pi^2 (m^2 + n^2) \sqrt{D/\rho t}\,/a^2$ {cite:p}`leissa1969` |
| Clamped plate | the same plate, all edges clamped | Leissa's Table 4.23 {cite:p}`leissa1969` |
| Cantilever plate | the same plate, one edge clamped | Leissa's C-F-F-F values, ν = 0.3 {cite:p}`leissa1973plates` |
| [0/90]s plate | simply supported T300/5208, a/t = 200 | Navier series for a specially orthotropic plate {cite:p}`leissa1969` |
| Cylinder | shear-diaphragm ends, R = 0.5 m, L = 1 m, R/t = 100; one quarter with symmetry | exact solution of Sanders' equations {cite:p}`sanders1959,leissa1973shells` |

The plates have only their bending free. The quadratic elements run at n = 4, 8 and 16
elements along each edge, the linear and Kirchhoff-Love elements at 8, 16 and 32. The
cylinder has n elements along its half length and 3n round its half circumference.

```{figure} ../../examples/38_free_vibration/figures/free_vibration.png
:width: 100%

**Figure V9.1.** Worst error of the first six frequencies against degrees of freedom for
every element and problem (consistent mass), and consistent against lumped mass for the
fundamental of the clamped plate. Drawn by `examples/38_free_vibration`.
```

## Results

Worst $|\omega/\omega_\text{ref} - 1|$ over the first six modes on the finest mesh, with
consistent mass. The table is written from `results.json` at each docs build, and a row
outside its tolerance fails the build:

```{include} measured/V9.md
```

## Findings

- **The quadratic elements (Quad8, curved Quad8, Tri6) are within 0.35 % of every
  closed form** and of Leissa's clamped plate at n = 16. They sit just below the
  Kirchhoff references: transverse shear and rotary inertia, which the references leave
  out, take 0.1 to 0.3 % off at a/t = 100.
- **The cantilever plate reads 0.6 to 0.9 % low for every element.** Leissa's values come
  from a Ritz solution, an upper bound about 0.6 % above the converged frequencies; all
  eight elements converge to the same answer.
- **Kirchhoff-Love DKT and DKQ converge from above at order 2** and are within 0.9 % at
  n = 32; **Quad4 and curved MITC4** are within 1.1 % at order 2; **Tri3** is the stiffest
  and is 2.1 % high on the cross-ply plate at n = 32, inside its 3 % tolerance.
- **Lumped mass converges from below** for the linear and Kirchhoff-Love elements and
  reduces their error on a given mesh (from 0.63 to 0.33 % for DKQ on the simply
  supported plate at n = 32); on the quadratic elements lumped mass sits slightly lower,
  within 0.6 % of consistent mass at n = 16.
- **The Sanders cylinder** checks membrane-bending coupling: the six lowest modes are
  m = 1 with n = 3 to 8 circumferential waves, and the quadratic elements match all six
  to 0.12 %.

## Limits

No prestress or spin enters the stiffness, and there is no damping. The plates are
thin, so a thick-plate (Mindlin) reference is not tested here. Vibration in water, with
the strip-heave added mass, is the subject of a later example.

The test: `tests/test_vibration_benchmarks.py`. The example: `examples/38_free_vibration`.
