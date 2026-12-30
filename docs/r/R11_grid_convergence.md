# R11 · Mesh convergence and the grid convergence index

## 1. Problem

Estimate the discretisation error of one result from its values on three or more
systematically refined meshes, and say whether the meshes are in the asymptotic range
where that estimate can be trusted. The procedure is that of {cite:t}`celik2008`, the one
the ASME V&V 20 standard adopts.

## 2. Definitions and assumptions

1. $h_1 < h_2 < h_3$ are the representative element sizes of the fine, medium and coarse
   meshes, $h = (A/N)^{1/2}$ for $N$ elements of total area $A$; $\phi_k$ is the result on
   mesh $k$.
2. $r_{21} = h_2/h_1$ and $r_{32} = h_3/h_2$ are the refinement ratios, ideally above 1.3.
3. **Assumption.** The error behaves as $\phi = \phi_0 + C h^p$.

## 3. Derivation

With $e_{21} = \phi_2 - \phi_1$, $e_{32} = \phi_3 - \phi_2$ and $s = \operatorname{sign}(e_{32}/e_{21})$,
the observed order $p$ solves

\begin{equation*}
p = \frac{1}{\ln r_{21}} \left| \ln\left| \frac{e_{32}}{e_{21}} \right| + q(p) \right|,\qquad
q(p) = \ln \frac{r_{21}^p - s}{r_{32}^p - s},
\tag{R11.1}
\end{equation*}

by fixed-point iteration ($q = 0$ when $r_{21} = r_{32}$), and by bisection where that does not
settle, as it cannot when $\ln r_{32} / \ln r_{21}$ is well above 2. Richardson extrapolation then
gives

\begin{equation*}
\phi_{\mathrm{ext}} = \frac{r_{21}^p \phi_1 - \phi_2}{r_{21}^p - 1},
\tag{R11.2}
\end{equation*}

and with the relative error $e_a = |(\phi_1 - \phi_2)/\phi_1|$ the grid convergence index
of the fine mesh is

\begin{equation*}
\mathrm{GCI}_{\mathrm{fine}} = \frac{F_s\,e_a}{r_{21}^p - 1},\qquad F_s = 1.25 .
\tag{R11.3}
\end{equation*}

$s < 0$ means the result oscillates between meshes. The asymptotic ratio
$\mathrm{GCI}_{32} / (r_{21}^p\,\mathrm{GCI}_{21})$ on absolute differences is exactly 1
when the three values follow $\phi_0 + C h^p$; far from 1, no positive order fits. The order
and the GCI are then what the iteration settles on, or nan if it does not settle.

## 4. Algorithm

Solve each mesh; compute $h$; for each fine-to-coarse triple solve (R11.1), then
(R11.2)–(R11.3). A result whose changes are within a tolerance has converged (GCI zero);
with four or more meshes, a result is reliable only if consecutive triples agree on $p$.

## 5. Implementation

{py:func}`~shell_fem.processing.diagnostics.gci.grid_convergence_index`, {py:class}`~shell_fem.processing.diagnostics.gci.GCIResult` and {py:func}`~shell_fem.processing.diagnostics.gci.mesh_size` in
{py:mod}`shell_fem.processing.diagnostics.gci`; {py:class}`~shell_fem.simulation_runner.convergence.mesh_convergence_study.MeshConvergenceStudy` and
{py:func}`~shell_fem.simulation_runner.convergence.mesh_convergence_study.blade_convergence_study` in `shell_fem.simulation_runner.convergence`.

## 6. Limits

The meshes must refine systematically (same topology, every size scaled). Three meshes
cannot show more than whether one power law fits; a result that hardly changes has no
reliable order and is reported as converged within its spread.

## 7. Verification

The full blade on two mesh ladders: [V8](../v/V8_mesh_convergence.md).

## 8. References

{cite:t}`celik2008`.
