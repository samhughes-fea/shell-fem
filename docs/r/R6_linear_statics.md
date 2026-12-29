# R6 · Constraints and the linear static solve

## 1. Problem

Assemble the element stiffness and loads of a mesh, impose supports, prescribed values,
skew supports and multi-point constraints, and solve many load cases on one
factorisation.

## 2. Definitions and assumptions

1. $\mathbf U$ is the global DOF vector, $\mathbf K$ the assembled stiffness and
   $\mathbf F$ a load vector.
2. Constraints are linear: a fixed DOF $u_s = c_0$, or $u_s = \sum_i c_i u_i + c_0$
   (multi-point, skew support, rigid and distributing links).
3. Loads do not depend on the displacement (small deflection).

## 3. Derivation

Every constraint expresses a slave DOF in terms of independent DOFs $\mathbf q$, so the
whole field is

\begin{equation*}
\mathbf U = \mathbf T\,\mathbf q + \mathbf g ,
\tag{R6.1}
\end{equation*}

with $\mathbf T$ the constraint map and $\mathbf g$ the prescribed part. A skew support
$\mathbf n \cdot \mathbf u = c$ takes the component of largest $|n_i|$ as slave.
Substituting (R6.1) in the potential energy
$\tfrac12 \mathbf U^\mathsf{T} \mathbf K \mathbf U - \mathbf U^\mathsf{T} \mathbf F$ and
making it stationary in $\mathbf q$ gives the reduced system

\begin{equation*}
\mathbf K_r\,\mathbf q = \mathbf T^\mathsf{T} (\mathbf F - \mathbf K \mathbf g),\qquad \mathbf K_r = \mathbf T^\mathsf{T} \mathbf K\,\mathbf T .
\tag{R6.2}
\end{equation*}

$\mathbf K_r$ is factorised once and (R6.2) solved for every load case. The reactions
follow from the full field,

\begin{equation*}
\mathbf R = \mathbf K \mathbf U - \mathbf F .
\tag{R6.3}
\end{equation*}

## 4. Algorithm

The stage classes are internal; `LinearStaticRunner` runs them.

| Stage | Step |
|---|---|
| `AssembleGlobalSystem` | element stiffness and springs into $\mathbf K$ |
| `ConstrainGlobalSystem` | supports and constraints as (R6.1) |
| `ReduceConstrainedSystem` | $\mathbf K_r$ of (R6.2) |
| `SolveReducedSystem` | factorise once, solve (R6.2) per load case |
| `AssembleLoadVector` | nodal, pressure, traction, line, body, centrifugal and hygrothermal loads into $\mathbf F$ |
| `ReconstructGlobalField` | (R6.1) |
| `ComputePrimaryResults` | (R6.3) |

A free rigid-body mode or mechanism makes $\mathbf K_r$ singular and raises
`SingularStiffnessError`. The test is the smallest eigenvalue of $\mathbf D\mathbf K_r\mathbf D$, with the
diagonal $\mathbf D$ that scales $\mathbf K_r$ to a unit diagonal, from three inverse iterations with the
factors. On a mechanism it is round-off, below $5\times10^{-15}$; the solver refuses a value of
$10^{-14}$ or less (`pivot_tolerance`). The scaling takes out units and element sizes, so a sound model comes
near the limit only when its solution has only about three digits left.

## 5. Implementation

The stages in `shell_fem.processing.static.operations`; {py:class}`~shell_fem.LinearStaticRunner` and
{py:class}`~shell_fem.StructuralGlobalSolver` run them; {py:class}`~shell_fem.SparseLinearSolver` (SciPy) and
{py:class}`~shell_fem.DenseLinearSolver` (Cholesky) factorise $\mathbf K_r$.

## 6. Limits

Linear and small-deflection; pressure acts along the undeformed normal. For large
deflection see [R8](R8_corotational.md).

## 7. Verification

Equilibrium residuals, reactions and the patch tests: [V1](../v/V1_element_tests.md);
plates and load cases: [V2](../v/V2_plates.md).

## 8. References

The elimination (R6.1)–(R6.2) is the standard master-slave transformation; no further
reference.
