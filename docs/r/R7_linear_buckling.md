# R7 · Linear buckling

## 1. Problem

Find the load factors at which a structure under a reference load loses stability,
assuming the prestress grows in proportion to the load and the deflection before
buckling is small.

## 2. Definitions and assumptions

1. $\mathbf K_r$ is the reduced stiffness of (R6.2) and $\mathbf K_{g}$ the geometric
   stiffness of the prestress of the reference load, reduced on the same constraints,
   $\mathbf K_{g,r} = \mathbf T^\mathsf{T} \mathbf K_g \mathbf T$.
2. The prestress is that of the linear static solution of the reference load: membrane
   resultants on shells, Cauchy stress on layered solids.

## 3. Derivation

Adding the second-order (geometric) energy of the prestress to the linear energy and
asking for a non-trivial equilibrium at load factor $\lambda$ gives the eigenproblem

\begin{equation*}
\mathbf K_r\,\boldsymbol\phi = \lambda \left(-\mathbf K_{g,r}\right) \boldsymbol\phi .
\tag{R7.1}
\end{equation*}

$\mathbf K_r$ is positive definite and $\mathbf K_{g,r}$ is not, so (R7.1) is solved in the
form

\begin{equation*}
-\mathbf K_{g,r}\,\boldsymbol\phi = \mu\,\mathbf K_r\,\boldsymbol\phi,\qquad \mu = 1/\lambda ,
\tag{R7.2}
\end{equation*}

where the largest $\mu$ give the lowest buckling loads. Negative $\lambda$ are the
buckling loads of the reversed load.

**Which way the load points.** (R7.1) takes the loads as dead: they keep their direction while
the structure buckles. The pressure of water or air turns with the surface instead. Its force
then changes with the displacement, $\delta\mathbf f = \lambda\,\mathbf K_p\,\delta\mathbf u$
with $\mathbf K_p$ the load stiffness of [R8](R8_corotational.md) at the undeformed shape, and

\begin{equation*}
\mathbf K_r\,\boldsymbol\phi = -\lambda \left(\mathbf K_{g} - \tfrac12(\mathbf K_p + \mathbf K_p^\mathsf{T})\right)_{\!r}
\boldsymbol\phi .
\tag{R7.4}
\end{equation*}

$\mathbf K_p$ is symmetric except at open, unheld edges of the loaded surface. Taking its
symmetric part keeps the eigenproblem symmetric. It is also on the safe side: with $\mathbf K_r$
symmetric and positive definite, no real $\mu$ of the full problem lies above the largest $\mu$ of
the symmetric part (Bromwich's bound), so the lowest factor of (R7.4) is never above that of the full
problem. On a tube clamped at one end and open at the other the two differ by 0.02%.

The difference can be large. When a closed section of enclosed area $A$ turns by $\theta$ about
its axis, a dead outside pressure $p$ does the work $p A \theta^2$ per unit length; a pressure
that turns with the wall does none. A tube of length $L$ and torsional stiffness $GJ$, clamped at one
end, therefore buckles in twist under the dead load at

\begin{equation*}
p = \frac{GJ}{2A}\left(\frac{\pi}{2L}\right)^2 ,
\tag{R7.5}
\end{equation*}

a mode that fluid pressure does not have.

**Members outside the mesh.** The work $p A \theta^2$ comes out right only if every member that
carries the prestress is in $\mathbf K_g$, because the prestress must balance the load. Springs added to
$\mathbf K$ alone take load off the walls and out of $\mathbf K_g$. A spring of length $\ell$ and tension
$N$ along the unit vector $\mathbf d$ needs $(N/\ell)(\mathbf I - \mathbf d\mathbf d^\mathsf{T})$ between the
translations of its ends: $N/\ell$ on the two directions across it, whichever way it runs.

## 4. Algorithm

Solve the static problem for the reference load; assemble $\mathbf K_g$ from its
prestress; reduce; solve (R7.2) densely below 800 independent DOFs (or without SciPy)
and by Lanczos above; keep the positive factors (or both signs); expand the modes with
(R6.1). With `pressure="follower"`, take the symmetric part of $\mathbf K_p$ off
$\mathbf K_g$ before reducing (R7.4); add `extra_geometric_stiffness` when given.

## 5. Implementation

{py:class}`~shell_fem.LinearBucklingRunner` and {py:func}`~shell_fem.linear_buckling`; the stages `AssembleGeometricStiffness`
(`processing.buckling.geometric`), {py:class}`~shell_fem.SolveBucklingEigenproblem`
(`processing.buckling.eigen`) and `ComputeBucklingModes`.

## 6. Limits

A linear (bifurcation) estimate: it ignores pre-buckling deflection and imperfections,
and over-predicts the collapse load of imperfection-sensitive shells such as the axially
compressed cylinder. Loads are dead unless `pressure="follower"`, which covers pressure on
shell elements only, at the undeformed shape. Forces and tractions stay dead. Post-buckling needs [R8](R8_corotational.md).

## 7. Verification

Plates, a column and a cylinder against closed forms: [V4](../v/V4_buckling.md); the
blade against CalculiX: [V7](../v/V7_calculix.md). Rings, tubes and boxes under dead and
follower pressure: `tests/test_follower_pressure.py` and V4.

## 8. References

The geometric stiffness of membrane prestress is standard; the closed forms used to
check it are cited in V4.
