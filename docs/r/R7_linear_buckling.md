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

## 4. Algorithm

Solve the static problem for the reference load; assemble $\mathbf K_g$ from its
prestress; reduce; solve (R7.2) densely below 800 independent DOFs (or without SciPy)
and by Lanczos above; keep the positive factors (or both signs); expand the modes with
(R6.1).

## 5. Implementation

{py:class}`~shell_fem.LinearBucklingRunner` and {py:func}`~shell_fem.linear_buckling`; the stages `AssembleGeometricStiffness`
(`processing.buckling.geometric`), {py:class}`~shell_fem.SolveBucklingEigenproblem`
(`processing.buckling.eigen`) and {py:class}`~shell_fem.ComputeBucklingModes`.

## 6. Limits

A linear (bifurcation) estimate: it ignores pre-buckling deflection and imperfections,
and over-predicts the collapse load of imperfection-sensitive shells such as the axially
compressed cylinder. Post-buckling needs [R8](R8_corotational.md).

## 7. Verification

Plates, a column and a cylinder against closed forms: [V4](../v/V4_buckling.md); the
blade against CalculiX: [V7](../v/V7_calculix.md).

## 8. References

The geometric stiffness of membrane prestress is standard; the closed forms used to
check it are cited in V4.
