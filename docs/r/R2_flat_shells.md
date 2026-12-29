# R2 · Flat Mindlin-Reissner shells: MITC4 Quad4, MITC3 Tri3 and Quad8

## 1. Problem

The generalised section of [R1](R1_shell_kinematics.md) needs an interpolation. Plain
isoparametric interpolation of (R1.2) locks: the bilinear membrane is too stiff in
in-plane bending, and the transverse shear strains of low-order elements cannot vanish
in pure bending of a thin plate, so the element is far too stiff as $h \to 0$. This
document gives the flat elements and the measures that remove both kinds of locking.

## 2. Definitions and assumptions

1. **Flat facet.** The nodes are projected onto the element's mean plane, which carries
   the local frame of R1. The out-of-plane distance of the nodes is the warping; each
   projected point is tied to its node by a rigid offset along the normal, so a warped
   element still has six rigid-body modes.
2. **Natural coordinates** $\xi, \eta \in [-1, 1]$ on the quad, area coordinates on the
   triangle; $N_a(\xi, \eta)$ the shape function of node $a$.
3. **Covariant shear strains** $\gamma_{\xi z}$, $\gamma_{\eta z}$ are the transverse shear
   strains along the natural directions; the Cartesian $\boldsymbol\gamma$ of (R1.2)
   follows through the inverse Jacobian.

## 3. Derivation

### 3.1 MITC4 shear of the quad

The displacement-based $\gamma_{\xi z}$ of the bilinear quad varies linearly in $\eta$
and carries a spurious part in bending. Following {cite:t}`dvorkin1984`, it is evaluated
at the midpoints of the edges only, A $(0, 1)$, B $(-1, 0)$, C $(0, -1)$ and D $(1, 0)$,
and interpolated between them,

\begin{equation*}
\tilde\gamma_{\xi z} = \tfrac12 (1 + \eta)\,\gamma_{\xi z}^{A} + \tfrac12 (1 - \eta)\,\gamma_{\xi z}^{C},\qquad
\tilde\gamma_{\eta z} = \tfrac12 (1 + \xi)\,\gamma_{\eta z}^{D} + \tfrac12 (1 - \xi)\,\gamma_{\eta z}^{B} .
\tag{R2.1}
\end{equation*}

At the edge midpoints the shear strain is exact for a pure bending field, so (R2.1)
vanishes in pure bending at any thickness. $\tilde{\boldsymbol\gamma}$ replaces
$\mathbf B_s \mathbf u$ in (R1.8).

### 3.2 Incompatible membrane modes of the quad

The bilinear membrane cannot represent the linear variation of strain across the
element in in-plane bending, and develops a parasitic shear strain instead. Two
internal modes per in-plane displacement are added,

\begin{equation*}
\mathbf u^{m} = \sum_a N_a \mathbf u_a + (1 - \xi^2)\,\boldsymbol\alpha_1 + (1 - \eta^2)\,\boldsymbol\alpha_2 ,
\tag{R2.2}
\end{equation*}

with the derivatives of the internal modes corrected so that their strain integrates to
zero over a distorted element (the QM6 element of {cite:t}`taylor1976`), which keeps the
patch test. The four amplitudes $\boldsymbol\alpha$ are condensed out element by element,

\begin{equation*}
\mathbf K = \mathbf K_{uu} - \mathbf K_{u\alpha} \mathbf K_{\alpha\alpha}^{-1} \mathbf K_{\alpha u} .
\tag{R2.3}
\end{equation*}

### 3.3 The triangle and the serendipity quad

Tri3 has a constant-strain membrane and the MITC3 shear of {cite:t}`lee2004`: covariant
shear strains tied along the three edges. Quad8 is the serendipity quad, with membrane
and bending integrated on 3 × 3 Gauss points and transverse shear on 2 × 2 (selective
reduced integration), the lower rule removing most of its shear locking.

## 4. Algorithm

Project the nodes on the mean plane; build the frame and the warping offsets; evaluate
$\mathbf B_e$ with the membrane of (R2.2) and the shear of (R2.1) or its triangle and
Quad8 counterparts; integrate (R1.8) on 2 × 2 points (quad), 3 points (triangle) or
the selective rule (Quad8); condense (R2.3).

## 5. Implementation

{py:class}`~shell_fem.Quad4ShellElement` (`membrane="incompatible"`, the default, or `"standard"`),
{py:class}`~shell_fem.Tri3ShellElement` and {py:class}`~shell_fem.Quad8ShellElement` in
`shell_fem.pre_processing.element_library.shell`.

## 6. Limits

The facets approximate a curved surface by planes: on curved shells use
[R3](R3_curved_shells.md). Tri3 and the flat Quad8 lock on thin curved shells, and Tri3
is markedly stiffer than Quad4 on the same mesh. Quad4 is 26–31% too flexible on the
twisted beam, an effect of its drilling term on warped facets. With an offset laminate,
flat facets under-predict the torsion stiffness of thick closed sections, and any element
does where walls meet at an angle ([U7](../u/U7_limitations.md)).

## 7. Verification

Patch tests and rigid-body modes: [V1](../v/V1_element_tests.md); plates against Navier:
[V2](../v/V2_plates.md); the obstacle course and locking: [V3](../v/V3_shell_obstacle_course.md).

## 8. References

{cite:t}`dvorkin1984`, {cite:t}`taylor1976`, {cite:t}`lee2004`.
