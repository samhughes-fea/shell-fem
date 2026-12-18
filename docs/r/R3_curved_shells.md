# R3 · Curved degenerated shells: curved Quad8, curved MITC4 and MITC6 Tri6

## 1. Problem

Flat facets ([R2](R2_flat_shells.md)) approximate a curved surface by planes, which
spoils the coupling between membrane and bending that carries a curved shell. These
elements follow the curved geometry instead, in the manner of the degenerated-solid
shells of {cite:t}`ahmad1970` reduced to stress resultants, and tie their strains to
stay free of locking.

## 2. Definitions and assumptions

1. **Geometry.** The reference surface is interpolated from the nodes,
   $\mathbf x(\xi, \eta) = \sum_a N_a \mathbf x_a$, quadratic for Quad8 and Tri6 and
   bilinear for the curved MITC4.
2. **Frame.** At every integration point $\mathbf e_3$ is the surface normal and
   $\mathbf e_1, \mathbf e_2$ are tangent, $\mathbf e_1$ the projected material axis.
   Derivatives $(\cdot)_{,\alpha}$ are along $\mathbf e_\alpha$.
3. **Director.** $\mathbf d = \sum_a N_a \mathbf d_a$, interpolated from nodal directors
   $\mathbf d_a$, the unit normals at the nodes.
4. **Rotations** $\boldsymbol\theta_a$ are global vectors; the rotation of the director is
   $\boldsymbol\beta = \sum_a N_a (\boldsymbol\theta_a \times \mathbf d_a)$. No nodal frames
   are needed for the six standard DOFs.

## 3. Derivation

### 3.1 Strains of the curved shell

Linearising the degenerated-solid displacement $\mathbf u + z\boldsymbol\beta$ about the
curved reference surface and keeping the resultant terms gives

\begin{equation*}
\varepsilon_{\alpha\beta} = \operatorname{sym}\left(\mathbf e_\alpha \cdot \mathbf u_{,\beta}\right),
\tag{R3.1}
\end{equation*}

\begin{equation*}
\kappa_{\alpha\beta} = \operatorname{sym}\left(\mathbf e_\alpha \cdot \boldsymbol\beta_{,\beta} + \mathbf d_{,\alpha} \cdot \mathbf w_{,\beta}\right),
\tag{R3.2}
\end{equation*}

\begin{equation*}
\gamma_{\alpha 3} = \mathbf e_\alpha \cdot \boldsymbol\beta + \mathbf d \cdot \mathbf w_{,\alpha} ,
\tag{R3.3}
\end{equation*}

where $\mathbf w_{,\beta} = \mathbf u_{,\beta} - \varepsilon_{\lambda\beta}\,\mathbf e_\lambda$
is the displacement gradient with its membrane stretch taken off, so that only its
rotation part reaches the director terms.

The term $\mathbf d_{,\alpha} \cdot \mathbf w_{,\beta}$ in (R3.2) is the curvature
coupling: without it a rigid rotation of a curved element would bend it. With
$\mathbf u_{,\beta}$ in its place, as before #155, a uniform stretch $\varepsilon$ of a
curved surface would bend it by $b\varepsilon$ ($b_{\alpha\lambda} = \mathbf d_{,\alpha}
\cdot \mathbf e_\lambda$, the curvature): the bending strain would be Koiter's change of
curvature, which is not zero for a dilation. A heated tube whose curvature varies round
the section then changed shape as well as size (bug log SO-002). With
$\mathbf w_{,\beta}$, (R3.2) is the modified bending strain of Koiter and of Budiansky and
Sanders {cite:p}`budiansky1963`,
$\rho_{\alpha\beta} = \kappa_{\alpha\beta} - \tfrac12 (b_{\alpha\lambda}\varepsilon_{\lambda\beta}
+ b_{\beta\lambda}\varepsilon_{\lambda\alpha})$, zero for rigid motions and for uniform
dilations, so a free hygrothermal expansion of an isotropic wall is strain-free on every
curved element. The two measures differ in the energy by terms of order $(t/R)^2$:
mechanical results move by less than 0.03% on the curvature matrix's problems, and the
pressurised tube loses the small bending moment the old measure put in it. The drilling
penalty of (R1.9) acts on $\boldsymbol\theta \cdot \mathbf e_3$ against
$\tfrac12 (\mathbf e_2 \cdot \mathbf u_{,x} - \mathbf e_1 \cdot \mathbf u_{,y})$.
(R3.1)–(R3.3) enter the generalised section of (R1.5) unchanged, so every
through-thickness theory runs on these elements.

### 3.2 Curved Quad8

The 8-node quad integrates membrane (with its coupling to bending) and transverse shear
on 2 × 2 Gauss points and bending, drilling and enrichment terms on 3 × 3
(`integration="selective"`). The lower rule removes membrane and shear locking on thin
curved shells. Moving the membrane-bending coupling of offset or unsymmetric laminates
to the same 2 × 2 rule as the membrane keeps the stiffness positive semi-definite. A
single element keeps the serendipity quad's one non-communicable membrane mode, as
S8R does; a mesh of two or more has exactly six rigid-body modes.

### 3.2a MITC9

The MITC9 shell of {cite:t}`bucalem1993` (`quad9_mitc9`, the 9-node Lagrange quad, and
`quad8_mitc9`, the same tying on the curved serendipity quad) ties all three strain
families. The covariant transverse shears are interpolated as

\begin{equation*}
e_{rt} \in \{1, r, s, rs, s^2, rs^2\},\qquad e_{st} \in \{1, s, r, rs, r^2, r^2 s\},
\tag{R3.2a}
\end{equation*}

$e_{rt}$ tied at $r = \pm 1/\sqrt3$, $s = -1, 0, 1$ and $e_{st}$ at $s = \pm 1/\sqrt3$,
$r = -1, 0, 1$. The covariant in-plane strains, membrane and curvature alike, take
$e_{rr}$ on the first field of (R3.2a) tied at $r = \pm 1/\sqrt3$, $s = 0, \pm\sqrt{3/5}$,
$e_{ss}$ on the second tied at $s = \pm 1/\sqrt3$, $r = 0, \pm\sqrt{3/5}$, and $e_{rs}$
bilinear tied at $r, s = \pm 1/\sqrt3$ (the tying of {cite:t}`chapelle2011`, Fig. 8.9).
Every term is integrated on 3 × 3 points. On a flat element both versions equal
OpenSG's MITC9 to round-off ([V10](../v/V10_opensg_elements.md)).

### 3.3 Curved MITC4

On a bilinear quad the surface carries no curvature of its own, so it comes from the
directors: $\mathbf d_a$ are the normals of the true surface at the nodes, shared by
neighbouring elements (`directors=`). The transverse shear is tied as in (R2.1), now on
the covariant components of (R3.3) {cite:p}`dvorkin1984`, and the membrane takes the
incompatible modes of (R2.2).

### 3.3a MITC4+

On a warped quad, which a mesh not aligned with the lines of curvature always has,
the bilinear membrane locks in bending-dominated thin shells. The MITC4+ element of
{cite:t}`ko2017` (`quad4_mitc4p`, or `membrane="mitc4+"`) keeps the MITC4 shear and
ties the covariant membrane strains instead: $e_{rr}$ at A $(0, 1)$ and B $(0, -1)$,
$e_{ss}$ at C $(1, 0)$ and D $(-1, 0)$, $e_{rs}$ at the centre E, each from the
displacement-based strains of (R3.1) at that point, and interpolates them with
coefficients of the element's distortion. With $\mathbf x_r$, $\mathbf x_s$ and
$\mathbf x_d = \tfrac14\sum_i r_i s_i \mathbf x_i$ the geometric vectors of the
bilinear quad and $\mathbf m_r$, $\mathbf m_s$ their duals in the plane of
$\mathbf x_r$, $\mathbf x_s$, let $c_r = \mathbf x_d\cdot\mathbf m_r$,
$c_s = \mathbf x_d\cdot\mathbf m_s$ and $d = c_r^2 + c_s^2 - 1$; then

\begin{equation*}
a_A = \frac{c_r (c_r - 1)}{2d},\quad a_B = \frac{c_r (c_r + 1)}{2d},\quad
a_C = \frac{c_s (c_s - 1)}{2d},\quad a_D = \frac{c_s (c_s + 1)}{2d},\quad
a_E = \frac{2 c_r c_s}{d}
\tag{R3.3a}
\end{equation*}

and

\begin{align*}
e_{rr} &= \tfrac12 (1 - 2a_A + s + 2a_A s^2)\, e^A_{rr} + \tfrac12 (1 - 2a_B - s + 2a_B s^2)\, e^B_{rr}
          + (s^2 - 1)(a_C e^C_{ss} + a_D e^D_{ss} + a_E e^E_{rs}), \\
e_{ss} &= (r^2 - 1)(a_A e^A_{rr} + a_B e^B_{rr} + a_E e^E_{rs})
          + \tfrac12 (1 - 2a_C + r + 2a_C r^2)\, e^C_{ss} + \tfrac12 (1 - 2a_D - r + 2a_D r^2)\, e^D_{ss}, \\
e_{rs} &= \tfrac14 (r + 4a_A rs)\, e^A_{rr} + \tfrac14 (-r + 4a_B rs)\, e^B_{rr}
          + \tfrac14 (s + 4a_C rs)\, e^C_{ss} + \tfrac14 (-s + 4a_D rs)\, e^D_{ss} + (1 + a_E rs)\, e^E_{rs}
\tag{R3.3b}
\end{align*}

(Ko, Lee and Bathe, Eq. 27), turned back to the tangent frame of the Gauss point by
the inverse Jacobian. On a flat element, distorted or not, (R3.3b) gives the bilinear
membrane back, so the element differs from the bilinear `quad4_curved` only where the
quad is warped; it equals OpenSG's MITC4+ on flat elements to round-off
([V10](../v/V10_opensg_elements.md)).

### 3.3b MITC3+

The linear triangle locks in shear and, with MITC3 tying alone, stays too stiff in
bending. The MITC3+ element of {cite:t}`lee2014` (`tri3_mitc3p`) enriches the
rotations with the cubic bubble $f_4 = 27 rs(1-r-s)$ on two amplitudes about axes in
the tangent plane at the centroid, so that
$\boldsymbol\beta = \sum_i N_i\,\boldsymbol\theta_i\times\mathbf d_i + f_4\,\mathbf q\times\mathbf d$,
and ties the covariant transverse shear of the corner and bubble columns alike at the
points A $(\tfrac16, \tfrac23)$, B $(\tfrac23, \tfrac16)$, C $(\tfrac16, \tfrac16)$ and
D, E, F at the offset $d = 10^{-4}$ round the centroid:

\begin{align*}
e_{rt} &= \tfrac23\left(e^B_{rt} - \tfrac12 e^B_{st}\right) + \tfrac13\left(e^C_{rt} + e^C_{st}\right) + \tfrac13\,\hat c\,(3s - 1), \\
e_{st} &= \tfrac23\left(e^A_{st} - \tfrac12 e^A_{rt}\right) + \tfrac13\left(e^C_{rt} + e^C_{st}\right) + \tfrac13\,\hat c\,(1 - 3r), \\
\hat c &= e^F_{rt} - e^D_{rt} - e^F_{st} + e^E_{st}
\tag{R3.3c}
\end{align*}

(Lee, Lee and Bathe, Eq. 16–17). The membrane is displacement-based; every term is
integrated on the 7-point rule and the bubble amplitudes are condensed out element by
element. A single element has six zero eigenvalues and an in-plane twisting mode of
order $d^2$, as published {cite:p}`jeon2015`. On a flat triangle the element equals
OpenSG's MITC3+ to round-off ([V10](../v/V10_opensg_elements.md)); the directors
give it single and double curvature.

### 3.4 MITC6 Tri6

The quadratic triangle locks in membrane and in shear on thin curved shells. Both are
tied, after {cite:t}`lee2004`. The transverse shear is a rotated Raviart-Thomas field of
degree 1, tied at two Gauss points on each edge and to the element means. The membrane
interpolates the covariant strains along the three edge directions, $e_{rr}$, $e_{ss}$
and $e_{qq}$ (along edge 2–3), linearly over the element, tied at the two Gauss points
of each edge and to their element means, and recovers the in-plane shear from

\begin{equation*}
e_{rs} = \tfrac12 \left( e_{rr} + e_{ss} - e_{qq} \right) .
\tag{R3.4}
\end{equation*}

(R3.4) treats the three edges alike and keeps the six rigid-body modes.

## 4. Algorithm

At each integration point: interpolate the geometry, the frame and the director;
evaluate (R3.1)–(R3.3), or their tied forms (R2.1), (R3.4); integrate (R1.8) on the
rules above. Results are sampled at the 2 × 2 points (quads) or 3 points (triangle).

## 5. Implementation

{py:class}`~shell_fem.CurvedShellElement` and its subclasses {py:class}`~shell_fem.CurvedQuad8ShellElement` (`"quad8_curved"`),
{py:class}`~shell_fem.CurvedQuad4ShellElement` (`"quad4_curved"`, `membrane=`, `directors=`),
{py:class}`~shell_fem.MITC4PlusShellElement` (`"quad4_mitc4p"`),
{py:class}`~shell_fem.MITC3PlusShellElement` (`"tri3_mitc3p"`),
{py:class}`~shell_fem.MITC9ShellElement` (`"quad9_mitc9"`),
{py:class}`~shell_fem.MITC9Quad8ShellElement` (`"quad8_mitc9"`) and
{py:class}`~shell_fem.Tri6ShellElement` (`"tri6"`, `membrane="mitc"` or `"standard"`; `tying="none"`
for the untied Tri6, every term on the 6-point rule, as OpenSG's) in
`shell_fem.pre_processing.element_library.curved_shell`. {py:meth}`~shell_fem.CurvedShellElement.curvature`
returns the principal curvatures of the element surface.

## 6. Limits

Nodal directors come from each element's own geometry unless given, so neighbouring
directors agree only as well as the mesh resolves the surface. With curved in-plane
edges the MITC6 membrane reproduces a constant membrane strain only approximately, a
few percent on strongly curved edges. The curved MITC4 keeps a mild membrane locking on
the thin pinched cylinder at coarse meshes, as every MITC4 does; MITC4+ does too, since
that mesh's quads are flat, and the drop is mostly resolution of the load
([V3](../v/V3_shell_obstacle_course.md)).

## 7. Verification

Rigid-body modes and patch tests: [V1](../v/V1_element_tests.md); the obstacle course and
the locking sweep: [V3](../v/V3_shell_obstacle_course.md); the blade against CalculiX
S8R/S6: [V7](../v/V7_calculix.md).

## 8. References

{cite:t}`ahmad1970`, {cite:t}`dvorkin1984`, {cite:t}`bucalem1993`, {cite:t}`chapelle2011`, {cite:t}`jeon2015`, {cite:t}`ko2017`, {cite:t}`lee2004`, {cite:t}`lee2014`.
