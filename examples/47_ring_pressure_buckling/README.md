# 47 · Ring buckling under external pressure

A pressure that turns with the wall buckles a thin ring at 3 EI/R³. One that keeps its
first direction needs 4 EI/R³, and how the ring is held changes that number. Six shell
elements reproduce both within 0.2 %, and the path after buckling follows the elastica
until opposite walls touch, within 0.2 % at contact.

## Repositories used

| Repository | Role | Version | What this example takes from it |
|---|---|---|---|
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.12.0 | The isotropic one-ply laminate and its ABD |

The references are closed forms and a boundary value problem solved with SciPy, so no
other model is run.

![Error of the follower and dead buckling pressures against degrees of freedom for six elements, pressure against deflection after buckling with the elastica, and the ring's shape at three pressures](figures/ring_pressure_buckling.png)

## The model

A ring of radius R = 1 m with a 10 mm wall (R/h = 100), one strip of elements 50 mm wide,
E = 1 MPa and ν = 0. The rotations and displacements out of the ring's plane are held at
every node. All pressures are in units of EI/R³ per unit length of ring, with I = h³/12.

```python
from shell_fem import ArcLengthRunner, LoadCase

load = LoadCase().add_pressure(-p)               # normals point outward, so this pushes in
results = ArcLengthRunner(mesh, bcs, load, initial_load_factor=0.6, max_load_factor=8.0,
                          max_arc=1.0, pressure="follower").execute().get_results()
results.bifurcations[0].load_factor              # the buckling pressure over p
```

`pressure="follower"` keeps the load along the current normal and adds its load stiffness
to the tangent; the default, `"dead"`, keeps the undeformed normal. The follower value here comes
from the arc-length runner's bifurcation; `LinearBucklingRunner(..., pressure="follower")` gives
it without a path, and the linear buckling columns below are for its default, a dead pressure.

| Supports | Follower | Dead |
|---|---|---|
| A quarter of the ring, symmetry on both cuts | 3 | 4 |
| The whole ring, held tangentially at three points: both ends of one diameter and one end of the other | 3 | 36/11 = 3.273 |

3 is the classical hydrostatic value (Timoshenko and Gere 1961) and 4 the
constant-direction one (Singer and Babcock 1970).

**Why the supports matter for a dead pressure.** An inextensible ring that buckles as
w = A cos 2θ, v = −(A/2) sin 2θ has bending energy 9πA² EI/2R³, and the
prestress −pR takes off 9πA² p/8, which gives p = 4. Turned by 45° the same mode moves the
held points along the wall, so the ring must also turn as a rigid body by A/2R to keep
them still. A dead pressure does work in that rotation, another πA² p/4, so the
ring buckles at p = (9/2)/(9/8 + 1/4) = 36/11. A follower pressure turns with the ring and
does no work in a rotation, so its value stays 3.

## Results

Buckling pressure over its closed form, quarter ring:

| Element | Elements per quarter | Follower / 3 | Dead / 4 | Linear buckling / 4 |
|---|---|---|---|---|
| Curved Quad8 | 2, 4, 8 | 1.0166, 1.0011, 1.0000 | 1.0200, 1.0014, 1.0000 | 1.0233, 1.0016, 1.0000 |
| Tri6 | 2, 4, 8 | 1.9325, 1.0087, 1.0001 | 1.9320, 1.0092, 1.0002 | 1.9373, 1.0093, 1.0001 |
| Quad4 | 8, 16, 32 | 1.0312, 1.0076, 1.0019 | 1.0345, 1.0084, 1.0021 | 1.0345, 1.0084, 1.0020 |
| Curved Quad4 | 8, 16, 32 | 1.0213, 1.0052, 1.0013 | 1.0246, 1.0060, 1.0015 | 1.0245, 1.0060, 1.0014 |
| DKQ | 8, 16, 32 | 1.0178, 1.0045, 1.0011 | 1.0211, 1.0053, 1.0013 | 1.0211, 1.0052, 1.0013 |
| DKT | 8, 16, 32 | 1.0217, 1.0051, 1.0011 | 1.0251, 1.0059, 1.0013 | 1.0250, 1.0059, 1.0012 |

Whole ring held at three points, finest mesh:

| Element | Follower / 3 | Dead / (36/11) | Linear buckling / (36/11) |
|---|---|---|---|
| Curved Quad8 | 1.0000 | 0.9996 | 0.9996 |
| Tri6 | 1.0001 | 0.9997 | 0.9997 |
| Quad4 | 1.0019 | 1.0017 | 1.0017 |
| Curved Quad4 | 1.0013 | 1.0011 | 1.0011 |
| DKQ | 1.0011 | 1.0010 | 1.0010 |
| DKT | 1.0011 | 1.0009 | 1.0009 |

After buckling, pressure at a given inward deflection of the flattening wall (quarter
ring, first mode as an imperfection of 0.05 of the wall thickness):

| Deflection / R | 0.1 | 0.2 | 0.4 | 0.6 | 0.8 | 1.0 (walls touch) |
|---|---|---|---|---|---|---|
| Follower, elastica | 3.023 | 3.086 | 3.319 | 3.706 | 4.306 | 5.247 |
| Follower, curved Quad8 × 8 | 3.007 | 3.078 | 3.314 | 3.703 | 4.303 | 5.243 |
| Follower, Quad4 × 32 | 3.013 | 3.083 | 3.320 | 3.710 | 4.311 | 5.254 |
| Dead, elastica | 4.010 | 4.037 | 4.134 | 4.282 | 4.487 | 4.763 |
| Dead, curved Quad8 × 8 | 3.982 | 4.023 | 4.126 | 4.276 | 4.482 | 4.759 |
| Dead, Quad4 × 32 | 3.990 | 4.031 | 4.134 | 4.285 | 4.492 | 4.769 |

What the numbers show:

- **Dead pressure is unsafe here.** Real fluid pressure follows the wall. Modelled as dead,
  it overstates this ring's strength by 9 % or 33 %, depending on supports that carry no load.
  Linear buckling has the same error unless it is given `pressure="follower"`.
- **The dead buckling point agrees with linear buckling** on every mesh of 4 or more
  elements within 0.1 %, as it should with almost no deflection before buckling.
- **The linear and Kirchhoff-Love elements converge at order 2**; the quadratic ones are
  within 0.02 % at 8 elements per quarter. Two Tri6 per quarter are too few (93 % high).
- **The ring keeps carrying load after buckling.** Pressure rises by 75 % between buckling
  and contact, and the shell reaches the known contact pressure, 5.247 (Flaherty, Keller and
  Rubinow 1972), within 0.1 % (0.13 % on Quad4).
- **The imperfection rounds off the start of the path**: at 0.1 R the imperfect ring is
  0.5 to 0.7 % below the perfect elastica, and the gap closes as the deflection grows.

## Reading the figure

Left: relative error of the buckling pressure on the quarter ring; filled marks are the
follower pressure, open ones the dead. Middle: solid lines are curved Quad8, circles
Quad4, dashed lines the elastica. Right: the ring under follower pressure, dots at the
curved Quad8 corner nodes, the dotted circle undeformed.

## Limits

- **No contact.** The path stops where opposite walls meet; beyond that the walls would
  pass through each other.
- **Plane ring, ν = 0.** A long tube in plane strain buckles at 3EI/(1 − ν²)R³; a short one
  held at its ends buckles higher, in more waves.
- **Elastic and thin.** At R/h = 100 the wall's shortening before buckling is about 3 × 10⁻⁵.

## Things to try

- Hold the whole ring at other points in `ring` and watch the dead value move while the
  follower one stays at 3.
- Raise `IMPERFECTION` to 1 and see the buckling point disappear into a smooth curve.

References: S. P. Timoshenko and J. M. Gere, *Theory of Elastic Stability*, 2nd ed. (1961);
J. Singer and C. D. Babcock, "On the buckling of rings under constant directional and
centrally directed pressure", *J. Appl. Mech.* 37 (1970) 215–218; J. E. Flaherty, J. B. Keller
and S. I. Rubinow, "Post buckling behavior of elastic tubes and rings with opposite sides in
contact", *SIAM J. Appl. Math.* 23 (1972) 446–455.

Run it with `python examples/47_ring_pressure_buckling/ring_pressure_buckling.py` (under a
minute; `--replot` redraws the figure from `results.json`).
