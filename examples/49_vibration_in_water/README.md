# 49 · Vibration in water

How far the strip added mass of `vibration_modes` can be trusted, on cantilever plates and a
closed box. On a plate ten chords long its bending frequencies are 4 to 5% below a
potential-flow solution. On a square plate they are 25 to 31% below, and first twist is 30 to
35% low at any length unless the coefficient is changed. On a closed section the coefficient
has to be shared between the two skins, and even then the chordwise mode is wrong. The same flow put on
whole sections, as matrices along the span, removes all three errors in one run.

## Repositories used

| Repository | Role | Version | What this example takes from it |
|---|---|---|---|
| [bem](https://github.com/samhughes-fea/bem) | input | v0.3.0 | `plate_added_mass_per_length` and `plate_added_inertia_per_length`, the water's coefficients per unit span |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | input | v0.12.0 | The isotropic ply card, the single-ply laminate and its density |

`requirements/suite.txt` installs both. The shapes are a flat plate and a box, so the geometry kernel is
not used. shell-fem itself does not import bem: the caller hands the number in.

![Square plate against the measurements, longer plates against potential flow, and a closed box against a beam](figures/vibration_in_water.png)

## The model

Water moved by a vibrating plate adds to its mass. Strip theory takes each chordwise strip as
a flat plate in two-dimensional flow, moving normal to itself: bem gives
m_a = ρ π (c/2)² per unit span, and shell-fem takes it spread over the chord, as a mass per
area on the wall's normal.

```python
from bem import plate_added_mass_per_length
from shell_fem import StripHeaveAddedMass, vibration_modes

density = plate_added_mass_per_length(1000.0, chord) / chord      # kg/m2
vibration_modes(mesh, bcs, added_mass=StripHeaveAddedMass(areal_density=density))
```

The plate is Lindholm's: steel, 203.2 mm square, 4.84 mm thick, clamped on one edge, 8 × 8
Quad8 (E = 206 GPa, ν = 0.3, ρ = 7830 kg/m³, water 1000 kg/m³). The water adds 159.6 kg/m²
to a plate of 37.9 kg/m². The longer plates keep the chord and the thickness.

## The references

| Reference | What it is |
|---|---|
| Measured | Lindholm, Kana, Chu and Abramson (1965), five modes in air and in water of the square plate and of one five chords long |
| Fu and Price (1987) | Their computed frequencies of the same plate in water |
| Potential flow | `flow_added_mass` in the script: doublet panels on the plate in unbounded ideal fluid, acting on the plate's modes in air |
| Beam | For the box: a beam that carries m_a in flap and none along the chord |

**The published numbers are second-hand.** The 1965 and 1987 papers are not open, so the values come
from papers that quote them: Wu et al. (2009) for the tests, Monterrubio and Krysl (2012) for the tests
and for Fu and Price. The two agree on the tests in water to 0.1%. They disagree by up to 3% on the
tests in air, so `results.json` keeps both, and the split below gives a range where they differ. The tests on
the longer plate come from Yildizdag et al. (2019).

**The potential flow is checked first.** For rigid plates 5, 10 and 20 chords long its added mass is
within 0.5% of Gracey's (1941) formula, 1 − 0.537 c / L of the strip value, and its pitch
inertia tends to bem's two-dimensional ρ π (c/2)⁴ / 8 (0.970, 0.989 and 0.998 of it). A finer plate mesh
and other panel lattices move the frequencies below by at most 0.1%.

## Results

### The square plate, Hz in water

| Mode | Measured | Fu and Price | Potential flow | Strip | Strip / measured |
|---|---|---|---|---|---|
| 1, bending | 51.4 | 57.6 | 58.7 | 44.0 | 0.86 |
| 2, twist | 154 | 158.2 | 164.7 | 107.1 | 0.70 |
| 3 | 355 | 395.1 | 391.6 | 269.2 | 0.76 |
| 4 | 534 | 551.5 | 552.5 | 343.1 | 0.64 |
| 5 | 585 | 617.6 | 624.9 | 389.1 | 0.67 |

The strip model divides every frequency by the same number, 2.28. The real water weighs less on
the higher modes, because it flows between parts of the plate that move in opposite directions. Both potential-flow
solutions agree to about 4% and lie 3 to 14% above the measurements.

### Where the gap to the measurements comes from

Strip over measured is the product of four ratios, computed for each mode (`gap` in `results.json`):

| Square plate, mode | Strip / measured | Even spread across the chord | No flow along the span | Computed / measured in air | What is left |
|---|---|---|---|---|---|
| 1, first bending | 0.86 | 1.00 | 0.75 | 1.01 to 1.04 | 1.10 to 1.13 |
| 2, first twist | 0.70 | 0.71 | 0.92 | 1.01 | 1.05 to 1.06 |
| 3, second bending | 0.76 | 0.98 | 0.70 | 1.01 to 1.04 | 1.06 to 1.10 |
| 4, chordwise bending | 0.64 | 0.65 | 0.95 | 1.00 | 1.03 |
| 5, second twist | 0.67 | 0.71 | 0.87 | 1.00 to 1.02 | 1.04 to 1.07 |

| Five chords long, mode | Strip / measured | Even spread across the chord | No flow along the span | Computed / measured in air | What is left |
|---|---|---|---|---|---|
| 1, first bending | 0.97 | 1.00 | 0.92 | 1.02 | 1.02 |
| 2, second bending | 0.94 | 1.00 | 0.91 | 1.02 | 1.02 |
| 3, first twist | 0.71 | 0.70 | 0.99 | 1.00 | 1.02 |
| 4, third bending | 0.90 | 1.00 | 0.87 | 1.01 | 1.02 |
| 5, second twist | 0.69 | 0.71 | 0.98 | 0.99 | 1.02 |

The third column is the strip model over strips that carry the exact two-dimensional pressure; the
fourth is those strips over the three-dimensional flow.

- **The added mass model is the whole shortfall.** It takes 25 to 38% off the square plate. In bending the
  missing part is the flow along the span and round the tip; in twist and chordwise bending it is mostly
  the even spread, which is too heavy where the plate's two halves move in opposite directions.
- **On the square plate the other causes push the other way** and hide part of it. The plate is up to 4% too stiff in air.
  A plate 4.2 mm longer, as a clamp that gives a little would make it, matches one paper's five frequencies in air
  within 1.2%; the other paper's need no correction. The clamp is thus a possible cause, not a proven one.
- **The mesh is not a cause.** 12 × 12 elements move the frequencies in air and in the potential flow by less
  than 0.1%.
- **About 2% is left on the long plate, the same in all five modes**, which 5 to 6% more added mass would
  close. The potential flow, and with it the comparison of the longer plates below, is confirmed to that.
- **3 to 13% is left on the square plate, and is not explained.** It would take 14 to 42% more water than an ideal
  fluid moves. A rigid wall at the clamp gives at most 3%, and a free surface acts the other way.
  The 1965 paper itself needed an empirical factor for aspect and thickness ratio, so settling this needs its
  own tables and description of the tank.

### Longer plates, strip against potential flow

| Span / chord | First bending | Second bending | First twist | First twist, pitch density |
|---|---|---|---|---|
| 1 | −25.0% | −31.3% | −35.0% | −7.6% |
| 2 | −16.0% | −20.3% | −32.0% | −3.4% |
| 3 | −11.7% | −14.8% | −31.1% | −2.0% |
| 5 | −7.6% | −9.4% | −30.4% | −1.0% |
| 10 | −4.0% | −4.8% | −29.9% | −0.4% |

- **Bending** improves with length, as the flow round the tip matters less.
- **Twist does not.** A uniform mass m_a / c has a pitch inertia of ρ π b⁴ / 3 per unit span
  (b = c/2), and the water's is ρ π b⁴ / 8: the model is 8/3 too heavy.
- **A second run fixes twist.** `12 * plate_added_inertia_per_length(rho, c) / c**3` is the
  uniform density with the right pitch inertia, 3/8 of the first. Read the twisting modes from that
  run and the bending modes from the other.
- **No simple spread does both.** Shaping the mass across the chord as the heave pressure,
  √(1 − (x/b)²), keeps the heave mass but still has twice the pitch inertia
  ([R12](../../docs/r/R12_free_vibration.md), section 6).

These percentages are for steel, where the water weighs 4.2 times the plate. A lighter
composite plate is more sensitive to the added mass, a thicker one less.

### A closed box, Hz

The 0.4 m × 0.2 m × 8 mm aluminium box of Example 46, 4 m long.

| | Flap | Edge |
|---|---|---|
| In air | 15.51 | 26.15 |
| Beam with m_a in flap only | 6.42 | 26.15 |
| m_a / c on every wall | 4.74 | 10.82 |
| m_a / (2c) on every wall | 6.41 | 14.15 |

- **Halve the coefficient on a closed section.** The model loads every shell, so both skins
  carry it, and m_a / c counts the water twice.
- **The edge mode is still too low.** The side walls carry the same mass per area along the
  chord. The beam leaves that out altogether; a real box this deep would
  move some water edgewise, but less than this.

### The flow on whole sections

`SectionAddedMass` takes the water as matrices between points along the span, here from the script's potential
flow (`flow_on_sections`). They act on each section's heave and pitch, not on each wall:

| Span / chord | First bending | Second bending | First twist |
|---|---|---|---|
| 1 | +0.2% | −0.7% | +0.2% |
| 2 | +0.1% | −0.4% | 0.0% |
| 3 | 0.0% | −0.2% | 0.0% |
| 5 | 0.0% | −0.1% | 0.0% |
| 10 | 0.0% | 0.0% | 0.0% |

The box, in Hz: flap 6.68, against 6.69 for a beam in the same flow, and edge 26.15, as in air. The water is
counted once and the side walls carry none. The water a box this deep moves along its chord is left out here; the
option `edgewise_kg_m` adds it.

This shows that the matrices are applied as given. It is not a second check of the flow, which both sides share.

- **Use it on smooth outlines at least five chords long.** The square plate's fourth and fifth modes bend across the
  chord, which heave and pitch do not see: they read 14% and 23% above the potential flow.
- **The flow is a flat plate's.** Its pitch matrix is too heavy for a thick section, the box included. For a blade, take the
  matrix from bem's `finite_plate_added_mass` with the section's `thickness_ratio` (not in a bem release yet).

## Limits

- **One density for the whole mesh** with `StripHeaveAddedMass`. A blade whose chord changes along the span, or whose webs should
  carry none, cannot be given its own value per element. That is why a whole tidal
  blade is not run here. The limits of the model are listed in [issue 220](https://github.com/samhughes-fea/shell-fem/issues/220).
- Still, unbounded, ideal water: no free surface, flow, damping or neighbouring blades.
- The box is compared with a beam under the same assumed added mass, or the flow of a flat plate, not with a flow round the box.

## Things to try

- Swap in a laminate and watch the ratio of the frequencies in water and in air change with the
  plate's mass alone.
- Raise `THICKNESS` until the strip error in first bending at span / chord 5 falls below 5%.

References: U. S. Lindholm, D. D. Kana, W.-H. Chu and H. N. Abramson, "Elastic vibration
characteristics of cantilever plates in water", *J. Ship Res.* 9(2) (1965) 11–36; Y. Fu and W. G. Price,
"Interactions between a partially or totally immersed vibrating cantilever plate and the
surrounding fluid", *J. Sound Vib.* 118 (1987) 495–513; W. Gracey, "The additional-mass effect
of plates as determined by experiments", NACA Report 707 (1941); Z. Wu, X. Ma, P. N. Brett and
J. Xu, "Vibration analysis of submerged rectangular microplates with distributed mass loading",
*Proc. R. Soc. A* 465 (2009); L. E. Monterrubio and P. Krysl, "Efficient calculation of the added mass
matrix for vibration analysis of submerged structures" (2012); M. E. Yildizdag, I. T. Ardic, M. Demirtas and A. Ergin,
"Hydroelastic vibration analysis of plates partially submerged in fluid with an isogeometric FE-BE approach",
*Ocean Eng.* 172 (2019) 316–329; J. N. Newman, *Marine
Hydrodynamics*, MIT Press (1977).

Run it with `python examples/49_vibration_in_water/vibration_in_water.py` (about 40 seconds;
`--replot` redraws the figure from `results.json`).
