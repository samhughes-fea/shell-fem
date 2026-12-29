"""Cantilever plates and a closed box vibrating in water: what the strip added mass gets right.

``vibration_modes(added_mass=StripHeaveAddedMass(areal_density=...))`` with the coefficient
of bem's ``plate_added_mass_per_length`` over the chord, against

- Lindholm, Kana, Chu and Abramson's (1965) measured frequencies of a square steel
  cantilever and one five chords long, in air and in water, and Fu and Price's (1987)
  computed ones;
- a potential-flow solution of the same plates (``flow_added_mass``) for
  aspect ratios 1 to 10, itself checked against Gracey's (1941) formula for a rigid plate and
  against the two-dimensional pitch inertia;
- a beam carrying the same added mass, for a closed box.

``SectionAddedMass`` then puts that flow on whole sections, as matrices along the span, and one run
gives bending, twist and the box.

Writes figures/vibration_in_water.png and results.json; ``--replot`` redraws from results.json.
"""

import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from numpy.polynomial.chebyshev import chebvander
from scipy.interpolate import RectBivariateSpline
from scipy.linalg import eigh

from _shared.plotting import REFERENCE, SERIES, plt, save
from bem import plate_added_inertia_per_length, plate_added_mass_per_length
from laminate_constitutive_model import FSDTModel
from shell_fem import BoundaryConditions, DOF, RectangularPlateBuilder, SectionAddedMass, StripHeaveAddedMass, vibration_modes
from shell_fem.verification.rotating_benchmarks import BOX_LENGTH, r8_box
from shell_fem.verification.section_reference_cases import BOX, RHO as RHO_BOX, BoxSection
from shell_fem.verification.shell_benchmarks import isotropic_laminate

HERE = Path(__file__).resolve().parent
RHO_WATER = 1000.0
# Lindholm's square plate: 8 in x 8 in, 4.84 mm thick, steel.
CHORD, THICKNESS = 0.2032, 0.00484
E, NU, RHO = 206.0e9, 0.3, 7830.0
# Hz. Measured in water as quoted by Wu et al. (2009); Monterrubio and Krysl (2012) quote the same tests on a
# plate scaled to 10 m, and Fu and Price's results on it, in rad/s: to_hz undoes the scaling. The two papers'
# frequencies in air differ by up to 3 %, so both are kept.
LINDHOLM_WATER = np.array([51.4, 154.0, 355.0, 534.0, 585.0])
LINDHOLM_AIR = np.array([99.5, 243.0, 610.0, 782.0, 887.0])
SCALED_LINDHOLM_WATER = np.array([6.56, 19.66, 45.32, 68.18, 74.69])
SCALED_LINDHOLM_AIR = np.array([12.30, 30.78, 75.46, 99.84, 110.57])
SCALED_FU_PRICE_WATER = np.array([7.35, 20.20, 50.45, 70.41, 78.85])
# Their plate five chords long, same chord and thickness: in air and fully under water,
# as quoted by Yildizdag et al. (2019). The fifth mode is the second twist.
LONG_AIR, LONG_WATER = np.array([3.84, 24.20, 39.10, 68.10, 121.00]), np.array([1.78, 11.50, 24.20, 33.50, 75.26])
ASPECT_RATIOS = (1, 2, 3, 5, 10)
N_CHORD = 8          # Quad8 across the chord
LATTICES = (12, 24)  # panels across the chord, extrapolated to zero panel size
N_ROWS = 10          # points along the span where the added mass matrices act
N_BASIS = 14         # modes in air that span the modes in water


def to_hz(scaled):
    return np.asarray(scaled) / (2.0 * np.pi) * 10.0 / CHORD


def plate_modes(length, n_chord=N_CHORD, areal_density=None, n_modes=N_BASIS, added=None):
    """Modes of the cantilever plate (x along the span, clamped at x = 0), dry or with an added mass."""
    n_span = min(n_chord * round(length / CHORD), 5 * n_chord)
    named = RectangularPlateBuilder(length, CHORD, n_span, n_chord, element="quad8").build_named(
        isotropic_laminate(E, NU, THICKNESS, density=RHO), FSDTModel())
    bcs = BoundaryConditions().fix(named.mesh.node_ids, [DOF.UX, DOF.UY, DOF.RZ]).clamp(named.nodes("left"))
    if areal_density is not None:
        added = StripHeaveAddedMass(areal_density=areal_density)
    return named.mesh, vibration_modes(named.mesh, bcs, n_modes, added_mass=added)


def deflections(mesh, modes, length, n_chord=N_CHORD):
    """Functions w_k(x, y) through the corner nodes of the mesh, as one callable."""
    n_span = min(n_chord * round(length / CHORD), 5 * n_chord)
    xyz, w = mesh.coordinates_array(), modes.modes[mesh.standard_dof_indices()[:, 2]]
    place = {(round(2 * n_span * x / length), round(2 * n_chord * y / CHORD)): i for i, (x, y, _) in enumerate(xyz)}
    corners = np.array([[place[2 * i, 2 * j] for j in range(n_chord + 1)] for i in range(n_span + 1)])
    x, y = np.linspace(0.0, length, n_span + 1), np.linspace(0.0, CHORD, n_chord + 1)
    splines = [RectBivariateSpline(x, y, w[corners, k]) for k in range(w.shape[1])]
    return lambda px, py: np.stack([s.ev(px, py) for s in splines], axis=1)


def panel_velocity(x, y, px, py):
    """Normal velocity at the points (px, py) from a unit jump on each panel of the lattice x, y."""
    u, v = x[None, :, None] - px[:, None, None], y[None, None, :] - py[:, None, None]
    corner = -np.sqrt(u ** 2 + v ** 2) / (u * v)
    return -np.diff(np.diff(corner, axis=1), axis=2).reshape(px.size, -1) / (4.0 * np.pi)


def flow_added_mass(length, chord, shapes, lattices=LATTICES, spanwise_flow=True, root_wall=False):
    """Added mass matrix of the thin plate moving as ``shapes(x, y)`` in unbounded ideal fluid.

    Constant-strength doublet panels, bunched at the edges: the normal velocity at each
    panel's centre is the finite-part integral of -jump / (4 pi r^3), and the jumps that give each shape's
    velocity carry its kinetic energy. The error is proportional to the panel size, so two
    lattices are extrapolated to zero. ``spanwise_flow=False`` keeps the water of each chordwise strip in
    its own plane: strip theory with the exact two-dimensional pressure in place of an even mass.
    ``root_wall`` adds a rigid wall across the root, as a large clamp would be, by its mirror image.
    """
    masses = []
    for n in lattices:
        nx = int(n * min(max(length / chord, 1.0), 3.0))
        x, y = (0.5 * s * (1.0 - np.cos(np.linspace(0.0, np.pi, m + 1))) for s, m in ((length, nx), (chord, n)))
        px, py = (g.ravel() for g in np.meshgrid(0.5 * (x[1:] + x[:-1]), 0.5 * (y[1:] + y[:-1]), indexing="ij"))
        if spanwise_flow:
            velocity = panel_velocity(x, y, px, py)
            if root_wall:
                image = panel_velocity(-x[::-1], y, px, py).reshape(px.size, nx, n)
                velocity = velocity + image[:, ::-1].reshape(px.size, -1)
        else:
            strip = np.diff(1.0 / (y[None, :] - 0.5 * (y[1:] + y[:-1])[:, None]), axis=1) / (2.0 * np.pi)
            velocity = np.kron(np.eye(nx), strip)
        w = shapes(px, py)
        jump = np.linalg.solve(velocity, w)
        mass = RHO_WATER * w.T @ (np.outer(np.diff(x), np.diff(y)).ravel()[:, None] * jump)
        masses.append(0.5 * (mass + mass.T))
    coarse, fine = masses
    return fine + (fine - coarse) * lattices[0] / (lattices[1] - lattices[0])


def flow_on_sections(length, chord, origin, axis, normal):
    """The potential flow of a flat plate as matrices between points along its mid-chord line.

    The motion between the points is the polynomial through them. bem's ``finite_plate_added_mass`` gives such matrices.
    """
    span = 0.5 * length * (1.0 - np.cos(np.pi * (np.arange(N_ROWS) + 0.5) / N_ROWS))

    def shapes(x, y):
        rows = chebvander(2.0 * x / length - 1.0, N_ROWS - 1) @ np.linalg.inv(chebvander(2.0 * span / length - 1.0, N_ROWS - 1))
        return np.hstack([rows, rows * (y - chord / 2.0)[:, None]])

    m = flow_added_mass(length, chord, shapes)
    return SectionAddedMass(np.asarray(origin) + np.outer(span, axis), normal, m[:N_ROWS, :N_ROWS], m[N_ROWS:, N_ROWS:])


def flow_modes(mesh, dry, length, n_chord=N_CHORD, lattices=LATTICES):
    """Frequencies (Hz) in the potential flow and each mode's make-up from the modes in air."""
    added = flow_added_mass(length, CHORD, deflections(mesh, dry, length, n_chord), lattices)
    squared, vectors = eigh(np.diag(dry.angular_frequencies_rad_s ** 2), np.eye(len(dry)) + added)
    return np.sqrt(squared) / (2.0 * np.pi), vectors


def twisting(mesh, vectors):
    """True for each mode whose deflection changes sign across the chord (twist), False for bending."""
    xyz, w = mesh.coordinates_array(), vectors[mesh.standard_dof_indices()[:, 2]]
    side = np.sign(np.round(xyz[:, 1] / CHORD - 0.5, 9))
    tip = np.isclose(xyz[:, 0], xyz[:, 0].max())
    odd = np.abs((side[tip, None] * w[tip]).sum(axis=0))
    return odd > np.abs(w[tip].sum(axis=0))


def rigid_plate_check():
    """Added mass of rigid plates against Gracey's formula, and their pitch inertia against two dimensions."""
    rows = []
    for ratio in (5, 10, 20):
        m = flow_added_mass(ratio * CHORD, CHORD, lambda x, y: np.stack([np.ones_like(x), y - CHORD / 2], axis=1))
        rows.append(dict(aspect_ratio=ratio, gracey=1.0 - 0.537 / ratio,
                         heave=m[0, 0] / (plate_added_mass_per_length(RHO_WATER, CHORD) * ratio * CHORD),
                         pitch=m[1, 1] / (plate_added_inertia_per_length(RHO_WATER, CHORD) * ratio * CHORD)))
    return rows


def square_plate(heave):
    """Lindholm's plate; the last entries repeat the potential flow on a finer mesh and on other lattices."""
    mesh, dry = plate_modes(CHORD)
    fine_mesh, fine = plate_modes(CHORD, 12)
    water = flow_on_sections(CHORD, CHORD, (0.0, CHORD / 2.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0))
    return dict(
        air_hz=dry.frequencies_hz[:5], strip_hz=plate_modes(CHORD, areal_density=heave)[1].frequencies_hz[:5],
        flow_hz=flow_modes(mesh, dry, CHORD)[0][:5], sections_hz=plate_modes(CHORD, added=water)[1].frequencies_hz[:5],
        fu_price_hz=to_hz(SCALED_FU_PRICE_WATER),
        measured_water_hz=LINDHOLM_WATER, measured_water_scaled_hz=to_hz(SCALED_LINDHOLM_WATER),
        measured_air_hz=LINDHOLM_AIR, measured_air_scaled_hz=to_hz(SCALED_LINDHOLM_AIR),
        flow_fine_mesh_hz=flow_modes(fine_mesh, fine, CHORD, 12)[0][:5],
        flow_other_lattices_hz=flow_modes(mesh, dry, CHORD, lattices=(10, 20))[0][:5])


def gap_split(heave):
    """What separates the strip model from the measurements, for each mode in air of the two measured plates.

    ``strip / measured`` is the product of ``spread`` (even mass over exact two-dimensional pressure), ``tip``
    (that over three-dimensional flow), ``air`` (computed over measured in air) and ``rest``.
    """
    rows = []
    for ratio, air, water in ((1, to_hz(SCALED_LINDHOLM_AIR), LINDHOLM_WATER), (1, LINDHOLM_AIR, LINDHOLM_WATER),
                              (5, LONG_AIR, LONG_WATER)):
        length = ratio * CHORD
        mesh, dry = plate_modes(length)
        shapes, hz = deflections(mesh, dry, length), dry.frequencies_hz[:5]

        def wet(**kwargs):
            """Frequency in water of the mode that is mostly mode k in air, for the first five."""
            squared, vectors = eigh(np.diag(dry.angular_frequencies_rad_s ** 2),
                                    np.eye(len(dry)) + flow_added_mass(length, CHORD, shapes, **kwargs))
            made_of = list(np.abs(vectors).argmax(axis=0))
            return np.sqrt(squared[[made_of.index(k) for k in range(5)]]) / (2.0 * np.pi)

        strip, flat, flow = plate_modes(length, areal_density=heave)[1].frequencies_hz[:5], wet(spanwise_flow=False), wet()
        rows.append(dict(aspect_ratio=ratio, measured_air_hz=air, measured_water_hz=water, air_hz=hz, strip_hz=strip,
                         two_dimensional_hz=flat, flow_hz=flow, strip_over_measured=strip / water, spread=strip / flat,
                         tip=flat / flow, air=hz / air, rest=(flow / water) / (hz / air),
                         added_mass_missing=((air / water) ** 2 - 1.0) / ((hz / flow) ** 2 - 1.0) - 1.0,
                         root_wall=wet(root_wall=True) / flow))
    return rows


def aspect_ratio_study(heave, pitch):
    """First two bending modes and the first twisting mode, the added mass models against potential flow."""
    rows = []
    for ratio in ASPECT_RATIOS:
        length = ratio * CHORD
        mesh, dry = plate_modes(length)
        flow, mix = flow_modes(mesh, dry, length)
        found = {"flow": (flow, twisting(mesh, dry.modes @ mix)), "air": (dry.frequencies_hz, twisting(mesh, dry.modes))}
        for name, density in (("strip", heave), ("strip_pitch", pitch)):
            _, wet = plate_modes(length, areal_density=density)
            found[name] = (wet.frequencies_hz, twisting(mesh, wet.modes))
        water = flow_on_sections(length, CHORD, (0.0, CHORD / 2.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0))
        _, wet = plate_modes(length, added=water)
        found["sections"] = (wet.frequencies_hz, twisting(mesh, wet.modes))
        row = dict(aspect_ratio=ratio)
        for name, (f, twist) in found.items():
            row[name] = dict(bending_1=f[~twist][0], bending_2=f[~twist][1], twist_1=f[twist][0])
        rows.append(row)
    return rows


def closed_box():
    """First flap and edge modes of the R8 box in water, for two ways to spread bem's coefficient.

    A beam that carries the added mass m_a in flap alone keeps its shape in water, so its
    frequencies fall by sqrt(m / (m + m_a)) in flap and not at all along the chord.
    """
    blade, bcs = r8_box("quad8", 2)
    xyz_dofs = blade.mesh.standard_dof_indices()
    m = RHO_BOX * BoxSection(BOX["width"], BOX["height"], BOX["thickness"]).area
    m_a = plate_added_mass_per_length(RHO_WATER, BOX["width"])

    def first_modes(density=None, added=None):
        if density is not None:
            added = StripHeaveAddedMass(areal_density=density)
        modes = vibration_modes(blade.mesh, bcs, 4, added_mass=added)
        # flap moves along y, edge along x: the sum over the nodes picks the beam's mode, not the walls' own
        along = np.abs([modes.modes[xyz_dofs[:, k]].sum(axis=0) for k in (0, 1)])
        flap = int(np.flatnonzero(along[1] > along[0])[0])
        edge = int(np.flatnonzero(along[0] > along[1])[0])
        return dict(flap=modes.frequencies_hz[flap], edge=modes.frequencies_hz[edge])

    dry = first_modes()
    water = flow_on_sections(BOX_LENGTH, BOX["width"], (0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (0.0, 1.0, 0.0))
    # the same water on a beam: the flow's kinetic energy in the first bending shape of a cantilever
    x, k = water.midchord[:, 2] / BOX_LENGTH, 1.875104
    w = np.cosh(k * x) - np.cos(k * x) - 0.734096 * (np.sinh(k * x) - np.sin(k * x))
    flow_mass = w @ water.heave_kg @ w             # the shape's own mass is m * length: its mean square is 1
    return dict(mass_per_length=m, added_mass_per_length=m_a, air_hz=dry,
                beam_hz=dict(flap=dry["flap"] * np.sqrt(m / (m + m_a)), edge=dry["edge"]),
                beam_in_flow_hz=dict(flap=dry["flap"] * np.sqrt(m * BOX_LENGTH / (m * BOX_LENGTH + flow_mass)), edge=dry["edge"]),
                sections_hz=first_modes(added=water), over_chord_hz=first_modes(m_a / BOX["width"]), over_both_skins_hz=first_modes(m_a / (2.0 * BOX["width"])))


def solve():
    heave = plate_added_mass_per_length(RHO_WATER, CHORD) / CHORD
    # the uniform density whose pitch inertia, density * chord^3 / 12, is the flat plate's
    pitch = 12.0 * plate_added_inertia_per_length(RHO_WATER, CHORD) / CHORD ** 3
    results = dict(example="49_vibration_in_water", units="Hz, kg, m", areal_density=heave, areal_density_pitch=pitch,
                   plate_areal_density=RHO * THICKNESS, rigid_plate=rigid_plate_check(),
                   square_plate=square_plate(heave), gap=gap_split(heave), aspect_ratio=aspect_ratio_study(heave, pitch), box=closed_box())
    return json.loads(json.dumps(results, default=lambda a: np.asarray(a).tolist()), parse_float=lambda s: round(float(s), 5))


def report(r):
    print(f"added mass {r['areal_density']:.1f} kg/m2 on a plate of {r['plate_areal_density']:.1f} kg/m2")
    for row in r["rigid_plate"]:
        print(f"rigid plate, span / chord {row['aspect_ratio']:>2}: heave {row['heave']:.4f} (Gracey {row['gracey']:.4f}), "
              f"pitch over two dimensions {row['pitch']:.4f}")
    for name, values in r["square_plate"].items():
        print(f"{name:<26}" + "".join(f"{v:>9.1f}" for v in values))
    for row in r["gap"]:
        print(f"strip over measured, span / chord {row['aspect_ratio']}")
        for name in ("strip_over_measured", "spread", "tip", "air", "rest", "added_mass_missing", "root_wall"):
            print(f"  {name:<24}" + "".join(f"{v:>9.3f}" for v in row[name]))
    for row in r["aspect_ratio"]:
        print(f"span / chord {row['aspect_ratio']:>2}: " + "  ".join(
            f"{mode} {row['strip'][mode] / row['flow'][mode] - 1:+.1%}" for mode in ("bending_1", "bending_2", "twist_1"))
            + f"  twist_1 with the pitch density {row['strip_pitch']['twist_1'] / row['flow']['twist_1'] - 1:+.1%}")
        print(f"{'on whole sections':>20}: " + "  ".join(
            f"{mode} {row['sections'][mode] / row['flow'][mode] - 1:+.1%}" for mode in ("bending_1", "bending_2", "twist_1")))
    for name in ("air_hz", "beam_hz", "over_chord_hz", "over_both_skins_hz", "beam_in_flow_hz", "sections_hz"):
        print(f"box {name:<20} flap {r['box'][name]['flap']:.2f}  edge {r['box'][name]['edge']:.2f}")


def figure(r):
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.6), gridspec_kw=dict(width_ratios=(1.1, 1.1, 0.9)))
    ax, plate = axes[0], r["square_plate"]
    measured, x = np.array(plate["measured_water_hz"]), np.arange(1, 6)
    for key, label, colour, marker in (("fu_price_hz", "Fu and Price (1987)", SERIES[3], "D"),
                                       ("flow_hz", "potential flow, this example", SERIES[2], "s"),
                                       ("strip_hz", "strip added mass", SERIES[0], "o")):
        ax.plot(x, np.array(plate[key]) / measured, marker=marker, ls="none", color=colour, label=label, ms=8)
    ax.axhline(1.0, color=REFERENCE, ls="--", lw=1.0, label="measured (Lindholm et al. 1965)")
    ax.set(xticks=x, ylim=(0.5, 1.4), xlabel="mode (2 is the first twist)", ylabel="frequency in water / measured",
           title="Square steel plate")
    ax.legend(loc="upper right")

    ax, rows = axes[1], r["aspect_ratio"]
    ratio = [row["aspect_ratio"] for row in rows]
    for mode, label, colour, marker in (("bending_1", "first bending", SERIES[0], "o"),
                                        ("bending_2", "second bending", SERIES[2], "s"),
                                        ("twist_1", "first twist", SERIES[1], "^")):
        ax.plot(ratio, [row["strip"][mode] / row["flow"][mode] for row in rows], color=colour, marker=marker, label=label)
    ax.plot(ratio, [row["strip_pitch"]["twist_1"] / row["flow"]["twist_1"] for row in rows], color=SERIES[1], ls=":",
            marker="^", mfc="none", label="first twist, density from the pitch inertia")
    ax.axhline(1.0, color=REFERENCE, ls="--", lw=1.0)
    ax.set_xscale("log")
    ax.minorticks_off()
    ax.set(xticks=ratio, xticklabels=ratio, ylim=(0.6, 1.2), xlabel="span / chord", ylabel="strip / potential flow",
           title="Longer plates")
    ax.legend(loc="upper left", ncol=1, fontsize=7.5)

    ax, box = axes[2], r["box"]
    ax.set_axisbelow(True)
    for offset, key, label, colour in ((-0.18, "over_chord_hz", "$m_a$ / chord on every wall", SERIES[1]),
                                       (0.18, "over_both_skins_hz", "$m_a$ / (2 chord) on every wall", SERIES[0])):
        values = [box[key][m] / box["beam_hz"][m] for m in ("flap", "edge")]
        for bar in ax.bar(np.arange(2) + offset, values, 0.32, color=colour, label=label):
            ax.annotate(f"{bar.get_height():.2f}", (bar.get_x() + 0.16, bar.get_height()), ha="center", va="bottom",
                        fontsize=8.5)
    ax.axhline(1.0, color=REFERENCE, ls="--", lw=1.0)
    ax.set(xticks=[0, 1], xticklabels=["flap", "edge"], ylim=(0.0, 1.45), ylabel="frequency in water / beam",
           title="Closed box: two skins share it")
    ax.legend(loc="upper right")
    fig.suptitle("Strip added mass suits bending of slender plates; it is too heavy in twist and on short plates",
                 x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout()
    save(fig, __file__, "vibration_in_water.png")


def main():
    start = time.perf_counter()
    path = HERE / "results.json"
    if "--replot" in sys.argv:
        results = json.loads(path.read_text(encoding="utf-8"))
    else:
        results = solve()
        path.write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")
    report(results)
    figure(results)
    print(f"({time.perf_counter() - start:.0f} s)")


if __name__ == "__main__":
    main()
