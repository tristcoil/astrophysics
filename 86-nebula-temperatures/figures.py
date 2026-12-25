"""All figures of the README, drawn from cached results. ``python figures.py fig1 fig6``"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import atoms as A  # noqa: E402
import config as C  # noqa: E402
import gas as G  # noqa: E402
import numpy as np  # noqa: E402
import plotstyle as P  # noqa: E402
from plotstyle import plt  # noqa: E402

EV = 1.239841984e-4                 # eV per cm^-1


def fig1_how_a_line_ratio_becomes_a_temperature() -> None:
    """Energy levels of N+, and the three thermometers and density gauges we use."""
    fig, ax = plt.subplots(1, 3, figsize=(11.6, 4.0), gridspec_kw={"width_ratios": (0.95, 1.2, 1.2),
                                                                   "wspace": 0.3})
    a, ion = ax[0], A.ion("N2")
    e = ion.energy[:5] * EV
    a.set_title("Two lines of N$^+$")
    for y, name in ((0.0, "ground"), (e[3], "$^1$D"), (e[4], "$^1$S")):
        a.plot([0.18, 0.92], [y, y], color=P.INK, lw=1.8, solid_capstyle="butt")
        a.text(0.94, y, name, va="center", fontsize=8, color=P.INK_SECONDARY)
    arrow = {"arrowstyle": "-|>", "lw": 1.8, "shrinkA": 0, "shrinkB": 0, "mutation_scale": 11}
    a.annotate("", (0.84, e[3]), (0.84, e[4]), arrowprops={**arrow, "color": P.ORANGE})
    a.annotate("", (0.84, 0.0), (0.84, e[3]), arrowprops={**arrow, "color": P.MUTED})
    a.text(0.81, (e[3] + e[4]) / 2, "5755 Å\nfaint", ha="right", va="center", fontsize=8.5)
    a.text(0.81, e[3] / 2, "6548, 6584 Å\nbright", ha="right", va="center", fontsize=8.5)
    up = {**arrow, "linestyle": (0, (2, 1.6)), "color": P.INK_SECONDARY, "lw": 1.1}
    a.annotate("", (0.23, e[4]), (0.23, 0.0), arrowprops=up)
    a.annotate("", (0.31, e[3]), (0.31, 0.0), arrowprops=up)
    a.text(0.18, -0.16, "dashed: knocked up by electrons", fontsize=7.5, color=P.INK_SECONDARY,
           va="top", ha="left")
    a.set_xlim(0.0, 1.1)
    a.set_ylim(-0.55, 4.6)
    a.set_ylabel("Energy (eV)")
    a.set_xticks([])
    a.grid(False)
    a.spines["bottom"].set_visible(False)

    t = np.linspace(5000, 16000, 120)
    a = ax[1]
    a.set_title("Thermometers")
    for name, at, dy in (("T[S III]", 8400, 2.6), ("T[N II]", 11200, 2.0),
                         ("T[O III]", 12200, 0.42)):
        d, colour = A.diagnostic(name), P.THERMOMETER[name]
        lo, hi = d.ratio(t, 1e3), d.ratio(t, 1e4)
        a.fill_between(t, lo, hi, color=P.lighten(colour, 0.62), lw=0)
        a.plot(t, lo, color=colour)
        label = {"T[S III]": "[S III] 6312 / 9069", "T[N II]": "[N II] 5755 / 6584+6548",
                 "T[O III]": "[O III] 4363 / 5007+4959"}[name]
        a.text(at, d.ratio(at, 1e3) * dy, label, fontsize=8, ha="center", va="center",
               path_effects=P.halo())
    a.set_yscale("log")
    a.set_ylim(3e-4, 0.4)
    a.set_xlim(5000, 16000)
    a.set_xlabel("Electron temperature (K)")
    a.set_ylabel("Faint line / bright line")
    a.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    a.set_xticks([6000, 9000, 12000, 15000])
    a.text(0.03, 0.97, "bands: 1,000 to 10,000 electrons per cm$^3$", transform=a.transAxes,
           fontsize=7.5, color=P.INK_SECONDARY, va="top")

    n = np.logspace(1.5, 6, 160)
    a = ax[2]
    a.set_title("Density gauges")
    for name, label, at, shift, colour in (
            ("n[S II]", "[S II]\n6731 / 6716", 2e5, (0, -0.35), P.BLUE),
            ("n[Cl III]", "[Cl III]\n5538 / 5518", 2e4, (-0.62, 0.55), P.ORANGE),
            ("n[Ar IV]", "[Ar IV]\n4740 / 4711", 6e4, (-0.55, 0.35), P.AQUA)):
        d = A.diagnostic(name)
        r = d.ratio(9000.0, n)
        a.plot(n, r, color=colour)
        a.text(at * 10 ** shift[0], d.ratio(9000.0, at) + shift[1], label, fontsize=8, ha="center",
               va="center", path_effects=P.halo())
    a.set_xscale("log")
    a.set_xlabel("Electrons per cm$^3$")
    a.set_ylabel("Ratio of the two lines")
    a.set_xlim(30, 1e6)
    a.set_ylim(0.4, 4.6)
    P.save(fig, C.FIGURE_DIR / "fig1_how_a_line_ratio_becomes_a_temperature")


def _saturn_extent(m: dict) -> list:
    e, n = m["east"], m["north"]
    de, dn = (e[0, 0] - e[0, 1]) / 2, (n[1, 0] - n[0, 0]) / 2
    return [e.max() + de, e.min() - de, n.min() - dn, n.max() + dn]


def _saturn_axes(ax) -> None:
    ax.set_xlim(29, -29)
    ax.set_ylim(-17.5, 18.5)


def fig6_the_hot_core_that_is_not() -> None:
    """NGC 7009: the nitrogen temperature as measured, the light of recombining N++, the rest."""
    import ngc7009 as N
    m = N.physics()
    ext = _saturn_extent(m)
    fig, ax = plt.subplots(1, 3, figsize=(12.4, 3.9), gridspec_kw={"wspace": 0.05})
    for a, key, title in ((ax[0], "T[N II] raw", "[N II] temperature, as measured"),
                          (ax[2], "T[N II]", "The rest: no hot core")):
        P.show_map(a, m[key], "temperature", 8000, 16000, ext, label="K",
                   ticks=[8000, 10000, 12000, 14000, 16000])
        a.set_title(title)
    P.show_map(ax[1], 100 * m["fed share"], "ink", 0, 70, ext, ticks=[0, 20, 40, 60],
               label="% of the 5755 Å line")
    ax[1].set_title("Light from N$^{++}$ catching an electron")
    for a in ax:
        _saturn_axes(a)
        a.plot(0, 0, "+", color=P.INK, ms=6, mew=1)
    P.scale_bar(ax[0], 10, '10"', color=P.INK, at=(0.04, 0.05))
    P.save(fig, C.FIGURE_DIR / "fig6_the_hot_core_that_is_not")


def _profile(m: dict, key: str, edges, weight=None) -> tuple:
    """Median and 16-84 % range of a map in rings around the star."""
    r = np.hypot(m["east"], m["north"])
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        q = m[key][(r >= lo) & (r < hi)]
        q = q[np.isfinite(q)]
        rows.append(np.percentile(q, [50, 16, 84]) if len(q) > 15 else [np.nan] * 3)
    return tuple(np.array(rows).T)


def fig8_oxygen_counted_twice() -> None:
    """NGC 7009: the oxygen discrepancy, and which of the two counts causes it."""
    import ngc7009 as N
    from matplotlib.patches import Rectangle
    m = N.physics()
    fig, ax = plt.subplots(1, 2, figsize=(11.4, 4.3), gridspec_kw={"width_ratios": (1.35, 1),
                                                                   "wspace": 0.2})
    P.show_map(ax[0], m["ADF"], "discrepancy", 1, 7, _saturn_extent(m), ticks=[1, 2, 3, 4, 5, 6, 7],
               label="recombination count / collision count")
    _saturn_axes(ax[0])
    ax[0].set_title("Oxygen: the two counts disagree most in the middle")
    ax[0].plot(0, 0, "+", color="white", ms=6, mew=1.2)
    ax[0].add_patch(Rectangle((-5.7, -1.3), 11.4, 7.3, fill=False, ec=P.INK, lw=1.1))
    ax[0].text(-6.4, 6.6, "Tsamis et al. (2008):\n5.1 in this box, here 4.8", fontsize=7.5,
               ha="left", va="bottom", path_effects=P.halo())
    P.scale_bar(ax[0], 10, '10"', color=P.INK, at=(0.04, 0.05))
    edges = np.array([1.2, 2.5, 4, 5.5, 7, 8.5, 10, 12, 14, 17, 20, 23, 26, 29])
    mid = (edges[1:] + edges[:-1]) / 2
    a = ax[1]
    for key, colour, name, at in (("O++ recombination", P.VIOLET, "recombination lines", (9.6, 17.6)),
                                  ("O++ collisions", P.AQUA, "lines excited by collisions",
                                   (9.6, 5.6))):
        q, lo, hi = (1e4 * v for v in _profile(m, key, edges))
        a.fill_between(mid, lo, hi, color=P.lighten(colour, 0.75), lw=0)
        a.plot(mid, q, color=colour)
        a.text(*at, name, fontsize=8.5, color=P.INK)
    a.set_xlim(0, 28)
    a.set_ylim(0, 25)
    a.set_xlabel("Distance from the star (arcsec)")
    a.set_ylabel("O$^{++}$ ions per 10,000 H$^+$")
    a.set_title("Counted by collisions, oxygen is even")
    P.save(fig, C.FIGURE_DIR / "fig8_oxygen_counted_twice")


def fig11_the_ring_from_filters() -> None:
    """Hubble's narrow-band images turned into thermometers, checked against two other teams."""
    import literature as Lit
    import ring as R
    m, q = R.hubble(), R.rings()
    ok = R.usable(m)
    h = R.HALF_FIELD
    fig, ax = plt.subplots(1, 4, figsize=(13.6, 4.1),
                           gridspec_kw={"width_ratios": (1, 1, 0.26, 1.25), "wspace": 0.05})
    ax[2].remove()
    ax = (ax[0], ax[1], ax[3])
    bright = m["F487N"] > 0.10 * np.nanpercentile(m["F487N"], 98)
    for a, key, title in ((ax[0], "T[O III]", "Temperature from O$^{++}$"),
                          (ax[1], "T[N II]", "Temperature from N$^+$")):
        show = np.where(ok & bright, m[key], np.nan)
        P.show_map(a, show, "temperature", 8500, 12500, (-h, h, -h, h), label="kelvin",
                   ticks=(9000, 10000, 11000, 12000))
        a.set_xlim(40, -40)
        a.set_ylim(-36, 36)
        a.set_title(title)
        a.plot(0, 0, "+", color=P.INK, ms=6, mew=1)
        for name, (e, n) in {"1": (-7.4, 24.3), "2": (-23.2, 4.9)}.items():
            a.plot(e, n, "o", mfc="none", mec=P.INK, ms=6, mew=1)
            a.text(e - 2.5, n, name, fontsize=8, va="center", path_effects=P.halo())
    P.scale_bar(ax[0], 10, '10"', color=P.INK, at=(0.04, 0.05))
    a = ax[2]
    x = np.linspace(0, 36, 200)
    a.plot(x, R.odell(x), color=P.MUTED, lw=2, label="O'Dell et al. (2013), O$^{++}$")
    for key, name in (("T[O III]", "ours, O$^{++}$"), ("T[N II]", "ours, N$^+$")):
        colour = P.THERMOMETER[key]
        a.fill_between(q["r"], q[key][1], q[key][2], color=colour, alpha=0.18, lw=0)
        a.plot(q["r"], q[key][0], "o-", color=colour, label=name)
    for key, mark in (("T[O III]", "D"), ("T[N II]", "D")):
        t, e = Lit.WEAVE[key]
        a.errorbar([4.4], [t], yerr=[e], fmt=mark, color=P.THERMOMETER[key], ms=7, mec=P.INK,
                   mew=1.1, ecolor=P.INK, zorder=5)
    a.plot([], [], "D", color=P.SURFACE, mec=P.INK, ms=6, label="WEAVE spectra (2026)")
    a.set_xlim(0, 31)
    a.set_ylim(8400, 12900)
    a.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    a.set_xlabel("Distance from the star (arcsec)")
    a.set_ylabel("Temperature (K)")
    a.set_title("Cooler outwards")
    a.legend(loc="upper right", fontsize=8.5)
    P.save(fig, C.FIGURE_DIR / "fig11_the_ring_from_filters")


def fig12_real_or_noise() -> None:
    """The Ring's fine temperature structure, seen by two different parts of Hubble's detector."""
    import literature as Lit
    import ring as R
    from scipy.ndimage import gaussian_filter
    q = R.small_scales("FQ437N")
    n = q["strong"].shape[0]
    x = (np.arange(n) + 0.5) * R.FINE - R.HALF_FIELD
    ok = np.isfinite(q["strong"]) & np.isfinite(q["first look"]) & np.isfinite(q["second look"])
    west, south, size = -21.0, 8.0, 11.0                        # the window shown, arcsec
    i, j = (x > west) & (x < west + size), (x > south) & (x < south + size)
    w = np.where(ok, q["strong"], 0.0)

    def blur(image, width):
        with np.errstate(invalid="ignore", divide="ignore"):
            return gaussian_filter(np.where(ok, image, 0.0) * w, width) / gaussian_filter(w, width)

    def soft(image, width):                            # less what is smooth over 1.5 arcsec
        out = blur(image, width) - blur(image, 1.5 / R.FINE)
        return 100 * np.where(gaussian_filter(ok.astype(float), width) > 0.4, out, np.nan)

    fig, ax = plt.subplots(1, 4, figsize=(13.6, 4.2),
                           gridspec_kw={"width_ratios": (1, 1, 0.24, 1.25), "wspace": 0.05})
    ax[2].remove()
    for a, key, title in ((ax[0], "first look", "One part of the detector"),
                          (ax[1], "second look", "Another part, same sky")):
        P.show_map(a, soft(q[key], 0.16 / R.FINE)[np.ix_(j, i)][:, ::-1], "difference", -12, 12,
                   (west + size, west, south, south + size), ticks=(-10, -5, 0, 5, 10),
                   label="temperature against its surroundings (%)")
        a.set_title(title)
    P.scale_bar(ax[0], 2, '2"', color=P.INK, at=(0.04, 0.04))
    a = ax[3]
    s = q["scale"]
    a.plot(*zip(*Lit.ODELL_FINE), "D-", color=P.MUTED, label="published (O'Dell et al. 2013)")
    for key, colour, name in (("same pixels", P.ORANGE, "ours, same pixels twice"),
                              ("other pixels", P.BLUE, "ours, two parts of the detector")):
        y, e = 1e3 * q[key], 1e3 * q[key + " err"]
        a.fill_between(s, y - e, y + e, color=colour, alpha=0.2, lw=0)
        a.plot(s, y, "o-", color=colour, label=name)
    a.set_xscale("log")
    a.set_xticks(s, [f"{v:.2g}" for v in s])
    a.minorticks_off()
    a.set_xlim(0.07, 3.0)
    a.set_ylim(0, 6.4)
    a.set_xlabel("Size of the patches (arcsec)")
    a.set_ylabel("Unevenness $t^2$ (thousandths)")
    a.set_title("The finest structure is noise")
    a.legend(loc="upper right", fontsize=8.5)
    P.save(fig, C.FIGURE_DIR / "fig12_real_or_noise")


def fig13_warm_molecules_beside_hot_gas() -> None:
    """The Ring with JWST: a mid-infrared spectrum and the temperature ladder of H2."""
    import ring as R
    fig, ax = plt.subplots(1, 2, figsize=(12.2, 4.3), gridspec_kw={"width_ratios": (1.75, 1),
                                                                   "wspace": 0.17})
    a = ax[0]
    for band in C.MRS_BANDS:
        w, f, _, _ = R.spectrum(1, band)
        k = np.isfinite(f) & (f > 3)
        a.plot(w[k], f[k], color=P.INK_SECONDARY, lw=0.6)
    a.set_yscale("log")
    a.set_xscale("log")
    a.set_xlim(4.85, 27.5)
    a.set_ylim(7, 6e6)
    for name, (lam, *_) in R.H2_ROTATION.items():
        a.plot(lam, 2.6e5, "v", color=P.ORANGE, ms=5, mec="none")
        a.text(lam * (0.985 if name == "S(5)" else 1), 4e5, name, rotation=90, fontsize=7.5,
               ha="center", va="bottom")
    for name, lam in (("[Ar II]", 6.985), ("[Ar III]", 8.991), ("[S IV]", 10.511),
                      ("[Ne II]", 12.814), ("[Ne III]", 15.555), ("[S III]", 18.713),
                      ("[O IV]", 25.89)):
        a.plot(lam, 2.6e5, "v", color=P.BLUE, ms=5, mec="none")
        a.text(lam * (1.02 if name == "[Ar II]" else 1), 4e5, name, rotation=90, fontsize=7.5,
               ha="center", va="bottom")
    a.text(0.985, 0.045, "orange: H$_2$ molecules     blue: ionized gas", fontsize=8,
           transform=a.transAxes, ha="right", color=P.INK_SECONDARY)
    a.text(11.35, 21, "PAH band", fontsize=7.5, ha="center", va="top")
    a.set_xticks([5, 6, 7, 8, 10, 12, 15, 20, 25])
    a.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))
    a.xaxis.set_minor_formatter(plt.NullFormatter())
    a.set_xlabel("Wavelength (micron)")
    a.set_ylabel("Surface brightness (MJy/sr)")
    a.set_title("Molecules and ionized gas in one 2.4 arcsec circle")
    a = ax[1]
    for pos, colour, marker, shift in ((1, P.BLUE, "o", 0.0), (2, P.ORANGE, "s", 0.0)):
        h = R.h2_ladder(R.jwst_lines(pos))
        q = h["params"]
        e = np.linspace(700, 9100, 200)
        curve = np.logaddexp(q[0] - e / q[1], q[2] - e / q[3])
        a.plot(e / 1000, (curve + shift) / np.log(10), color=colour, lw=1.4)
        a.plot(h["energy"] / 1000, (h["ln_n_g"] + shift) / np.log(10), marker, color=colour, ms=5.5,
               mec=P.SURFACE, mew=0.8)
        a.text(*((3.3, 16.45) if pos == 1 else (1.05, 15.1)),
               f"position {pos}: {round(h['T_warm'], -1):,.0f} K gas\nplus "
               f"{100 * h['hot share']:.0f}% at {round(h['T_hot'], -2):,.0f} K", fontsize=8,
               va="center")
    a.set_xlim(0.5, 9.2)
    a.set_xlabel("Energy of the rotating molecule (1,000 K)")
    a.set_ylabel("log (molecules per state and cm$^2$)")
    a.set_title("The slope of the ladder is a temperature")
    P.save(fig, C.FIGURE_DIR / "fig13_warm_molecules_beside_hot_gas")


def _screen(image, low: float, high: float) -> np.ndarray:
    lo, hi = np.nanpercentile(image, [low, high])
    return np.clip(np.nan_to_num((image - lo) / (hi - lo)), 0, 1) ** 0.75


def fig14_layers_and_knots() -> None:
    """The Ring with JWST: shells of ever cooler gas, and what a count of knots is worth."""
    import ring as R
    from matplotlib.patches import Wedge
    layers, knots = R.layers(), R.knot_test()
    fig, ax = plt.subplots(1, 3, figsize=(13.2, 4.3), gridspec_kw={"width_ratios": (1.0, 1.12, 1.12),
                                                                   "wspace": 0.24})
    a = ax[0]
    m = layers["maps"]
    rgb = np.stack([np.maximum(_screen(m["F212N"], 5, 99.7), 0.75 * _screen(m["F1130W"], 5, 99.7)),
                    0.85 * _screen(m["F1500W"], 5, 99.8) + 0.12 * _screen(m["F1130W"], 5, 99.7),
                    _screen(m["F1000W"], 5, 99.8)], -1)
    h = R.HALF_FIELD
    a.imshow(np.clip(rgb, 0, 1), extent=[-h, h, -h, h])
    a.set_xlim(46, -46)
    a.set_ylim(-42, 42)
    a.axis("off")
    pa, half = R.WEDGE
    a.add_patch(Wedge((0, 0), 41, 90 - pa - half, 90 - pa + half, fill=False, ec="white", lw=0.9,
                      ls=(0, (4, 3))))
    a.set_title("Hot inside, molecules outside")
    a.text(0.02, 0.025, "blue S$^{3+}$, green Ne$^{++}$, red H$_2$ and dust", color="white",
           fontsize=7.5, transform=a.transAxes)
    P.scale_bar(a, 10, '10"', at=(0.86, 0.045))
    a = ax[1]
    for (key, name), colour in zip(R.LAYERS.items(), (P.BLUE, P.AQUA, P.ORANGE, P.VIOLET)):
        a.plot(layers["r"], layers[key], color=colour)
        x, y, side = {"F1000W": (12.0, 0.86, "right"), "F1500W": (15.6, 0.44, "right"),
                      "F212N": (21.0, 0.10, "right"), "F1130W": (31.4, 0.72, "left")}[key]
        a.text(x, y, name.split(" (")[0], fontsize=9, ha=side, va="center", path_effects=P.halo())
    a.set_xlim(3, 44)
    a.set_ylim(0, 1.06)
    a.set_xlabel("Distance from the star along the dashed wedge (arcsec)")
    a.set_ylabel("Brightness (peak = 1)")
    a.set_title("One layer after the other")
    a = ax[2]
    th = knots["threshold"]
    for key, name, colour, at in (("peaks", "bright peaks", P.ORANGE, (10.2, 1900)),
                                  ("scrambled", "same texture, scrambled", P.MUTED, (3.5, 17600)),
                                  ("dips", "dark dips", P.BLUE, (4.6, 330))):
        a.plot(th, np.where(knots[key] > 0, knots[key], np.nan), "o-", color=colour, ms=4)
        a.text(*at, name, fontsize=8.5)
    a.set_yscale("log")
    a.set_ylim(40, 30000)
    a.set_xlim(2.5, 15.5)
    a.set_xlabel("Smallest height counted (times the noise)")
    a.set_ylabel("Number of peaks in the H$_2$ image")
    a.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    a.set_title("A count of peaks is not a count of knots")
    P.save(fig, C.FIGURE_DIR / "fig14_layers_and_knots")


def compared() -> dict:
    """Our line strengths over the published ones in the same slit: {data set: [(line, wavelength,
    ours over published, published error in per cent)]}. Orion: light as observed, with the dust
    left in, so that the dust law does not matter. NGC 7009: without dust, as published."""
    import literature as Lit
    import ngc7009 as N
    import orion as O
    import ppak as K
    fibres, saturn = K.esteban_slit()["strength"], N.fang_liu_slit()
    muse = O.slit(Lit.ESTEBAN_OFFSET, Lit.ESTEBAN_SIZE)["lines"]
    waves = {k: w for window in O.WINDOWS.values() for k, w in window[4].items()}
    lines = {k: v for k, v in Lit.ESTEBAN.items() if k != "Hb"}
    return {
        "Orion, fibres": [(k, fibres[k][0], fibres[k][1] / v[0], v[2]) for k, v in lines.items()
                          if k in fibres and fibres[k][1] > 0],
        "Orion, MUSE": [(k, waves[k], 100 * muse[k] / muse["Hb"] / v[0], v[2])
                        for k, v in lines.items() if k in waves],
        "NGC 7009, MUSE": [(k, saturn[k][0], saturn[k][1] / v, 0.0) for k, v in Lit.FANG_LIU.items()
                           if k in saturn and k != "Hb" and saturn[k][1] > 0]}


#: Names in figure 3: {line: (name, points right and up of the dot, alignment)}.
FIG3_LABELS = {
    "Orion, fibres": {"[O II] 3727": ("[O II] 3727", 7, -8, "left"),
                      "[S II] 4076": ("[S II] 4069, 4076", 7, -3, "left"),
                      "Hd": ("H$\\delta$, H$\\gamma$", -7, -3, "right"),
                      "Si III 5740": ("Si III 5740", -7, -3, "right"),
                      "He I 6678": ("He I 6678", 7, -3, "left")},
    "Orion, MUSE": {"[N II] 5755": ("[N II] 5755", -7, -3, "right"),
                    "[O I] 6300": ("[O I] 6300", -7, -3, "right"),
                    "[N II] 6584": ("[N II] 6548, 6584", 8, 1, "left"), "P10": ("P10", -7, -3, "right"),
                    "P9": ("[S III] 9069, P9", 7, 9, "right")},
    "NGC 7009, MUSE": {"O II 4609": ("O II 4609", -7, -3, "right"),
                       "[Ar III] 5192": ("[Ar III] 5192", 7, -14, "right"),
                       "N II 5686": ("N II 5676, 5686", 7, -5, "left"),
                       "[N II] 6584": ("[N II] 6584", -7, -3, "right"),
                       "[S II] 6731": ("[S II] 6716, 6731", 0, 8, "center"),
                       "[O II] 7319": ("[O II] 7319", 7, -3, "left"),
                       "He II 6683": ("He II 6683", 7, -3, "left"), "P12": ("P12", -7, -3, "right"),
                       "P9": ("P9", -7, -3, "right")}}


def fig3_checked_line_by_line() -> None:
    """Our line strengths over those from echelle and long-slit spectra of the same spots."""
    q = compared()
    fig, ax = plt.subplots(1, 2, figsize=(11.6, 4.0), sharey=True, sharex=True,
                           gridspec_kw={"wspace": 0.05})
    for a, sets, title in (
            (ax[0], (("Orion, fibres", P.MUTED, "o", "fibres of 2004"),
                     ("Orion, MUSE", P.BLUE, "s", "MUSE")), "Orion, slit of Esteban et al. (2004)"),
            (ax[1], (("NGC 7009, MUSE", P.ORANGE, "s", "MUSE"),),
             "NGC 7009, slit of Fang & Liu (2011)")):
        a.axhspan(1 / 1.1, 1.1, color=P.WASH, lw=0)
        a.axhline(1, color=P.AXIS, lw=1)
        for key, colour, mark, name in sets:
            a.plot([v[1] for v in q[key]], [v[2] for v in q[key]], mark, color=colour, ms=5.5,
                   mec=P.SURFACE, mew=0.6, label=name)
            for line, x, y, _ in q[key]:
                if line in FIG3_LABELS[key]:
                    name, dx, dy, side = FIG3_LABELS[key][line]
                    a.annotate(name, (x, y), (dx, dy), textcoords="offset points", fontsize=7.5,
                               color=P.INK_SECONDARY, ha=side, path_effects=P.halo())
        a.set_yscale("log")
        a.set_ylim(0.45, 2.2)
        a.set_yticks([0.5, 0.7, 1.0, 1.4, 2.0], ["0.5", "0.7", "1", "1.4", "2"])
        a.minorticks_off()
        a.set_xlabel("Wavelength (Å)")
        a.set_title(title)
        a.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax[0].set_ylabel("Line over H$\\beta$: ours / published")
    ax[0].legend(loc="upper right", fontsize=8.5, ncols=2)
    ax[1].text(0.985, 0.03, "grey band: within 10%", transform=ax[1].transAxes, fontsize=8,
               ha="right", color=P.INK_SECONDARY)
    P.save(fig, C.FIGURE_DIR / "fig3_checked_line_by_line")


def fig4_across_the_bar() -> None:
    """Orion's ionization front seen edge-on: lines, density and temperature along one cut."""
    import orion as O
    import ppak as K
    b, old = O.bar(), K.bar()
    x = b["across"]
    fig, ax = plt.subplots(3, 1, figsize=(7.6, 7.6), sharex=True,
                           gridspec_kw={"height_ratios": (1.25, 0.8, 1.1), "hspace": 0.13})
    a = ax[0]
    for ion, name, colour in (("O++", "O$^{++}$ (5007 Å)", P.THERMOMETER["T[O III]"]),
                              ("N+", "N$^+$ (6584 Å)", P.THERMOMETER["T[N II]"]),
                              ("S+", "S$^+$ (6716, 6731 Å)", P.VIOLET)):
        a.plot(x, b["light of " + ion], color=colour, label=name, lw=2)
    a.set_ylim(0, 1.08)
    a.set_ylabel("Brightness (peak = 1)")
    a.legend(loc="upper right", fontsize=8.5)
    a.set_title("Layer by layer through the Bright Bar")
    a.annotate("towards the star", (0.02, 0.06), (0.09, 0.06), xycoords="axes fraction", fontsize=8,
               va="center", color=P.INK_SECONDARY, arrowprops={
                   "arrowstyle": "-|>", "lw": 1.0, "color": P.INK_SECONDARY, "mutation_scale": 9})
    a = ax[1]
    a.plot(x, b["n[S II]"], color=P.INK, lw=2)
    a.set_ylabel("Electrons per cm$^3$")
    a.set_ylim(0, 6200)
    a.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    a = ax[2]
    ok = old["fibres"] > 4
    for source, key, name, use, where in ((b, "T[N II]", "from N$^+$", np.isfinite(x), 9420),
                                          (b, "T[S III]", "from S$^{++}$", np.isfinite(x), 8450),
                                          (old, "T[O III]", "from O$^{++}$ (fibres)", ok, 7800)):
        t, e = (np.where(use, source[k], np.nan) for k in (key, key + "_err"))
        colour, at = P.THERMOMETER[key], source["across"]
        a.fill_between(at, t * (1 - e), t * (1 + e), color=colour, alpha=0.25, lw=0)
        a.plot(at, t, color=colour, lw=2)
        a.text(-41, where, name, fontsize=8.5, ha="center", va="center", path_effects=P.halo())
    a.set_ylim(7700, 9700)
    a.set_ylabel("Temperature (K)")
    a.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    a.set_xlabel("Distance across the Bar (arcsec; 10 arcsec = 0.065 light-years)")
    for a in ax:
        a.axvline(0, color=P.MUTED, lw=1, ls=(0, (3, 3)))
        a.set_xlim(-66, 42)
    P.save(fig, C.FIGURE_DIR / "fig4_across_the_bar")


def fig5_hot_spots_that_are_dense() -> None:
    """Orion: the hot spots of the N+ map sit on evaporating discs, whose gas is dense, not hot."""
    import literature as Lit
    import orion as O
    import proplyd as Q
    m, sharp, p, found = O.gas(), Q.maps(), Q.light(), Q.own_light()
    fig = plt.figure(figsize=(11.4, 10.6))
    grid = fig.add_gridspec(2, 2, width_ratios=(1, 1), height_ratios=(1.12, 0.88), wspace=0.2,
                            hspace=0.2)
    ax = [fig.add_subplot(g) for g in grid]
    a = ax[0]
    P.show_map(a, np.where(O.stars(), np.nan, m["T[N II]"]), "temperature", 7500, 14000,
               orion_extent(m), label="kelvin, if the gas were no denser than around it",
               ticks=(8000, 10000, 12000, 14000))
    a.set_xlim(34, -40)
    a.set_ylim(-42, 32)
    a.set_title("Hot spots sit on evaporating discs")
    for name, (e, n) in Lit.IONIZED_DISCS.items():
        if name == Q.NEIGHBOUR or not (-39 < e < 33 and -41 < n < 31):
            continue
        this = name.startswith(C.PROPLYD)
        a.plot(e, n, "o", mfc="none", mec=P.INK, ms=13 if this else 9, mew=1.6 if this else 0.8)
    a.text(20.4, -24.0, C.PROPLYD, fontsize=9, weight="bold", ha="center", path_effects=P.halo())
    P.scale_bar(a, 10, '10"', color=P.INK, at=(0.8, 0.05))
    a = ax[1]
    light = sharp["[N II] 6584"]
    lo, hi = np.nanpercentile(light, 2), np.nanpercentile(light, 99.9)
    show = np.arcsinh(12 * np.clip((light - lo) / (hi - lo), 0, 1)) / np.arcsinh(12)
    e, n = sharp["east"], sharp["north"]
    im = a.imshow(show, cmap=P.ramp("ink").reversed(), vmin=-0.05, vmax=1.0,
                  extent=(e[0, 0], e[0, -1], n[0, 0], n[-1, 0]))
    a.set_xticks([])
    a.set_yticks([])
    a.grid(False)
    for side in a.spines.values():
        side.set_visible(False)
    a.set_title(f"Disc {C.PROPLYD}, nine times sharper")
    a.add_patch(plt.Circle((p["east"], p["north"]), 0.4, fill=False, ec="white", lw=1.4))
    a.text(p["east"] - 0.5, p["north"] + 0.35, "sharpness of the map\non the left", color="white",
           fontsize=8.5, ha="left", va="bottom", path_effects=P.halo(2, "#00000088"))
    a.set_xlim(p["east"] + 3.75, p["east"] - 3.75)
    a.set_ylim(p["north"] - 4.0, p["north"] + 3.5)
    empty = fig.colorbar(im, ax=a, orientation="horizontal", fraction=0.045, pad=0.025,
                         shrink=0.92, extend="both")
    empty.ax.set_visible(False)
    a = ax[2]
    dens = np.logspace(2.5, 6.9, 200)
    d = A.diagnostic("T[N II]")
    for t, colour in ((9000.0, P.BLUE), (12000.0, P.ORANGE)):
        a.plot(dens, (1 + G.NII_PAIR) * d.ratio(t, dens), color=colour,
               label=f"gas of {t:,.0f} K")
    r = np.hypot(m["east"] - p["east"], m["north"] - p["north"])
    ring = (r > 4) & (r < 8) & ~O.stars()
    here = [float(np.nanmedian(m[k][ring])) for k in ("T[N II]", "n[S II]")]
    quiet = (1 + G.NII_PAIR) * float(d.ratio(*here))
    a.plot([here[1]], [quiet], "o", color=P.INK, ms=7)
    a.annotate("the nebula\nbeside it", (here[1], quiet), (1.1e3, 0.05), fontsize=8.5,
               ha="center", arrowprops={"arrowstyle": "-", "color": P.MUTED, "lw": 0.8})
    this = found["177-341W"]
    a.plot([this["density"]], [this["ratio"]], "D", color=P.INK, ms=7)
    a.annotate(f"disc {C.PROPLYD}", (this["density"], this["ratio"]), (2.2e4, 0.32), fontsize=8.5,
               ha="center", arrowprops={"arrowstyle": "-", "color": P.MUTED, "lw": 0.8})
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_ylim(0.008, 1.2)
    a.set_yticks([0.01, 0.03, 0.1, 0.3, 1.0], ["1%", "3%", "10%", "30%", "100%"])
    a.minorticks_off()
    a.set_xlabel("Electrons per cm$^3$")
    a.set_ylabel("[N II] 5755 / 6584")
    a.set_title("Dense gas mimics hot gas")
    a.legend(loc="lower right", fontsize=8.5)
    a = ax[3]
    good = {k: v for k, v in found.items() if v["measured"]}
    x, y = (np.array([v[k] for v in good.values()]) for k in ("distance", "density"))
    bars = np.array([[v["density"] - v["low"], v["high"] - v["density"]] for v in good.values()]).T
    a.errorbar(x, y, yerr=bars, fmt="o", color=P.ORANGE, ms=5.5, mec=P.SURFACE, mew=0.6, lw=1,
               label="our discs, at 9,000 K", zorder=3)
    less = [v for v in found.values() if not v["measured"]]
    a.plot([v["distance"] for v in less], [v["density"] for v in less], "^", color=P.ORANGE, ms=5.5,
           mfc="none", label="only a lower limit", zorder=2)
    a.plot([found[k]["distance"] for k in Lit.DISC_DENSITY], list(Lit.DISC_DENSITY.values()), "D",
           mfc="none", mec=P.INK, ms=9, mew=1.2, label="published", zorder=4)
    trend = Q.density_trend()
    far = np.array([5.5, 130.0])
    a.plot(far, trend["density at 30 arcsec"] * (far / 30) ** (-4 / 3), color=P.MUTED, lw=1.4,
           ls=(0, (4, 3)), label="same loss of gas for all", zorder=1)
    a.set_xscale("log")
    a.set_yscale("log")
    a.set_xticks([6, 10, 20, 50, 100], ["6", "10", "20", "50", "100"])
    a.minorticks_off()
    a.set_ylim(1e4, 6e6)
    a.set_xlabel("Arcseconds from the brightest star")
    a.set_ylabel("Electrons per cm$^3$")
    a.set_title("Closer to the star, denser")
    handles, names = a.get_legend_handles_labels()
    order = sorted(range(len(names)), key=lambda k: ("our" not in names[k], "limit" not in names[k],
                                                     "published" not in names[k]))
    a.legend([handles[k] for k in order], [names[k] for k in order], loc="lower left", fontsize=8.5)
    P.save(fig, C.FIGURE_DIR / "fig5_hot_spots_that_are_dense")


#: Curves that divide the galaxy diagram, log [O III]/H beta = 0.61 / (log [N II]/H alpha - a) + b: the
#: most that young stars can do (Kewley et al. 2001), and the edge of the galaxies known to be lit by
#: young stars (Kauffmann et al. 2003).
CURVES = {"Kewley": (0.47, 1.19), "Kauffmann": (0.05, 1.30)}


def galaxy_diagram() -> dict:
    """log [N II]/H alpha and log [O III]/H beta for a sample of pixels of each nebula."""
    import ngc7009 as N
    import orion as O
    import ring as R
    o, c, h = O.gas(), N.combined(), R.hubble()
    parts = {
        "Orion": (o["[N II]/Ha"], o["[O III]/Hb"], ~O.stars(), 37),
        "NGC 7009": (c["[N II] 6584"] / c["Ha"], c["[O III] 5007"] / c["Hb"],
                     (c["Hb"] > 3e4) & (np.hypot(c["east"], c["north"]) > 2), 3),
        "Ring": (h["F658N"] / h["F656N"], h["F502N"] / h["F487N"],
                 h["F487N"] > 0.06 * np.nanpercentile(h["F487N"], 99), 5)}
    out = {}
    for name, (x, y, use, every) in parts.items():
        with np.errstate(invalid="ignore", divide="ignore"):
            x, y = np.log10(x[use])[::every], np.log10(y[use])[::every]
        ok = np.isfinite(x + y)
        out[name] = (x[ok], y[ok])
    return out


def above(x, y, curve: str) -> float:
    """Share of the points above one of ``CURVES``."""
    a, b = CURVES[curve]
    return float(np.mean((x >= a) | (y > 0.61 / np.minimum(x - a, -1e-9) + b)))


def fig15_uneven_or_only_noisy() -> None:
    """Hubble's temperatures of 2003 along slits in Orion against MUSE, and what of t2 is real."""
    import hubble_slits as H
    same, plotted = H.against_muse(), H.unevenness()
    fig = plt.figure(figsize=(12.6, 5.4))
    grid = fig.add_gridspec(2, 2, width_ratios=(1.55, 1), hspace=0.5, wspace=0.2)
    for row, slit, title in ((0, 2, "Slit 2, near the Trapezium: a cool stretch, seen by both"),
                             (1, 5, "Slit 5, across the Bright Bar: only Hubble's points jump")):
        a, q = fig.add_subplot(grid[row, 0]), same[slit]
        gap = np.flatnonzero(np.diff(q["x"]) > 1.2) + 1
        x, theirs, ours = (np.insert(q[k], gap, np.nan) for k in ("x", "T, Hubble", "T, MUSE"))
        a.plot(x, theirs, "o-", color=P.MUTED, ms=3.6, lw=0.8, mfc=P.SURFACE)
        a.plot(x, ours, color=P.ORANGE, lw=2.2)
        a.set_ylim(6700, 13300)
        a.set_yticks([8000, 10000, 12000], ["8,000", "10,000", "12,000"])
        a.set_xlim(q["x"].min() - 1, q["x"].max() + 1)
        a.set_ylabel("N$^+$ temperature (K)")
        a.set_title(title)
        if row == 0:
            a.text(0.02, 0.9, "Hubble, every 0.5\"", color=P.INK_SECONDARY, fontsize=8.5,
                   transform=a.transAxes)
            a.text(0.02, 0.79, "MUSE, same places", color=P.ORANGE, fontsize=8.5, weight="bold",
                   transform=a.transAxes)
        else:
            a.set_xlabel("Along the slit, towards the north-west (arcsec)")
    a = fig.add_subplot(grid[:, 1])
    rows = [(ion, slit) for ion in ("N+", "O++") for slit in same]
    y = np.array([i + (0.9 if ion == "O++" else 0) for i, (ion, _) in enumerate(rows)])
    a.axvline(0, color=P.AXIS, lw=1)
    a.plot([1e3 * plotted[s, ion]["published"][1] for ion, s in rows], y, "D", color=P.MUTED, ms=6.5,
           label="published")
    v, e = 1e3 * np.array([plotted[s, ion]["shared by neighbours"] for ion, s in rows]).T
    a.errorbar(v, y - 0.13, xerr=e, fmt="o", color=P.BLUE, ms=6, lw=1.4,
               label="shared by neighbouring points")
    v, e = 1e3 * np.array([same[s]["shared by both"] for s in same]).T
    a.errorbar(v, y[:4] + 0.17, xerr=e, fmt="s", color=P.ORANGE, ms=5.5, lw=1.4,
               label="shared with MUSE")
    a.set_yticks(y, [f"slit {s}" for _, s in rows])
    for at, name in ((y[0] - 0.62, "N$^+$"), (y[4] - 0.62, "O$^{++}$")):
        a.text(18.6, at, name, fontsize=10, weight="bold", ha="right", va="center")
    a.set_ylim(y[-1] + 2.15, -1.05)
    a.set_xlim(-4, 19)
    a.grid(axis="y", visible=False)
    a.set_xlabel("Unevenness $t^2$ of the temperature (thousandths)")
    a.set_title("Little of the published unevenness is real")
    a.legend(loc="lower right", fontsize=8.5)
    P.save(fig, C.FIGURE_DIR / "fig15_uneven_or_only_noisy")


def fig16_three_nebulae_in_the_galaxy_diagram() -> None:
    """Pixels of all three nebulae in the diagram that sorts galaxies by what lights their gas."""
    fig, ax = plt.subplots(figsize=(6.6, 5.2))
    for (x, y), colour in zip(galaxy_diagram().values(), (P.BLUE, P.ORANGE, P.AQUA)):
        ax.plot(x, y, ".", color=colour, ms=2.2, alpha=0.35, mew=0, rasterized=True)
    for (a, b), style, width, span in zip(CURVES.values(), ("-", (0, (4, 3))), (1.4, 1.2),
                                          ((-3, 0.3), (-1.28, -0.05))):
        n2 = np.linspace(*span, 200)
        ax.plot(n2, 0.61 / (n2 - a) + b, color=P.INK, lw=width, ls=style)
    ax.text(-2.45, 0.22, "galaxies lit by\nyoung stars", fontsize=8.5, color=P.INK_SECONDARY)
    ax.text(0.16, 0.3, "galaxies lit by a\nfeeding black hole", fontsize=8.5, color=P.INK_SECONDARY,
            path_effects=P.halo())
    for text, at in (("Orion", (-0.98, 0.17)), ("NGC 7009", (-2.35, 1.17)), ("the Ring", (0.12, 0.72))):
        ax.text(*at, text, fontsize=9.5, weight="bold", path_effects=P.halo())
    ax.set_xlim(-2.6, 0.9)
    ax.set_ylim(-0.6, 1.35)
    ax.set_xlabel("log [N II] 6584 / H$\\alpha$")
    ax.set_ylabel("log [O III] 5007 / H$\\beta$")
    ax.set_title("Three nebulae in the galaxy diagram")
    P.save(fig, C.FIGURE_DIR / "fig16_three_nebulae_in_the_galaxy_diagram")


def fig7_five_thermometers() -> None:
    """NGC 7009: what each thermometer reads, ring by ring."""
    import literature as Lit
    import ngc7009 as N
    a, b, p = N.physics(), N.physics(mode="nom"), N.paschen()
    edges = np.array([2.0, 3.5, 5, 6.5, 8, 9.5, 11, 13, 15, 18, 22, 27])
    mid = 0.5 * (edges[1:] + edges[:-1])
    fig, ax = plt.subplots(figsize=(8.2, 4.6))
    for key, name, at in (("T[N II]", "nitrogen [N II]", (28.0, 9930)),
                          ("T[S III]", "sulphur [S III]", (28.0, 9060)),
                          ("T(He I)", "helium (He I)", (28.0, 4750))):
        colour = P.THERMOMETER[key]
        q = [_profile(m, key, edges)[0] for m in (a, b)]
        ax.fill_between(mid, np.minimum(*q), np.maximum(*q), color=colour, alpha=0.25, lw=0)
        ax.plot(mid, np.mean(q, 0), "o-", color=colour)
        ax.text(*at, name, fontsize=8.5, va="center")
    keep = edges[:-1] < 11
    lo, hi = _profile(p, "T", edges)[0][keep], _profile(p, "T tilted", edges)[0][keep]
    colour = P.THERMOMETER["T(Paschen jump)"]
    ax.fill_between(mid[keep], lo, hi, color=colour, alpha=0.3, lw=0)
    ax.plot(mid[keep], 0.5 * (lo + hi), "o-", color=colour)
    ax.text(11.2, 7800, "hydrogen (Paschen jump)", fontsize=8.5, va="center")
    t, e = Lit.TSAMIS["T[O III]"]
    ax.fill_between([1.5, 6.0], t - e, t + e, color=P.AQUA, alpha=0.28, lw=0)
    ax.plot([1.5, 6.0], [t, t], color=P.AQUA, lw=2)
    ax.text(1.5, 10900, "oxygen [O III], from Tsamis et al. (2008)", fontsize=8.5, va="center")
    ax.set_xlim(1, 36)
    ax.set_ylim(3500, 11500)
    ax.set_xticks([5, 10, 15, 20, 25])
    ax.set_xlabel("Distance from the central star (arcsec)")
    ax.set_ylabel("Temperature (K)")
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax.set_title("Five thermometers in the same gas")
    P.save(fig, C.FIGURE_DIR / "fig7_five_thermometers")


def rivals() -> dict:
    """The readings of NGC 7009, and how close the two explanations come."""
    import literature as Lit
    import mixture as X
    import ngc7009 as N
    r = N.readings()
    target = {k: float(np.mean(r[k])) for k in ("T[S III]", "T(He I)", "T(Paschen jump)", "ADF")}
    dens = float(np.mean(r["n[Cl III]"]))
    return {"target": target, "dens": dens, "T[O III]": Lit.TSAMIS["T[O III]"],
            "fluctuations": X.best_fluctuations(target, dens),
            "two gases": {he: {tc: X.best_two_gases(target, dens, tc, he)
                               for tc in (1000.0, 2000.0, 4000.0)} for he in (1.0, 3.0, 10.0, 30.0)}}


def fig9_two_explanations() -> None:
    """Uneven temperature against a second, cold gas: which one meets all the readings?"""
    import mixture as X
    q = rivals()
    flat, two = q["fluctuations"], q["two gases"][10.0][1000.0]
    fig, ax = plt.subplots(1, 2, figsize=(10.6, 3.5), gridspec_kw={"width_ratios": (2.1, 1),
                                                                   "wspace": 0.12})
    rows = (("T[O III]", "oxygen [O III]*"), ("T[S III]", "sulphur [S III]"),
            ("T(Paschen jump)", "hydrogen (Paschen jump)"), ("T(He I)", "helium (He I)"))
    a = ax[0]
    for i, (key, name) in enumerate(rows):
        y = len(rows) - 1 - i
        if key == "T[O III]":
            value, err = q["T[O III]"]
        else:
            value = q["target"][key]
            err = value * X.READING_ERROR[key]
        a.plot([value - err, value + err], [y, y], color=P.WASH, lw=17, solid_capstyle="butt",
               zorder=1)
        a.plot([value], [y], "|", color=P.INK, ms=17, mew=2, zorder=2)
        a.plot([flat[key]], [y + 0.12], "s", color=P.ORANGE, ms=7, zorder=3)
        a.plot([two[key]], [y - 0.12], "o", color=P.BLUE, ms=7.5, zorder=3)
    a.set_yticks(range(len(rows)), [name for _, name in rows[::-1]], fontsize=9)
    a.set_ylim(-0.6, 3.6)
    a.set_xlim(5000, 11200)
    a.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    a.set_xlabel("Temperature (K)")
    a.set_title("What the thermometers read")
    a.grid(axis="y", visible=False)
    b = ax[1]
    value = q["target"]["ADF"]
    err = value * X.READING_ERROR["ADF"]
    b.plot([value - err, value + err], [1, 1], color=P.WASH, lw=17, solid_capstyle="butt")
    b.plot([value], [1], "|", color=P.INK, ms=17, mew=2, label="measured, with its uncertainty")
    b.plot([flat["ADF"]], [1.12], "s", color=P.ORANGE, ms=7, label="uneven temperature")
    b.plot([two["ADF"]], [0.88], "o", color=P.BLUE, ms=7.5, label="a little cold, enriched gas")
    b.set_ylim(-1.1, 1.9)
    b.set_xlim(1, 5.5)
    b.set_yticks([])
    b.set_xlabel("Oxygen: recombination count / collision count")
    b.set_title("Oxygen counted twice")
    b.legend(loc="lower left", fontsize=8.5, bbox_to_anchor=(0.0, 0.02))
    b.grid(axis="y", visible=False)
    P.save(fig, C.FIGURE_DIR / "fig9_two_explanations")


def fig10_seen_twice() -> None:
    """NGC 7009's sulphur temperature from 2014 and from 2016: what both saw is real."""
    import ngc7009 as N
    a, b, s = N.physics(), N.physics(mode="nom"), N.structure(2)
    fig, ax = plt.subplots(1, 3, figsize=(13.2, 3.9), gridspec_kw={"width_ratios": (1, 1, 0.72),
                                                                   "wspace": 0.08})
    for x, m, year in ((ax[0], a, "2016"), (ax[1], b, "2014")):
        q = np.where(m["Hb"] > 4e4, m["T[S III]"], np.nan)
        P.show_map(x, q, "temperature", 8400, 9800, _saturn_extent(m), label="K",
                   ticks=[8400, 8800, 9200, 9600])
        x.set_title(f"[S III] temperature, {year}")
        _saturn_axes(x)
        x.plot(0, 0, "+", color=P.INK, ms=6, mew=1)
    P.scale_bar(ax[0], 10, '10"', color=P.INK, at=(0.04, 0.05))
    c = ax[2]
    real = 100 * np.sqrt(s["T[S III]"]["t2"])
    flat = 100 * np.sqrt(rivals()["fluctuations"]["t2"])
    bars = (("seen in both maps: real", real, P.BLUE),
            ("asked for by the uneven-temperature idea", flat, P.ORANGE))
    for i, (name, value, colour) in enumerate(bars):
        y = len(bars) - 1 - i
        c.barh(y, value, color=colour, height=0.34)
        c.text(0, y + 0.24, name, va="bottom", fontsize=8.5)
        c.text(value + 0.6, y, f"{value:.1f}%" if value < 10 else f"{value:.0f}%", va="center",
               fontsize=9)
    c.set_yticks([])
    c.set_ylim(-0.4, 1.75)
    c.set_xlim(0, 36)
    c.set_xlabel("Spread of temperature (rms, %)")
    c.set_title("Real, but small")
    c.grid(axis="y", visible=False)
    c.set_box_aspect(0.6)
    P.save(fig, C.FIGURE_DIR / "fig10_seen_twice")


def _orion_axes(ax) -> None:
    ax.set_xlim(184.9, -168.3)
    ax.set_ylim(-168.1, 127.1)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    for side in ax.spines.values():
        side.set_visible(False)


def orion_extent(m: dict) -> tuple:
    """Edges of the MUSE maps for drawing: east, west, south, north (arcsec from theta1 Ori C)."""
    e, n, h = m["east"], m["north"], 0.2
    return e[0, 0] + h, e[0, -1] - h, n[0, 0] - h, n[-1, 0] + h


def fig2_orion_the_keeper() -> None:
    """Orion as an eye would see it, and as maps of temperature, density, dust and ionization."""
    import orion as O
    import ppak as K
    m, fibres, bad = O.gas(), K.maps(), O.stars()
    extent = orion_extent(m)
    rgb = P.srgb(O.colour(), *O.EXPOSURE)
    fig, ax = plt.subplots(2, 3, figsize=(13.2, 8.6), gridspec_kw={"wspace": 0.04, "hspace": 0.12})
    ax = ax.ravel()
    im = ax[0].imshow(rgb, extent=extent)
    ax[0].set_title("The colour an eye would see")
    empty = fig.colorbar(im, ax=ax[0], orientation="horizontal", fraction=0.045, pad=0.025,
                         shrink=0.92, extend="both")          # keeps the panel as large as the maps
    empty.ax.set_visible(False)
    clean = lambda key: np.where(bad, np.nan, m[key])                           # noqa: E731
    for a, (q, box, kind, lo, hi, log, ticks, title, label) in zip(ax[1:], (
            (clean("T[N II]"), extent, "temperature", 7500, 12000, False,
             (8000, 9000, 10000, 11000, 12000), "Temperature, outer gas (N$^+$)", "kelvin"),
            (fibres["T[O III]"], fibres["extent"], "temperature", 7500, 12000, False,
             (8000, 9000, 10000, 11000, 12000), "Temperature, inner gas (O$^{++}$)", "kelvin"),
            (clean("n[S II]"), extent, "density", 300, 12000, True, (300, 1000, 3000, 10000),
             "Electron density", "electrons per cm$^3$"),
            (clean("c"), extent, "dust", 0.0, 1.5, False, (0, 0.5, 1.0, 1.5), "Dust in front",
             "c(H$\\beta$): 1 dims blue-green light tenfold"),
            (clean("[O III]/Hb"), extent, "ionization", 0.5, 4.5, False, (1, 2, 3, 4), "Ionization",
             "[O III] 5007 / H$\\beta$"))):
        P.show_map(a, q, kind, lo, hi, box, label=label, log=log, ticks=ticks)
        a.set_title(title)
    for a in ax:
        _orion_axes(a)
    ax[2].set_facecolor(P.MISSING)
    ink = {"color": "white", "fontsize": 8, "ha": "center"}
    for text, at in (("Trapezium", (0, 24)), ("Dark Bay", (105, 45)), ("Bright Bar", (45, -128))):
        ax[0].text(*at, text, path_effects=P.halo(2.0, "#00000088"), **ink)
    ax[0].plot([162, 102], [-155, -155], color="white", lw=1.6, solid_capstyle="butt")
    ax[0].text(132, -150, "0.4 light-years", fontsize=7.5, va="bottom", ha="center", color="white",
               path_effects=P.halo(2.0, "#00000088"))
    P.save(fig, C.FIGURE_DIR / "fig2_orion_the_keeper")


FIGURES = {k.split("_")[0]: v for k, v in list(globals().items())
           if k.startswith("fig") and callable(v)}


def main(argv=None) -> None:
    P.use_style()
    for key in (argv or FIGURES):
        FIGURES[key]()
        print(f"  {FIGURES[key].__name__}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
