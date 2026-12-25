"""Every figure of I13, from the cached results (run.py writes data/results.json).

    python figures.py            # all figures
    python figures.py 3 8        # only figures 3 and 8
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

import config as cfg  # noqa: E402
import literature as lit  # noqa: E402
import plotstyle as ps  # noqa: E402

FIG = cfg.FIGURE_DIR
K = cfg.KMS_PER_MASYR_KPC
ROBUST = cfg.H24_ROBUST


def _out(name: str) -> Path:
    FIG.mkdir(parents=True, exist_ok=True)
    return FIG / name


def _results() -> dict:
    return json.loads(cfg.RESULTS_PATH.read_text())


def _cat():
    import catalog
    return catalog.load()


def _sci(x: float, digits: int = 1) -> str:
    """2.3e-08 -> '2.3 x 10^-8' in mathtext (a readable power of ten in labels)."""
    m, e = f"{x:.{digits}e}".split("e")
    m = m.rstrip("0").rstrip(".") if "." in m else m
    return f"{m} $\\times$ 10$^{{{int(e)}}}$"


def _sig(x: float, n: int = 2) -> str:
    """18,899 -> '19,000': a mass rounded to n significant figures, for captions."""
    return f"{round(x, n - 1 - int(math.floor(math.log10(abs(x))))):,.0f}"


def _fast_marker(ax, x, y, robust, size=5.5, zorder=5, **kw):
    ax.plot(x, y, "o", ms=size, mfc=ps.C_FAST if robust else ps.SURFACE, mec=ps.C_FAST, mew=1.2,
            zorder=zorder, **kw)


def _star_xy(cat, name):
    i = lit.H24_TABLE[name]["id"]
    return float(cat["xi"][i]), float(cat["eta"][i]), float(cat["pmra"][i]), float(cat["pmdec"][i])


def _centre(key):
    import catalog
    return catalog.centre_offset(key)


# --- 1. the image ------------------------------------------------------------------------------

def fig_core_image(res, cat):
    from astropy.io import fits
    from astropy.visualization import make_lupton_rgb

    d = cfg.RAW_DIR / "omegacat2" / "stack_cutouts"

    def band(f):
        a = fits.getdata(d / f"{f}_center_256.fits").astype(float)
        bg = np.nanpercentile(a, 25)
        # clipped at 1 so that a star saturated in one band turns white, not green
        return np.clip((a - bg) / (np.nanpercentile(a, 99.7) - bg), 0, 1)

    rgb = make_lupton_rgb(band("F814W"), band("F606W"), band("F435W"), minimum=0, stretch=0.35, Q=9)
    half = (cfg.STACK_HALF + 0.5) * cfg.PIXSCALE
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.85), gridspec_kw=dict(wspace=0.08))
    for ax, lim in zip(axes, (half, 3.1)):
        ax.imshow(rgb, extent=[half, -half, -half, half], interpolation="nearest")
        ax.set_xlim(lim, -lim)
        ax.set_ylim(-lim, lim)
        ax.set_aspect("equal")
        ax.grid(False)
        ax.set_xlabel("east offset from the AvdM10 centre (arcsec)")
    axes[0].set_ylabel("north offset (arcsec)")
    axes[1].tick_params(labelleft=False)
    t = np.linspace(0, 2 * np.pi, 200)
    axes[0].plot(3 * np.cos(t), 3 * np.sin(t), color=ps.SURFACE, lw=0.9, ls="--")
    axes[0].text(0, 3.25, "3\"", color=ps.SURFACE, ha="center", va="bottom", fontsize=7.5)
    axes[0].plot([3.1, 3.1, -3.1, -3.1, 3.1], [-3.1, 3.1, 3.1, -3.1, -3.1], color=ps.SURFACE, lw=0.6)
    scale = 500.0                                       # arrow = motion over 500 years
    for name in "ABCDEFG":
        x, y, pa, pd = _star_xy(cat, name)
        rob = name in ROBUST
        for ax in axes:
            _fast_marker(ax, x, y, rob, size=4.5 if ax is axes[0] else 7)
        ax = axes[1]
        ax.annotate("", xy=(x + pa * scale / 1e3, y + pd * scale / 1e3), xytext=(x, y),
                    arrowprops=dict(arrowstyle="-|>", color=ps.C_FAST, lw=1.3, shrinkA=4, shrinkB=0,
                                    mutation_scale=9), zorder=6)
        dx, dy = {"A": (-0.10, -0.38), "B": (-0.12, -0.36)}.get(name, (-0.16, 0.12))
        ax.text(x + dx, y + dy, name, color=ps.SURFACE, fontsize=8.5, fontweight="bold",
                path_effects=ps.halo(2.0, ps.INK), zorder=7)
    mm = res["minmass"]["h24_condition"]
    marks = [((0.0, 0.0), "+", ps.SURFACE, 10, "AvdM10 centre (star counts)"),
             ((mm["xi"], mm["eta"]), "D", ps.C_H24, 6, "least-mass point, H24 condition (ours)"),
             (_centre("h24_mcmc"), "s", ps.C_H24, 5.5, "H24 MCMC position"),
             ((lit.HB26["dra"], lit.HB26["ddec"]), "^", ps.C_HB26, 6.5, "HB26 Kepler position"),
             (_centre("noyola10"), "x", ps.MUTED, 7, "Noyola+10 kinematic centre")]
    for (x, y), mk, col, s, lab in marks:
        for ax in axes:
            ax.plot(x, y, mk, color=col, ms=s, mew=1.6, mfc="none" if mk in "Ds^" else col, zorder=8)
        # legend handles on the light background: the white cross is drawn in ink there
        axes[1].plot([], [], mk, color=ps.INK if col == ps.SURFACE else col, ms=s, mew=1.6,
                     mfc="none" if mk in "Ds^" else None, label=lab)
    axes[1].plot([], [], "o", ms=6, mfc=ps.C_FAST, mec=ps.C_FAST, label="fast star, > 3 sigma (A C D E F)")
    axes[1].plot([], [], "o", ms=6, mfc=ps.SURFACE, mec=ps.C_FAST, label="fast star, < 3 sigma (B G)")
    axes[1].text(2.95, -2.95, "arrows: motion over 500 years", color=ps.SURFACE, fontsize=7,
                 va="bottom", path_effects=ps.halo(1.8, ps.INK))
    axes[0].set_title("The centre of omega Centauri")
    axes[1].set_title("The inner 3\": seven stars faster than escape")
    axes[1].legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=7, labelcolor=ps.INK)
    ps.caption(fig, "HST stacked images of oMEGACat II (F435W, F606W, F814W as blue, green, red; 0.04\"/pixel); "
                    "north up, east left. Orange: the fast stars of H24, found again in the public catalogue.",
               y=0.0)
    return ps.save(fig, _out("fig01_core_image"))


# --- 2. colour-magnitude diagram ------------------------------------------------------------------

def fig_cmd(res, cat):
    import catalog
    import faststars
    hq = catalog.h24_quality(cat) & (np.asarray(cat["r"]) < 90)
    m6 = np.asarray(cat["m606_m3"], float)
    m8 = np.asarray(cat["m814_m3"], float)
    ok = hq & np.isfinite(m6) & np.isfinite(m8)
    col, mag = (m6 - m8)[ok], m6[ok]
    fig, ax = plt.subplots(figsize=(4.4, 4.8))
    h, xe, ye = np.histogram2d(col, mag, bins=(220, 260), range=((-0.2, 2.4), (13.5, 26.5)))
    ax.imshow(np.log10(h.T + 1), extent=[xe[0], xe[-1], ye[0], ye[-1]], origin="lower", aspect="auto",
              cmap=matplotlib.colors.LinearSegmentedColormap.from_list("g", [ps.SURFACE, "#8a8983", ps.INK]),
              interpolation="nearest")
    poly = catalog.cmd_polygon()
    ax.plot(np.append(poly[:, 0], poly[0, 0]), np.append(poly[:, 1], poly[0, 1]), color=ps.C_H24, lw=1.2,
            ls="--", label="H24's selection envelope (read from their Fig. 2)")
    for name in "ABCDEFG":
        i = lit.H24_TABLE[name]["id"]
        _fast_marker(ax, m6[i] - m8[i], m6[i], name in ROBUST, size=6)
        ax.text(m6[i] - m8[i] + 0.06, m6[i], name, fontsize=7.5, color=ps.INK, va="center",
                path_effects=ps.halo())
    ax.set_xlim(-0.2, 2.4)
    ax.set_ylim(26.5, 13.5)
    ax.grid(False)
    ax.set_xlabel("F606W - F814W (KS2 method-3 magnitudes)")
    ax.set_ylabel("F606W")
    n_in = int(res["faststars"]["n_hq_90"])
    ax.set_title("The colour-magnitude cut of H24")
    ax.legend(loc="lower left", fontsize=7)
    ps.caption(fig, f"{ok.sum():,} stars within 90\" that pass the astrometric cuts (grey, log density); "
                    f"{n_in:,} also inside the envelope (H24: 157,320). The fast stars (orange) are faint "
                    "main-sequence stars, not giants.", y=0.0)
    return ps.save(fig, _out("fig02_cmd"))


# --- 3. the fast stars -------------------------------------------------------------------------

def fig_fast_stars(res, cat):
    import faststars
    fs = res["faststars"]
    s = faststars.search(cat, hq=faststars.sample(cat, 100.0))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 3.5), gridspec_kw=dict(wspace=0.28))
    m = s["hq"] & (s["r"] < 11) & ~s["fast"]
    a1.plot(s["r"][m], s["v"][m], ".", ms=1.2, color=ps.lighten(ps.INK, 0.55), rasterized=True)
    a1.axhline(cfg.VESC_CLUSTER, color=ps.C_H24, lw=1.1, ls="--", label="escape speed, 62 km/s (H24)")
    a1.axvspan(0, 3, color=ps.WASH, zorder=0)
    fast = np.nonzero(s["fast"] & (s["r"] < 11))[0]
    names = {v["id"]: k for k, v in lit.H24_TABLE.items()}
    for i in fast:
        rob = bool(s["robust"][i])
        a1.errorbar(s["r"][i], s["v"][i], yerr=s["sv"][i], fmt="none", ecolor=ps.C_FAST, elinewidth=1, zorder=4)
        _fast_marker(a1, s["r"][i], s["v"][i], rob, size=5)
        lab = names.get(int(i))
        if lab:
            dx, dy = {"F": (-0.05, 3.0), "G": (0.2, -3.8)}.get(lab, (0.18, 1.2))
            a1.text(s["r"][i] + dx, s["v"][i] + dy, lab, fontsize=7.5, path_effects=ps.halo())
    a1.plot([], [], "o", ms=5, mfc=ps.C_FAST, mec=ps.C_FAST, label="fast, > 3 sigma above the cut")
    a1.plot([], [], "o", ms=5, mfc=ps.SURFACE, mec=ps.C_FAST, mew=1.2, label="fast, within 3 sigma")
    a1.legend(loc="upper right", fontsize=7)
    a1.set_xlim(0, 11)
    a1.set_ylim(0, 125)
    a1.set_xlabel("distance from the centre (arcsec)")
    a1.set_ylabel("speed on the sky (km/s, at 5.43 kpc)")
    a1.set_title("Speed against radius")
    a1.text(1.7, 118, "inner 3\"", ha="center", fontsize=7.5, color=ps.INK_SECONDARY)
    # density profile
    p = fs["profile"]
    e = np.asarray(p["edges"])
    rc = np.sqrt(e[1:] * e[:-1])
    rc[0] = 0.5 * e[1]
    dens = np.asarray(p["density"])
    lo, hi = np.asarray(p["lo"]), np.asarray(p["hi"])
    n = np.asarray(p["n"])
    det = n > 0
    a2.errorbar(rc[det], dens[det], yerr=[dens[det] - lo[det], hi[det] - dens[det]], fmt="o", color=ps.INK,
                ms=4, elinewidth=1)
    a2.plot(rc[~det], hi[~det], "v", color=ps.INK, ms=4, mfc="none")
    bg, ebg = fs["bg_density"], fs["bg_density_err"]
    a2.axhspan(bg - ebg, bg + ebg, color=ps.lighten(ps.INK, 0.8), zorder=0)
    a2.axhline(bg, color=ps.INK_SECONDARY, lw=0.9)
    a2.text(0.36, 6.3e-4, f"grey band: the field level,\n{fs['n_fast_20_90']} fast stars at 20-90\" "
                          f"(H24: {lit.H24['n_fast_20_90']});\nH24's foreground model: "
                          f"{lit.H24['n_fg_expected_20_90']}",
            ha="left", va="bottom", fontsize=7, color=ps.INK_SECONDARY)
    a2.set_xscale("log")
    a2.set_yscale("log")
    a2.set_xlim(0.3, 100)
    a2.set_ylim(5e-4, 1)
    a2.set_xlabel("distance from the centre (arcsec)")
    a2.set_ylabel("fast stars (> 3 sigma) per arcsec$^2$")
    a2.set_title("Where the fast stars are")
    ps.annotate(a2, f"{fs['n_robust_3']} within 3\": chance {_sci(fs['p_robust_by_chance'])}\n"
                    f"if they were field stars ({fs['lam_3']:.3f} expected)",
                (rc[1], dens[1]), (2.0, 0.3), fontsize=7)
    ps.caption(fig, "Left: every star of H24's high-quality sample within 11\" (grey) and the fast ones "
                    "(orange; filled when more than 3 sigma above the cut). Right: surface density of the "
                    "> 3-sigma fast stars; triangles are 84% upper limits.", y=-0.04)
    return ps.save(fig, _out("fig03_fast_stars"))


# --- 4. the escape-speed ring test --------------------------------------------------------------

def fig_ring_test(res, cat):
    import faststars
    fs = res["faststars"]
    s = faststars.search(cat, hq=faststars.sample(cat, 100.0))
    fig, ax = plt.subplots(figsize=(5.0, 3.6))
    v = np.linspace(30, 125, 400)
    for lab, m, col, ls in (("inner 3\"", s["hq"] & (s["r"] < 3), ps.C_FAST, "-"),
                            ("ring 3-10\"", s["hq"] & (s["r"] >= 3) & (s["r"] < 10), ps.INK, "-")):
        vv = np.sort(s["v"][m])
        frac = 1 - np.searchsorted(vv, v, side="right") / vv.size
        ax.step(v, np.where(frac > 0, frac, np.nan), where="post", color=col, lw=1.5,
                label=f"{lab} ({vv.size:,} stars)")
    sig = fs["sigma_ring"][0]
    ax.plot(v, np.exp(-v ** 2 / (2 * sig ** 2)), color=ps.MUTED, ls="--", lw=1.2,
            label=f"Maxwellian, sigma = {sig:.1f} km/s (no escape)")
    ax.axvline(cfg.VESC_CLUSTER, color=ps.C_H24, lw=1, ls=":")
    ax.text(cfg.VESC_CLUSTER + 1, 0.6, "62 km/s", color=ps.C_H24, fontsize=7.5)
    ax.set_yscale("log")
    ax.set_ylim(2e-4, 1.2)
    ax.set_xlim(30, 125)
    ax.set_xlabel("speed on the sky v (km/s)")
    ax.set_ylabel("fraction of stars faster than v")
    ax.set_title("Escape speed truncates the ring, not the centre")
    ax.legend(loc="upper right", fontsize=7)
    ps.caption(fig, f"In the 3-10\" ring only {fs['k_ring']} of {fs['n_ring']:,} stars are faster than 62 km/s "
                    f"by 3 sigma, where an untruncated Maxwellian would give {fs['maxwell_expected_ring_own']:.0f}: "
                    "the cluster's escape speed is real. The inner 3\" has "
                    f"{fs['k_inner']} of {fs['n_inner']} (one-sided Fisher p = {_sci(fs['p_fisher'])}).", y=-0.03)
    return ps.save(fig, _out("fig04_ring_test"))


# --- 5. minimum mass ----------------------------------------------------------------------------

def fig_minmass(res, cat):
    import minmass
    st = minmass.star_inputs(cat)
    mm = res["minmass"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 3.6), gridspec_kw=dict(wspace=0.55, width_ratios=[1.1, 1]))
    gx = np.linspace(-1.6, 2.9, 361)
    gy = np.linspace(-1.2, 2.5, 297)
    X, Y = np.meshgrid(gx, gy)
    M = np.max(np.stack(list(minmass.cones(st, X, Y).values())), 0)
    bounds = [8e3, 1e4, 2e4, 5e4, 1e5, 2e5, 1e7]
    cmap = matplotlib.colors.ListedColormap(ps.SEQ_BLUE[1:7])
    cs = a1.contourf(X, Y, M, levels=bounds, cmap=cmap, norm=matplotlib.colors.BoundaryNorm(bounds, 6))
    a1.contour(X, Y, M, levels=bounds[1:-1], colors=ps.SURFACE, linewidths=0.6)
    # the colour bar follows the map's box after the equal aspect has shrunk it
    cax = a1.inset_axes([1.04, 0.0, 0.05, 1.0])
    cb = fig.colorbar(cs, cax=cax, ticks=bounds[:-1])
    cb.ax.set_yticklabels(["8k", "10k", "20k", "50k", "100k", "200k"], fontsize=7)
    cb.ax.set_title("Msun", fontsize=7, loc="left")
    for name, s in st.items():
        a1.plot(s["xi"], s["eta"], "o", ms=5, color=ps.C_FAST, mec=ps.SURFACE, mew=0.6)
        a1.text(s["xi"] + 0.07, s["eta"] + 0.07, name, fontsize=7.5, path_effects=ps.halo())
    h = mm["h24_condition"]
    a1.plot(h["xi"], h["eta"], "*", ms=11, color=ps.INK, mec=ps.SURFACE, mew=0.8,
            label=f"ours: {h['mass']:,.0f} Msun")
    pub = mm["h24_minmass"]
    a1.plot(pub["xi"], pub["eta"], "D", ms=6, mfc="none", mec=ps.C_H24, mew=1.4,
            label="H24 published: ~8,200 Msun")
    a1.plot(0, 0, "+", ms=9, color=ps.INK, mew=1.3, label="AvdM10 centre")
    a1.set_xlim(gx[-1], gx[0])
    a1.set_aspect("equal")
    a1.grid(False)
    a1.set_xlabel("east offset (arcsec)")
    a1.set_ylabel("north offset (arcsec)")
    a1.set_title("Least mass that binds all five")
    a1.legend(loc="upper right", fontsize=6.8, framealpha=0.85, frameon=True, edgecolor="none")
    # against the escape speed
    vv = mm["vs_vesc"]
    x = np.array([r["vesc"] for r in vv])
    y = np.array([r["mass"] for r in vv])
    good = y > 1.0
    a2.plot(x[good], y[good], "o-", color=ps.INK, ms=3, lw=1.3)
    v_c = cfg.KMS_PER_MASYR_KPC * st["C"]["mu"] * cfg.DIST_KPC
    a2.axvline(v_c, color=ps.C_FAST, lw=0.8, ls=":")
    a2.text(v_c - 1.2, 3.8e4, f"star C's\nspeed, {v_c:.0f} km/s:\nonly A beyond", color=ps.C_FAST,
            fontsize=6.5, ha="right", va="top", path_effects=ps.halo())
    jv = [f["vesc0_inf"] for k, f in res["jeans"]["families"].items()]
    a2.axvspan(min(jv), max(jv), color=ps.lighten(ps.INK, 0.85), zorder=0)
    a2.text(0.5 * (min(jv) + max(jv)), 1.25e4, "Jeans\nmodels", ha="center", fontsize=7,
            color=ps.INK_SECONDARY, path_effects=ps.halo())
    a2.axvline(62, color=ps.C_H24, lw=1, ls="--")
    a2.text(61, 1.7e3, "H24: 62", color=ps.C_H24, fontsize=7, ha="right")
    a2.annotate(f"bound to the black hole\nalone: {y[0]:,.0f} Msun", (0, y[0]), (2, 1.05e4), fontsize=6.8,
                color=ps.INK_SECONDARY, arrowprops=dict(arrowstyle="-", color=ps.INK_SECONDARY, lw=0.7))
    a2.set_yscale("log")
    a2.set_ylim(1.5e3, 4e4)
    a2.set_xlim(-3, 100)
    a2.set_xlabel("escape speed of the cluster itself (km/s)")
    a2.set_ylabel("least black-hole mass (Msun)")
    a2.set_title("It depends on the escape speed")
    ps.caption(fig, "Left: for each trial position the mass that makes every star slower than the local "
                    "escape speed, M > (v$^2$ - 62$^2$) r/2G (H24's corrected condition); the black hole must "
                    "sit where the highest of the five cones is lowest. Right: the same minimum for other "
                    "cluster escape speeds (0 = stars bound to the black hole alone, as in HB26's eq. 13); "
                    "van der Marel & Anderson (2010) had 55.4 km/s.",
               y=-0.04)
    return ps.save(fig, _out("fig05_minimum_mass"))


# --- 6. Kepler posterior ---------------------------------------------------------------------

def fig_kepler(res):
    import kepler
    bp = kepler.baseline_posterior()
    gx, gy, full = kepler.lattice(bp["px"], bp["py"], bp["lp"])
    p = np.exp(full - np.nanmax(full))
    p /= p.sum()
    pm = p.sum(axis=(1, 2, 3))
    masses = bp["masses"]
    pos = p.sum(axis=(0, 1))
    base = res["kepler"]["baseline"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 3.5), gridspec_kw=dict(wspace=0.3))
    dens = pm / np.gradient(np.log10(masses))
    a1.fill_between(masses, dens, color=ps.lighten(ps.INK, 0.85), lw=0)
    a1.plot(masses, dens, color=ps.INK, lw=1.5, label="posterior (HB26's model, public data)")
    top = dens.max()
    lo, hi = base["m_med"] - base["m_lo"], base["m_hi"] - base["m_med"]
    a1.errorbar([base["m_med"]], [1.24 * top], xerr=[[lo], [hi]], fmt="o", color=ps.INK, ms=5, capsize=0,
                label=f"ours: {base['m_med'] / 1e4:.2f} (+{hi / 1e4:.2f} -{lo / 1e4:.2f}) x 10$^4$")
    a1.errorbar([lit.HB26["m_med"]], [1.1 * top], xerr=[[lit.HB26["m_lo"]], [lit.HB26["m_hi"]]], fmt="^",
                color=ps.C_HB26, ms=6, capsize=0, label="HB26: 4.5 (+1.2 -0.7) x 10$^4$")
    for m, lab, ls in ((8.2e3, "H24 least mass", "--"), (2.11e4, "H24 MCMC, 99%", ":")):
        a1.axvline(m, color=ps.C_H24, lw=1, ls=ls)
        a1.text(m * 1.04, 0.12 * top, lab, rotation=90, color=ps.C_H24, fontsize=6.8, va="bottom")
    a1.set_xscale("log")
    a1.set_xlim(6e3, 1.2e5)
    a1.set_ylim(0, 1.75 * top)
    a1.set_yticks([])
    a1.set_xlabel("black-hole mass (Msun)")
    a1.set_ylabel("posterior density")
    a1.set_title("Mass from bound Kepler orbits")
    a1.legend(loc="upper left", fontsize=6.8)
    # position
    X, Y = np.meshgrid(gx, gy, indexing="ij")
    flat = np.sort(pos.ravel())[::-1]
    c = np.cumsum(flat)
    lev = [flat[np.searchsorted(c, f)] for f in (0.997, 0.95, 0.68)]
    a2.contourf(X, Y, pos, levels=lev + [pos.max() * 1.01],
                colors=[ps.lighten(ps.INK, 0.86), ps.lighten(ps.INK, 0.7), ps.lighten(ps.INK, 0.5)])
    a2.contour(X, Y, pos, levels=lev, colors=ps.INK, linewidths=0.5)
    for name in ROBUST:
        s = lit.HB26_STARS[name]
        a2.plot(s["dra"], s["ddec"], "o", color=ps.C_FAST, ms=5, mec=ps.SURFACE, mew=0.6)
        a2.text(s["dra"] + 0.07, s["ddec"] + 0.07, name, fontsize=7.5, path_effects=ps.halo())
    a2.plot(base["dx_med"], base["dy_med"], "o", color=ps.INK, ms=5, label="ours: median")
    a2.plot(lit.HB26["dra"], lit.HB26["ddec"], "^", color=ps.C_HB26, ms=7, mfc="none", mew=1.4,
            label="HB26 median")
    xm, ym = _centre("h24_mcmc")
    a2.plot(xm, ym, "s", color=ps.C_H24, ms=6, mfc="none", mew=1.4, label="H24 MCMC")
    a2.plot(0, 0, "+", color=ps.INK, ms=9, mew=1.3, label="AvdM10 centre")
    a2.set_xlim(2.4, -2.1)
    a2.set_ylim(-1.4, 2.4)
    a2.set_aspect("equal")
    a2.set_xlabel("east offset (arcsec)")
    a2.set_ylabel("north offset (arcsec)")
    a2.set_title("Where the black hole sits")
    a2.legend(loc="upper right", fontsize=6.6, framealpha=0.85, frameon=True, edgecolor="none")
    ps.caption(fig, "The five robust stars must all be on bound Kepler orbits around one point mass. Grid "
                    "posterior over mass, position and parallax, with HB26's priors and selection "
                    "correction; contours enclose 68, 95 and 99.7%.", y=-0.04)
    return ps.save(fig, _out("fig06_kepler_posterior"))


def _variant_names(kv) -> dict:
    be = kv.get("_beta_eff", {})
    b03 = f" ({be['beta+0.3']['mean']:+.2f} at the stars)" if "beta+0.3" in be else ""
    return {"baseline": "baseline: A C D E F", "remove A": "without A", "remove C": "without C",
            "remove D": "without D", "remove E": "without E", "remove F": "without F",
            "add B": "with B", "add G": "with G", "add B and G": "with B and G",
            "no LOS": "no line-of-sight velocities", "no accelerations": "no accelerations",
            "rho r^-1": r"density $\propto r^{-1}$", "rho r^-7/4": r"density $\propto r^{-7/4}$",
            "beta -0.3": r"tangential, $\beta \approx {-}0.3$",
            "beta +0.3": r"radial, $\beta \approx {+}0.3$ (input +0.5)",
            "beta +0.3 input": r"radial, input $\beta = {+}0.3$" + b03,
            "Pmax 2.5e5": r"periods below $2.5 \times 10^5$ yr", "Pmax 1e6": r"periods below $10^6$ yr",
            "uniform mass": "uniform mass prior", "no selection": "no selection correction"}


def fig_variants(res):
    kv = res["kepler"]
    labels = []
    for k in lit.HB26_VARIANTS:
        labels += [k, "beta +0.3 input"] if k == "beta +0.3" else [k]
    labels = [k for k in labels + ["no selection"] if k in kv]
    names = _variant_names(kv)
    fig, ax = plt.subplots(figsize=(5.6, 0.26 * len(labels) + 1.1))
    for j, lab in enumerate(labels):
        y = len(labels) - j
        r = kv[lab]
        ax.errorbar(r["m_med"], y + 0.12, xerr=[[r["m_med"] - r["m_lo"]], [r["m_hi"] - r["m_med"]]],
                    fmt="o", color=ps.INK, ms=4, capsize=0, lw=1.2)
        ax.plot(r["m99"], y + 0.12, "|", color=ps.INK, ms=7, mew=1.2)
        if lab in lit.HB26_VARIANTS:
            h = lit.HB26_VARIANTS[lab]
            ax.errorbar(h[0] * 1e4, y - 0.12, xerr=[[h[2] * 1e4], [h[1] * 1e4]], fmt="^", color=ps.C_HB26,
                        ms=4.5, capsize=0, lw=1.2)
            ax.plot(h[3] * 1e4, y - 0.12, "|", color=ps.C_HB26, ms=7, mew=1.2)
        elif lab == "no selection":      # HB26 sec. 3 quotes only the median and the 99% bound
            ax.plot(lit.HB26["m_med_noselect"], y - 0.12, "^", color=ps.C_HB26, ms=4.5)
            ax.plot(lit.HB26["m99_noselect"], y - 0.12, "|", color=ps.C_HB26, ms=7, mew=1.2)
    ax.set_yticks(range(len(labels), 0, -1))
    ax.set_yticklabels([names.get(k, k) for k in labels], fontsize=7.5)
    ax.set_xscale("log")
    ax.set_xlim(1.8e4, 1.1e5)
    ax.set_xticks([2e4, 3e4, 5e4, 7e4, 1e5])
    ax.set_xticklabels(["20k", "30k", "50k", "70k", "100k"])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("black-hole mass (Msun): median, 68% range, | = 99% lower bound")
    ax.plot([], [], "o", color=ps.INK, label="ours")
    ax.plot([], [], "^", color=ps.C_HB26, label="HB26 (Table C1; sec. 3 for no selection)")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, fontsize=7, frameon=False)
    ax.set_title("Every variant of the Kepler fit, reproduced", pad=20)
    return ps.save(fig, _out("fig07_kepler_variants"))


# --- 8-9. dispersion profiles and Jeans models -------------------------------------------------------

def fig_dispersion(res):
    J = res["jeans"]
    d = {k: np.asarray(v) for k, v in J["data"].items()}
    cur = J["curves"]
    fig, axes = plt.subplots(3, 1, figsize=(5.8, 7.2), sharex=True, gridspec_kw=dict(hspace=0.12))
    kinds = ((1, "rad", "radial PM dispersion (mas/yr)"), (2, "tan", "tangential PM disp. (mas/yr)"),
             (0, "los", "line-of-sight RMS (km/s)"))
    shades = {"H24 lower limit": ps.SEQ_ORANGE[1], "H24 MCMC 99%": ps.SEQ_ORANGE[2],
              "HB26 median": ps.SEQ_ORANGE[4]}
    for ax, (kind, key, lab) in zip(axes, kinds):
        m = d["kind"] == kind
        ax.errorbar(d["r_med"][m], d["val"][m], yerr=d["err"][m], fmt="o", color=ps.INK, ms=3, elinewidth=0.9,
                    zorder=5, label="oMEGACat (ours; VI's bins)")
        c0 = cur["mass follows light"]["none"]
        ax.plot(c0["R"], c0[key], color=ps.C_NONE, ls="--", lw=1.2, label="mass follows light, no BH")
        cd = cur["with dark cluster"]
        ax.plot(cd["none"]["R"], cd["none"][key], color=ps.C_DARK, lw=1.8, label="+ dark cluster, no BH")
        for mk, col in shades.items():
            ax.plot(cd[mk]["R"], cd[mk][key], color=col, lw=1.2,
                    label=f"+ dark cluster + BH {MBH_LABEL[mk]}")
        ax.axvspan(100, 320, color=ps.WASH, zorder=0)
        ax.set_ylabel(lab)
    axes[0].text(105, 0.86, "not fitted", fontsize=7, color=ps.MUTED)
    axes[-1].set_xscale("log")
    axes[-1].set_xlim(1.0, 320)
    axes[-1].set_xlabel("distance from the centre (arcsec)")
    axes[0].set_ylim(0.5, 0.95)
    axes[1].set_ylim(0.45, 0.98)
    axes[2].set_ylim(10, 25)
    axes[0].legend(loc="lower left", fontsize=6.6, ncol=2)
    axes[0].set_title("How fast all the stars move: Jeans models")
    ps.caption(fig, "Fits use the bins inside 100\" (white); each model has its own best distance, stellar "
                    "mass, anisotropy and, with a dark cluster, the cluster's mass and size. Orange: the same "
                    "model forced to hold a black hole of 8,200 (H24's least mass), 21,100 (H24's 99% MCMC "
                    "bound) and 45,000 Msun (HB26's median).", y=0.02)
    return ps.save(fig, _out("fig08_dispersion_profiles"))


MBH_LABEL = {"H24 lower limit": "8,200", "H24 MCMC 99%": "21,100", "HB26 median": "45,000"}


def fig_chi2(res):
    J = res["jeans"]
    grid = np.asarray(J["mbh_grid"])
    fig, ax = plt.subplots(figsize=(5.6, 3.7))
    style = {"constant beta": (ps.C_NONE, "--", 1.3, "mass follows light"),
             "isotropic": (ps.C_NONE, ":", 1.0, "mass follows light, isotropic"),
             "constant beta + dark cluster": (ps.C_DARK, "-", 2.0, "with a dark cluster (baseline)")}
    for name, fam in J["families"].items():
        chi = np.array([r["chi2"] for r in fam["rows"]])
        col, ls, lw, lab = style.get(name, (ps.lighten(ps.C_DARK, 0.45), "-", 0.9, None))
        x = np.where(grid > 0, grid, 150.0)
        ax.plot(x, chi - chi.min(), color=col, ls=ls, lw=lw, label=lab)
    ax.plot([], [], color=ps.lighten(ps.C_DARK, 0.45), lw=0.9, label="dark-cluster variants")
    for y, t in ((1, "1 sigma"), (4, "2 sigma"), (9, "3 sigma")):
        ax.axhline(y, color=ps.GRID, lw=0.8, zorder=0)
        ax.text(1.42e5, y + 0.3, t, fontsize=6.5, color=ps.MUTED, ha="right")
    for m, c, ls, t in ((8.2e3, ps.C_H24, "--", "H24 least mass"), (2.11e4, ps.C_H24, ":", "H24 MCMC 99%"),
                        (4.5e4, ps.C_HB26, "-", "HB26")):
        ax.axvline(m, color=c, ls=ls, lw=1)
        ax.text(m * 1.05, 15, t, color=c, fontsize=6.8, rotation=90, va="top", path_effects=ps.halo())
    ax.axvspan(lit.HB26["m_med"] - lit.HB26["m_lo"], lit.HB26["m_med"] + lit.HB26["m_hi"],
               color=ps.lighten(ps.C_HB26, 0.85), zorder=0)
    ax.set_xscale("log")
    ax.set_xlim(150, 1.5e5)
    ax.set_ylim(0, 30)
    ax.set_xticks([150, 1e3, 1e4, 1e5])
    ax.set_xticklabels(["none", "1,000", "10,000", "100,000"])
    ax.set_xlabel("black-hole mass (Msun)")
    ax.set_ylabel("$\\Delta\\chi^2$ from each model's best fit")
    ax.set_title("What the dispersion profile allows")
    ax.legend(loc="upper left", fontsize=6.8)
    base = J["families"]["constant beta + dark cluster"]["limits"]
    ps.caption(fig, f"With a dark cluster of remnants the profile is fitted without a black hole; adding one "
                    f"helps a little (best {_sig(base['best'])} Msun) and more than {_sig(base['3sigma'])} Msun is "
                    "excluded at 3 sigma. Without the dark cluster the black hole is the only way to steepen the "
                    "profile and the fits 'find' one.", y=-0.03)
    return ps.save(fig, _out("fig09_chi2_black_hole_mass"))


# --- 10. every constraint ---------------------------------------------------------------------

def fig_summary(res):
    mm = res["minmass"]
    kv = res["kepler"]["baseline"]
    J = res["jeans"]["families"]
    jl = J["constant beta + dark cluster"]["limits"]
    rows = [
        ("escape speed, bound to the cluster (H24 condition)", "lower", mm["h24_condition"]["mass"], ps.INK,
         lit.H24["mmin_5stars"], ps.C_H24),
        ("escape speed, bound to the black hole alone", "lower", mm["floor_condition"]["mass"], ps.INK, None, None),
        ("Kepler orbits of five stars (HB26's model)", "range", (kv["m_lo"], kv["m_med"], kv["m_hi"], kv["m99"]),
         ps.INK, (lit.HB26["m_med"] - lit.HB26["m_lo"], lit.HB26["m_med"], lit.HB26["m_med"] + lit.HB26["m_hi"],
                  lit.HB26["m99"]), ps.C_HB26),
        ("H24 MCMC with accelerations (99%)", "lower_lit", lit.H24["mcmc_m99"], ps.C_H24, None, None),
        ("H24 N-body comparison", "band_lit", lit.H24["nbody_best"], ps.C_H24, None, None),
        ("Jeans + dark cluster (ours)", "jeans", (jl["best"], jl["1sigma"], jl["3sigma"]), ps.INK, None, None),
        ("van der Marel & Anderson 2010 (4.8 kpc)", "upper_lit", (lit.VDMA10["imbh_1sigma"], lit.VDMA10["imbh_3sigma"]),
         ps.MUTED, None, None),
        ("Bañares-Hernández et al. 2025 (3 sigma)", "upper_lit", (None, lit.BH25["imbh_3sigma"]), ps.MUTED, None, None),
    ]
    fig, ax = plt.subplots(figsize=(7.0, 3.9))
    n = len(rows)
    for j, (lab, kind, val, col, lv, lcol) in enumerate(rows):
        y = n - j
        if kind == "lower":
            ax.annotate("", xy=(2e5, y), xytext=(val, y), arrowprops=dict(arrowstyle="-|>", color=col, lw=1.6))
            ax.plot(val, y, "|", color=col, ms=10, mew=2)
            ax.text(val, y + 0.22, f"> {val:,.0f}", fontsize=7, color=col, ha="center")
            if lv:
                ax.plot(lv, y - 0.12, "v", color=lcol, ms=5)
        elif kind == "range":
            lo, med, hi, m99 = val
            ax.plot([lo, hi], [y, y], color=col, lw=3, solid_capstyle="butt")
            ax.plot(med, y, "o", color=col, ms=6)
            ax.plot(m99, y, "|", color=col, ms=10, mew=2)
            ax.text(med, y + 0.22, f"{med / 1e4:.2f} (+{(hi - med) / 1e4:.2f} -{(med - lo) / 1e4:.2f}) x 10$^4$",
                    fontsize=7, ha="center")
            lo2, med2, hi2, _ = lv
            ax.plot([lo2, hi2], [y - 0.2, y - 0.2], color=lcol, lw=1.6)
            ax.plot(med2, y - 0.2, "^", color=lcol, ms=5)
        elif kind == "lower_lit":
            ax.annotate("", xy=(2e5, y), xytext=(val, y), arrowprops=dict(arrowstyle="-|>", color=col, lw=1.3))
            ax.plot(val, y, "|", color=col, ms=10, mew=2)
            ax.text(val, y + 0.22, f"> {val:,.0f}", fontsize=7, color=col, ha="center")
        elif kind == "band_lit":
            ax.plot(val, [y, y], color=col, lw=3, solid_capstyle="butt")
            ax.text(val[1] * 1.08, y - 0.08, "39,000-47,000", fontsize=7, color=col, va="center")
        elif kind == "jeans":
            best, s1, s3 = val
            ax.annotate("", xy=(s3, y), xytext=(1.2e3, y), arrowprops=dict(arrowstyle="-[", color=col, lw=1.6))
            ax.plot([1.2e3, s1], [y, y], color=col, lw=3.2, solid_capstyle="butt")
            ax.plot(best, y, "o", color=col, ms=6)
            ax.text(s3 * 1.1, y, f"< {s3:,.0f} (3 sigma)", fontsize=7, va="center")
        elif kind == "upper_lit":
            s1, s3 = val
            ax.annotate("", xy=(1.2e3, y), xytext=(s3, y), arrowprops=dict(arrowstyle="-|>", color=col, lw=1.3))
            ax.plot(s3, y, "|", color=col, ms=10, mew=2)
            ax.text(s3, y + 0.22, f"< {s3:,.0f}", fontsize=7, color=col, ha="center")
            if s1:
                ax.plot(s1, y, "o", color=col, ms=4)
    ax.set_yticks(range(n, 0, -1))
    ax.set_yticklabels([r[0] for r in rows], fontsize=7.5)
    ax.set_xscale("log")
    ax.set_xlim(1.2e3, 2e5)
    ax.set_ylim(0.4, n + 0.7)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("black-hole mass (Msun)")
    ax.set_title("Every constraint on the black hole in omega Centauri")
    ps.caption(fig, "Ink: this project, from the public catalogues. Blue: H24's published values; violet: HB26; "
                    "grey: published Jeans-model limits (vdMA10: HST proper motions at 4.8 kpc; BH25: oMEGACat "
                    "and pulsar accelerations at 5.2 kpc). The fast stars set lower limits "
                    f"({mm['h24_condition']['mass']:,.0f} Msun with the cluster's help, "
                    f"{mm['floor_condition']['mass']:,.0f} bound to the black hole alone); our dispersion "
                    f"profile sets an upper one ({jl['3sigma']:,.0f} at 3 sigma), below HB26's Kepler median.",
               y=-0.02)
    return ps.save(fig, _out("fig10_mass_constraints"))


# --- 11. alternatives -----------------------------------------------------------------------------

def fig_alternatives(res):
    alt = res["alternatives"]
    dc = alt["dark_cluster"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.8, 3.7), gridspec_kw=dict(wspace=0.32, width_ratios=[1.35, 1]))
    a = np.array([r["a_pc"] for r in dc["curve"]])
    a1.plot(a, [r["m_h24"] for r in dc["curve"]], color=ps.C_FAST, lw=1.8, label="needed to bind the stars")
    a1.plot(a, [r["m_floor"] for r in dc["curve"]], color=ps.C_FAST, lw=1.1, ls="--",
            label="... bound to the dark cluster alone")
    ja = dc.get("jeans_allowed")
    if ja:
        aa = np.array(ja["a_pc"])
        up = np.array([np.nan if v is None else v for v in ja["3sigma"]])
        x = np.where(aa > 0, aa, 1e-3)
        a1.fill_between(x, 1e2, up, color=ps.lighten(ps.C_DARK, 0.75), lw=0, label="allowed by the Jeans fits (3 sigma)")
        a1.plot(x, up, color=ps.C_DARK, lw=1.2)
    base = res["jeans"]["families"]["constant beta + dark cluster"]["no_bh"]
    a1.plot(base["a_dark_pc"], base["m_dark"], "o", color=ps.C_DARK, ms=6, mec=ps.SURFACE,
            label="the extended dark cluster (ours)")
    a1.add_patch(matplotlib.patches.Rectangle((1.5, 2e5), 0.7, 1e5, fc="none", ec=ps.MUTED, lw=1))
    a1.text(1.5, 3.3e5, "BH25", fontsize=7, color=ps.MUTED)
    # the largest scale that both binds the stars and passes the Jeans fits, and how fast a
    # cluster of 10-Msun black holes that compact would evaporate
    top = dc.get("at_a_max")
    if top:
        amax = top["a_pc"]
        t = top["lifetimes"]["black holes (10)"]["t_evap_yr"]
        a1.axvline(amax, color=ps.INK_SECONDARY, lw=0.8, ls=":")
        a1.text(amax * 1.15, 4.0e3, f"largest workable scale:\n{_sig(top['a_au'])} AU ({amax:.3f} pc);\n"
                                    f"10-Msun black holes would\nevaporate in ~{t / 1e6:.0f} Myr",
                ha="left", va="bottom", fontsize=6.8, color=ps.INK, path_effects=ps.halo(2.0))
    a1.set_xscale("log")
    a1.set_yscale("log")
    a1.set_xlim(1e-3, 3)
    a1.set_ylim(3e3, 3e6)
    a1.set_xlabel("Plummer scale of a dark cluster (pc)")
    a1.set_ylabel("mass (Msun)")
    a1.set_title("A dark cluster would have to be tiny")
    a1.legend(loc="upper left", fontsize=6.4)
    # directions
    d = alt["directions"]
    cols = {"avdm10": (ps.INK, "o", "AvdM10 centre"), "h24_minmass": (ps.C_H24, "D", "H24 least mass"),
            "hb26": (ps.C_HB26, "^", "HB26 position")}
    names = list(d["avdm10"]["angles"])
    for k, (col, mk, lab) in cols.items():
        off = {"avdm10": 0.18, "h24_minmass": 0.0, "hb26": -0.18}[k]
        for j, nme in enumerate(names):
            a2.plot(d[k]["angles"][nme], len(names) - j + off, mk, color=col, ms=5, mfc=col if mk == "o" else "none",
                    mew=1.2, label=lab if j == 0 else None)
    a2.axvspan(0, 90, color=ps.WASH, zorder=0)
    a2.text(45, 0.45, "moving outward", ha="center", fontsize=7, color=ps.INK_SECONDARY)
    a2.text(135, 0.45, "moving inward", ha="center", fontsize=7, color=ps.INK_SECONDARY)
    a2.set_yticks(range(len(names), 0, -1))
    a2.set_yticklabels([f"star {n}" for n in names])
    a2.set_xlim(0, 180)
    a2.set_xticks([0, 45, 90, 135, 180])
    a2.set_ylim(0.2, len(names) + 0.6)
    a2.grid(axis="y", visible=False)
    a2.set_xlabel("angle between motion and outward direction (deg)")
    a2.set_title("Not ejected: most move inward")
    a2.legend(loc="lower left", bbox_to_anchor=(0.0, 0.2), fontsize=6.4, framealpha=0.85, frameon=True,
              edgecolor="none")
    ps.caption(fig, "Left: a Plummer sphere of mass M and scale a deepens the potential by GM/sqrt(r$^2$+a$^2$); "
                    "binding the stars then needs the orange mass, while the dispersion profile allows the aqua "
                    "region on top of the extended dark cluster. Right: stars flung out of the centre would all "
                    "move outward (angle near 0); from any of the three centres only C does.", y=-0.03)
    return ps.save(fig, _out("fig11_alternatives"))


# --- 12. the centre -----------------------------------------------------------------------------

def fig_centres(res):
    cen = res["minmass"]["centres"]
    keys = sorted(cen, key=lambda k: cen[k]["offset"])
    fig, ax = plt.subplots(figsize=(6.0, 0.3 * len(keys) + 1.2))
    for j, k in enumerate(keys):
        c = cen[k]
        y = len(keys) - j
        col = ps.C_H24 if k.startswith("h24") else ps.C_HB26 if k == "hb26" else ps.INK
        ax.plot(c["mass_h24"], y, "o", color=col, ms=5)
        ax.plot(c["mass_floor"], y, "o", color=col, ms=5, mfc="none", mew=1.2)
        ax.plot([c["mass_h24"], c["mass_floor"]], [y, y], color=ps.lighten(col, 0.6), lw=1, zorder=0)
    ax.set_yticks(range(len(keys), 0, -1))
    ax.set_yticklabels([f"{cen[k]['label']} ({cen[k]['offset']:.2f}\")" for k in keys], fontsize=7)
    ax.set_xscale("log")
    ax.set_xlim(4e3, 1e6)
    ax.grid(axis="y", visible=False)
    ax.axvline(res["minmass"]["h24_condition"]["mass"], color=ps.INK_SECONDARY, lw=0.8, ls=":")
    ax.plot([], [], "o", color=ps.INK, ms=5, label="bound to the cluster (H24 condition)")
    ax.plot([], [], "o", color=ps.INK, ms=5, mfc="none", label="bound to the black hole alone")
    ax.legend(loc="upper right", fontsize=7)
    ax.set_xlabel("least black-hole mass if it sits at this centre (Msun)")
    ax.set_title("The centre matters: least mass at each published centre")
    ps.caption(fig, "Offsets from the AvdM10 centre in brackets. The dotted line is the best position for the "
                    "black hole (any centre); the fast stars rule out the centres several arcseconds away.",
               y=-0.02)
    return ps.save(fig, _out("fig12_centres"))


# --- 13. M-sigma ---------------------------------------------------------------------------------

def fig_msigma(res):
    import csv
    ms = res.get("msigma")
    if not ms:
        return []
    fig, ax = plt.subplots(figsize=(5.4, 4.0))
    rows = [r for r in csv.DictReader(open(cfg.MSIGMA_KH13_CSV))
            if r["sigma"] and r["M"] and r["M_lo"] and r["M_hi"] and r["upper"] != "True"]
    sig = np.array([float(r["sigma"]) for r in rows])
    m = np.array([float(r["M"]) for r in rows])
    lo = np.array([float(r["M_lo"]) for r in rows])
    hi = np.array([float(r["M_hi"]) for r in rows])
    ax.errorbar(sig, m, yerr=[m - lo, hi - m], fmt="o", ms=3, color=ps.MUTED, elinewidth=0.7, alpha=0.8,
                label="galaxies (Kormendy & Ho 2013)")
    s = np.geomspace(8, 450, 200)
    for key, col, lab in (("kh13", ps.INK, "KH13 fit (I1)"), ("vdb16", ps.INK_SECONDARY, "vdB16 fit (I1)")):
        f = ms["fits"][key]
        y = 10 ** (f["a"] + f["b"] * np.log10(s / f["pivot"]))
        ls = "-" if key == "kh13" else "--"
        ext = s < 60
        ax.plot(s[~ext], y[~ext], color=col, ls=ls, lw=1.3, label=lab)
        ax.plot(s[ext], y[ext], color=col, ls=":", lw=1.1)
        if key == "kh13":
            ax.fill_between(s, y / 10 ** f["eps"], y * 10 ** f["eps"], color=ps.lighten(ps.INK, 0.9), lw=0)
    sw = ms["sigma_e"]
    kv = res["kepler"]["baseline"]
    jl = res["jeans"]["families"]["constant beta + dark cluster"]["limits"]
    ax.errorbar(sw, kv["m_med"], yerr=[[kv["m_med"] - kv["m_lo"]], [kv["m_hi"] - kv["m_med"]]], fmt="^",
                color=ps.C_HB26, ms=6, label="omega Cen, Kepler (HB26 model)")
    ax.errorbar(sw * 1.06, jl["best"], yerr=[[jl["best"] - (jl.get("1sigma_lower") or 0)], [jl["1sigma"] - jl["best"]]],
                fmt="o", color=ps.INK, ms=5, label="omega Cen, Jeans + dark cluster (ours)")
    ax.annotate("", xy=(sw * 0.94, 1.6e4), xytext=(sw * 0.94, lit.H24["mmin_5stars"]),
                arrowprops=dict(arrowstyle="-|>", color=ps.C_H24, lw=1.3))
    ax.plot(sw * 0.94, lit.H24["mmin_5stars"], "_", color=ps.C_H24, ms=9, mew=2, label="H24 least mass")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(8, 450)
    ax.set_ylim(1e3, 3e10)
    ax.set_xlabel("velocity dispersion sigma (km/s)")
    ax.set_ylabel("black-hole mass (Msun)")
    ax.set_title("omega Centauri on the galaxies' M-sigma relation")
    ax.legend(loc="upper left", fontsize=6.6)
    pred = ms["predicted"]["kh13"]
    ps.caption(fig, f"sigma_e = {sw:.1f} km/s inside the half-light radius (our LOS profile; the three omega Cen "
                    "points are spread in sigma to keep them apart). The KH13 relation (fitted in I1, extrapolated: "
                    f"dotted) predicts {_sig(pred['M'])} Msun, give or take a factor {10 ** pred['eps']:.1f}. "
                    "omega Cen is thought to be the stripped nucleus of a dwarf galaxy.", y=-0.03)
    return ps.save(fig, _out("fig13_m_sigma"))


FIGURES = {1: fig_core_image, 2: fig_cmd, 3: fig_fast_stars, 4: fig_ring_test, 5: fig_minmass,
           6: fig_kepler, 7: fig_variants, 8: fig_dispersion, 9: fig_chi2, 10: fig_summary,
           11: fig_alternatives, 12: fig_centres, 13: fig_msigma}
NEEDS_CAT = {1, 2, 3, 4, 5}


def main(argv=None) -> list:
    argv = sys.argv[1:] if argv is None else argv
    which = [int(a) for a in argv] if argv else sorted(FIGURES)
    ps.use_style()
    res = _results()
    cat = _cat() if NEEDS_CAT & set(which) else None
    written = []
    for n in which:
        f = FIGURES[n]
        out = f(res, cat) if n in NEEDS_CAT else f(res)
        written += out
        print("  wrote", ", ".join(Path(o).name for o in out), flush=True)
    return written


if __name__ == "__main__":
    main()
