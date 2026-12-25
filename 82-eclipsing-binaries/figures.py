"""Every figure of the project, from the saved results.

    python figures.py            # all of them (needs data/derived from run.py)
    python figures.py 3 7        # only some
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as cfg  # before numpy: it sets one BLAS thread per process
import numpy as np

import eclipse as ec
import literature as lit
from plotstyle import (AQUA, AXIS, BLUE, C1, C2, C3, GRID, INK, INK_SECONDARY, MUTED, ORANGE, SEQ_BLUE,
                       SURFACE, VIOLET, WASH, annotate, caption, halo, lighten, plt, save, use_style)

FIG = cfg.FIGURE_DIR
P1 = lit.MAXTED26["period"][0]
SMALL = dict(fontsize=7.5, color=INK_SECONDARY)
MINUS = "\N{MINUS SIGN}"


def _year(jd):
    return 2000 + (np.asarray(jd) - 2451545.0) / 365.25


def _key(ax, x, y, color, text, *, marker=None, dx=0.018, **kw):
    """A coloured mark with its name in ink beside it (axes coordinates)."""
    ax.plot([x], [y], marker or "s", ms=5, color=color, mec=SURFACE, mew=0.6, transform=ax.transAxes,
            clip_on=False, zorder=6)
    ax.text(x + dx, y, text, transform=ax.transAxes, va="center", ha="left", **{**SMALL, **kw})


# --- 1. One binary, end to end --------------------------------------------------------------------

def fig_weighing(res: dict) -> None:
    import fit_aiphe
    import fit_triple as ft
    import tess
    import triple as tr

    lc, a = res["_lc"], res["ai_phe"]
    best = lc["subset"]["all"]
    fig = plt.figure(figsize=(10.4, 10.6))
    outer = fig.add_gridspec(3, 1, height_ratios=[0.85, 1.75, 1.75], hspace=0.34)

    # (a) one month of TESS
    ax = fig.add_subplot(outer[0])
    s = next(q for q in tess.load("AI Phe") if q.sector == 105)
    y = s.sap / np.nanpercentile(s.sap, 90)
    ax.plot(s.t - 4200, y, ".", ms=1.6, color=INK, rasterized=True)
    ax.set(xlabel="days (one month of TESS, sector 105, June-July 2026)", ylabel="brightness",
           ylim=(0.52, 1.04), title="a  What TESS saw: two unequal dips per orbit of 24.6 days")
    e = {q["label"]: q["t"] - 4200 for q in best["eclipses"]}
    for lab, txt, yy, yt in (("P+86", "primary eclipse: the hotter F star\nhides behind the K star", 0.60, 0.66),
                             ("S+86", "secondary eclipse: the F star\nin front of the K star", 0.81, 0.69)):
        annotate(ax, txt, (e[lab] + 0.05, yy), (e[lab] + 0.9, yt), va="center")

    # (b, c) the eclipses, folded, with the model
    mid = outer[1].subgridspec(1, 2, wspace=0.18)
    for col, (which, name) in enumerate(((1, "primary"), (2, "secondary"))):
        sub = mid[col].subgridspec(2, 1, height_ratios=[3.1, 1], hspace=0.08)
        ax = fig.add_subplot(sub[0])
        ar = fig.add_subplot(sub[1], sharex=ax)
        st = best["stack"][str(which)]
        h, f, r, er = (np.array(st[k]) for k in ("h", "flux", "res", "res_err"))
        x, m = fit_aiphe.model_curve(best, which, 14)
        ax.plot(x, m, color=(C1, C2)[col], lw=2.0, zorder=2)
        ax.plot(h, f, "o", ms=3.4, color=INK, mec=SURFACE, mew=0.5, zorder=3)
        ax.set(xlim=(-12, 12), ylabel="brightness" if col == 0 else "",
               title=f"{'bc'[col]}  {st['eclipses']} {name} eclipses, stacked")
        ax.tick_params(labelbottom=False, bottom=False)
        ax.text(0.5, 0.93, "dots: TESS, 15-minute averages\nline: our two spheres", transform=ax.transAxes,
                ha="center", va="top", **SMALL)
        ar.axhline(0, color=AXIS, lw=0.8)
        ar.errorbar(h, r, er, fmt="o", ms=2.6, color=INK, elinewidth=0.6)
        ar.set(xlabel="hours from the middle of the eclipse", ylim=(-420, 420),
               ylabel="difference\n(millionths)" if col == 0 else "")

    # (d) velocities
    low = outer[2].subgridspec(1, 2, wspace=0.18)
    ax = fig.add_subplot(low[0])
    ar = fig.add_subplot(low[1])
    names, chain, p, ps = ft.posterior()
    d = ft.load_data()
    q = ft.Fit(d).parts(p)
    rv, z = q["model"]["rv"], dict(zip(d.lin, q["zero"]))
    fr = p["M2"] / (p["M1"] + p["M2"])
    pair = (1 - fr) * rv[:, 0] + fr * rv[:, 1]
    ph = lambda t: ((t - tr.T_REF) / P1) % 1.0
    grid = np.linspace(0, 1, 400)
    el = [a["fit"][k][0] for k in ("e1", "omega1", "inc1", "K1", "K2")]
    tp = ec.time_of_periastron(tr.T_REF, P1, el[0], np.radians(el[1]), np.radians(el[2]))
    f, _ = ec.radial_velocity(tr.T_REF + grid * P1, tp, P1, el[0], np.radians(el[1]), 1., 1., 0., 0.)
    ax.plot(grid, el[3] * f, color=C1, lw=1.6)
    ax.plot(grid, -el[4] * f, color=C2, lw=1.6)
    i0, marks = 0, {"HARPS": ("o", 5.2), "UCLES": ("s", 4.2), "CHIRON": ("^", 4.6)}
    rms = {}
    for k in d.inst:
        r = d.rv[k]
        sl = slice(i0, i0 + r.n)
        i0 += r.n
        zp = z["system"] + z.get(f"{k} pair", 0.0)
        ds = z["HARPS stars"] if k == "HARPS" else z[f"{k} stars"]
        fib = np.zeros(r.n)
        if k == "HARPS":
            fib = z["HARPS new fibre"] * (r.t > ft.FIBRE_CHANGE) + z["HARPS EGGS"] * (
                (r.t > ft.EGGS[0] - 1) & (r.t < ft.EGGS[1] + 1))
        for star, v, sg, c, off in ((0, r.v1, -0.5, C1, 0), (1, r.v2, 0.5, C2, -50)):
            clean = v - zp - fib - sg * ds
            mk, ms = marks[k]
            ax.plot(ph(r.t), clean - pair[sl], mk, ms=ms, color=c, mec=SURFACE, mew=0.6, zorder=3)
            if k == "HARPS":
                dv = 1e3 * (clean - rv[sl, star])
                rms[star] = float(np.sqrt(np.mean(dv ** 2)))
                ar.errorbar(_year(r.t), dv + off, 1e3 * (r.s1 if star == 0 else r.s2), fmt="o", ms=5, color=c,
                            elinewidth=0.8, mec=SURFACE, mew=0.6)
    for k, (mk, ms) in marks.items():
        ax.plot([], [], mk, ms=ms, color=MUTED, label={"HARPS": "HARPS (measured by us)", "UCLES": "UCLES",
                                                       "CHIRON": "CHIRON"}[k])
    ax.legend(loc="lower center", fontsize=7.2, ncol=3, handletextpad=0.1, columnspacing=1.0, borderaxespad=0.1)
    ax.text(0.80, 53, "F star", ha="center", va="bottom", fontsize=8.5)
    ax.text(0.80, -52, "K star", ha="center", va="top", fontsize=8.5)
    ax.set(xlabel="fraction of the orbit since primary eclipse", ylabel="speed along our line of sight (km/s)",
           xlim=(0, 1), ylim=(-83, 72), title="d  Speeds of both stars over one orbit")
    ar.axhline(0, color=AXIS, lw=0.8)
    ar.axhline(-50, color=AXIS, lw=0.8)
    ar.text(2011.3, 27, f"F star: scatter {rms[0]:.0f} m/s", **SMALL)
    ar.text(2011.3, -34, f"K star: scatter {rms[1]:.0f} m/s (moved down by 50)", **SMALL)
    ar.set(ylim=(-75, 40), xlabel="year", ylabel="measured - model (m/s)",
           title="e  HARPS against the fitted orbits")
    save(fig, FIG / "01_weighing_ai_phe")


# --- 2. One spectrum, two stars -------------------------------------------------------------------

def fig_spectra(res: dict) -> None:
    import triple as tr

    z = np.load(cfg.DERIVED_DIR / "aiphe_harps.npz")
    lam, tab = z["lam"], z["table"][0]
    lo, hi = 4990.4, 4999.7
    m = (lam >= lo) & (lam <= hi)
    ph = ((z["t"] - tr.T_REF) / P1) % 1.0
    a = res["ai_phe"]["fit"]
    fig = plt.figure(figsize=(10.4, 9.0))
    gs = fig.add_gridspec(3, 1, height_ratios=[0.85, 1.15, 2.4], hspace=0.30)

    ax = fig.add_subplot(gs[0])
    j = int(np.argmin(np.abs(ph - 0.228)))
    ax.plot(lam[m], 1 - z["obs"][j][m], color=INK, lw=0.9)
    ax.set(xlim=(lo, hi), ylim=(0.25, 1.08), ylabel="brightness", title=(
        "a  What HARPS records: the light of both stars in one spectrum"))
    ax.tick_params(labelbottom=False)

    ax = fig.add_subplot(gs[1])
    top = 1.0
    for y, c, name, off in ((z["A"], C1, "F star", 0.0), (z["B"], C2, "K star", -0.62)):
        yy = top - y - np.nanpercentile(top - y[m], 97) + 1.0 + off
        ax.plot(lam[m], yy[m], color=c, lw=1.1)
        ax.text(lo + 0.05, 1.06 + off, name, fontsize=8.5, va="bottom")
    ax.set(xlim=(lo, hi), ylim=(-0.25, 1.2), title="b  The two stars' own spectra, separated from all 36 exposures by our code")
    ax.set_yticks([])
    ax.tick_params(labelbottom=False)

    ax = fig.add_subplot(gs[2])
    o = np.argsort(ph)
    ax.set_facecolor(WASH)
    mid = 0.5 * (ph[o][1:] + ph[o][:-1])
    low = np.concatenate([[ph[o][0] - 0.02], mid])
    up = np.concatenate([mid, [ph[o][-1] + 0.02]])
    share = a["M2"][0] / (a["M1"][0] + a["M2"][0])
    pair = (1 - share) * tab[0] + share * tab[2]                  # the third star's doing: taken out
    for k, q in enumerate(o):
        y0, y1 = max(low[k], ph[q] - 0.02), min(up[k], ph[q] + 0.02)
        row = np.interp(lam[m] * (1 + pair[q] / 299792.458), lam, 1 - z["obs"][q])
        ax.imshow(row[None, :], aspect="auto", extent=(lo, hi, y0, y1), cmap="gray", vmin=0.35, vmax=1.0,
                  interpolation="nearest", zorder=2)
    g = np.linspace(0, 1, 300)
    tp = ec.time_of_periastron(tr.T_REF, P1, a["e1"][0], np.radians(a["omega1"][0]), np.radians(a["inc1"][0]))
    f, _ = ec.radial_velocity(tr.T_REF + g * P1, tp, P1, a["e1"][0], np.radians(a["omega1"][0]), 1., 1., 0., 0.)
    line = 4994.13
    for amp, c in ((a["K1"][0], C1), (-a["K2"][0], C2)):
        ax.plot(line * (1 + amp * f / 299792.458), g, color=c, lw=1.6, zorder=4)
    ax.set(xlim=(lo, hi), ylim=(0, 1), xlabel="wavelength (angstrom; green light)",
           ylabel="fraction of the orbit since primary eclipse",
           title="c  All 36 spectra in orbital order: every dark line is a pair that crosses and parts")
    ax.grid(False)
    ax.text(line, 0.70, "the fitted orbits,\ndrawn on one iron line", ha="center", va="center", fontsize=7.5,
            color=INK, path_effects=halo(2.5), zorder=6)
    save(fig, FIG / "02_two_stars_in_one_spectrum")


# --- 3. Masses, radii, age --------------------------------------------------------------------------

def _track(mass: float, feh: float) -> tuple[np.ndarray, np.ndarray]:
    """Age (Gyr) and radius of a star of given mass, composition interpolated at equal phase."""
    import models

    a, b = (models.mist(g).track(mass, models.ZAMS, models.RGB_TIP) for g in ("metal-poor", "solar"))
    w = (feh + 0.25) / 0.25
    t = np.exp((1 - w) * np.log(a["star_age"]) + w * np.log(b["star_age"]))
    return t / 1e9, 10 ** ((1 - w) * a["log_R"] + w * b["log_R"])


def fig_masses(res: dict) -> None:
    a = res["ai_phe"]
    fig = plt.figure(figsize=(10.4, 7.8))
    gs = fig.add_gridspec(2, 4, height_ratios=[1.0, 1.5], hspace=0.46, wspace=0.10)
    rows = lit.AIPHE_HISTORY + [("this project", {k: a[k] for k in ("M1", "M2", "R1", "R2")})]
    head = {"M1": "F star, mass", "M2": "K star, mass", "R1": "F star, radius", "R2": "K star, radius"}
    for k, (key, title) in enumerate(head.items()):
        ax = fig.add_subplot(gs[0, k])
        c = C1 if key[1] == "1" else C2
        v0 = a[key][0]
        ax.axvline(v0, color=lighten(c, 0.55), lw=1.0, zorder=1)
        for i, (name, v) in enumerate(rows):
            if key not in v:
                continue
            own = name == "this project"
            ax.errorbar(v[key][0], len(rows) - 1 - i, xerr=v[key][1], fmt="o", ms=7 if own else 5.5,
                        color=c if own else MUTED, elinewidth=1.6, mec=SURFACE, mew=0.8, zorder=3)
        ax.set(yticks=range(len(rows)), ylim=(-0.7, len(rows) - 0.4), title=("a  " if k == 0 else "") + title,
               xlabel="solar masses" if key[0] == "M" else "solar radii")
        ax.set_yticklabels([r[0] for r in rows][::-1] if k == 0 else [])
        ax.grid(axis="y", visible=False)
        ax.tick_params(left=False)
        ax.locator_params(axis="x", nbins=3)

    ax = fig.add_subplot(gs[1, :])
    age = {i: a["age_gyr"][f"star{i}"] for i in (1, 2)}
    for i, c, name in ((1, C1, "F star"), (2, C2, "K star")):
        t, r = _track(a[f"M{i}"][0], -0.12)
        k = t < 5.2
        ax.plot(t[k], r[k], color=c, lw=2.0, zorder=3)
        R = a[f"R{i}"][0]
        ax.plot([0, age[i][0]], [R, R], color=lighten(c, 0.35), lw=1.0, zorder=2)
        ax.plot([age[i][0]] * 2, [0.9, R], color=lighten(c, 0.35), lw=1.0, zorder=2)
        ax.plot(age[i][0], R, "o", ms=9, color=c, mec=SURFACE, mew=1.2, zorder=4)
        ax.text(0.08, R + 0.05, f"{name}: measured {R:.3f} solar radii", fontsize=8.5)
    lo = min(age[i][0] - age[i][1] for i in (1, 2))
    hi = max(age[i][0] + age[i][1] for i in (1, 2))
    ax.axvspan(lo, hi, color=WASH, zorder=0)
    ax.text(hi + 0.05, 1.02, f"both reach their size {age[1][0]:.1f}–{age[2][0]:.1f} billion years\nafter birth "
            f"(shaded: errors, ±{age[1][1]:.1f})", va="bottom", **SMALL)
    ax.set(xlim=(0, 6.6), ylim=(0.95, 3.9), xlabel="age (billion years)", ylabel="radius (solar radii)",
           title="b  Two clocks, one age: how the computed stars of these two masses grow")
    save(fig, FIG / "03_masses_radii_age")


# --- 4. The third star ------------------------------------------------------------------------------

def _pair_velocity(p: dict, jd: np.ndarray) -> np.ndarray:
    """Velocity of the pair's centre of mass about that of the triple (km/s, + = receding)."""
    import triple as tr

    s = tr.simulate(p, [], np.zeros(0, int), [], jd)[2]
    return p["m3"] / (p["M1"] + p["M2"] + p["m3"]) * s[:, 11] * tr.KMS


def _star_mean(p: dict, jd: np.ndarray) -> np.ndarray:
    """The same from the two measured velocities; light-travel time makes it wobble by 15 m/s."""
    import triple as tr

    v = tr.simulate(p, [], np.zeros(0, int), jd, [])[1]
    f = p["M2"] / (p["M1"] + p["M2"])
    return (1 - f) * v[:, 0] + f * v[:, 1]


def _gaia_paths(res: dict, d, best: dict, bins: int = 18) -> dict:
    """Gaia's 110 passes as positions: what is left of the pair's motion on the sky after its
    parallax and the best straight line are removed, and the same quantity for every candidate orbit
    (fitted without Gaia; only the straight line is free).

    A pass measures one direction only, so about six passes make one point. The path bends during
    those months, and the passes that measure north are not the ones that measure east; each point is
    therefore the adopted orbit at the mean date plus the average distance of its passes from it."""
    import astrometry as ast
    import fit_triple as ft
    import triple as tr

    g = d.g
    t = ast.year(g.t) - ast.T_ASTRO
    L = np.column_stack([g.sin, g.cos, t * g.sin, t * g.cos])
    W = 1 / d.g_err ** 2
    line = lambda w: np.linalg.solve(L.T @ (L * W[:, None]), L.T @ (W * w))
    f = ft.Fit(d)
    fine = np.linspace(t.min(), t.max(), 240)

    def curve(p):
        x = f.parts(p)["astro"]
        f3 = p["m3"] / (p["M1"] + p["M2"] + p["m3"])

        def wobble(jd):
            s = tr.simulate(p, [], np.zeros(0, int), [], jd)[2]
            e, n = ft.to_sky(s[:, 3], s[:, 4], p["node1"])
            return x[4] * f3 * e, x[4] * f3 * n
        E, N = wobble(g.t)
        c = line(E * g.sin + N * g.cos)
        Ef, Nf = wobble(ast.jd_of(fine + ast.T_ASTRO))
        return Ef - c[0] - c[2] * fine, Nf - c[1] - c[3] * fine

    q = f.parts(best)
    x = q["astro"]
    s = q["model"]["state"][d.sl["gaia"]]
    e, n = ft.to_sky(s[:, 0], s[:, 1], best["node1"])
    w = g.w - x[4] * g.plx - x[5] * (e * g.sin + n * g.cos)
    w = w - L @ line(w)
    f3 = best["m3"] / (best["M1"] + best["M2"] + best["m3"])
    E, N = ft.to_sky(s[:, 3], s[:, 4], best["node1"])
    m = x[4] * f3 * (E * g.sin + N * g.cos)
    w = w - (m - L @ line(m))                                   # now: distance from the adopted orbit
    path = curve(best)
    pts = []
    for k in np.array_split(np.arange(t.size), bins):
        A = np.column_stack([g.sin[k], g.cos[k]])
        C = np.linalg.inv(A.T @ (A * W[k, None]))
        if max(np.diag(C)) > 0.1 ** 2:
            continue                                  # all scans in one direction: no position
        off = C @ (A.T @ (W[k] * w[k])) + [np.interp(t[k].mean(), fine, c) for c in path]
        pts.append((t[k].mean() + ast.T_ASTRO, *off, *np.sqrt(np.diag(C))))
    fam = {k.split(" |")[0]: r for k, r in res["families"].items() if "predict" in k}
    return dict(years=fine + ast.T_ASTRO, points=np.array(pts), curves={k: curve(r["params"]) for k, r in fam.items()},
                chi2={k: r["chi2"]["positions"] for k, r in fam.items()})


def fig_third_star(res: dict) -> None:
    import astrometry as ast
    import fit_triple as ft
    import triple as tr

    names, chain, best, ps = ft.posterior()
    a = res["ai_phe"]
    d = ft.load_data()
    q = ft.Fit(d).parts(best)
    z = dict(zip(d.lin, q["zero"]))
    fr = best["M2"] / (best["M1"] + best["M2"])
    pick = [ps[i] for i in np.random.default_rng(3).integers(0, len(ps), 60)]
    fig = plt.figure(figsize=(10.8, 9.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.35], hspace=0.30, wspace=0.2)

    # (a) the pair's own velocity
    ax = fig.add_subplot(gs[0, :])
    yr = np.unique(np.concatenate([np.arange(1975, 2061, 0.5), np.arange(2009, 2017, 0.04)]))
    jd = ast.jd_of(yr)
    lo, hi = np.percentile([_pair_velocity(p, jd) for p in pick], [16, 84], axis=0)
    ax.fill_between(yr, lo, hi, color=lighten(C3, 0.72), lw=0, zorder=1)
    ax.plot(yr, _pair_velocity(best, jd), color=C3, lw=1.8, zorder=2)
    marks = {"HARPS": ("o", 5.5), "UCLES": ("s", 4.6), "CHIRON": ("^", 5.4)}
    for k in d.inst:
        r = d.rv[k]
        zp = z["system"] + z.get(f"{k} pair", 0.0)
        if k == "HARPS":
            zp = zp + z["HARPS new fibre"] * (r.t > ft.FIBRE_CHANGE) + z["HARPS EGGS"] * (
                (r.t > ft.EGGS[0] - 1) & (r.t < ft.EGGS[1] + 1))
        ds = z["HARPS stars"] if k == "HARPS" else z[f"{k} stars"]
        v = (1 - fr) * (r.v1 + 0.5 * ds) + fr * (r.v2 - 0.5 * ds) - zp
        v += _pair_velocity(best, r.t) - _star_mean(best, r.t)
        ax.plot(_year(r.t), v, marks[k][0], ms=marks[k][1], color=INK, mec=SURFACE, mew=0.6, zorder=4,
                label={"HARPS": "HARPS", "UCLES": "UCLES", "CHIRON": "CHIRON"}[k])
    ax.errorbar(_year(ft.CORAVEL["t"]), ft.CORAVEL["v"] - z["system"] - z["CORAVEL"], 0.05, fmt="D", ms=5, color=INK,
                mec=SURFACE, mew=0.6, zorder=4, label="CORAVEL")
    ax.legend(loc="lower left", ncol=4, handletextpad=0.1, columnspacing=1.2)
    ax.set(xlim=(1976, 2060), xlabel="year", ylabel="velocity of the pair (km/s)",
           title="a  In 2012 something swung the pair around: a third star flew past")
    T3 = a["fit"]["T3"][0]
    annotate(ax, f"closest approach\n{T3:.1f}, {a['fit']['peri3_au'][0]:.1f} AU", (T3 + 0.1, -1.0), (2017.5, 0.75), va="center")

    # (b) Gaia
    g = _gaia_paths(res, d, best)
    sub = gs[1, 0].subgridspec(2, 1, hspace=0.12)
    for i, nm in enumerate(("east", "north")):
        ax = fig.add_subplot(sub[i])
        for k, c in g["curves"].items():
            own = k == "backward A"
            ax.plot(g["years"], c[i], color=C3 if own else MUTED, lw=2.0 if own else 1.2, zorder=3 if own else 2)
        ax.errorbar(g["points"][:, 0], g["points"][:, 1 + i], g["points"][:, 3 + i], fmt="o", ms=5.5, color=INK, mec=SURFACE,
                    mew=0.7, elinewidth=0.8, zorder=5)
        ax.set(ylabel=f"toward {nm} (mas)", xlim=(2014.7, 2020.15))
        if i == 0:
            ax.set_title("b  Four orbits to choose from; Gaia picks one")
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel("year")
    # (c) the orbit
    ax = fig.add_subplot(gs[1, 1])
    plx = q["astro"][4]
    span = ast.jd_of(np.linspace(2012.771 - 46, 2012.771 + 46, 1600))
    def third(p, when=span):
        s = tr.simulate(p, [], np.zeros(0, int), [], when)[2]
        e, n = ft.to_sky(s[:, 3], s[:, 4], p["node1"])
        return -e * plx, -n * plx
    for p in pick[:40]:
        ax.plot(*third(p), color=lighten(C3, 0.75), lw=0.7, zorder=1)
    ax.plot(*third(best), color=C3, lw=1.8, zorder=2)
    ax.plot(0, 0, "o", ms=7, color=INK, mec=SURFACE, mew=0.8, zorder=5)
    ax.text(-9, 0, "eclipsing\npair", va="center", **SMALL)
    for y in (1980, 1990, 2000, 2010, 2020, 2027, 2040, 2050):
        e, n = third(best, ast.jd_of([y]))
        ax.plot(e, n, "o", ms=6, color=C3, mec=SURFACE, mew=0.8, zorder=4)
        ve, vn = np.diff(third(best, ast.jd_of([y - 0.5, y + 0.5])), axis=1)[:, 0]
        r = np.hypot(ve, vn) * np.sign(vn * (e[0] + 50) - ve * (n[0] - 37))     # label on the outer side of the path
        ax.annotate(str(y), (e[0], n[0]), xytext=(e[0] + 17 * vn / r, n[0] - 9 * ve / r), ha="center", va="center",
                    fontsize=7.5, path_effects=halo(2), zorder=6)
    ax.set_aspect("equal")
    ax.set(xlim=(60, -165), ylim=(-95, 160), xlabel="offset toward east (mas)", ylabel="offset toward north (mas)",
           title="c  The third star around the pair, as seen from Earth")
    ax.plot([-60, -60 - 10 * plx], [-80, -80], color=INK, lw=1.4)
    ax.text(-60 - 5 * plx, -76, "10 AU", ha="center", va="bottom", fontsize=7.5)
    print("   chi2 of the four predictions:", {k: round(v) for k, v in g["chi2"].items()})
    save(fig, FIG / "04_third_star")


# --- 5. The third star in the images of 2018 ---------------------------------------------------------

def fig_image(res: dict) -> None:
    from matplotlib.colors import LinearSegmentedColormap, LogNorm

    m = res["image"]
    e0, n0 = -m["separation"] * np.sin(np.radians(m["angle"])), m["separation"] * np.cos(np.radians(m["angle"]))
    fig = plt.figure(figsize=(10.8, 8.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], hspace=0.30, wspace=0.16)
    seq = LinearSegmentedColormap.from_list("b", SEQ_BLUE)
    div = LinearSegmentedColormap.from_list("d", ["#0d366b", BLUE, "#9ec5f4", "#f0efec", "#f5b79b", ORANGE, "#8f3410"])

    def cross(ax, color, dy=-1):
        ax.plot(-e0, n0, "o", ms=15, mfc="none", mec=color, mew=1.5, zorder=6)
        ax.set(xlabel="offset toward east (mas)")
        ax.set_aspect("equal")

    # (a) the pictures as they are
    ax = fig.add_subplot(gs[0, 0])
    q = m["image"]
    x = np.array(q["axis"])
    im = ax.pcolormesh(x, x, np.clip(np.array(q["light"]), 1e-4, None), norm=LogNorm(1e-3, 1), cmap=seq, shading="nearest", rasterized=True)
    cross(ax, INK)
    ax.set(xlim=(150, -150), ylim=(-150, 150), ylabel="offset toward north (mas)",
           title="a  AI Phe in infrared light, 2018")
    ax.annotate("predicted place\nof the third star", (-e0, n0 - 12), xytext=(-55, -122), fontsize=8, color=INK, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", color=INK, lw=0.8, shrinkA=2, shrinkB=2), path_effects=halo(2.5))
    cb = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.02)
    cb.set_label("brightness (peak = 1)")
    cb.outline.set_visible(False)

    # (b) glare removed
    ax = fig.add_subplot(gs[0, 1])
    q = m["map"]
    x = np.array(q["axis"])
    im = ax.pcolormesh(x, x, np.array(q["signal"], float), cmap=div, vmin=-6, vmax=6, shading="nearest", rasterized=True)
    cross(ax, INK)
    ax.text(0, 0, "pair", ha="center", va="center", fontsize=8, color=INK_SECONDARY)
    ax.set(xlim=(120, -120), ylim=(-120, 120), title="b  With the pair's glare removed")
    cb = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.02)
    cb.set_label("signal of a second star there\n(1 = usual scatter among other stars)")
    cb.outline.set_visible(False)

    # (c) round the ring
    ax = fig.add_subplot(gs[1, :])
    a = np.array(m["angles"] + [360.0])
    wrap = lambda v: 100 * np.append(v, v[0])
    lo, hi = (100 * q for q in m["others"]["band95"])
    ax.axhspan(lo, hi, color=WASH, lw=0, zorder=0)
    ax.axhline(0, color=AXIS, lw=0.8, zorder=1)
    for k, n in enumerate(m["nights"]):
        ax.plot(a, wrap(np.array(n["ring"])), color=lighten(C3, 0.55), lw=1.1, zorder=2, label="each of the three nights" if k == 0 else None)
    ax.plot(a, wrap(np.array(m["ring"])), color=C3, lw=2.2, zorder=4, label="their mean")
    ax.axvline(m["angle"], color=INK_SECONDARY, lw=0.9, zorder=1)
    ax.errorbar(m["angle"], 100 * m["contrast"][0], 100 * m["contrast"][1], fmt="o", ms=6, color=INK, mec=SURFACE, mew=0.8, elinewidth=1.3, zorder=6)
    ax.plot(m["angle"], 100 * m["light"]["expected"], "D", ms=6, color=AQUA, mec=SURFACE, mew=0.8, zorder=7)
    ax.text(m["angle"] + 5, 100 * m["light"]["expected"] + 0.02, f"expected from a red dwarf of {res['ai_phe']['m3'][0]:.2f} solar masses: "
            f"{100 * m['light']['expected']:.2f}%", va="bottom", fontsize=8, path_effects=halo(2.5), zorder=8)
    ax.text(m["angle"] + 5, -0.62, "predicted direction", va="center", **SMALL)
    ax.text(356, hi - 0.015, "grey: 95% of the averages of three nights of other stars", ha="right", va="top", **SMALL)
    ax.legend(loc="upper left", ncol=2)
    ax.set(xlim=(0, 360), ylim=(-0.75, 1.0), xlabel=f"direction from the pair, {m['separation']:.0f} mas out (degrees from north through east)",
           ylabel="light of a second star\nthere (% of the pair's)", title="c  All round the pair: one direction stands out")
    ax.set_xticks([0, 45, 90, 135, 180, 225, 270, 315, 360], ["0 (N)", "45", "90 (E)", "135", "180 (S)", "225", "270 (W)", "315", "360 (N)"])
    save(fig, FIG / "05_third_star_image")


# --- 6. The tipping orbit ---------------------------------------------------------------------------

def _hidden(sep: np.ndarray, r_front: float, r_back: float) -> np.ndarray:
    """Share of the back star's disc covered by the front star, centres ``sep`` apart."""
    d, a, b = np.maximum(np.abs(sep), 1e-12), r_front, r_back
    with np.errstate(invalid="ignore"):
        x = np.arccos(np.clip((d ** 2 + b ** 2 - a ** 2) / (2 * d * b), -1, 1))
        y = np.arccos(np.clip((d ** 2 + a ** 2 - b ** 2) / (2 * d * a), -1, 1))
        lens = b ** 2 * (x - np.sin(2 * x) / 2) + a ** 2 * (y - np.sin(2 * y) / 2)
    area = np.where(d >= a + b, 0.0, np.where(d <= abs(a - b), np.pi * min(a, b) ** 2, lens))
    return area / (np.pi * b ** 2)


def fig_tipping(res: dict) -> None:
    from matplotlib.patches import Circle

    f, a = res["future"], res["ai_phe"]
    r1, r2 = a["r1"][0], a["r2"][0]
    years, inc = np.array(f["years"]), np.array(f["inc"])
    es, ec_ = np.array(f["esinw"]), np.array(f["ecosw"])
    b = np.cos(np.radians(inc)) * (1 - es ** 2 - ec_ ** 2)                     # signed, units of a
    b1, b2 = b / (1 + es), b / (1 - es)
    fig = plt.figure(figsize=(10.4, 9.8))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.2, 1.15, 1.25], hspace=0.38)

    # (a) what the primary eclipse looks like
    ax = fig.add_subplot(gs[0])
    ev = f["events"]
    y0, y1 = ev["first eclipses"][1], ev["last primary eclipse"][1]
    shown = [(y0, f"about {round(-y0, -2):,.0f} BC:\nthe first eclipses"), (-4000, "4000 BC"), (0, "2,000 years ago"),
             (2026, "today: just total"), (5000, "AD 5000"), (y1, f"about AD {round(y1, -2):,.0f}:\nthe last ones")]
    for k, (y, lab) in enumerate(shown):
        sep, x0 = float(np.interp(y, years, b1)), 0.262 * k         # below 0 before the orbit was edge-on
        ax.plot([x0 - 0.10, x0 + 0.10], [sep, sep], color=MUTED, lw=0.8, zorder=1)
        ax.add_patch(Circle((x0, sep), r1, fc=lighten(C1, 0.45), ec="none", zorder=2))
        ax.add_patch(Circle((x0, 0), r2, fc=C2, ec="none", zorder=3))
        ax.add_patch(Circle((x0, sep), r1, fc="none", ec=C1, lw=1.5, zorder=4))
        ax.text(x0, -0.152, lab, ha="center", va="top", fontsize=8)
    ax.set_aspect("equal", adjustable="datalim")
    ax.set(xlim=(-0.13, 1.44), ylim=(-0.205, 0.142),
           title="a  Primary eclipse through the ages: the F star (blue outline) passes behind the K star")
    ax.axis("off")

    # (b) the long view
    ax = fig.add_subplot(gs[1])
    ax.plot(years, 100 * _hidden(b1, r2, r1), color=C1, lw=1.8, zorder=3)
    ax.plot(years, 100 * _hidden(b2, r1, r2), color=C2, lw=1.8, zorder=3)
    ax.text(4700, 78, "primary eclipse:\nof the F star", ha="left", va="center", fontsize=8.5)
    ax.text(-350, 27, "secondary eclipse:\nof the K star", ha="center", va="top", fontsize=8.5)
    ax.axvline(2026, color=INK_SECONDARY, lw=0.8)
    ax.text(2150, 110, "today", va="center", **SMALL)
    ax.text(-11700, 110, "(the fine steps are real: see c)", va="center", **SMALL)
    ax.set(xlim=(-12000, 12000), ylim=(0, 118), xlabel="year (negative: BC)", ylabel="share of the disc hidden\nat mid-eclipse (%)",
           title=f"b  Eclipses come and go: this pair lines up with us for some {round(y1 - y0, -3):,.0f} years")
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.xaxis.set_major_formatter(lambda v, _: f"{v:,.0f}".replace("-", MINUS))

    # (c) the last and next centuries
    ax = fig.add_subplot(gs[2])
    t = np.array(f["fine_years"])
    lo, mid, hi = np.array(f["fine_inc_band"])
    ax.fill_between(t, lo, hi, color=lighten(C3, 0.7), lw=0, zorder=1)
    ax.plot(t, f["fine_inc"], color=C3, lw=1.8, zorder=2)
    e, w = a["fit"]["e1"][0], np.radians(a["fit"]["omega1"][0])
    total = np.degrees(np.arccos((r2 - r1) * (1 + e * np.sin(w)) / (1 - e ** 2)))
    ax.axhline(total, color=INK_SECONDARY, lw=0.8)
    ax.text(1902, total + 0.004, "above: primary eclipse total", va="bottom", **SMALL)
    ax.text(1902, total - 0.004, "below: a sliver of the F star stays in view", va="top", **SMALL)
    ax.errorbar(1980, 88.45, 0.05, fmt="s", ms=5, color=MUTED, mec=SURFACE, mew=0.6, elinewidth=1.0, zorder=3)
    ax.text(1983, 88.50, "light curves of 1977–82\n(Andersen et al. 1988)", va="center", **SMALL)
    q = [r for r in res["_lc"]["inclination"] if r["err"] < 0.02]
    ax.errorbar(_year([r["t"] + cfg.BTJD0 for r in q]), [r["inc"] for r in q], [r["err"] for r in q], fmt="o", ms=5,
                color=INK, mec=SURFACE, mew=0.6, elinewidth=0.8, zorder=4)
    ax.text(2029, 88.372, "TESS, 2018–2026", va="bottom", **SMALL)
    P3, T3 = a["fit"]["P3"][0], a["fit"]["T3"][0]
    ax.plot([T3 + k * P3 for k in (-1, 0, 1, 2)], [88.212] * 4, "^", ms=6, color=C3, mec=SURFACE, mew=0.6)
    ax.text(T3 + 2 * P3 + 5, 88.212, "third star at its closest", va="center", **SMALL)
    ax.set(xlim=(1900, 2280), ylim=(88.20, 88.53), xlabel="year", ylabel="tilt of the pair's orbit (degrees)",
           title=f"c  The orbit tips in steps: one kick from the third star every {P3:.0f} years")
    save(fig, FIG / "06_tipping_orbit")


# --- 7. CM Draconis ---------------------------------------------------------------------------------

def fig_cm_dra(res: dict) -> None:
    lc, c = res["_cm"], res["cm_dra"]
    ad = lc["variant"]["adopted"]
    fig = plt.figure(figsize=(10.8, 10.4))
    outer = fig.add_gridspec(2, 1, height_ratios=[1, 1.02], hspace=0.27)
    top = outer[0].subgridspec(1, 2, wspace=0.24)
    low = outer[1].subgridspec(1, 2, wspace=0.52, width_ratios=[1.12, 1])

    # (a) the stacked eclipses
    sub = top[0].subgridspec(2, 1, height_ratios=[3, 1], hspace=0.08)
    ax = fig.add_subplot(sub[0])
    ar = fig.add_subplot(sub[1], sharex=ax)
    for which, col in ((1, C1), (2, C2)):
        st = ad["stack"][str(which)]
        h, f, r, er = (np.array(st[k]) for k in ("h", "flux", "res", "res_err"))
        k = np.abs(h) < 1.15
        h, f, r, er = h[k], f[k], r[k], er[k]
        shift = -1.35 if which == 1 else 1.35
        ax.plot(h + shift, f - r * 1e-6, color=col, lw=2.0, zorder=2)
        ax.plot(h + shift, f, "o", ms=3.4, color=INK, mec=SURFACE, mew=0.5, zorder=3)
        ax.text(shift, 0.495, f"{'primary' if which == 1 else 'secondary'}\n({st['eclipses']} eclipses)", ha="center", va="top",
                **SMALL)
        ar.errorbar(h + shift, r, er, fmt="o", ms=2.6, color=INK, elinewidth=0.6)
    ar.axhline(0, color=AXIS, lw=0.8)
    ax.tick_params(labelbottom=False, bottom=False)
    ax.set(xlim=(-2.6, 2.6), ylim=(0.41, 1.03), ylabel="brightness", title="a  CM Draconis: two red dwarfs, 1.27 days")
    ar.set(ylabel="difference\n(millionths)", xlabel="hours from the middle of each eclipse", ylim=(-1100, 1100))
    ar.set_xticks([-2.35, -1.35, -0.35, 0.35, 1.35, 2.35], [MINUS + "1", "0", "+1", MINUS + "1", "0", "+1"])

    # (b) the masses
    ax = fig.add_subplot(top[1])
    fits = c["velocity_fits"]
    j = [(float(k.split()[2]), v) for k, v in fits.items() if k.startswith("errors") and "," not in k]
    for i, col, nm in ((1, C1, "star A"), (2, C2, "star B")):
        ax.plot([q[0] for q in j], [q[1][f"M{i}"] for q in j], "o-", color=col, ms=6, mec=SURFACE, mew=0.8, lw=1.6, zorder=3)
        for src in (lit.MORALES09, lit.MARTIN24):
            ax.axhline(src[f"M{i}"][0], color=MUTED, lw=1.0, zorder=1)
        ax.text(3.05, lit.MORALES09[f"M{i}"][0] + 0.0004, "Morales et al. 2009", ha="right", va="bottom", **SMALL)
        ax.text(3.05, lit.MARTIN24[f"M{i}"][0] - 0.0004, "Martin et al. 2024", ha="right", va="top", **SMALL)
        ax.text(0.12, j[0][1][f"M{i}"] - 0.0002, nm, fontsize=8.5, va="center")
    ax.set(xlabel="extra error added to every velocity (km/s)", ylabel="mass (solar masses)", xlim=(-0.1, 3.1),
           ylim=(0.2045, 0.2355), title="b  Same velocities, two answers for the mass")

    # (c) the clock
    ax = fig.add_subplot(low[0])
    ck = c["clock"]
    s = np.array(ck["seasons"])
    y, second, sg = s[:, 0] - 2010.0, (s[:, 1] == 2) * 1.0, s[:, 3]
    tt = np.linspace(1973.5, 2025.5, 300)
    yy = tt - 2010.0
    geo = 0.5 * ck["expected_slowdown"] * cfg.YEAR
    A = np.column_stack([np.ones(y.size), y, second, second * y])
    x = np.linalg.lstsq(A / sg[:, None], (s[:, 2] - geo * y ** 2) / sg, rcond=None)[0]
    k = ck["coeff"]
    for w, col, mk in ((0, C1, "o"), (1, C2, "s")):
        m = second == w
        ax.plot(tt, x[0] + x[1] * yy + w * (x[2] + x[3] * yy) + geo * yy ** 2, color=MUTED, lw=1.2, zorder=1)
        ax.plot(tt, k[0] + k[1] * yy + w * (k[2] + k[3] * yy) + 0.5 * k[4] * yy ** 2, color=col, lw=1.8, zorder=2)
        ax.errorbar(s[m, 0], s[m, 2], s[m, 3], fmt=mk, ms=5.4, color=col, mec=SURFACE, mew=0.7, elinewidth=0.8, zorder=3)
    ax.axhline(0, color=AXIS, lw=0.8, zorder=0)
    ax.text(1990, 48, "secondary eclipses", ha="left", fontsize=8.5)
    ax.text(1974.5, -10, "primary eclipses", ha="left", fontsize=8.5)
    ax.text(2025.5, 92, "grey: a steady clock that only\nseems to slow down, because\nit crosses our sky", ha="right", va="top", **SMALL)
    ax.set(xlabel="year", ylabel=f"eclipse late (+) or early ({MINUS}), seconds", ylim=(-24, 95), xlim=(1973, 2026),
           title="c  Half a century of eclipses, timed")

    # (d) e sin(omega)
    ax = fig.add_subplot(low[1])
    t = c["turning"]
    f = c["forced"]
    pub = lambda q: (q["e"][0] * np.sin(np.radians(q["omega"][0])), q["e"][1])
    rows = [("Morales et al. 2009", *pub(lit.MORALES09), MUTED), ("Martin et al. 2024", *pub(lit.MARTIN24), MUTED),
            ("Kalomeni & Yakut 2025", *pub(lit.KALOMENI25), MUTED),
            ("velocities alone (ours)", *t["esinw_velocities"], INK),
            ("TESS, each star its own\nedge darkening (ours)", None, None, INK),
            ("TESS, one law for the\nnear-twins (ours)", *t["esinw_light_curves"], INK),
            ("needed, if the ellipse turns\nas fast as theory says", *t["esinw_needed"], C3)]
    for i, (nm, v, e, col) in enumerate(rows):
        yv = len(rows) - 1 - i
        if v is None:
            ax.plot([-0.005, 0.005], [yv, yv], color=INK, lw=5, alpha=0.25, solid_capstyle="butt")
            ax.text(-0.0022, yv + 0.2, "all of this fits", ha="center", va="bottom", **SMALL)
            continue
        ax.errorbar(1e0 * v, yv, xerr=e, fmt="o", ms=7, color=col, mec=SURFACE, mew=0.8, elinewidth=1.6, zorder=3)
    ax.axvline(t["esinw_needed"][0], color=lighten(C3, 0.6), lw=1.0, zorder=1)
    ax.set_yticks(range(len(rows)), [r[0] for r in rows][::-1])
    ax.set(xlim=(-0.0062, 0.0074), ylim=(-0.6, len(rows) - 0.4), xlabel="e sin ω (how unequal the two\neclipses' lengths are)")
    ax.set_title("d  The number behind the “slow ellipse” puzzle", x=-0.62)
    ax.grid(axis="y", visible=False)
    ax.tick_params(left=False)
    ax.set_xticks([-0.005, 0, 0.005], [MINUS + "0.005", "0", "0.005"])
    save(fig, FIG / "07_cm_draconis")


# --- 8. Mass, brightness, size ----------------------------------------------------------------------

AGES = ((1e8, "0.1"), (1e9, "1"), (4.6e9, "4.6"), (1e10, "10"))
AGE_COLORS = [SEQ_BLUE[2], SEQ_BLUE[3], SEQ_BLUE[5], SEQ_BLUE[7]]


def _own(ax, res: dict, key: str) -> None:
    """Our two systems, on top of everything."""
    a, c = res["ai_phe"], res["cm_dra"]
    for sys_, col in (("a", (C1, C2)), ("c", (C1, C2))):
        for i in (1, 2):
            if sys_ == "a":
                M, y = a[f"M{i}"][0], a[f"{'L' if key == 'L' else 'R'}{i}"][0]
            else:
                M, R = c[f"M{i}"][0], c[f"R{i}"][0]
                T = lit.MORALES09[f"teff{i}"][0]
                y = R if key == "R" else R ** 2 * (T / cfg.TEFF_SUN) ** 4
            ax.plot(M, y, "o", ms=8, color=col[i - 1], mec=SURFACE, mew=1.2, zorder=8)


def fig_relations(res: dict) -> None:
    import models
    import relations as rel

    s = rel.debcat()
    L = rel.luminosity(s)[0]
    ms, poor = rel.main_sequence(s), s.feh < rel.METAL_POOR
    M, R, Lum = 10 ** s.logM, 10 ** s.logR, 10 ** L
    mist = models.mist("solar")
    tab = res["relations"]["mass_luminosity"]
    fig = plt.figure(figsize=(10.8, 10.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.75, 1], hspace=0.27, wspace=0.2)
    for col, (y, key, ylab, title) in enumerate((
            (Lum, "L", "luminosity (Suns)", "a  Mass decides brightness"),
            (R, "R", "radius (Suns)", "b  ...and, less strictly, size"))):
        ax = fig.add_subplot(gs[0, col])
        ax.plot(M[~ms], y[~ms], ".", ms=4, color=lighten(MUTED, 0.45), zorder=2)
        ax.plot(M[ms & ~poor], y[ms & ~poor], ".", ms=5, color=MUTED, zorder=3)
        ax.plot(M[ms & poor], y[ms & poor], "o", ms=5, mfc="none", mec=AQUA, mew=1.3, zorder=4)
        for (age, lab), c in zip(AGES, AGE_COLORS):
            q = mist.isochrone(age, models.ZAMS, models.TAMS)
            yy = 10 ** q["log_L"] if key == "L" else 10 ** q["log_R"]
            ax.plot(q["mass"], yy, color=c, lw=2.0, zorder=5)
            end = np.argmax(q["mass"])
            ax.annotate(lab, (q["mass"][end], yy[end]), xytext=(-4, 5), textcoords="offset points", ha="right",
                        fontsize=8, path_effects=halo(2.5), zorder=9)
        ax.plot(1, 1, marker="o", ms=9, mfc=SURFACE, mec=INK, mew=1.2, zorder=9)
        ax.plot(1, 1, marker="o", ms=2.6, color=INK, zorder=10)
        ax.annotate("Sun", (1, 1), xytext=(9, -9), textcoords="offset points", fontsize=8, path_effects=halo(2.5), zorder=9)
        _own(ax, res, key)
        ax.set(xscale="log", yscale="log", xlim=(0.085, 45), xlabel="mass (Suns)", ylabel=ylab, title=title)
        ax.set_xticks([0.1, 0.3, 1, 3, 10, 30], ["0.1", "0.3", "1", "3", "10", "30"])
        ax.minorticks_off()
        if key == "L":
            ax.set(ylim=(3e-4, 2e6))
            ax.annotate("CM Dra", (0.23, 0.0048), xytext=(8, -10), textcoords="offset points", fontsize=8, zorder=9)
            annotate(ax, "AI Phe", (1.27, 4.6), (2.9, 1.3), fontsize=8, color=INK, zorder=9)
            y0 = 0.965
            for mk, c, t in ((".", MUTED, "weighed stars on the main sequence"),
                             (".", lighten(MUTED, 0.45), "giants, subgiants, newborn stars"),
                             ("o", AQUA, "metal-poor stars")):
                ax.plot([0.035], [y0], mk, ms=8 if mk == "." else 5, mfc="none" if mk == "o" else c, mec=c, mew=1.3,
                        transform=ax.transAxes)
                ax.text(0.065, y0, t, transform=ax.transAxes, va="center", **SMALL)
                y0 -= 0.042
            ax.plot([0.02, 0.05], [y0, y0], color=AGE_COLORS[2], lw=2, transform=ax.transAxes)
            ax.text(0.065, y0, "computed stars, age in billion years", transform=ax.transAxes, va="center", **SMALL)
        else:
            ax.set(ylim=(0.09, 60))
            ax.set_yticks([0.1, 0.3, 1, 3, 10, 30], ["0.1", "0.3", "1", "3", "10", "30"])
            ax.annotate("AI Phe", (1.24, 2.93), xytext=(-9, 4), textcoords="offset points", ha="right", fontsize=8,
                        path_effects=halo(2.5), zorder=9)
            ax.annotate("CM Dra", (0.23, 0.25), xytext=(-9, 5), textcoords="offset points", ha="right", fontsize=8,
                        path_effects=halo(2.5), zorder=9)

    # (c) the slope
    ax = fig.add_subplot(gs[1, :])
    for q, e in zip(tab, lit.EKER18_MLR):
        ax.fill_between([e[0], e[1]], e[2] - e[3], e[2] + e[3], color=WASH, lw=0, zorder=1)
        ax.plot([e[0], e[1]], [e[2]] * 2, color=MUTED, lw=1.6, zorder=2)
        x = np.sqrt(q["lo"] * q["hi"])
        ax.plot([q["lo"], q["hi"]], [q["a"]] * 2, color=INK, lw=2.0, zorder=3)
        ax.errorbar(x, q["a"], q["a_err"], fmt="o", ms=7, color=INK, mec=SURFACE, mew=0.8, elinewidth=1.4, zorder=4)
        ax.annotate(f"{q['a']:.1f}", (x, max(q["a"] + q["a_err"], e[2] + e[3])), xytext=(0, 4), textcoords="offset points",
                    ha="center", va="bottom", fontsize=8.5, zorder=5)
    ax.set(xscale="log", xlim=(0.16, 34), ylim=(1.2, 6.8), xlabel="mass (Suns)", ylabel="exponent p in L ∝ M$^p$",
           title="c  How steeply? Not one power law but six")
    ax.set_xticks([0.2, 0.45, 0.72, 1.05, 2.4, 7, 31], ["0.2", "0.45", "0.72", "1.05", "2.4", "7", "31"])
    ax.minorticks_off()
    ax.plot([0.60, 0.63], [0.93, 0.93], color=INK, lw=2, transform=ax.transAxes)
    n = sum(q["n"] for q in tab)
    ax.text(0.64, 0.93, f"this project ({n} stars)", transform=ax.transAxes, va="center", **SMALL)
    ax.plot([0.60, 0.63], [0.85, 0.85], color=MUTED, lw=1.6, transform=ax.transAxes)
    ax.text(0.64, 0.85, "Eker et al. 2018 (509 stars; band: errors)", transform=ax.transAxes, va="center", **SMALL)
    save(fig, FIG / "08_mass_luminosity_radius")


# --- 9. How long stars live -------------------------------------------------------------------------

def fig_lifetimes(res: dict) -> None:
    import relations as rel

    s = rel.debcat()
    tab = res["relations"]["mass_luminosity"]
    clock = rel.fuel_clock(s, tab)
    f = rel.lifetimes()
    k = (f["mass"] >= 0.1) & (f["mass"] <= 32)
    M, life, burnt, whole = f["mass"][k], f["life"][k] / 1e9, f["burnt"][k], f["exhausted"][k]
    fig = plt.figure(figsize=(10.6, 6.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.45, 1], hspace=0.42, wspace=0.22)
    ax = fig.add_subplot(gs[:, 0])
    ax.plot(10 ** clock["logM"], 10 ** clock["log_t"] / 1e9, ".", ms=4.5, color=lighten(MUTED, 0.3), zorder=2)
    ax.plot(M, life, color=BLUE, lw=2.2, zorder=4)
    x = np.array([0.3, 40])
    ax.plot(x, 10 * x ** -2.5, color=INK, lw=1.0, ls=(0, (5, 4)), zorder=3)
    ax.axhline(13.8, color=INK_SECONDARY, lw=0.8, zorder=1)
    ax.text(38, 15.5, "age of the Universe", ha="right", va="bottom", **SMALL)
    ax.plot(1, np.interp(1, M, life), "o", ms=8, mfc=SURFACE, mec=INK, mew=1.2, zorder=6)
    ax.annotate("Sun: 10 billion years", (1, np.interp(1, M, life)), xytext=(11, -5), textcoords="offset points", fontsize=8.5,
                path_effects=halo(2.5), zorder=7)
    for m, dx, dy in ((0.3, 8, 2), (2, 9, 4), (10, 8, 4)):
        y = float(np.interp(m, M, life))
        ax.plot(m, y, "o", ms=6, color=BLUE, mec=SURFACE, mew=1, zorder=6)
        t = f"{y:,.0f} billion yr" if y > 20 else (f"{y:.1f} billion yr" if y > 0.5 else f"{1000 * y:.0f} million yr")
        sep = "\n" if m == 10 else " "
        ax.annotate(f"{m:g} Suns:{sep}{t}", (m, y), xytext=(dx, dy), textcoords="offset points", fontsize=8, zorder=7,
                    path_effects=halo(2.5))
    ax.set(xscale="log", yscale="log", xlim=(0.095, 40), ylim=(2e-3, 1.2e4), xlabel="mass (Suns)",
           ylabel="life on the main sequence (billion years)", title="a  Heavy stars burn out fast")
    ax.set_xticks([0.1, 0.3, 1, 3, 10, 30], ["0.1", "0.3", "1", "3", "10", "30"])
    ax.minorticks_off()
    for yy, kind, c, t in ((0.20, "line", BLUE, "computed stars (MIST)"), (0.155, "dash", INK, "the textbook rule, 10 × M$^{-2.5}$"),
                           (0.11, "dot", lighten(MUTED, 0.3), "each weighed star: 10 × M / L")):
        if kind == "dot":
            ax.plot([0.055], [yy], ".", ms=8, color=c, transform=ax.transAxes)
        else:
            ax.plot([0.03, 0.08], [yy, yy], color=c, lw=2.2 if kind == "line" else 1.0,
                    ls="-" if kind == "line" else (0, (5, 4)), transform=ax.transAxes)
        ax.text(0.095, yy, t, transform=ax.transAxes, va="center", **SMALL)

    # Two pieces: red dwarfs up to 0.6 Suns are followed until 1% hydrogen is left in the centre, the rest to
    # the end. Nothing is fitted or drawn across the gap.
    parts = [np.flatnonzero(~whole), np.flatnonzero(whole)]
    ax = fig.add_subplot(gs[0, 1])
    for p in parts:
        x = np.log10(M[p])
        grid = np.linspace(x[0] + 0.03, x[-1] - 0.03, 160)
        slope = [np.polyfit(x, np.log10(life[p]), 1, w=np.exp(-0.25 * ((x - g) / 0.06) ** 2))[0] for g in grid]
        ax.plot(10 ** grid, slope, color=BLUE, lw=2.0)
    ax.axhline(-2.5, color=INK, lw=1.0, ls=(0, (5, 4)))
    ax.text(31, -2.56, "textbook: \u22122.5", ha="right", va="top", **SMALL)
    ax.set(xscale="log", xlim=(0.095, 34), ylabel="exponent q in life ∝ M$^{q}$", title="b  The rule is only an average")
    ax.set_xticks([0.1, 0.3, 1, 3, 10, 30], ["0.1", "0.3", "1", "3", "10", "30"])
    ax.minorticks_off()
    ax = fig.add_subplot(gs[1, 1])
    for p in parts:
        ax.plot(M[p], 100 * burnt[p], color=BLUE, lw=2.0)
    ax.plot(1, 100 * np.interp(1, M[whole], burnt[whole]), "o", ms=8, mfc=SURFACE, mec=INK, mew=1.2, zorder=6)
    ax.annotate("Sun", (1, 100 * np.interp(1, M[whole], burnt[whole])), xytext=(0, 9), textcoords="offset points", ha="center",
                fontsize=8.5)
    ax.annotate("stirred through\nand through", (0.125, 76), xytext=(8, 0), textcoords="offset points", va="center", **SMALL)
    ax.annotate("large stirred cores", (17, 36), xytext=(-6, 5), textcoords="offset points", ha="right", **SMALL)
    ax.set(xscale="log", xlim=(0.095, 34), ylim=(0, 92), xlabel="mass (Suns)", ylabel="hydrogen burnt (%)",
           title="c  Who uses the fuel well?")
    ax.set_xticks([0.1, 0.3, 1, 3, 10, 30], ["0.1", "0.3", "1", "3", "10", "30"])
    ax.minorticks_off()
    save(fig, FIG / "09_lifetimes")


# --- 10. Swollen red dwarfs --------------------------------------------------------------------------

def fig_swollen(res: dict) -> None:
    import models
    import relations as rel

    s = rel.debcat()
    q = rel.inflation(s)
    near = ~(q["feh"] < rel.METAL_POOR)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.8, 5.4), gridspec_kw=dict(wspace=0.2))
    m = np.linspace(0.105, 0.8, 120)
    ms = rel.main_sequence(s) & (s.logM < np.log10(0.8)) & ~(s.feh < rel.METAL_POOR)
    M, R = 10 ** s.logM[ms], 10 ** s.logR[ms]
    a1.errorbar(M, R, R * s.logRe[ms] * np.log(10), M * s.logMe[ms] * np.log(10), fmt="o", ms=4.5, color=MUTED, mec=SURFACE,
                mew=0.6, elinewidth=0.8, zorder=2)
    a1.plot(m, 10 ** rel.model_radius(m), color=BLUE, lw=2.0, zorder=3)
    a1.plot(m, 10 ** rel.model_radius(m, which="bhac"), color=ORANGE, lw=2.0, zorder=3)
    c = res["cm_dra"]
    for i in (1, 2):
        a1.plot(c[f"M{i}"][0], c[f"R{i}"][0], "o", ms=7.5, color=INK, mec=SURFACE, mew=1.0, zorder=5)
    annotate(a1, "CM Dra", (0.218, 0.247), (0.105, 0.33), fontsize=8.5, color=INK, zorder=6)
    a1.set(xlim=(0.08, 0.82), ylim=(0.08, 0.88), xlabel="mass (Suns)", ylabel="radius (Suns)",
           title="a  Most red dwarfs are larger than computed")
    for y, col, t in ((0.95, BLUE, "computed, MIST (5 billion years)"), (0.90, ORANGE, "computed, BHAC15 (5 billion years)")):
        a1.plot([0.03, 0.08], [y, y], color=col, lw=2, transform=a1.transAxes)
        a1.text(0.095, y, t, transform=a1.transAxes, va="center", **SMALL)
    P, y, k = q["period"], 100 * q["mist"], near & np.isfinite(q["mist"])
    a2.axhline(0, color=AXIS, lw=1.0, zorder=1)
    a2.plot(P[k], y[k], "o", ms=5.5, color=MUTED, mec=SURFACE, mew=0.6, zorder=2)
    edges = [0.15, 0.6, 1.5, 4, 12, 75]
    for lo, hi in zip(edges[:-1], edges[1:]):
        w = k & (P >= lo) & (P < hi)
        if w.sum() > 4:
            med = np.median(y[w])
            a2.plot([lo, hi], [med, med], color=INK, lw=2.2, zorder=4)
            a2.text(np.sqrt(lo * hi), 26.1, f"{med:+.0f}%", ha="center", va="center", fontsize=9)
            print(f"   {lo}-{hi} d: median {med:+.1f}% of {w.sum()}")
    a2.set(xscale="log", xlim=(0.15, 75), ylim=(-8.8, 27.3), xlabel="orbital period (days)", ylabel="radius against the MIST model (%)",
           title="b  The closer the pair, the larger its stars")
    a2.set_xticks([0.2, 0.5, 1, 2, 5, 10, 20, 50], ["0.2", "0.5", "1", "2", "5", "10", "20", "50"])
    a2.minorticks_off()
    a2.text(0.02, 0.03, "black bars and the numbers on top:\nthe median of each group", transform=a2.transAxes, va="bottom", **SMALL)
    save(fig, FIG / "10_swollen_red_dwarfs")


# --- 11. Gaia's two million --------------------------------------------------------------------------

def fig_gaia(res: dict) -> None:
    import population as pop
    from matplotlib.colors import LinearSegmentedColormap, LogNorm

    cmap = LinearSegmentedColormap.from_list("b9", SEQ_BLUE)
    fig = plt.figure(figsize=(10.4, 9.0))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.35, 1], hspace=0.27)
    ax = fig.add_subplot(gs[0])
    im = pop.galactic_image(pop.sky("dr4"), 1600)
    im = np.where(im <= 0, 0.5, im)
    h = ax.imshow(im, extent=(-2 * np.sqrt(2), 2 * np.sqrt(2), -np.sqrt(2), np.sqrt(2)), cmap=cmap,
                  norm=LogNorm(1, 3000), interpolation="nearest")
    t = np.linspace(0, 2 * np.pi, 400)
    ax.plot(2 * np.sqrt(2) * np.cos(t), np.sqrt(2) * np.sin(t), color=AXIS, lw=0.8)
    ax.axis("off")
    ax.set_title(f"a  {res['population']['dr4']['n'] / 1e6:.1f} million eclipsing-binary candidates in Gaia DR4, "
                 "in Galactic coordinates")
    from astropy import units as u
    from astropy.coordinates import SkyCoord
    marks = {n: (cfg.SYSTEMS[n]["ra"], cfg.SYSTEMS[n]["dec"], 0.07) for n in ("AI Phe", "CM Dra")}
    marks |= {"Large Magellanic Cloud": (80.9, -69.8, 0.15), "Small Magellanic Cloud": (13.2, -72.8, -0.1)}
    for n, (ra, dec, dx) in marks.items():
        g = SkyCoord(ra * u.deg, dec * u.deg).galactic
        th = g.b.rad
        for _ in range(60):
            th -= (2 * th + np.sin(2 * th) - np.pi * np.sin(g.b.rad)) / (2 + 2 * np.cos(2 * th))
        lon = (g.l.wrap_at(180 * u.deg)).rad
        x, y = -2 * np.sqrt(2) / np.pi * lon * np.cos(th), np.sqrt(2) * np.sin(th)
        if "Cloud" not in n:
            ax.plot(x, y, "o", ms=8, mfc="none", mec=INK, mew=1.4)
        ax.text(x + dx, y, n, va="center", ha="left" if dx > 0 else "right", fontsize=8.5, path_effects=halo(2.5))
    cb = fig.colorbar(h, ax=ax, orientation="horizontal", fraction=0.035, pad=0.02, aspect=45)
    cb.set_label("candidates per square degree")
    cb.outline.set_visible(False)
    cb.set_ticks([1, 10, 100, 1000], labels=["1", "10", "100", "1,000"])
    ax = fig.add_subplot(gs[1])
    for r, c, lw, lab in (("dr3", MUTED, 1.6, "DR3 (June 2022)"), ("dr4", BLUE, 2.0, "DR4 (December 2026)")):
        e, n = pop.periods(r)
        ax.step(10 ** e, n, where="post", color=c, lw=lw, label=lab)
    ax.set(xscale="log", yscale="log", xlim=(0.18, 1500), ylim=(1, 1.4e5), xlabel="orbital period (days)",
           ylabel="candidates per bin (0.02 in log P)", title="b  More than half have periods below half a day")
    ax.set_xticks([0.2, 0.5, 1, 2, 5, 10, 30, 100, 300, 1000], ["0.2", "0.5", "1", "2", "5", "10", "30", "100", "300", "1,000"])
    ax.minorticks_off()
    ax.legend(loc="upper right", fontsize=8)
    for n, P in (("CM Dra", 1.268), ("AI Phe", 24.59)):
        ax.plot([P, P], [1, 2.2], color=INK, lw=1.4)
        ax.text(P * 1.04, 1.5, n, fontsize=8, va="center", path_effects=halo(2.5))
    save(fig, FIG / "11_gaia_eclipsing_binaries")


ALL = {1: fig_weighing, 2: fig_spectra, 3: fig_masses, 4: fig_third_star, 5: fig_image, 6: fig_tipping, 7: fig_cm_dra,
       8: fig_relations, 9: fig_lifetimes, 10: fig_swollen, 11: fig_gaia}


def make_all(res: dict, which: list[int] | None = None) -> None:
    use_style()
    for k, fn in ALL.items():
        if which and k not in which:
            continue
        fn(res)
        print(f"  figure {k}: {fn.__name__}", flush=True)


if __name__ == "__main__":
    import warnings

    warnings.filterwarnings("ignore", category=RuntimeWarning)
    import run
    make_all(run.analyse(), [int(x) for x in sys.argv[1:]] or None)
