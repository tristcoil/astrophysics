"""Every figure of the project. ``python figures.py 01 04`` draws only those numbers."""

from __future__ import annotations

import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import plotstyle as S  # noqa: E402
import sizemass as Z  # noqa: E402

FIG = C.PROJECT_DIR / "figures" if hasattr(C, "PROJECT_DIR") else Path(__file__).resolve().parent / "figures"
NIGHT, NIGHT_INK, NIGHT_SOFT = "#0d0d0f", "#f2f1ed", "#a9a7a0"


def out(name: str) -> str:
    FIG.mkdir(exist_ok=True)
    return str(FIG / name)


def age(z: float) -> float:
    return float(Z.COSMO.age(z).value)


# --- 01: the family tree -----------------------------------------------------------------------------

def fig01_family_tree():
    import familytree as T
    d = T.select()
    stages = sorted(T.STAGES, reverse=True)
    n, rows = T.PER_STAGE, len(stages)
    panel, gap, label, top, bottom, side = 1.72, 0.05, 1.95, 1.0, 0.42, 0.12                   # inches
    w, h = side + label + n * (panel + gap) + side, top + rows * (panel + gap) + bottom
    fig = plt.figure(figsize=(w, h), facecolor=NIGHT)
    for i, z in enumerate(stages):
        gal = list(d[d.stage == z].itertuples())
        pics = T.colour([T.frame(r, T.STAGES[z][1]) for r in gal])
        y = h - top - (i + 1) * (panel + gap)
        for j, pic in enumerate(pics):
            ax = fig.add_axes([(side + label + j * (panel + gap)) / w, y / h, panel / w, panel / h])
            ax.imshow(pic, origin="lower", interpolation="lanczos")
            ax.set_axis_off()
            if i == rows - 1 and j == 0:
                k = 10 / T.KPC * T.NPIX
                ax.plot([16, 16 + k], [16, 16], color=NIGHT_INK, lw=2, solid_capstyle="butt")
                ax.text(16, 26, "10 kpc", color=NIGHT_INK, fontsize=8)
        m = 10 ** gal[0].logm_target
        e = int(np.floor(np.log10(m)))
        x, yc = side / w, (y + panel) / h
        line = 1 / h
        fig.text(x, yc - 0.20 * line, f"z = {z:g}", color=NIGHT_INK, fontsize=17, weight="bold", va="center")
        fig.text(x, yc - 0.53 * line, f"{age(z):.1f} billion years", color=NIGHT_INK, fontsize=9.5, va="center")
        fig.text(x, yc - 0.70 * line, "after the Big Bang", color=NIGHT_INK, fontsize=9.5, va="center")
        fig.text(x, yc - 0.98 * line, rf"{m / 10 ** e:.0f} $\times$ 10$^{{{e}}}$ solar masses", color=NIGHT_SOFT, fontsize=9, va="center")
        fig.text(x, yc - 1.15 * line, f"{100 * m / 10 ** 10.7:.0f}% of today's", color=NIGHT_SOFT, fontsize=9, va="center")
        cams = [("Hubble " if b in ("F814W", "F606W") else "JWST ") + b for b in T.STAGES[z][1]]
        for k, c in enumerate(cams):
            fig.text(x, yc - (1.38 + 0.12 * k) * line, c, color=NIGHT_SOFT, fontsize=6.8, va="center")
    fig.text(side / w, 1 - 0.30 / h, "The Milky Way's family tree", color=NIGHT_INK, fontsize=22, weight="bold", va="center")
    fig.text(side / w, 1 - 0.68 / h, "Star-forming galaxies with the mass our own should have had at that time, drawn at random. "
             "Every frame is 30 kpc (98,000 light-years) wide and shows the same visible light as it left the galaxy.",
             color=NIGHT_SOFT, fontsize=10, va="center")
    fig.text(side / w, 0.2 / h, "Red, green and blue are about 0.72, 0.55 and 0.42 micron in each galaxy's own frame. "
             "Brightness is scaled row by row.", color=NIGHT_SOFT, fontsize=8, va="center")
    fig.savefig(out("01_family_tree.png"), dpi=125, facecolor=NIGHT, bbox_inches=None)
    plt.close(fig)


# --- 02: how a galaxy is measured -------------------------------------------------------------------------

FIT_EXAMPLES = ((64603, "a spiral"), (49937, "a disc seen from the side"), (None, "a dead, round galaxy"), (45074, "a clumpy galaxy"))


def _stretch(im, sigma, top):
    return np.arcsinh(np.maximum(im, -2 * sigma) / (2 * sigma)) / np.arcsinh(top / (2 * sigma))


def fig02_how_it_works():
    import catalogs as K
    import faraway as W
    import measure as Me
    import restframe as F
    s = K.sample(9.0).set_index("id")
    f = F.ours("F200W")
    d = K.ceers()
    cat = d.x.to_numpy(), d.y.to_numpy()
    quiet = s[s.quiescent & (s.z > 1) & (s.z < 1.6)].join(f[["n", "q", "good", "mag"]])
    quiet = quiet[quiet.good & (quiet.n > 3.5) & (quiet.n < 5.5) & (quiet.q > 0.7)].sort_values("mag").index[1]
    ids = [(i or quiet, n) for i, n in FIT_EXAMPLES]
    fig = plt.figure(figsize=(10.4, 6.3))
    grid = fig.add_gridspec(4, 3, left=0.105, right=0.475, top=0.90, bottom=0.03, wspace=0.03, hspace=0.05)
    div = matplotlib.colors.LinearSegmentedColormap.from_list("d", ["#184f95", "#6da7ec", "#f0efec", "#f0986b", "#b5441a"])
    for i, (g, name) in enumerate(ids):
        r = Me.measure("F200W", float(s.x[g]), float(s.y[g]), *cat, W._psf("F200W"), Me.electrons_per_unit("F200W"), keep_images=True)
        p = r["stamp"]
        c, h = p["half"], int(np.clip(4.2 * r["re"] / 0.04, 22, p["half"]))
        cut = slice(c - h, c + h + 1), slice(c - h, c + h + 1)
        data, model = np.where(p["bad"], 0, p["img"])[cut], r["model"][cut]
        top = np.percentile(data, 99.7)
        for j, (im, title) in enumerate(((data, "galaxy"), (model, "model"), (data - model, "difference"))):
            ax = fig.add_subplot(grid[i, j])
            if j < 2:
                ax.imshow(_stretch(im, p["sigma"], top), cmap="gray", vmin=0, vmax=1)
            else:
                ax.imshow(im / p["sigma"], cmap=div, vmin=-15, vmax=15)
            ax.set_xticks([])
            ax.set_yticks([])
            ax.grid(False)
            for sp in ax.spines.values():
                sp.set_visible(False)
            if i == 0:
                ax.set_title(title, fontsize=9.5, loc="center", weight="normal")
            if j == 0:
                kpc = r["re"] * float(Z.kpc_per_arcsec(s.z[g]))
                ax.set_ylabel(f"{name}\nz = {s.z[g]:.2f}\n$R_e$ = {kpc:.1f} kpc\n$n$ = {r['n']:.1f},  $q$ = {r['q']:.2f}", rotation=0, ha="right",
                              va="center", fontsize=8, color=S.INK_SECONDARY, labelpad=5)
    fig.text(0.012, 0.965, "One smooth ellipse per galaxy, blurred like the telescope blurs", fontsize=10.5, weight="bold", va="center")
    right = fig.add_gridspec(2, 1, left=0.60, right=0.985, top=0.90, bottom=0.085, hspace=0.42)
    # sizes against the CEERS team's
    g = F.galfit("F200W", s.reset_index())
    j = f.join(g.add_suffix("_lit"), how="inner")
    j = j[j.good & j.good_lit]
    ax = fig.add_subplot(right[0])
    cm = matplotlib.colors.LinearSegmentedColormap.from_list("b", S.SEQ_BLUE)
    ax.hexbin(j.lre_lit, j.lre, gridsize=70, bins="log", cmap=cm, mincnt=1, extent=(-1.6, 0.35, -1.6, 0.35), linewidths=0)
    ax.plot([-1.6, 0.35], [-1.6, 0.35], color=S.INK, lw=1, ls=(0, (5, 3)))
    ticks = [0.03, 0.1, 0.3, 1, 2]
    ax.set_xticks(np.log10(ticks), [f"{v:g}" for v in ticks])
    ax.set_yticks(np.log10(ticks), [f"{v:g}" for v in ticks])
    ax.set(xlim=(-1.6, 0.35), ylim=(-1.6, 0.35), xlabel='$R_e$ published by the CEERS team (arcsec)', ylabel='$R_e$ measured here (arcsec)')
    dl = (j.lre - j.lre_lit)
    sc = 1.4826 * np.median(np.abs(dl - np.median(dl)))
    ax.set_title(f"{len(j):,} JWST galaxies, one by one")
    ax.text(0.03, 0.95, f"median difference {_pct(np.median(dl))}\ntypical scatter {100 * (10 ** sc - 1):.0f}%", transform=ax.transAxes, va="top",
            fontsize=8, color=S.INK_SECONDARY)
    ax2 = fig.add_subplot(right[1])
    h = _hubble_against_vdw(s)
    ax2.hexbin(h.lre_vdw, h.lre, gridsize=60, bins="log", cmap=cm, mincnt=1, extent=(-1.4, 0.35, -1.4, 0.35), linewidths=0)
    ax2.plot([-1.6, 0.35], [-1.6, 0.35], color=S.INK, lw=1, ls=(0, (5, 3)))
    ax2.set_xticks(np.log10(ticks), [f"{v:g}" for v in ticks])
    ax2.set_yticks(np.log10(ticks), [f"{v:g}" for v in ticks])
    ax2.set(xlim=(-1.4, 0.35), ylim=(-1.4, 0.35), xlabel="$R_e$ in van der Wel et al.'s catalogue (arcsec)", ylabel='$R_e$ measured here (arcsec)')
    dl = h.lre - h.lre_vdw
    sc = 1.4826 * np.median(np.abs(dl - np.median(dl)))
    ax2.set_title(f"{len(h):,} Hubble galaxies, one by one")
    ax2.text(0.03, 0.95, f"median difference {_pct(np.median(dl))}\ntypical scatter {100 * (10 ** sc - 1):.0f}%", transform=ax2.transAxes, va="top",
             fontsize=8, color=S.INK_SECONDARY)
    S.save(fig, out("02_how_it_works"))


def _pct(dex: float) -> str:
    """A difference in dex as a signed percentage; what rounds to nothing is 0%."""
    v = round(100 * (10 ** dex - 1))
    return "0%" if v == 0 else f"{v:+d}%".replace("-", "\u2212")


def _hubble_against_vdw(s):
    """This project's fits of Hubble's F160W images joined to van der Wel et al.'s."""
    import catalogs as K
    import restframe as F
    h = pd.read_csv(C.DERIVED_DIR / "fits_F160W.csv", float_precision="round_trip").set_index("id")
    h = h[(h.status == "ok") & ((h.flag.fillna(99).astype(int) & F.BAD) == 0) & (h.touch < F.TOUCH_MAX)]
    v = K.hst3d().set_index("phot_id")[["re_h", "f_h", "mag_h"]]
    j = h.join(s[["hst_phot_id"]], how="inner")
    j = j[j.hst_phot_id > 0]
    j = j.join(v, on="hst_phot_id")
    j = j[(j.f_h == 0) & (j.re_h > 0)]
    return j.assign(lre=np.log10(j.re), lre_vdw=np.log10(j.re_h))


# --- 03, 04: sizes ---------------------------------------------------------------------------------------

KPC_TICKS = [0.3, 1, 3, 10]


def _kpc_axis(ax, which="y", ticks=KPC_TICKS):
    a = ax.yaxis if which == "y" else ax.xaxis
    a.set_major_locator(matplotlib.ticker.FixedLocator(np.log10(ticks)))
    a.set_major_formatter(matplotlib.ticker.FixedFormatter([f"{v:g}" for v in ticks]))


def fig03_size_mass(source="ours"):
    import growth as G
    s, r, _ = G.tables(source)
    t = G.main() if source == "ours" else G.relation(s, r, n_boot=0)
    lr = r.lre.to_numpy() + np.log10(Z.kpc_per_arcsec(s.z.to_numpy()))
    ok = (r.how > 0).to_numpy() & np.isfinite(lr)
    fig, axes = plt.subplots(2, 4, figsize=(11.2, 6.0), sharex=True, sharey=True, constrained_layout=True)
    for ax, row in zip(axes.flat, t.itertuples()):
        lo, hi = row.z_lo, row.z_hi
        k = ok & (s.z >= lo).to_numpy() & (s.z < hi).to_numpy()
        for q, c, m in ((False, S.C_SF, "o"), (True, S.C_Q, "D")):
            u = k & (s.quiescent == q).to_numpy()
            ax.scatter(s.logm[u], lr[u], s=5 if not q else 13, color=c, marker=m, lw=0 if not q else 0.4,
                       edgecolor=S.SURFACE, alpha=0.35 if not q else 0.85, rasterized=True, zorder=2 + q)
        for cls, c, x0 in (("SF", S.C_SF, row.mmin_SF), ("Q", S.C_Q, G.Q_MIN)):
            if getattr(row, f"n_{cls}") >= G.MIN_N[cls]:
                x = np.array([x0, 11.5])
                ax.plot(x, getattr(row, f"logA_{cls}") + getattr(row, f"alpha_{cls}") * (x - Z.LOGM0), color=c, lw=2,
                        path_effects=S.halo(3.5), zorder=5)
        for zc, (q_, l_) in Z.VDW14.items():
            if lo <= zc < hi:
                for (a0, slope, *_), x0 in ((l_, G.SF_MIN), (q_, G.Q_MIN)):
                    x = np.array([x0, 11.5])
                    ax.plot(x, a0 + slope * (x - Z.LOGM0), color=S.INK, lw=1.1, ls=(0, (5, 3)), zorder=6)
        ax.set_title(f"z = {lo:g}\u2013{hi:g}")
        ax.text(0.97, 0.04, f"{age((lo + hi) / 2):.1f} billion years after the Big Bang", transform=ax.transAxes, ha="right", fontsize=7,
                color=S.INK_SECONDARY, path_effects=S.halo(3), zorder=8)
        ax.set(xlim=(9, 11.5), ylim=(-0.9, 1.35))
        ax.set_xticks([9, 9.5, 10, 10.5, 11, 11.5], ["10\u2079", "", "10\u00b9\u2070", "", "10\u00b9\u00b9", ""])
        _kpc_axis(ax)
    for ax in axes[:, 0]:
        ax.set_ylabel("half-light radius $R_e$ (kpc)")
    for ax in axes[1]:
        ax.set_xlabel("mass in stars ($M_\\odot$)")
    h = [plt.Line2D([], [], marker="o", ls="-", color=S.C_SF, ms=4, label="star-forming galaxies"),
         plt.Line2D([], [], marker="D", ls="-", color=S.C_Q, ms=4, label="quiescent galaxies"),
         plt.Line2D([], [], ls=(0, (5, 3)), color=S.INK, lw=1.1, label="van der Wel et al. 2014 (Hubble)")]
    fig.legend(handles=h, loc="outside upper left", ncols=3, fontsize=8.5, handlelength=2.6)
    S.save(fig, out("03_size_mass"))


def fig04_growth(source="ours"):
    import growth as G
    if source == "ours":
        t = G.main()
    else:
        s, r, _ = G.tables(source)
        t = G.relation(s, r, n_boot=20)
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.5), sharey=True, constrained_layout=True)
    zz = np.linspace(0, 9.5, 200)
    lit = {"SF": [("van der Wel+ 2014", "s", {z: v[1][0] for z, v in Z.VDW14.items()}),
                  ("McGrath+ 2026", "^", {z: v[0] for z, v in G.MCGRATH26.items()}),
                  ("Yang+ 2025", "v", {z: v[0] for z, v in G.YANG25_SF.items()})],
           "Q": [("van der Wel+ 2014", "s", {z: v[0][0] for z, v in Z.VDW14.items()}),
                 ("Yang+ 2025", "v", {z: v[0] for z, v in G.YANG25_Q.items()})]}
    for ax, cls, c, name in ((axes[0], "SF", S.C_SF, "Star-forming galaxies"), (axes[1], "Q", S.C_Q, "Quiescent galaxies")):
        for lab, m, v in lit[cls]:
            ax.plot(np.log10(1 + np.array(list(v))), list(v.values()), m, ms=6, mfc=S.SURFACE, mec=S.MUTED, mew=1.2, label=lab, zorder=3)
        k = t[f"n_{cls}"] >= G.MIN_N[cls]
        zk = (t.z if cls == "SF" else t.z_Q)[k]
        ax.errorbar(np.log10(1 + zk), t[f"logA_{cls}"][k], t[f"logA_{cls}_err"][k], fmt="o", ms=7, color=c, mec=S.SURFACE, mew=1.2,
                    elinewidth=1.5, label="this work", zorder=5)
        p = G.exponent(t, cls)
        u = zz[(zz > zk.min() * 0.8) & (zz < zk.max() * 1.1)]
        ax.plot(np.log10(1 + u), np.log10(p["B"]) + p["beta"] * np.log10(1 + u), color=c, lw=2, zorder=4)
        ax.set_title(f"{name}: $R_e \\propto (1+z)^{{{p['beta']:.2f} \\pm {p['dbeta']:.2f}}}$")
        ax.set_xticks(np.log10(1 + np.array([0, 0.5, 1, 2, 3, 4, 6, 8])), ["0", "0.5", "1", "2", "3", "4", "6", "8"])
        ax.set(xlabel="redshift", xlim=(0, 1), ylim=(-0.75, 1.1))
        _kpc_axis(ax)
        ax.legend(loc="lower left")
        top = ax.secondary_xaxis("top")
        ages = [12, 8, 6, 4, 3, 2, 1, 0.6]
        g = np.linspace(0, 12, 4000)
        top.set_xticks(np.log10(1 + np.interp(ages, Z.COSMO.age(g).value[::-1], g[::-1])), [f"{a:g}" for a in ages])
        top.set_xlabel("age of the universe (billion years)", fontsize=8)
        top.tick_params(labelsize=7.5)
        ax.title.set_position((0, 1.1))
    axes[0].set_ylabel(r"$R_e$ at 5 $\times$ 10$^{10}$ $M_\odot$ (kpc)")
    S.save(fig, out("04_growth"))


# --- 05: what the exponent depends on ----------------------------------------------------------------------------

def fig05_wavelength():
    """Left: sizes against wavelength. Right: the growth exponents under every choice."""
    import growth as G
    import restframe as F
    s, r, c = G.tables("ours")
    lam = np.log10(F.LAM[None, :] / (1 + s.z.to_numpy()[:, None]))
    rel = np.where(c["good"], c["lre"], np.nan) - np.where(r.how.to_numpy() == 2, r.lre.to_numpy(), np.nan)[:, None]
    fig, axes = plt.subplots(1, 3, figsize=(11.6, 5.3), gridspec_kw={"width_ratios": [1.25, 1, 0.8]}, constrained_layout=True)
    ax = axes[0]
    q, m, z = s.quiescent.to_numpy(bool), s.logm.to_numpy(), s.z.to_numpy()
    edges = np.log10([0.33, 0.42, 0.55, 0.7, 0.9, 1.15, 1.5, 2.0])
    for name, k, col, ls in (("star-forming, heavier than 3 \u00d7 10$^{10}$ $M_\\odot$", ~q & (m > 10.5), S.C_SF, "-"),
                             ("star-forming, 1\u20133 \u00d7 10$^9$ $M_\\odot$", ~q & (m < 9.5), S.lighten(S.C_SF, 0.45), "-"),
                             ("quiescent, heavier than 10$^{10}$ $M_\\odot$", q & (m > 10), S.C_Q, "-")):
        k = k & (z < 3)
        x, y, e = [], [], []
        for a, b in zip(edges[:-1], edges[1:]):
            v = rel[k][(lam[k] >= a) & (lam[k] < b)]
            v = v[np.isfinite(v)]
            if v.size >= 15:
                x.append((a + b) / 2)
                y.append(np.median(v))
                e.append(1.253 * 1.4826 * np.median(np.abs(v - np.median(v))) / np.sqrt(v.size))
        ax.errorbar(x, y, e, color=col, ls=ls, lw=2, marker="o", ms=5, mec=S.SURFACE, mew=0.8, label=name)
    ax.plot([np.log10(0.5)] * 2, [-0.215, 0.10], color=S.MUTED, lw=1, ls=(0, (4, 3)))
    ax.text(np.log10(0.512), 0.093, "sizes are compared\nat this wavelength", fontsize=7.5, color=S.INK_SECONDARY, va="top")
    ax.axhline(0, color=S.AXIS, lw=0.8)
    t = [0.35, 0.5, 0.7, 1, 1.5]
    ax.set_xticks(np.log10(t), [f"{v:g}" for v in t])
    yt = np.array([0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2])
    ax.set_yticks(np.log10(yt), [f"{100 * (v - 1):+.0f}%".replace("-", "\u2212") if v != 1 else "same" for v in yt])
    ax.set(xlabel="wavelength in the galaxy's own frame (micron)", ylabel="half-light radius relative to 0.5 micron", ylim=(-0.30, 0.10))
    ax.set_title("Galaxies are smaller in red light")
    ax.legend(loc="lower left", fontsize=7.5)
    v = G.variants().set_index("variant")
    show = [("this project's choice", "baseline"), ("the CEERS team's sizes", "CEERS team's GALFIT sizes"),
            ("spectroscopic redshifts only", "only spectroscopic redshifts"),
            ("no size from a single filter", "only sizes interpolated between two filters"),
            ("only galaxies 2.5\u00d7 brighter than the limit", "one magnitude brighter limit"),
            ("round sizes, $\\sqrt{q}\\,R_e$", "round sizes (sqrt(q) R_e)"),
            ("class border 0.1 mag bluer", "class border 0.1 mag bluer"), ("class border 0.1 mag redder", "class border 0.1 mag redder"),
            ("at 1 micron instead of 0.5", "at 1 micron instead of 0.5"), None,
            ("masses not recalibrated (EAZY)", "raw EAZY masses"), ("masses from LePhare", "masses from LePhare"),
            ("masses from CIGALE", "masses from CIGALE"), ("masses from Dense Basis", "masses from Dense Basis"), None,
            ("everything in F150W", "everything in F150W"), ("everything in F200W", "everything in F200W"),
            ("everything in F444W", "everything in F444W")]
    for ax, cls, col, title in ((axes[1], "SF", S.C_SF, "Star-forming galaxies"), (axes[2], "Q", S.C_Q, "Quiescent galaxies")):
        y, labels, ys = 0, [], []
        base = v[f"beta_{cls}"]["baseline"]
        for item in show:
            if item is None:
                y -= 0.6
                continue
            name, key = item
            if np.isfinite(v[f"beta_{cls}"][key]):
                ax.errorbar(v[f"beta_{cls}"][key], y, xerr=v[f"dbeta_{cls}"][key], fmt="o", ms=8 if key == "baseline" else 6,
                            color=S.SURFACE if key.startswith("everything") else col, mec=col, mew=1.5, ecolor=col, elinewidth=1.5, zorder=4)
            else:
                ax.text(base, y, "too few", fontsize=7.5, color=S.INK_SECONDARY, ha="center", va="center")
            labels.append(name)
            ys.append(y)
            y -= 1
        ax.set_yticks(ys, labels if cls == "SF" else [""] * len(ys), fontsize=8, color=S.INK_SECONDARY)
        ax.tick_params(axis="y", length=0)
        ax.grid(axis="y", visible=False)
        for a, b in ((ys[9] + 0.55, ys[12] - 0.55), (ys[13] + 0.55, ys[15] - 0.6)):
            ax.axhspan(b, a, color=S.WASH, zorder=0, lw=0)
        for x, n in ((-0.75, "vdW+ 2014"), (-1.21, "Yang+ 2025")) if cls == "SF" else ((-1.48, "vdW+ 2014"),):
            ax.plot([x, x], [ys[13] + 0.55, 1.3], color=S.MUTED, lw=1.2, ls=(0, (5, 3)), zorder=1)
            ax.text(x + 0.02, 0.85, n, fontsize=7.5, color=S.INK_SECONDARY, va="center")
        ax.set(ylim=(ys[-1] - 0.6, 1.3), xlim=(-1.38, -0.44) if cls == "SF" else (-2.5, -0.84), xlabel=r"$\beta$ in $R_e \propto (1+z)^\beta$")
        ax.set_title(title)
    axes[1].text(-1.36, ys[14], "one filter\nfor all redshifts", fontsize=7.5, color=S.INK_SECONDARY, va="center")
    S.save(fig, out("05_wavelength"))


# --- 10, 11: Hubble and JWST ----------------------------------------------------------------------------------------------

# --- 06: when did galaxies become smooth? ---------------------------------------------------------------------

def fig06_smooth():
    import smoothness as Q
    a, b = Q.tables()
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 4.3), constrained_layout=True)
    lx = lambda z: np.log10(1 + np.asarray(z, float))                                                  # noqa: E731
    panels = (("asymmetry", 1, "asymmetry (0 = the same upside down)", "Lopsided", (0, 0.265)),
              ("rough", 100, "light that a smooth ellipse misses (%)", "Rough", (0, 22)),
              ("merger", 100, "galaxies with several bright centres (%)", "Clumpy or merging", (0, 53)))
    for ax, (k, f, lab, head, lim) in zip(axes, panels):
        c = b[b.cls == "SF"]
        curve = {s: c[c["size"].isin(("home", s))].sort_values("z") for s in ("same", "shrunk")}
        v = np.array([curve[s][k] * f for s in curve])
        z = curve["same"].z.to_numpy()
        ax.fill_between(lx(z), v.min(0), v.max(0), color=S.C_MOVED, alpha=0.18, lw=0, zorder=1)
        ax.plot(lx(z), v[0], color=S.C_MOVED, lw=2, ls=(0, (4, 2)), zorder=2)
        ax.plot(lx(z), v[1], color=S.C_MOVED, lw=2, zorder=2)
        for cls, col, m in (("SF", S.C_SF, "o"), ("Q", S.C_Q, "D")):
            t = a[a.cls == cls]
            ax.errorbar(lx(t.z), f * t[k], f * t[k + "_err"], fmt=m, ms=7.5 if m == "o" else 6.5, color=col, mec=S.SURFACE, mew=1.1, elinewidth=1.5, zorder=4)
        ax.set_xticks(lx([0.5, 1, 2, 3, 4, 6]), ["0.5", "1", "2", "3", "4", "6"])
        ax.set(xlim=lx([0.45, 6.6]), ylim=lim, xlabel="redshift", ylabel=lab)
        ax.yaxis.set_major_locator(plt.MaxNLocator(5, steps=[1, 2, 5, 10]))
        ax.set_title(head)
    h = [plt.Line2D([], [], marker="o", ls="", ms=7.5, color=S.C_SF, label="star-forming galaxies"),
         plt.Line2D([], [], marker="D", ls="", ms=6.5, color=S.C_Q, label="quiescent galaxies"),
         plt.Line2D([], [], color=S.C_MOVED, lw=2, ls=(0, (4, 2)), label="star-forming galaxies of z \u2248 1.25, moved away"),
         plt.Line2D([], [], color=S.C_MOVED, lw=2, label="moved away and shrunk")]
    fig.legend(handles=h, loc="outside upper left", ncols=4, fontsize=8.5)
    S.save(fig, out("06_smooth"))


# --- 07: from flat pictures to three dimensions -------------------------------------------------------------

def fig07_three_dimensions():
    import growth as G
    import shape3d as H
    s, r, _ = G.tables()
    t, p = H.main(), H.published()
    fig = plt.figure(figsize=(10.4, 4.5), constrained_layout=True)
    left, right = fig.subfigures(1, 2, width_ratios=[1.0, 1.15])
    axes = left.subplots(2, 1, sharex=True)
    ml, mh = H.M_BINS[0]
    e = np.linspace(0, 1, 11)
    disc = H.model((0.8, 0.05, 0.0, 0.02), 0.03)
    for ax, (zl, zh), head in zip(axes, (H.Z_BINS[0], H.Z_BINS[-1]), ("Small galaxies late \u2026", "\u2026 and early")):
        q = r.q.to_numpy()[H.members(s, r, zl, zh, ml, mh)]
        n, _ = np.histogram(q, e)
        w = n / n.sum() / 0.1
        ax.bar(e[:-1] + 0.05, w, width=0.092, color=S.lighten(S.C_SF, 0.45), zorder=2)
        ax.errorbar(e[:-1] + 0.05, w, np.sqrt(np.maximum(n, 1)) / n.sum() / 0.1, fmt="none", color=S.C_SF, elinewidth=1.2, zorder=3)
        b = t[(t.z_lo == zl) & (t.logm_lo == ml)].iloc[0]
        ax.plot(H.Q_MID, H.model([b.best_mu_E, b.best_sigma_E, b.best_mu_T, b.best_sigma_T], b.q_err), color=S.INK, lw=2, zorder=4)
        ax.plot(H.Q_MID, disc, color=S.MUTED, lw=1.4, ls=(0, (4, 3)), zorder=4)
        ax.set(xlim=(0, 1), ylim=(0, 2.75), yticks=[0, 1, 2])
        ax.set_title(head)
        ax.text(0.985, 0.93, f"z = {zl:g}\u2013{zh:g}\n{len(q)} galaxies\n{100 * b.f_elongated:.0f}% elongated", transform=ax.transAxes, ha="right", va="top",
                fontsize=8, color=S.INK_SECONDARY)
    axes[0].legend(handles=[plt.Line2D([], [], color=S.INK, lw=2, label="best mix of 3-D shapes"),
                            plt.Line2D([], [], color=S.MUTED, lw=1.4, ls=(0, (4, 3)), label="if all were thin round discs")],
                   loc="upper left", fontsize=7.5)
    axes[1].set_xlabel("width / length on the sky")
    left.supylabel("relative number of galaxies", fontsize=9, color=S.INK_SECONDARY)
    ax = right.subplots()
    shades = (S.SEQ_BLUE[3], S.SEQ_BLUE[5], S.SEQ_BLUE[7])
    names = ("1\u20133 billion Suns", "3\u201310 billion", "10\u201330 billion")
    x0 = np.arange(len(H.Z_BINS))
    for j, ((ml, mh), c, name, m) in enumerate(zip(H.M_BINS, shades, names, "osD")):
        a, b = t[t.logm_lo == ml].sort_values("z_lo"), p[p.logm_lo == ml].sort_values("z_lo")
        x = x0 + 0.2 * (j - 1)
        ax.errorbar(x[:len(b)] + 0.06, 100 * b.f_prolate, 100 * b.f_prolate_err, fmt=m, ms=5, mfc=S.SURFACE, mec=S.MUTED, ecolor=S.GRID, elinewidth=1.2,
                    mew=1.1, zorder=3)
        ax.errorbar(x[:len(a)], 100 * a.f_elongated, 100 * a.f_elongated_err, fmt=m + "-", ms=7, color=c, mec=S.SURFACE, mew=1.0, lw=1.6, elinewidth=1.6,
                    label=name, zorder=5)
    h, lab = ax.get_legend_handles_labels()
    h.append(plt.Line2D([], [], marker="o", ls="", mfc=S.SURFACE, mec=S.MUTED, mew=1.1, ms=5))
    lab.append("Pandya et al. 2024")
    ax.legend(h, lab, loc="upper left", fontsize=8, title="mass in stars", title_fontsize=8, alignment="left")
    ax.set_xticks(x0, [f"{a:g}\u2013{b:g}" for a, b in H.Z_BINS])
    ax.set(ylim=(0, 119), yticks=[0, 25, 50, 75, 100], xlabel="redshift", ylabel="elongated galaxies (%)")
    ax.set_title("Discs came later, and first to the massive")
    S.save(fig, out("07_three_dimensions"))


# --- 08: a gallery of bars --------------------------------------------------------------------------------------

#: Called barred by the finder; picked by eye from all 97 to show what is found ...
BARS = (78599, 74122, 71845, 6243, 64603, 14737, 56245, 63431, 62687, 60019, 62962, 62431)
#: ... and what fools it
FOOLED = {13256: "tilted disc", 70959: "tilted disc", 37682: "merger", 41791: "two clumps", 59586: "clumps", 40333: "two clumps"}


def fig08_bars():
    import bar_fraction as D
    import catalogs as K
    import familytree as T
    s = D.sample().join(K.ceers().set_index("id")[["x", "y"]])
    s["id"] = s.index
    kpc, n = 24.0, 240
    rows = [BARS[:6], BARS[6:], tuple(FOOLED)]
    panel, gap, side, head = 1.62, 0.05, 0.12, 0.42
    w, h = 2 * side + 6 * (panel + gap), 3 * (panel + gap) + 2 * head + 0.1
    fig = plt.figure(figsize=(w, h), facecolor=NIGHT)
    y = h
    for i, ids in enumerate(rows):
        if i in (0, 2):
            y -= head
            fig.text(side / w, (y + 0.12) / h, ("Bars found by the computer" if i == 0 else "What fools it"), color=NIGHT_INK, fontsize=11, fontweight="bold")
        y -= panel + gap
        for j, k in enumerate(ids):
            r = s.loc[k]
            im = T.image(r, "F200W", 0.08, kpc, n)
            sig = 1.4826 * np.median(np.abs(im - np.median(im)))
            ax = fig.add_axes([(side + j * (panel + gap)) / w, y / h, panel / w, panel / h])
            ax.imshow(_stretch(im, max(sig, 1e-9), np.percentile(im, 99.8)), cmap="gray", vmin=0, vmax=1, origin="lower", interpolation="lanczos")
            c, t = (n - 1) / 2, np.radians(r.pa_bar)
            a = r.a_bar * 0.04 * float(Z.kpc_per_arcsec(r.z)) / kpc * n
            for sgn in (-1, 1):
                ax.plot([c + sgn * (a + 6) * np.cos(t), c + sgn * (a + 26) * np.cos(t)], [c + sgn * (a + 6) * np.sin(t), c + sgn * (a + 26) * np.sin(t)],
                        color=S.C_Q, lw=1.8, solid_capstyle="butt")
            ax.set(xlim=(0, n - 1), ylim=(0, n - 1))
            ax.set_axis_off()
            ax.text(8, n - 10, f"z = {r.z:.2f}", color=NIGHT_INK, fontsize=8, va="top", path_effects=S.halo(2, NIGHT))
            if i == 2:
                ax.text(n - 8, 8, FOOLED[k], color=NIGHT_INK, fontsize=8, ha="right", path_effects=S.halo(2, NIGHT))
            if i == 0 and j == 0:
                ax.plot([10, 10 + 5 / kpc * n], [12, 12], color=NIGHT_INK, lw=2, solid_capstyle="butt")
                ax.text(10, 18, "5 kpc", color=NIGHT_INK, fontsize=7.5, path_effects=S.halo(2, NIGHT))
    fig.savefig(out("08_bars.png"), dpi=190, facecolor=NIGHT, bbox_inches=None)
    plt.close(fig)


# --- 09: the bar fraction ---------------------------------------------------------------------------------------------

def fig09_bar_fraction():
    import bar_fraction as D
    o = D.main()
    b, c, same = pd.DataFrame(o["bins"]), pd.DataFrame(o["control"]), pd.DataFrame(o["control_same_size"])
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.5), constrained_layout=True, sharey=True)
    ax = axes[0]
    for t, ls, a in ((same, (0, (4, 2)), 0.10), (c, "-", 0.18)):
        ax.fill_between(t.z, 100 * (t.share - t.err), 100 * (t.share + t.err), color=S.C_MOVED, alpha=a, lw=0, zorder=1)
        ax.plot(t.z, 100 * t.share, color=S.C_MOVED, lw=2, ls=ls, zorder=3)
    ax.errorbar(b.z, 100 * b.raw, [100 * (b.raw - b.raw_lo), 100 * (b.raw_hi - b.raw)], fmt="o", ms=8, color=S.C_SF, mec=S.SURFACE, mew=1.2, elinewidth=1.6, zorder=5)
    for r in b.itertuples():
        ax.text(r.z, 1.0, f"{r.bars}/{r.n}", ha="center", fontsize=7.5, color=S.INK_SECONDARY)
    e = same.iloc[-1]
    ax.text(e.z + 0.05, 100 * e.share, "the discs of z \u2248 1\nsimply farther away", fontsize=8, va="center", color=S.INK_SECONDARY)
    e = c.iloc[-1]
    ax.text(e.z + 0.05, 100 * e.share, "farther away and\nas small as discs\nwere then", fontsize=8, va="center", color=S.INK_SECONDARY)
    ax.legend(handles=[plt.Line2D([], [], marker="o", ls="", ms=8, color=S.C_SF, label="real galaxies"),
                       plt.Line2D([], [], color=S.C_MOVED, lw=2, label="z \u2248 1 galaxies moved by the computer")], loc="upper right", fontsize=8)
    ax.set(xlim=(0.4, 4.75), ylim=(0, 41), xlabel="redshift", ylabel="discs called barred (%)", xticks=[1, 2, 3, 4])
    ax.set_title("Early bars: rare, or too small to see?")
    ax = axes[1]
    p, g = pd.read_csv(C.LIT_DIR / "bar_fractions.csv", comment="#"), D.volunteers()
    ax.errorbar(g.z_med, 100 * g.fbar_fd_zcorr, [100 * g.fbar_fd_zcorr_ll, 100 * g.fbar_fd_zcorr_ul], fmt="D", ms=6, color=S.C_ZOO, mec=S.SURFACE, mew=1.0, elinewidth=1.3,
                label="Galaxy Zoo volunteers, corrected (G\u00e9ron+ 2025)", zorder=4)
    for src, m, lab in (("Guo25", "s", "ellipse fits + eye (Guo+ 2025)"), ("LeConte24", "^", "by eye (Le Conte+ 2024)"), ("LeConte25", "v", "by eye (Le Conte+ 2025)")):
        q = p[p.source == src]
        zc = (q.z_lo + q.z_hi) / 2 + {"Guo25": 0.0, "LeConte24": -0.06, "LeConte25": 0.06}[src]
        ax.errorbar(zc, q.f, [q.err_lo, q.err_hi], fmt=m, ms=6, mfc=S.SURFACE, mec=S.MUTED, ecolor=S.AXIS, mew=1.2, elinewidth=1.2, label=lab, zorder=3)
    ax.errorbar(b.z + 0.03, 100 * b.f, [100 * (b.f - b.f_lo), 100 * (b.f_hi - b.f)], fmt="o", ms=8, color=S.C_SF, mec=S.SURFACE, mew=1.2, elinewidth=1.6,
                label="this work, corrected for distance and size", zorder=5)
    h, lab = ax.get_legend_handles_labels()
    ax.legend([h[-1]] + h[:-1], [lab[-1]] + lab[:-1], loc="upper right", fontsize=8)
    ax.set(xlabel="redshift", xlim=(0.4, 4.0), xticks=[1, 2, 3, 4])
    ax.set_title("Five ways to count bars")
    S.save(fig, out("09_bar_fraction"))


PAIRS = (66879, 6243, 64603, 56245, 45074, 62962, 60122)


def _hubble_frame(row, name, kpc, npix):
    """Hubble's own pixels resampled to the frame, no sharpening."""
    from scipy import ndimage as ndi

    import hubble as H
    t = H.table_of_stamps(name).set_index("id")
    z = np.load(H.OUT / f"{name}.npz")
    if int(row.id) not in t.index:
        return None
    r = t.loc[int(row.id)]
    im = z[f"s{int(row.id)}"].astype(float)
    dx, dy = H.local_shift(r.px, r.py)[0]
    x, y = r.px - round(r.px) + H.HALF + dx, r.py - round(r.py) + H.HALF + dy
    step = kpc / npix / float(Z.kpc_per_arcsec(row.z)) / H.PIXEL
    u = (np.arange(npix) - (npix - 1) / 2) * step
    yy, xx = np.meshgrid(y + u, x + u, indexing="ij")
    out_ = ndi.map_coordinates(im, [yy, xx], order=1, cval=np.nan)
    return out_ - np.nanmedian(im)


def _mosaic(band):
    import mosaics
    return mosaics.mosaic(band)


def _grey(im, floor=2.0):
    v = im[np.isfinite(im)]
    sg = 1.4826 * np.median(np.abs(v[v < np.median(v)] - np.median(v)))
    n = im.shape[0]
    top = max(np.nanpercentile(im[3 * n // 8:5 * n // 8, 3 * n // 8:5 * n // 8], 99), 12 * sg)
    return np.clip(np.arcsinh(np.nan_to_num(im) / (floor * sg)) / np.arcsinh(top / (floor * sg)), -0.05, 1)


def fig10_hubble_and_jwst():
    import catalogs as K
    import compare_hst as X
    import familytree as T
    s = K.sample(8.5)
    first = s.set_index("id").loc[list(PAIRS)].reset_index().sort_values("z")
    lost, _ = X.missed()
    import hubble as H
    have = set(H.table_of_stamps("f160w_missed").id)
    blends = {28528, 62961}                                  # two galaxies on top of each other
    lost = lost[lost.id.isin(have) & ~lost.id.isin(blends)].sort_values("mag_f444w").head(7).sort_values("z")
    n, panel, gap, side, label = 7, 1.55, 0.05, 0.14, 1.12
    w, h = side + label + n * (panel + gap) + side, 10.15
    fig = plt.figure(figsize=(w, h), facecolor=NIGHT)
    fig.text(side / w, 1 - 0.32 / h, "The same galaxies, two telescopes", color=NIGHT_INK, fontsize=19, weight="bold", va="center")
    names = {"hubble": ("Hubble", "1.5 micron"), "sharp": ("JWST", "1.5 micron"),
             "colour": ("JWST", "1.5, 2.8 and\n4.4 micron,\nequally blurred")}

    def block(rows, name, kpc, y0, title, sub, kinds):
        fig.text(side / w, y0 / h, title, color=NIGHT_INK, fontsize=12, weight="bold", va="center")
        fig.text(side / w, (y0 - 0.23) / h, sub, color=NIGHT_SOFT, fontsize=9, va="center")
        for j, r in enumerate(rows.itertuples()):
            for i, kind in enumerate(kinds):
                ax = fig.add_axes([(side + label + j * (panel + gap)) / w, (y0 - 0.60 - (i + 1) * (panel + gap)) / h, panel / w, panel / h])
                ax.set_axis_off()
                if kind == "hubble":
                    ax.imshow(_grey(_hubble_frame(r, name, kpc, 240)), cmap="gray", vmin=0, vmax=1, interpolation="nearest")
                elif kind == "sharp":
                    half = int(np.ceil(0.5 * kpc / float(Z.kpc_per_arcsec(r.z)) / 0.04))
                    im, _ = _mosaic("F150W").cut(r.x, r.y, half)
                    ax.imshow(_grey(im - np.nanmedian(im)), cmap="gray", vmin=0, vmax=1, interpolation="nearest")
                else:
                    f = T.frame(r, ("F444W", "F277W", "F150W"), kpc, 300)
                    ax.imshow(T.colour([f], weights=np.array([1.0, 1.15, 1.5]))[0], interpolation="lanczos")
                    if j == 0:
                        ax.plot([14, 14 + 10 / kpc * 300], [16, 16], color=NIGHT_INK, lw=2, solid_capstyle="butt")
                        ax.text(14, 25, "10 kpc", color=NIGHT_INK, fontsize=7.5)
                if i == 0:
                    ax.set_title(f"z = {r.z:.2f}", color=NIGHT_INK, fontsize=8.5, loc="center", pad=3, weight="normal")
        for i, kind in enumerate(kinds):
            y = (y0 - 0.60 - (i + 0.5) * (panel + gap)) / h
            fig.text(side / w, y + 0.012, names[kind][0], color=NIGHT_INK, fontsize=11, weight="bold", va="center")
            fig.text(side / w, y - 0.002, names[kind][1], color=NIGHT_SOFT, fontsize=8, va="top")

    block(first, "f160w_stamps", 32.0, h - 0.85, f"Spirals and bars at z = {first.z.min():.1f}\u2013{first.z.max():.1f}",
          "Hubble saw them all. At the same wavelength JWST is three times sharper, and it adds the red light of old stars.",
          ("hubble", "sharp", "colour"))
    block(lost, "f160w_missed", 24.0, h - 6.45, "Massive galaxies that are not in Hubble's catalogue",
          "All weigh more than 10 billion suns. Dust and distance shift their light beyond Hubble's red limit.", ("hubble", "colour"))
    fig.savefig(out("10_hubble_and_jwst.png"), dpi=125, facecolor=NIGHT, bbox_inches=None)
    plt.close(fig)


def fig11_hubble_sizes():
    import compare_hst as X
    p = X.pairs()
    d = np.log10(p.re_hst / p.re_jwst)
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.4), constrained_layout=True, gridspec_kw={"width_ratios": [1.15, 1]})
    ax = axes[0]
    for q, c, m, n in ((False, S.C_SF, "o", "star-forming"), (True, S.C_Q, "D", "quiescent")):
        k = (p.quiescent == q).to_numpy()
        ax.scatter(np.log10(p.re_jwst[k]), d[k], s=9 if not q else 14, color=c, marker=m, lw=0.3, edgecolor=S.SURFACE, alpha=0.55, label=n, rasterized=True)
    x = np.log10(p.re_jwst)
    e = np.array([-1.3, -1.0, -0.8, -0.65, -0.5, -0.35, -0.2, 0.0, 0.3])
    xm = [x[(x >= a) & (x < b)].median() for a, b in zip(e[:-1], e[1:])]
    ym = [d[(x >= a) & (x < b)].median() for a, b in zip(e[:-1], e[1:])]
    ax.plot(xm, ym, color=S.INK, lw=2, path_effects=S.halo(4), label="median")
    ax.axhline(0, color=S.AXIS, lw=1)
    t = [0.05, 0.1, 0.2, 0.5, 1]
    ax.set_xticks(np.log10(t), [f"{v:g}" for v in t])
    yt = np.array([0.7, 0.8, 0.9, 1, 1.1, 1.25, 1.5])
    ax.set_yticks(np.log10(yt), [f"{100 * (v - 1):+.0f}%".replace("-", "\u2212") if v != 1 else "same" for v in yt])
    ax.set(ylim=(-0.2, 0.2), xlim=(-1.4, 0.25), xlabel="half-light radius from JWST, 1.50 micron (arcsec)", ylabel="Hubble's size (1.54 micron) relative to JWST's")
    sc = 1.4826 * np.median(np.abs(d - d.median()))
    ax.set_title(f"Hubble's sizes were right: {100 * (10 ** d.median() - 1):+.0f}% \u00b1 {100 * (10 ** sc - 1):.0f}%".replace("+", "").replace("-", "\u2212"))
    ax.plot([np.log10(0.187 / 2)] * 2, [-0.13, 0.2], color=S.MUTED, lw=1, ls=(0, (4, 3)))
    ax.text(np.log10(0.187 / 2) - 0.02, 0.19, "half the width\nof Hubble's blur", fontsize=7.5, color=S.INK_SECONDARY, ha="right", va="top")
    h = [plt.Line2D([], [], marker="o", ls="", color=S.C_SF, ms=4.5, label="star-forming"),
         plt.Line2D([], [], marker="D", ls="", color=S.C_Q, ms=4.5, label="quiescent"), plt.Line2D([], [], color=S.INK, lw=2, label="median")]
    ax.legend(handles=h, loc="lower left", fontsize=7.5)
    ax = axes[1]
    _, t = X.missed()
    y = np.arange(len(t))[::-1]
    ax.barh(y, 100 * t.share, height=0.55, color=S.C_SF, zorder=3)
    for yy, r in zip(y, t.itertuples()):
        ax.plot([100 * r.lo, 100 * r.hi], [yy, yy], color=S.INK, lw=1.2, zorder=4)
        ax.text(100 * r.hi + 0.6, yy, f"{r.missed} of {r.n}", va="center", fontsize=8, color=S.INK_SECONDARY)
    ax.set_yticks(y, [f"z = {r.z_lo:g}\u2013{r.z_hi:g}" for r in t.itertuples()], fontsize=8.5)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="y", visible=False)
    ax.set_xticks([0, 5, 10, 15, 20])
    ax.set(xlim=(0, 22), xlabel="share of galaxies above 10$^{10}$ $M_\\odot$ that Hubble's catalogue lacks (%)")
    ax.set_title("\u2026 but it missed the reddest galaxies")
    S.save(fig, out("11_hubble_sizes"))


# --- 12: tests with known answers ---------------------------------------------------------------------------------------

def fig12_tests():
    import bar_profiles as Q
    import bar_tests as T
    import restframe as F
    import simulate as I
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.3), constrained_layout=True)
    ax = axes[0]
    for b in F.BANDS:
        d = pd.read_csv(C.DERIVED_DIR / f"injections_{b}.csv")
        g = I.summary(d)
        g = g[g.mag < F.MAG_LIMIT[b] + 0.2]
        main_ = b == "F200W"
        if main_:
            ok = d[(d.status == "ok") & ((d.flag.fillna(99).astype(int) & F.BAD) == 0) & (d.in_mag < F.MAG_LIMIT[b])]
            ax.scatter(ok.in_mag, np.log10(ok.re / ok.in_re), s=7, color=S.C_SF, alpha=0.35, lw=0, zorder=2, rasterized=True)
        ax.plot(g.mag, g.dlogre, color=S.INK if main_ else S.MUTED, lw=2.2 if main_ else 1.2, zorder=5 if main_ else 4,
                path_effects=S.halo(4) if main_ else None)
    t = np.array([0.5, 0.7, 0.8, 0.9, 1, 1.1, 1.25, 1.5, 2])
    ax.set_yticks(np.log10(t), ["half", "\u221230%", "\u221220%", "\u221210%", "right", "+10%", "+25%", "+50%", "double"])
    ax.set(xlim=(20.9, 26.7), ylim=(-0.33, 0.33), xlabel="magnitude of the artificial galaxy", ylabel="measured size against true size")
    ax.legend(handles=[plt.Line2D([], [], marker="o", ls="", ms=4, color=S.C_SF, label="one artificial galaxy (F200W)"),
                       plt.Line2D([], [], color=S.INK, lw=2.2, label="median, F200W"), plt.Line2D([], [], color=S.MUTED, lw=1.2, label="median, the other five filters")],
              loc="upper left", fontsize=8)
    ax.set_title("Sizes come out right")
    ax = axes[1]
    c = T.completeness()
    for b, col, m in (("F200W", S.C_SF, "o"), ("F444W", S.MUTED, "s")):
        k = c[(c.band == b) & (c.n_strong >= 10)]
        x = np.sqrt(np.maximum(k.length_lo, 1.2) * np.minimum(k.length_hi, 14))
        p = k.found_strong.to_numpy()
        e = np.sqrt(np.maximum(p * (1 - p), 0.02) / k.n_strong)
        ax.errorbar(x, 100 * p, 100 * e, fmt=m + "-", color=col, ms=7, mec=S.SURFACE, mew=1.0, lw=1.8, elinewidth=1.4, zorder=4)
        kpc = Q.fwhm_px(b) * 0.04 * float(Z.kpc_per_arcsec(2.0))
        ax.plot([], [], marker=m, color=col, lw=1.8, ms=7, mec=S.SURFACE, label=f"{b}: 1 width = {kpc:.1f} kpc at z = 2")
    ax.set_xscale("log")
    ax.set_xticks([1.5, 2, 3, 4, 6, 10], ["1.5", "2", "3", "4", "6", "10"])
    ax.minorticks_off()
    ax.set(xlim=(1.35, 13), ylim=(0, 100), xlabel="length of the bar from the centre (in widths of the blur)", ylabel="artificial strong bars found (%)")
    ax.legend(loc="upper left", fontsize=8)
    ax.set_title("Short bars are lost in the blur")
    S.save(fig, out("12_tests"))


FIGURES = {k[3:5]: v for k, v in list(globals().items()) if k.startswith("fig") and k[3:5].isdigit()}


def main(which=None):
    S.use_style()
    warnings.filterwarnings("ignore")
    for k in sorted(FIGURES):
        if not which or k in which:
            FIGURES[k]()
            print(f"    figure {k}: {FIGURES[k].__name__[6:]}", flush=True)
    _ = pd


if __name__ == "__main__":
    main(sys.argv[1:])
