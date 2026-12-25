"""Every figure of the project, drawn from data/derived and the raw catalogues."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

import config as cfg
import eos as E
import nicer
import plotstyle as ps
import tov

FIG = cfg.FIGURE_DIR
R_RANGE = (7.5, 16.0)
RCAUSAL_GM = 2.8245  # R_min / (GM/c^2) for any causal EOS
M_RANGE = (0.0, 2.75)

# --- shared pieces ---------------------------------------------------------------------------

_CURVES = cfg.DERIVED_DIR / "named_curves.npz"


def named_curves() -> dict:
    """M-R-Lambda curves of the named EOSs (cached)."""
    if _CURVES.exists():
        d = np.load(_CURVES, allow_pickle=False)
        names = [str(x) for x in d["names"]]
        return {n: dict(m=d[f"m_{i}"], r=d[f"r_{i}"], lam=d[f"lam_{i}"], crust=d[f"crust_{i}"],
                        m_max=float(d[f"mmax_{i}"])) for i, n in enumerate(names)}
    import scorecard
    out, arrays, names = {}, {}, []
    for i, (key, label, kind, eos) in enumerate(scorecard.named_eos()):
        fam = tov.dense(tov.family(eos, n=80), n=400)
        out[label] = dict(m=fam.m, r=fam.r, lam=fam.lam, crust=fam.crust_frac, m_max=fam.m_max)
        names.append(label)
        arrays.update({f"m_{i}": fam.m, f"r_{i}": fam.r, f"lam_{i}": fam.lam,
                       f"crust_{i}": fam.crust_frac, f"mmax_{i}": fam.m_max})
    np.savez_compressed(_CURVES, names=np.array(names), **arrays)
    return out


def j0740_band(ax, label=True, outside=False):
    ax.axhspan(2.08 - 0.07, 2.08 + 0.07, color=ps.WASH, zorder=0, lw=0)
    if not label:
        return
    if outside:
        ax.text(1.01, 2.08, "J0740+6620\n2.08 ± 0.07 M$_\\odot$\n(radio timing)",
                transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=7,
                color=ps.INK_SECONDARY, clip_on=False)
    else:
        ax.text(R_RANGE[1] - 0.15, 2.08, "PSR J0740+6620\n2.08 ± 0.07 M$_\\odot$ (radio)",
                ha="right", va="center", fontsize=7, color=ps.INK_SECONDARY)


def nicer_contours(ax, key, color, label=None, filled=True, zorder=2):
    """Filled 68%/95% regions of one NICER posterior; returns (kde, outline segments)."""
    kde = nicer.posterior(key).kde
    l95, l68 = kde.hpd_levels((0.954, 0.683))
    R, M = np.meshgrid(kde.r_axis, kde.m_axis)
    light, dark = ps.RAMPS[color]
    if filled:
        ax.contourf(R, M, kde.pdf_grid, levels=[l95, l68], colors=[light], zorder=zorder,
                    alpha=0.85)
        ax.contourf(R, M, kde.pdf_grid, levels=[l68, kde.pdf_grid.max() * 2], colors=[dark],
                    zorder=zorder, alpha=0.9)
    cs = ax.contour(R, M, kde.pdf_grid, levels=[l95], colors=[color], linewidths=0.8,
                    zorder=zorder)
    segs = [s for s in cs.allsegs[0] if len(s) > 1]
    return kde, segs


def gw_box(ax, text=True):
    """LIGO/Virgo 2018: R = 11.9 +/- 1.4 km (90%) for the two stars of GW170817,
    whose masses were 1.17-1.60 Msun (low-spin prior, 90%)."""
    ax.add_patch(Rectangle((11.9 - 1.4, 1.17), 2.8, 0.43, facecolor=ps.RAMPS[ps.C_GW][0],
                           edgecolor=ps.C_GW, lw=0.9, zorder=1, alpha=0.75))
    if text:
        ax.text(11.9, 1.10, "GW170817\n(LIGO/Virgo 2018, 90%)", ha="center", va="top",
                fontsize=6.8, color=ps.INK_SECONDARY)


def mr_axes(ax):
    ax.set_xlim(*R_RANGE)
    ax.set_ylim(*M_RANGE)
    ax.set_xlabel("Equatorial radius R (km)")
    ax.set_ylabel("Gravitational mass M (M$_\\odot$)")
    # No star with a causal EOS (c_s <= c) is more compact than R = 2.8245 GM/c^2: the
    # maximum-mass star of p = eps - eps0 (Koranda, Stergioulas & Friedman 1997; checked
    # in test_physics.py)
    m = np.linspace(0, 3, 50)
    ax.fill_betweenx(m, 0, RCAUSAL_GM * m * E.MSUN_KM, color=ps.GRID, zorder=0, lw=0)
    ax.text(R_RANGE[0] + 0.15, M_RANGE[1] - 0.08, "no causal\nequation of state\nreaches here",
            fontsize=6.5, color=ps.MUTED, ha="left", va="top")


# --- 1. From Oppenheimer & Volkoff to now ------------------------------------------------------

def fig_ov_to_now():
    curves = named_curves()
    fig, ax = plt.subplots(figsize=(7.0, 5.2))
    mr_axes(ax)
    ax.set_ylim(0, 2.95)
    j0740_band(ax, outside=True)
    read_set = [d["label"] for d in cfg.NAMED_EOS.values()]
    items = []
    for name in read_set:
        c = curves[name]
        ax.plot(c["r"], c["m"], color=ps.MUTED, lw=1.0, zorder=3)
        i = int(np.argmax(c["m"]))
        items.append((c["r"][i], c["m"][i], name))
    ov = curves["Free neutrons (OV 1939)"]
    ax.plot(ov["r"], ov["m"], color=ps.INK, lw=2.0, zorder=4)
    i = int(np.argmax(ov["m"]))
    ax.plot(ov["r"][i], ov["m"][i], "o", color=ps.INK, ms=5, zorder=5)
    ax.annotate(f"Oppenheimer & Volkoff 1939:\nfree neutrons, M$_{{max}}$ = {ov['m_max']:.2f} "
                f"M$_\\odot$\nat R = {ov['r'][i]:.1f} km", xy=(ov["r"][i], ov["m"][i]),
                xytext=(7.75, 0.42), fontsize=7.5, color=ps.INK, ha="left", va="top",
                arrowprops=dict(arrowstyle="-", color=ps.INK, lw=0.7, shrinkA=2, shrinkB=4))
    ps.place_labels(ax, sorted(items, key=lambda t: -t[1]))
    ax.set_title(f"Mass-radius curves: a free neutron gas (1939) and {len(items)} nuclear "
                 "equations of state")
    ps.caption(fig, f"Curves of {len(items)} published equations of state (LALSuite tables, the "
               "set of Read et al. 2009) and Oppenheimer & Volkoff's ideal neutron Fermi gas, "
               "solved with this project's TOV code. Each curve ends at its maximum mass. Grey "
               "band: the heaviest precisely weighed pulsar (Fonseca et al. 2021).")
    return ps.save(fig, FIG / "fig01_ov1939_to_now")


# --- 2. Every constraint on one plot ------------------------------------------------------------

NICER_SHOWN = {
    "X-PSI": ["J0030_kini26", "J0740_salmi24", "J0437_choudhury24", "J0614_mauviard25",
              "J1614_mauviard26"],
    "IM": ["J0030_miller19", "J0740_dittmann24", "J0437_miller26", "J0614_miller26"],
}
EOS_SHOWN = ["SLy", "APR4", "MPA1", "H4", "MS1", "WFF1", "ALF2", "DD2 (BSk24 crust)", "PAL6"]


def fig_constraints():
    import pandas as pd
    curves = named_curves()
    sc = pd.read_csv(cfg.DERIVED_DIR / "scorecard.csv")
    ok = dict(zip(sc["label"], sc["pass_mass"] & sc["pass_gw"]))
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 5.4), sharey=True,
                             gridspec_kw=dict(wspace=0.08))
    for ax, team in zip(axes, ("X-PSI", "IM")):
        mr_axes(ax)
        ax.set_ylim(0.8, 2.9)
        j0740_band(ax, label=(team == "IM"), outside=True)
        ax.add_patch(Rectangle((11.9 - 1.4, 1.17), 2.8, 0.43, facecolor=ps.RAMPS[ps.C_GW][0],
                               edgecolor=ps.C_GW, lw=0.9, zorder=1, alpha=0.75))
        box = np.array([[10.5, 1.17], [13.3, 1.17], [13.3, 1.6], [10.5, 1.6], [10.5, 1.17]])
        box = np.vstack([np.linspace(box[i], box[i + 1], 30) for i in range(4)])
        obstacles = [box]
        pulsars = []
        for key in NICER_SHOWN[team]:
            kde, segs = nicer_contours(ax, key, ps.TEAM_COLOR[team])
            obstacles += segs
            i, j = np.unravel_index(np.argmax(kde.pdf_grid), kde.pdf_grid.shape)
            psr = nicer.source(key)["psr"].split("+")[0].split("-")[0]
            pulsars.append((kde.r_axis[j], kde.m_axis[i], psr))
        eos_items = []
        for name in EOS_SHOWN:
            c = curves[name]
            good = ok.get(name, False)
            ax.plot(c["r"], c["m"], color=ps.INK_SECONDARY if good else ps.MUTED,
                    lw=1.1, ls="-" if good else (0, (3, 2)), zorder=4)
            k = int(np.argmax(c["m"]))
            eos_items.append((c["r"][k], c["m"][k], name.replace(" (BSk24 crust)", "")))
        ps.place_labels(ax, pulsars, obstacles, fontsize=7.2, color=ps.INK)
        ps.place_labels(ax, eos_items, obstacles, fontsize=6.4)
        ps.place_labels(ax, [(11.9, 1.17, "GW170817 (90%)")], obstacles, fontsize=6.8)
        ax.set_title(f"{ps.TEAM_NAME[team]}: NICER 68% and 95% regions")
    axes[1].set_ylabel("")
    handles = [Patch(facecolor=ps.RAMPS[ps.C_XPSI][1], label="NICER, X-PSI team"),
               Patch(facecolor=ps.RAMPS[ps.C_IM][1], label="NICER, Illinois-Maryland team"),
               Patch(facecolor=ps.RAMPS[ps.C_GW][0], edgecolor=ps.C_GW, label="GW170817"),
               Line2D([], [], color=ps.INK_SECONDARY, label="EOS that passes M$_{max}$ and GW170817"),
               Line2D([], [], color=ps.MUTED, ls=(0, (3, 2)), label="EOS that fails one of them")]
    fig.legend(handles=handles, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.06),
               fontsize=7.4)
    ps.caption(fig, "Contours: kernel density estimates of each team's published posterior "
               "samples, using the most recent analysis of each pulsar (labels at the most "
               "probable point). Grey band: radio-timing mass of J0740 (Fonseca et al. 2021). Box: "
               "LIGO/Virgo's spectral-EOS radius for GW170817's two stars, 11.9 ± 1.4 km over "
               "their mass range 1.17-1.60 M☉. Dark grey curves pass the mass and tidal tests of "
               "Fig. 3, dashed ones fail at least one.", y=-0.1)
    return ps.save(fig, FIG / "fig02_all_constraints")


# --- posteriors, scorecard and comparisons ------------------------------------------------

SCORE_SKIP = {"SLy4", "SkI2 (BSk24 crust)", "SLy230a (BSk24 crust)"}




#: Readable names for the scenarios in the comparison figure.
SCENARIO_SHORT = {
    "gw_lvk": "GW170817, M_TOV ≥ 1.97",
    "xpsi_2021": "X-PSI J0030 + J0740 (2021)",
    "im_2021": "IM J0030 + J0740 (2021)",
    "xpsi_now": "X-PSI, 5 pulsars",
    "xpsi_now_stammler": "X-PSI, Stammler's J0437",
    "im_now": "IM, 4 pulsars",
}


# --- glitches ----------------------------------------------------------------------------------

def fig_glitch_sizes():
    import glitches as G
    df = G.catalogue()
    sd = G.size_distribution(df)
    ok = df[(df["dnu_nu"] > 0) & ~df["magnetar"]]
    x = np.log10(ok["dnu_nu"])
    fig, ax = plt.subplots(figsize=(7.0, 4.0))
    bins = np.arange(-12, -4.75, 0.25)
    counts, _, _ = ax.hist(x, bins=bins, color=ps.RAMPS[ps.BLUE][1], edgecolor=ps.SURFACE, lw=1.0)
    best = sd["frac"]["fits"][sd["frac"]["best"]]
    xx = np.linspace(-12, -4.5, 400)
    scale = len(x) * 0.25
    total = np.zeros_like(xx)
    centres = 0.5 * (bins[1:] + bins[:-1])
    for mu, sg, w in zip(best["means"], best["sigmas"], best["weights"]):
        comp = w * np.exp(-0.5 * ((xx - mu) / sg) ** 2) / (sg * np.sqrt(2 * np.pi)) * scale
        total += comp
        ax.plot(xx, comp, color=ps.INK_SECONDARY, lw=1.0, ls=(0, (3, 2)))
        top = counts[np.abs(centres - mu) < 0.6].max()
        mant, ex = f"{10**mu:.1e}".split("e")
        ax.text(mu, top + 3, f"peak at {mant}×10$^{{{int(ex)}}}$\n(weight {w:.2f})",
                ha="center", va="bottom", fontsize=7.2, color=ps.INK_SECONDARY)
    ax.plot(xx, total, color=ps.INK, lw=1.4)
    ax.set_ylim(0, counts.max() * 1.25)
    ax.set_xlabel("Glitch size log$_{10}$(Δν/ν)")
    ax.set_ylabel("Glitches per 0.25 dex")
    ax.set_title(f"Sizes of {sd['n_glitches']} glitches in {sd['n_pulsars']} pulsars")
    ps.caption(fig, "Jodrell Bank Glitch Catalogue (Basu et al. 2022 and updates; downloaded "
               "December 2026), magnetars left out. Solid line: the two-component Gaussian "
               "mixture preferred by the Bayesian information criterion; dashed: its components. "
               "Small glitches are missed in noisy pulsars, so the left side is incomplete.")
    return ps.save(fig, FIG / "fig07_glitch_sizes")


def fig_vela():
    import glitches as G
    df = G.catalogue()
    v = df[df["jname"] == cfg.VELA_JNAME].sort_values("mjd")
    res = G.vela(df)
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10.0, 4.0),
                                  gridspec_kw=dict(width_ratios=[1.6, 1]))
    t = v["year"].to_numpy()
    cum = np.cumsum(v["dnu_nu"].to_numpy()) * 1e6
    ax.step(np.r_[t[0] - 1.5, t, 2026.95], np.r_[0, cum, cum[-1]], where="post",
            color=ps.BLUE, lw=1.6, label=f"Σ Δν/ν over its {len(t)} glitches")
    nl = res["lel_window"]["n"]
    for key, ls, lab in (("lel_window", (0, (3, 2)), f"fit to the {nl} glitches of 1969-1996\n"
                          "(Link et al. 1999 used 13)"),
                         ("all", "-", f"fit to all {len(t)} glitches, 1969-2024")):
        a = res[key]
        sel = (t >= a["t0"] - 1e-6) & (t <= a["t1"] + 1e-6)
        b = np.polyfit(t[sel], cum[sel], 1)
        tt0 = np.array([a["t0"], a["t1"]])
        g = res["g_" + key]
        ax.plot(tt0, np.polyval(b, tt0), color=ps.INK_SECONDARY, lw=1.0, ls=ls,
                label=f"{lab}:\nA = {a['a_per_yr']*1e7:.2f}×10$^{{-7}}$/yr, G = {100*g:.2f}%")
    ax.set_xlim(1966, 2028)
    ax.set_xlabel("Year")
    ax.set_ylabel("Cumulative Σ Δν/ν (10$^{-6}$)")
    ax.set_title("Vela pulsar: cumulative glitch size, 1969-2024")
    ax.legend(loc="upper left", fontsize=7.2, handlelength=2.6)
    big = v[v["dnu_nu"] >= 1e-7]
    dt = np.diff(big["mjd"].to_numpy()) / 365.25
    ax2.hist(dt, bins=np.arange(0, 6.01, 0.5), color=ps.RAMPS[ps.BLUE][1], edgecolor=ps.SURFACE)
    b7 = res["big_1e-07"]
    ax2.axvline(b7["mean_interval_yr"], color=ps.INK, lw=1.0)
    ax2.set_ylim(0, ax2.get_ylim()[1] * 1.12)
    ax2.text(b7["mean_interval_yr"] + 0.1, ax2.get_ylim()[1] * 0.97,
             f"mean {b7['mean_interval_yr']:.2f} yr\nscatter {b7['std_interval_yr']:.2f} yr",
             fontsize=7, color=ps.INK, va="top")
    ax2.set_xlabel("Years between large glitches (Δν/ν ≥ 10$^{-7}$)")
    ax2.set_ylabel("Intervals")
    ax2.set_title(f"Intervals between its {b7['n']} large glitches")
    ps.caption(fig, "Jodrell Bank Glitch Catalogue. A is the slope of the cumulative sum; the "
               "fraction of the spin-down that glitches give back is G = A × ν/|ν̇|, with ν/|ν̇| = "
               f"{res['spin_down_time_kyr']:.1f} kyr from the ATNF catalogue. Link, Epstein & "
               "Lattimer (1999) found A = 6.44×10$^{-7}$/yr and G = 1.4% from the 13 glitches "
               "they had for 1969-1996; our fit to the catalogue's 14 is 9% steeper, and we "
               "could not find why (see README).")
    return ps.save(fig, FIG / "fig08_vela")


def fig_j0537():
    import glitches as G
    j = G.j0537()
    size = np.array(j["size_uhz"])
    wait = np.array(j["wait_d"])
    year = np.array(j["year"])
    used = np.array(j["used"])
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    for sel, col, era in ((used & (year < 2012), ps.BLUE, "RXTE"),
                          (used & (year > 2016), ps.ORANGE, "NICER")):
        lab = f"{era} era ({int(year[sel].min())}-{int(year[sel].max())}), {sel.sum()} waits"
        ax.plot(size[sel], wait[sel], "o", ms=5.5, color=col, mec=ps.SURFACE, mew=0.8, label=lab)
    a = j["all"]
    xx = np.linspace(0, size[used].max() * 1.05, 10)
    ax.plot(xx, a["slope_d_per_uhz"] * xx + a["intercept_d"], color=ps.INK, lw=1.2)
    ax.text(0.98, 0.05,
            f"line: wait = {a['slope_d_per_uhz']:.2f} d/µHz × Δν + {a['intercept_d']:.0f} d, "
            f"r = {a['r']:.2f}\nAntonopoulou et al. 2018: 5.17 d/µHz × Δν + 22.8 d",
            transform=ax.transAxes, fontsize=7, color=ps.INK, ha="right", va="bottom")
    ax.set_xlabel("Glitch size Δν (µHz)")
    ax.set_ylabel("Days until the next glitch")
    ax.set_title("PSR J0537-6910: glitch size vs wait until the next glitch")
    ax.legend(loc="upper left")
    ps.caption(fig, f"{j['n']} glitches (Jodrell Bank Glitch Catalogue). The one wait that spans "
               "the 2011-2017 gap in X-ray monitoring is left out.")
    return ps.save(fig, FIG / "fig09_j0537")


def fig_activity():
    import glitches as G
    pa = G.population_activity()
    pooled = G.pooled_ratio(pa)
    fig, ax = plt.subplots(figsize=(6.6, 4.6))
    x = pa["f1"].abs().to_numpy()
    y = pa["nudot_g"].to_numpy()
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(5e-16, 3e-9)
    ax.set_ylim(1e-19, 1e-11)
    ax.axvspan(1e-14, 3.2e-11, color=ps.WASH, lw=0, zorder=0)
    ax.text(np.sqrt(1e-14 * 3.2e-11), 4e-12, "range of the pooled ratio", fontsize=6.8,
            color=ps.MUTED, ha="center", va="center")
    ax.plot(x, y, "o", ms=4.5, color=ps.BLUE, mec=ps.SURFACE, mew=0.6, zorder=3)
    xx = np.geomspace(5e-16, 3e-9, 10)
    ax.plot(xx, 0.01 * xx, color=ps.INK_SECONDARY, lw=1.0, ls=(0, (3, 2)), zorder=2)
    # rotate the line's label to the line's on-screen angle
    p0, p1 = ax.transData.transform([(1e-15, 1e-17), (1e-13, 1e-15)])
    ang = np.degrees(np.arctan2(p1[1] - p0[1], p1[0] - p0[0]))
    ax.annotate("1% of the spin-down", (2e-15, 2e-17), xytext=(-4, 5), textcoords="offset points",
                rotation=ang, rotation_mode="anchor", fontsize=7, color=ps.INK_SECONDARY,
                ha="left", va="bottom")
    for jn, lab in ((cfg.VELA_JNAME, "Vela"), (cfg.CRAB_JNAME, "Crab"),
                    (cfg.BIG_GLITCHER_JNAME, "J0537-6910")):
        r = pa[pa["jname"] == jn]
        if len(r):
            ax.annotate(lab, (abs(r["f1"].iloc[0]), r["nudot_g"].iloc[0]), xytext=(6, -2),
                        textcoords="offset points", fontsize=7, color=ps.INK)
    ax.set_xlabel("Spin-down rate |ν̇| (Hz/s)")
    ax.set_ylabel("Average spin-up from glitches (Hz/s)")
    ax.set_title("Spin-up from glitches vs spin-down, per pulsar")
    ps.caption(fig, f"{len(pa)} pulsars with at least two glitches (Jodrell Bank Glitch "
               "Catalogue; spin-down from ATNF). Spin-up = sizes after the first glitch over the "
               "span from first to last. Pooled over the shaded range, glitches return "
               f"{100*pooled['ratio']:.2f} ± {100*pooled['err']:.2f}% of the spin-down "
               f"({pooled['n']} pulsars; Fuentes et al. 2017: 1.2 ± 0.1%).")
    return ps.save(fig, FIG / "fig10_glitch_activity")


def fig_scorecard():
    import pandas as pd
    import posterior as P
    from scorecard import LT_HPD90
    sc = pd.read_csv(cfg.DERIVED_DIR / "scorecard.csv")
    sc = sc[~sc["label"].isin(SCORE_SKIP)].sort_values("m_max").reset_index(drop=True)
    names = [s.replace(" (BSk24 crust)", "").replace("Free neutrons (OV 1939)",
                                                    "free neutrons (OV 1939)") for s in sc["label"]]
    y = np.arange(len(sc))
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 5.6), sharey=True,
                             gridspec_kw=dict(wspace=0.08))
    ax1, ax2, ax3 = axes
    top = len(sc) - 0.35

    def dots(ax, x, ok, neutral=False):
        for yi, xi, good in zip(y, x, ok):
            if not np.isfinite(xi):
                ax.text(ax.get_xlim()[0], yi, "  no 1.4 M$_\\odot$ star", fontsize=6.5,
                        color=ps.MUTED, va="center")
                continue
            if neutral:
                ax.plot(xi, yi, "D", ms=4.5, color=ps.INK_SECONDARY, zorder=4)
            else:
                ax.plot(xi, yi, "o", ms=6, mfc=ps.INK if good else ps.SURFACE, mec=ps.INK,
                        mew=1.2, zorder=4)

    ax1.set_xlim(0.5, 2.9)
    ax1.axvspan(2.08 - 0.07, 2.08 + 0.07, color=ps.WASH, lw=0, zorder=0)
    ax1.text(2.08, top, "J0740+6620", ha="center", va="bottom", fontsize=6.8,
             color=ps.INK_SECONDARY)
    dots(ax1, sc["m_max"].to_numpy(), sc["pass_mass"].to_numpy())
    ax1.set_xlabel("Maximum mass M$_{TOV}$ (M$_\\odot$)")
    ax1.set_title("Heaviest pulsar", loc="left")
    ax2.set_xscale("log")
    ax2.set_xlim(40, 4000)
    lo, hi = LT_HPD90
    ax2.axvspan(lo, hi, color=ps.RAMPS[ps.C_GW][0], lw=0, zorder=0)
    ax2.text(np.sqrt(lo * hi), top, f"GW170817: {lo:.0f}-{hi:.0f} (90%)", ha="center",
             va="bottom", fontsize=6.8, color=ps.INK_SECONDARY)
    dots(ax2, sc["lt_q087"].to_numpy(), sc["pass_gw"].to_numpy())
    ax2.set_xlabel("Tidal deformability Λ̃ of GW170817 (q = 0.87)")
    ax2.set_title("Tides in GW170817", loc="left")
    ax3.set_xlim(9.5, 16.0)
    for scn, col, lab in (("xpsi_now", ps.C_XPSI, "X-PSI"), ("im_now", ps.C_IM, "IM")):
        iv = P.interval(P.load(scn)["r14"], 0.9)
        ax3.axvspan(iv["median"] - iv["minus"], iv["median"] + iv["plus"],
                    color=ps.RAMPS[col][0], alpha=0.6, lw=0, zorder=0)
        ax3.text(iv["median"], top, lab, ha="center", va="bottom", fontsize=6.8,
                 color=ps.INK_SECONDARY)
    dots(ax3, sc["r14"].to_numpy(), np.ones(len(sc), bool), neutral=True)
    ax3.set_xlabel("Radius of a 1.4 M$_\\odot$ star (km)")
    ax3.set_title("NICER radii (for reference)", loc="left")
    ax1.set_yticks(y, names)
    ax1.set_ylim(-0.7, len(sc) + 0.6)
    for ax in axes:
        ax.grid(axis="y", visible=False)
        ax.tick_params(axis="y", length=0)
    fig.suptitle(f"{len(sc)} equations of state against three kinds of measurement",
                 x=0.02, ha="left", fontsize=11, fontweight="bold")
    handles = [Line2D([], [], ls="", marker="o", ms=6, mfc=ps.INK, mec=ps.INK, label="passes"),
               Line2D([], [], ls="", marker="o", ms=6, mfc=ps.SURFACE, mec=ps.INK, mew=1.2,
                      label="fails")]
    fig.legend(handles=handles, loc="upper right", ncol=2, bbox_to_anchor=(0.98, 1.0))
    ps.caption(fig, "Fails the mass test: P(M_TOV > mass of J0740) < 5% (Fonseca et al. 2021: "
               "2.08 ± 0.07 M☉). Fails the tidal test: Λ̃ outside LIGO/Virgo's 90% interval "
               "70-720 at GW170817's chirp mass and mass ratio 0.87 (Abbott et al. 2019). "
               "Right: R1.4 of each equation of state (diamonds) against the 90% range from "
               "this project's fits to each team's NICER results (Fig. 4); how well each "
               "equation of state fits the NICER data is in the README. Not shown: SLy4 "
               "(identical to SLy) and two crust swaps that move R1.4 by under 12 m.", y=-0.01)
    return ps.save(fig, FIG / "fig03_scorecard")


def _band(post, curve, keep=None, min_frac=0.5, cut_rho=False):
    import posterior as P
    arr = post[curve].copy()
    if keep is not None:
        arr = arr[keep]
    if cut_rho:  # only densities reached inside the heaviest star
        rc = post["rho_c_max"] if keep is None else post["rho_c_max"][keep]
        arr[P.RHO_GRID[None, :] > rc[:, None]] = np.nan
    frac = np.mean(np.isfinite(arr), axis=0)
    with np.errstate(all="ignore"):
        pct = np.nanpercentile(arr, [5, 50, 95], axis=0)
    pct[:, frac < min_frac] = np.nan
    return pct


def _mr_band(ax, scn, color, label, z=2, fill_alpha=0.35):
    import posterior as P
    pct = _band(P.load(scn), "r_curve")
    m = P.M_GRID
    ok = np.isfinite(pct[0])
    ax.fill_betweenx(m[ok], pct[0, ok], pct[2, ok], color=ps.RAMPS[color][0], alpha=fill_alpha,
                     lw=0, zorder=z)
    for k in (0, 2):
        ax.plot(pct[k, ok], m[ok], color=color, lw=1.0, zorder=z + 1)
    ax.plot(pct[1, ok], m[ok], color=color, lw=1.4, ls=(0, (4, 2)), zorder=z + 1, label=label)
    top = np.where(ok)[0][-1]
    return pct[1, top], m[top]


def fig_posterior_mr():
    import posterior as P
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 5.0), sharey=True,
                             gridspec_kw=dict(wspace=0.06))
    sets = (("2021", "xpsi_2021", "im_2021", "NICER results of 2021 (J0030, J0740)"),
            ("now", "xpsi_now", "im_now", "NICER results to 2026 (4-5 pulsars)"))
    for ax, (tag, sx, si, title) in zip(axes, sets):
        ax.set_xlim(9.0, 15.0)
        ax.set_ylim(1.0, 2.45)
        ax.set_xlabel("Radius R (km)")
        _mr_band(ax, "gw_j0740", ps.C_GW, "GW170817 + J0740 mass only", z=1, fill_alpha=0.5)
        _mr_band(ax, sx, ps.C_XPSI, "+ X-PSI team's NICER radii", z=3)
        _mr_band(ax, si, ps.C_IM, "+ Illinois-Maryland team's NICER radii", z=5)
        ax.set_title(title)
        ax.legend(loc="upper left", fontsize=7.2)
        for scn in (sx, si, "gw_j0740"):
            iv = P.interval(P.load(scn)["r14"], 0.9)
            ax.plot([iv["median"]], [1.4], "o", ms=5, color=ps.SCENARIO_COLOR[scn],
                    mec=ps.SURFACE, mew=0.8, zorder=9)
        ax.axhline(1.4, color=ps.AXIS, lw=0.7, zorder=0)
    axes[0].set_ylabel("Mass M (M$_\\odot$)")
    fig.suptitle("What each team's NICER radii imply for all neutron stars: 90% bands of R(M)",
                 x=0.02, ha="left", fontsize=11, fontweight="bold")
    ps.caption(fig, "Posterior bands of this project's piecewise-polytrope fits (dynesty): "
               "solid lines are the 5th and 95th percentiles of the radius at each mass, dashed "
               "the median, over equations of state that reach that mass (cut where fewer than "
               "half do). All fits include GW170817's tides and require causality; the 2021 fits "
               "add J0348's radio mass, the newer Illinois-Maryland fit J1614's. Dots: median "
               "R at 1.4 M☉.", y=-0.01)
    return ps.save(fig, FIG / "fig04_posterior_mr")


def _lvk_pressure_band():
    d = np.loadtxt(cfg.RAW_DIR / "gw" / "P1800115" / "Pressure_density_credible_levels.dat")
    return 10 ** d[:, 0], 10 ** d[:, 1:]


def fig_pressure():
    import posterior as P
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.6), sharey=True,
                             gridspec_kw=dict(wspace=0.06))
    rho = P.RHO_GRID
    rho_l, p_l = _lvk_pressure_band()
    for ax in axes:
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(1e14, 2.2e15)
        ax.set_ylim(1e32, 3e36)
        ax.set_xlabel("Rest-mass density ρ (g/cm³)")
        for mult, lab in ((1, "ρ$_{nuc}$"), (2, "2ρ$_{nuc}$"), (6, "6ρ$_{nuc}$")):
            ax.axvline(mult * P.RHO_NUC_LVK, color=ps.AXIS, lw=0.8, ls=(0, (2, 2)), zorder=0)
            ax.text(mult * P.RHO_NUC_LVK * 1.04, 1.3e32, lab, fontsize=7, color=ps.MUTED)

    def band(ax, scn, color, label, z, fill=True, alpha=0.5):
        post = P.load(scn)
        pct = 10 ** _band(post, "logp_curve", cut_rho=True)
        ok = np.isfinite(pct[0])
        if fill:
            ax.fill_between(rho[ok], pct[0, ok], pct[2, ok], color=ps.RAMPS[color][0],
                            alpha=alpha, lw=0, zorder=z)
        for k in (0, 2):
            ax.plot(rho[ok], pct[k, ok], color=color, lw=1.0, zorder=z + 1)
        ax.plot(rho[ok], pct[1, ok], color=color, lw=1.4, ls=(0, (4, 2)), zorder=z + 1,
                label=label)
        return P.interval(post["p_2nuc"], 0.9)

    ax = axes[0]
    ax.plot(rho_l, p_l[:, 0], color=ps.INK, lw=1.0, zorder=6,
            label="LIGO/Virgo 2018, spectral EOS (5-95%)")
    ax.plot(rho_l, p_l[:, 3], color=ps.INK, lw=1.0, zorder=6)
    iv = band(ax, "gw_lvk", ps.C_GW, "this project, piecewise polytropes (5-95%)", 2)
    x2 = 2 * P.RHO_NUC_LVK
    ax.errorbar([x2 * 0.95], [3.5e34], yerr=[[1.7e34], [2.7e34]], fmt="s", ms=4, color=ps.INK,
                capsize=2, lw=1.0, zorder=8)
    ax.errorbar([x2 * 1.05], [iv["median"]], yerr=[[iv["minus"]], [iv["plus"]]], fmt="o", ms=4,
                color=ps.C_GW, mec=ps.SURFACE, capsize=2, lw=1.0, zorder=8)
    ax.text(1.05e15, 2.2e32,
            f"p(2ρ$_{{nuc}}$), 90%:\nLIGO/Virgo (square) 3.5$^{{+2.7}}_{{-1.7}}$\nthis project "
            f"(dot) {iv['median']/1e34:.1f}$^{{+{iv['plus']/1e34:.1f}}}_{{-{iv['minus']/1e34:.1f}}}$"
            "\n×10$^{34}$ dyn/cm²", fontsize=6.8, color=ps.INK_SECONDARY, va="bottom",
            ha="center")
    ax.set_title("GW170817 alone (M$_{TOV}$ ≥ 1.97 M$_\\odot$, c$_s$ < 1.1c)")
    ax.set_ylabel("Pressure p (dyn/cm²)")
    ax.legend(loc="upper left", fontsize=7)
    ax = axes[1]
    band(ax, "gw_j0740", ps.C_GW, "GW170817 + J0740 mass", 1, alpha=0.6)
    band(ax, "xpsi_now", ps.C_XPSI, "+ X-PSI NICER radii", 3, fill=False)
    band(ax, "im_now", ps.C_IM, "+ Illinois-Maryland NICER radii", 5, fill=False)
    ax.set_title("Adding NICER (results to 2026)")
    ax.legend(loc="upper left", fontsize=7)
    fig.suptitle("Pressure against density inside neutron stars: 90% bands",
                 x=0.02, ha="left", fontsize=11, fontweight="bold")
    ps.caption(fig, "Solid lines: 5th and 95th percentiles; dashed: medians. Each draw's curve "
               "stops at the central density of its heaviest star, and bands are cut where fewer "
               "than half the draws reach that density. ρ$_{nuc}$ = 2.8×10¹⁴ g/cm³ as in "
               "LIGO/Virgo (2018), whose released 5th-95th percentile band is drawn in black. "
               "Their spectral models follow SLy below about half ρ$_{nuc}$; ours follow SLy's "
               "crust only up to where the first core polytrope crosses it, anywhere from "
               "5×10¹² to 4×10¹⁴ g/cm³ - hence our wider band at low density.", y=-0.01)
    return ps.save(fig, FIG / "fig05_pressure_density")


def fig_compare():
    import posterior as P
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 5.4),
                             gridspec_kw=dict(width_ratios=[1.25, 1], wspace=0.85))
    for ax, rows, q, xl in ((axes[0], cfg.PUBLISHED_R14, "r14", "Radius of a 1.4 M$_\\odot$ star (km)"),
                            (axes[1], cfg.PUBLISHED_MTOV, "m_max", "Maximum mass M$_{TOV}$ (M$_\\odot$)")):
        ticks, labels = [], []
        for k, row in enumerate(rows):
            name, v, up, dn, lev, scn = row[:6]
            y0 = -3.0 * k
            iv = P.interval(P.load(scn)[q], lev)
            col = ps.SCENARIO_COLOR[scn]
            ax.errorbar([v], [y0], xerr=[[dn], [up]], fmt="s", ms=4.5, color=ps.INK, lw=1.2,
                        capsize=0)
            ax.errorbar([iv["median"]], [y0 - 1], xerr=[[iv["minus"]], [iv["plus"]]], fmt="o",
                        ms=5, color=col, mec=ps.SURFACE, lw=1.6, capsize=0)
            ticks += [y0, y0 - 1]
            labels += [f"{name}, {int(lev*100)}%", f"this project: {SCENARIO_SHORT[scn]}"]
        ax.set_yticks(ticks, labels, fontsize=7)
        for t, lab in zip(ax.get_yticklabels(), labels):
            t.set_color(ps.INK if not lab.startswith("this") else ps.INK_SECONDARY)
        ax.set_xlabel(xl)
        ax.grid(axis="y", visible=False)
        ax.tick_params(axis="y", length=0)
        ax.set_ylim(-3.0 * len(rows) + 1.2, 0.9)
    axes[0].set_title("Radius at 1.4 M$_\\odot$", fontsize=9.5)
    axes[1].set_title("Maximum mass", fontsize=9.5)
    fig.suptitle("Published equation-of-state fits and this project's, at the same credible level",
                 x=0.02, ha="left", fontsize=11, fontweight="bold")
    ps.caption(fig, "Black squares: published medians and credible intervals at the level each "
                    "paper quotes; coloured dots: this project's posterior from the same NICER "
                    "results at the same level (blue X-PSI, orange Illinois-Maryland, green "
                    "GW170817 only). The published fits use other equation-of-state priors - "
                    "chiral effective field theory at low density (Raaijmakers, Mendes, "
                    "Stammler), Gaussian processes (Legred, Miller 2026), the spectral model "
                    "(LIGO/Virgo) - and some add GW190425, the AT2017gfo kilonova or more "
                    "pulsars. Miller+2021 is their piecewise-polytrope result.", y=-0.01)
    return ps.save(fig, FIG / "fig06_compare_published")


def fig_superfluid():
    import posterior as P
    import superfluid as S
    sf = S.load()
    req = sf["requirement"]
    curves = named_curves()
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.8), gridspec_kw=dict(wspace=0.22))
    ax.set_yscale("log")
    ax.set_xlim(0.5, 2.3)
    ax.set_ylim(0.005, 0.3)
    shown = ["SLy", "APR4", "MPA1", "H4", "DD2 (BSk24 crust)"]
    for k, name in enumerate(shown):
        c = curves[name]
        sel = c["m"] >= 0.5
        ax.plot(c["m"][sel], c["crust"][sel], color=ps.MUTED, lw=0.9, zorder=3,
                label="published EOS: SLy, APR4, MPA1,\nH4, DD2" if k == 0 else None)
    for scn, col, lab in (("xpsi_now", ps.C_XPSI, "X-PSI fit"),
                          ("im_now", ps.C_IM, "Illinois-Maryland fit")):
        post = P.load(scn)
        pt = S.transition_pressure(post["theta"])
        pct = _band(post, "crust_curve", keep=pt <= S.PT_MAX_NUCLEAR)
        ok = np.isfinite(pct[0])
        ax.fill_between(P.M_GRID[ok], pct[0, ok], pct[2, ok], color=ps.RAMPS[col][0], alpha=0.4,
                        lw=0, zorder=2)
        for k in (0, 2):
            ax.plot(P.M_GRID[ok], pct[k, ok], color=col, lw=1.0, zorder=2)
        ax.plot(P.M_GRID[ok], pct[1, ok], color=col, lw=1.4, ls=(0, (4, 2)), zorder=2, label=lab)
    for need, lab in ((req["need_plain"], f"Vela needs {100*req['need_plain']:.1f}%"),
                      (req["need_entrained"], f"{100*req['need_entrained']:.1f}% with entrainment")):
        ax.axhline(need, color=ps.INK, lw=1.1, zorder=5)
        ax.text(2.28, need * 1.07, lab, fontsize=7.2, color=ps.INK, ha="right", va="bottom",
                zorder=6, bbox=dict(fc=ps.SURFACE, ec="none", pad=0.6, alpha=0.85))
    ax.set_xlabel("Mass M (M$_\\odot$)")
    ax.set_ylabel("Crust's share of the moment of inertia, I$_{crust}$/I")
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{100*v:g}%"))
    ax.set_title("Crust's share of the moment of inertia vs mass")
    ax.legend(loc="lower left", fontsize=7)
    ax2.set_xlim(8.0, 16.5)
    ax2.set_ylim(0.3, 2.4)
    _mr_band(ax2, "xpsi_now", ps.C_XPSI, "X-PSI fit", z=2)
    _mr_band(ax2, "im_now", ps.C_IM, "Illinois-Maryland fit", z=4)
    m = np.linspace(0.3, 2.4, 50)
    ax2.plot(3.6 + 3.9 * m, m, color=ps.INK, lw=1.1, zorder=7)
    ax2.plot(8.51 + 5.23 * m, m, color=ps.INK, lw=1.1, ls=(0, (4, 2)), zorder=7)
    ax2.text(8.15, 2.27, "Link et al. 1999 (1.4%):\nR ≥ 3.6 + 3.9 M", fontsize=7, color=ps.INK,
             ha="left", va="center")
    ax2.annotate("Chamel 2013, with\nentrainment:\nR ≥ 8.51 + 5.23 M", xy=(16.0, (16.0 - 8.51) / 5.23),
                 xytext=(14.2, 1.85), fontsize=7, color=ps.INK, ha="left", va="center",
                 arrowprops=dict(arrowstyle="-", color=ps.INK, lw=0.7, shrinkA=2, shrinkB=2))
    ax2.set_xlabel("Radius R (km)")
    ax2.set_ylabel("Mass M (M$_\\odot$)")
    ax2.set_title("Published glitch limits: stars must lie right of a line")
    ax2.legend(loc="lower right", fontsize=7)
    s_now = {k: sf["scenarios"][k]["nuclear"] for k in ("xpsi_now", "im_now")}
    ps.caption(fig, "Left: 90% bands (solid) and medians (dashed) from this project's fits, over "
               "draws whose crust-core pressure lies within nuclear models (P_t ≤ "
               f"{S.PT_MAX_NUCLEAR} MeV/fm³); horizontal lines: what Vela's glitches need "
               f"(G = {100*req['g_vela']:.2f}% from Fig. 8; entrained neutrons are "
               f"{req['mstar']} times heavier). A 1.4 M☉ crust holds 1.6% with probability "
               f"{s_now['xpsi_now']['p_plain_14']:.2f} (X-PSI) and {s_now['im_now']['p_plain_14']:.2f} "
               "(IM); the heaviest star whose crust holds 8.2% has a median mass of "
               f"{s_now['xpsi_now']['m_glitch_entrained']['median']:.2f} and "
               f"{s_now['im_now']['m_glitch_entrained']['median']:.2f} M☉. Right: the same fits "
               "with the published analytic limits.", y=-0.01)
    return ps.save(fig, FIG / "fig11_superfluid")


def main(argv=None) -> list:
    """Draw the figures named in argv (all of them by default)."""
    ps.use_style()
    names = list(argv or []) or sorted(n for n in globals() if n.startswith("fig_"))
    written = []
    for n in names:
        out = globals()[n]()
        print(f"   {n}: {Path(out[0]).name}")
        written += out
    return written


if __name__ == "__main__":
    import sys
    main(sys.argv[1:])
