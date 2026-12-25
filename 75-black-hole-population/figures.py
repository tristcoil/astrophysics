"""Figures for C5: the black hole population after GWTC-5.0.

    python figures.py          # every figure from the cached results (run.py makes them)

Colour follows the entity (see plotstyle.py): black holes found by gravitational
waves blue, neutron stars orange, black holes weighed by light violet; in the
population figures our GWTC-5.0 fit is blue, our GWTC-4.0 fit aqua (named in
words, its contrast is low), and the LVK's published results ink.
"""

from __future__ import annotations

import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402

import analysis  # noqa: E402
import catalogue  # noqa: E402
import config as cfg  # noqa: E402
import plotstyle as ps  # noqa: E402
import population as pop  # noqa: E402
from plotstyle import AQUA, BLUE, INK, INK_SECONDARY, MUTED, ORANGE, VIOLET  # noqa: E402

FIG = cfg.FIGURE_DIR
NS_LIKE = 3.0          # a component lighter than this is drawn as a (possible) neutron star
MASS_TICKS = [1, 2, 3, 5, 10, 20, 50, 100, 200]
RUN_GROUPS = {"O1-O2": ("O1", "O2"), "O3": ("O3a", "O3b"), "O4": ("O4a", "O4b")}
RUN_COLOURS = {"O1-O2": "#6da7ec", "O3": "#256abf", "O4": "#0d366b"}


def _mass_axis(ax, axis: str = "y", ticks=MASS_TICKS) -> None:
    fmt = FuncFormatter(lambda v, _: f"{v:g}")
    if axis == "y":
        ax.set_yscale("log")
        ax.yaxis.set_major_locator(FixedLocator(ticks))
        ax.yaxis.set_major_formatter(fmt)
        ax.yaxis.set_minor_locator(NullLocator())
    else:
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_major_formatter(fmt)
        ax.xaxis.set_minor_locator(NullLocator())


def _curves(name: str) -> dict | None:
    got = analysis._load(name)
    return got[1] if got else None


def _numbers(name: str) -> dict | None:
    got = analysis._load(name)
    return got[0] if got else None


def _band(ax, x, c, key, colour, label, *, fill=True, ls="-", lw=1.6, zorder=3):
    lo, med, hi = c[f"{key}_p05"], c[f"{key}_median"], c[f"{key}_p95"]
    if fill:
        ax.fill_between(x, lo, hi, color=ps.RAMPS[colour][0], lw=0, alpha=0.75, zorder=zorder - 1)
    else:
        ax.plot(x, lo, color=colour, lw=0.7, ls=ls, zorder=zorder)
        ax.plot(x, hi, color=colour, lw=0.7, ls=ls, zorder=zorder)
    ax.plot(x, med, color=colour, lw=lw, ls=ls, zorder=zorder, label=label)


def _populations() -> list[tuple[str, dict, str, dict]]:
    """(label, curves, colour, style) for every population result available."""
    out = []
    for name, label, colour, style in (
            ("ours_GWTC-5.0", "this project, GWTC-5.0 (259 BBHs)", BLUE, {"fill": True}),
            ("lvk_GWTC-4.0", "LVK, GWTC-4.0 (their samples)", INK, {"fill": False, "ls": "--"}),
            ("ours_GWTC-4.0", "this project, GWTC-4.0 (same 153 BBHs)", AQUA,
             {"fill": False, "lw": 1.3})):
        c = _curves(name)
        if c is not None:
            out.append((label, c, colour, style))
    return out


def _gw_published() -> pd.DataFrame:
    """GWOSC's published medians and 90% bounds (stored there as offsets)."""
    df = catalogue.gw_catalogue().copy()
    for k in ("mass_1_source", "mass_2_source", "final_mass_source", "luminosity_distance",
              "chirp_mass_source", "chi_eff"):
        df[k + "_p05"] = df[k] + df[k + "_lower"]
        df[k + "_p95"] = df[k] + df[k + "_upper"]
    return df


# ---------------------------------------------------------------------------
# 1. The stellar graveyard
# ---------------------------------------------------------------------------

def fig_graveyard(R: dict) -> list:
    gw = _gw_published()
    gw["mtot"] = gw["mass_1_source"] + gw["mass_2_source"]
    gw = gw.sort_values("mtot").reset_index(drop=True)
    ns = catalogue.neutron_stars().sort_values("m").reset_index(drop=True)
    bh = catalogue.em_black_holes().sort_values("m").reset_index(drop=True)
    sep = 16
    x_ns = np.arange(len(ns))
    x_bh = x_ns[-1] + sep + 2.4 * np.arange(len(bh))
    x_gw = x_bh[-1] + sep + np.arange(len(gw))

    fig, ax = plt.subplots(figsize=(10.5, 5.4))
    _mass_axis(ax)
    ax.set_ylim(0.95, 340)
    ax.set_xlim(-6, x_gw[-1] + 6)
    for lo, hi in (cfg.LOWER_GAP, cfg.PISN_GAP):
        ax.axhspan(lo, hi, color=ps.GAP_WASH, lw=0, zorder=0)
    ax.text(x_ns[len(ns) // 2], 3.55, "lower mass gap? (2.5-5)", ha="center", va="center",
            fontsize=7.5, color=INK_SECONDARY)
    ax.text(x_ns[len(ns) // 2], 81, "pair-instability gap\n(predicted, ~50-130)", ha="center",
            va="center", fontsize=7.5, color=INK_SECONDARY)

    # neutron stars from radio timing
    ax.errorbar(x_ns, ns["m"], yerr=[ns["minus"], ns["plus"]], fmt="none",
                ecolor=ps.RAMPS[ORANGE][1], elinewidth=0.9, zorder=2)
    ax.scatter(x_ns, ns["m"], s=9, color=ORANGE, zorder=3, lw=0)
    # black holes weighed by light
    two = ~bh["lower_limit"]
    ax.errorbar(x_bh[two], bh["m"][two],
                yerr=[bh["m"][two] - bh["p05"][two], bh["p95"][two] - bh["m"][two]],
                fmt="none", ecolor=ps.RAMPS[VIOLET][1], elinewidth=0.9, zorder=2)
    ax.scatter(x_bh[two], bh["m"][two], s=11, color=VIOLET, zorder=3, lw=0)
    for x, m in zip(x_bh[~two], bh["m"][~two]):
        ax.annotate("", xy=(x, m * 1.9), xytext=(x, m),
                    arrowprops={"arrowstyle": "-|>", "color": VIOLET, "lw": 0.9,
                                "mutation_scale": 6})
        ax.scatter([x], [m], s=11, color=VIOLET, zorder=3, lw=0)
    # gravitational-wave mergers
    for comp in ("mass_1_source", "mass_2_source"):
        m = gw[comp].to_numpy()
        lo = gw[comp + "_p05"].to_numpy()
        hi = gw[comp + "_p95"].to_numpy()
        light = m < NS_LIKE
        for sel, col in ((~light, BLUE), (light, ORANGE)):
            ax.vlines(x_gw[sel], lo[sel], hi[sel], color=ps.RAMPS[col][0], lw=0.8, zorder=1)
            ax.scatter(x_gw[sel], m[sel], s=5, color=col, lw=0, zorder=3)
    mf = gw["final_mass_source"].to_numpy()
    ok = np.isfinite(mf)
    ax.scatter(x_gw[ok], mf[ok], s=9, facecolor=ps.SURFACE, edgecolor=INK_SECONDARY, lw=0.6,
               zorder=3)

    # group titles above the plot
    tr = ax.get_xaxis_transform()
    for xs, text in ((x_ns, f"Neutron stars weighed\nby radio timing ({len(ns)})"),
                     (x_bh, f"Black holes weighed\nby light ({len(bh)})"),
                     (x_gw, f"Gravitational-wave mergers ({len(gw)}), sorted by total mass")):
        ax.text(0.5 * (xs[0] + xs[-1]), 1.015, text, transform=tr, ha="center", va="bottom",
                fontsize=7.8, color=INK_SECONDARY)
    for xb in (x_bh[0] - sep / 2, x_gw[0] - sep / 2):
        ax.axvline(xb, color=ps.AXIS, lw=0.6, zorder=0)
    ax.set_xticks([])
    ax.grid(axis="x", visible=False)
    ax.set_ylabel("mass (solar masses)")

    def at(name):
        r = gw.index[gw["name"] == name]
        return int(r[0]) if len(r) else None

    def masses(i):
        g = gw.loc[i]
        return (f"{g['mass_1_source']:.0f} + {g['mass_2_source']:.0f} -> "
                f"{g['final_mass_source']:.0f} Msun")

    # (event, mass column, text, text position as (GW index, mass), alignment); the first
    # two sit above the black-hole column, right-aligned, so their leaders stay vertical
    notes = []
    for name, comp, text, where, ha in (
            ("GW170817", "mass_1_source", "GW170817: two neutron stars", ("left", 235), "right"),
            ("GW230529_181500", "mass_1_source",
             "GW230529: a {m:.1f} Msun object\ninside the lower gap", ("left", 125), "right"),
            ("GW190814", "mass_2_source", "GW190814: a {m:.1f} Msun companion",
             (None, 1.95), "left"),
            ("GW191219_163120", "mass_2_source",
             "GW191219: {m1:.0f} + {m2:.1f} Msun, the most unequal", (None, 1.06), "left"),
            ("GW190521", "final_mass_source", None, (150, 185), "left"),
            ("GW231123_135430", "final_mass_source", None, (150, 275), "left")):
        i = at(name)
        if i is None:
            continue
        if text is None:
            text = f"{name.split('_')[0]}: {masses(i)}"
            if name.startswith("GW231123"):
                text += ", the heaviest"
        else:                                    # masses from the catalogue, not typed in
            g = gw.loc[i]
            text = text.format(m=g[comp], m1=g["mass_1_source"], m2=g["mass_2_source"])
        if where[0] == "left":
            xi = x_gw[0] - 4
        elif where[0] is None:
            xi = x_gw[i] + 9
        else:
            xi = x_gw[where[0]]
        notes.append(name)
        ax.annotate(text, xy=(x_gw[i], gw.loc[i, comp]), xytext=(xi, where[1]),
                    textcoords="data", ha=ha, va="center", fontsize=7.5, color=INK_SECONDARY,
                    arrowprops={"arrowstyle": "-", "color": INK_SECONDARY, "linewidth": 0.7,
                                "shrinkA": 2, "shrinkB": 3,
                                "relpos": (1.0, 0.5) if ha == "right" else (0.0, 0.5)})
    handles = [
        Line2D([], [], marker="o", ls="", color=BLUE, ms=4, label="black hole (merger component)"),
        Line2D([], [], marker="o", ls="", color=ORANGE, ms=4,
               label="neutron star (pulsar, or merger component < 3 Msun)"),
        Line2D([], [], marker="o", ls="", mfc=ps.SURFACE, mec=INK_SECONDARY, ms=4.5,
               label="remnant after the merger"),
        Line2D([], [], marker="o", ls="", color=VIOLET, ms=4, label="black hole weighed by light"),
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.01), ncol=4,
              fontsize=7.5, handletextpad=0.3, columnspacing=1.6)
    ax.set_title("The stellar graveyard: every compact object with a measured mass", pad=34)
    ps.caption(fig, "Dots: medians; lines: 90% intervals. Merger masses as published in GWOSC's "
               "cumulative catalogue (GWTC-1 to GWTC-5.0; 282 candidates with source-frame "
               "masses and p_astro >= 0.5), assuming Planck 2015 cosmology. Pulsar masses: "
               "Freire's table; black holes weighed by light: project I4. The two gaps are "
               "theoretical expectations, not data; Swift J1727.8-1613 is a lower limit.",
               y=-0.03)
    return ps.save(fig, FIG / "fig1_graveyard")


# ---------------------------------------------------------------------------
# 2. The m1-m2 plane
# ---------------------------------------------------------------------------

def fig_m1_m2(R: dict) -> list:
    import pe_samples

    s = catalogue.pe_summary()
    fig, ax = plt.subplots(figsize=(7.2, 6.2))
    _mass_axis(ax, "x")
    _mass_axis(ax, "y")
    ax.set_xlim(1, 250)
    ax.set_ylim(1, 250)
    for lo, hi in (cfg.LOWER_GAP, cfg.PISN_GAP):
        ax.axvspan(lo, hi, color=ps.GAP_WASH, lw=0, zorder=0)
        ax.axhspan(lo, hi, color=ps.GAP_WASH, lw=0, zorder=0)
    m = np.geomspace(1, 250, 50)
    ax.fill_between(m, m, 250, color="#f3f2ee", lw=0, zorder=0)
    ax.text(3.0, 120, "m2 > m1: empty by definition", fontsize=7.5, color=MUTED)
    for q in (1.0, 0.5, 0.2, 0.1):
        ax.plot(m, q * m, color=ps.AXIS, lw=0.7, ls=":", zorder=1)
        xl = 200 if q * 200 > 1.3 else 1.3 / q
        ax.text(xl, q * xl * 1.08, f"q = {q:g}", fontsize=7, color=MUTED, ha="center",
                rotation=45, rotation_mode="anchor")
    highlight = {"GW190521_030229": "GW190521", "GW231123_135430": "GW231123",
                 "GW230529_181500": "GW230529", "GW190814_211039": "GW190814",
                 "GW150914_095045": "GW150914", "GW190425_081805": "GW190425"}
    for _, r in s.iterrows():
        d = pe_samples.load_event(r["name"])
        lx, ly = np.log10(d["mass_1_source"]), np.log10(d["mass_2_source"])
        xc, yc, H, lev = analysis.hpd_region(lx, ly)
        col = ORANGE if r["m2"] < NS_LIKE else BLUE
        hl = r["name"] in highlight
        ax.contour(10 ** xc, 10 ** yc, H, levels=[lev], colors=[col],
                   linestyles="--" if r["name"] == "GW190521_030229" else "-",
                   linewidths=1.5 if hl else 0.55, alpha=1.0 if hl else 0.45,
                   zorder=4 if hl else 2)
    # label positions in data coordinates (clear of the outlines)
    where = {"GW190521": (160, 62), "GW231123": (40, 150), "GW230529": (1.6, 4.6),
             "GW190814": (32, 2.6), "GW150914": (130, 12.5), "GW190425": (1.15, 2.6)}
    target = {"GW231123": (110, 112)}   # its outline: GW190521's small island fills the middle
    for full, short in highlight.items():
        row = s[s["name"] == full]
        if row.empty:
            continue
        ax.annotate(short, xy=target.get(short, (row["m1"].iloc[0], row["m2"].iloc[0])),
                    xytext=where[short],
                    textcoords="data", fontsize=7.5, color=INK, va="center", zorder=6,
                    bbox={"boxstyle": "round,pad=0.15", "fc": ps.SURFACE, "ec": "none",
                          "alpha": 0.85},
                    arrowprops={"arrowstyle": "-", "color": INK_SECONDARY, "linewidth": 0.7,
                                "shrinkA": 2, "shrinkB": 3})
    ax.text(math.sqrt(cfg.PISN_GAP[0] * cfg.PISN_GAP[1]), 205, "pair-instability gap",
            fontsize=7, color=INK_SECONDARY, ha="center")
    ax.text(math.sqrt(cfg.LOWER_GAP[0] * cfg.LOWER_GAP[1]), 205, "lower gap", fontsize=7,
            color=INK_SECONDARY, ha="center")
    ax.set_xlabel("primary (heavier) mass m1, source frame (solar masses)")
    ax.set_ylabel("secondary mass m2 (solar masses)")
    handles = [Line2D([], [], color=BLUE, lw=1.2, label="binary black hole"),
               Line2D([], [], color=BLUE, lw=1.5, ls="--", label="GW190521 (three islands)"),
               Line2D([], [], color=ORANGE, lw=1.2, label="with a component below 3 Msun")]
    ax.legend(handles=handles, loc="lower right", fontsize=7.5)
    ax.set_title(f"Where {len(s)} mergers sit in the m1-m2 plane (90% regions)")
    ps.caption(fig, "Each outline encloses 90% of one event's posterior samples (the samples "
               "used in this project: NRSur7dq4 or the LVK's mixed default per event). Masses "
               "are correlated: a medians-only plot would hide the long diagonal regions. "
               "GW190521 (dashed) has three separate solutions; the smallest one, near "
               "130 + 108, lies inside GW231123's outline. Source-frame masses assume Planck "
               "2015 cosmology.", y=0.0)
    return ps.save(fig, FIG / "fig2_m1_m2")


# ---------------------------------------------------------------------------
# 3. Effective spin
# ---------------------------------------------------------------------------

def fig_chi_eff(R: dict) -> list:
    s = catalogue.pe_summary()
    b = s[s["in_gwtc5_bbh"]].sort_values("chi_eff").reset_index(drop=True)
    fig, (ax, axp) = plt.subplots(1, 2, figsize=(9.2, 4.6), sharey=True,
                                  gridspec_kw={"width_ratios": [3.2, 1.25], "wspace": 0.05})
    x = np.arange(len(b))
    pos = b["chi_eff_p05"] > 0
    neg = b["chi_eff_p95"] < 0
    mid = ~(pos | neg)
    for sel, col, lw in ((mid, ps.RAMPS[BLUE][0], 0.9), (pos, BLUE, 1.0), (neg, BLUE, 1.0)):
        ax.vlines(x[sel], b["chi_eff_p05"][sel], b["chi_eff_p95"][sel], color=col, lw=lw)
    ax.scatter(x, b["chi_eff"], s=4, color=INK, lw=0, zorder=3)
    ax.axhline(0, color=INK_SECONDARY, lw=0.8)
    ax.set_xlim(-3, len(b) + 2)
    ax.set_ylim(-0.75, 0.95)
    ax.set_xticks([])
    ax.grid(axis="x", visible=False)
    ax.set_xlabel(f"{len(b)} binary black holes, sorted by median")
    ax.set_ylabel("effective inspiral spin chi_eff")
    ax.text(0.02, 0.96, f"dark bars: chi_eff > 0 with > 95% probability ({int(pos.sum())} "
            f"events),\nor chi_eff < 0 with > 95% probability ({int(neg.sum())})",
            transform=ax.transAxes, va="top", fontsize=7.5, color=INK_SECONDARY)
    gw231123 = b.index[b["name"] == "GW231123_135430"]
    if len(gw231123):
        i = int(gw231123[0])
        ps.annotate(ax, "GW231123", (i, b.loc[i, "chi_eff_p95"]), (-60, 14),
                    textcoords="offset points")
    pops = _populations()
    for label, c, colour, style in pops:
        g = c["chi_eff_grid"]
        if style.get("fill"):
            axp.fill_betweenx(g, c["p_chi_eff_p05"], c["p_chi_eff_p95"],
                              color=ps.RAMPS[colour][0], lw=0)
        axp.plot(c["p_chi_eff_median"], g, color=colour, lw=style.get("lw", 1.6),
                 ls=style.get("ls", "-"), label=label.split(" (")[0])
    axp.axhline(0, color=INK_SECONDARY, lw=0.8)
    axp.set_xlabel("population density")
    axp.set_xlim(left=0)
    axp.legend(loc="upper right", fontsize=6.8, handlelength=1.6)
    ax.set_title("Effective spins: each merger's 90% interval, and the population")
    ps.caption(fig, "chi_eff is the mass-weighted spin component along the orbit (+1: both "
               "black holes spinning fast and aligned; -1: anti-aligned). Individual intervals "
               "include the default prior (uniform spin magnitudes, isotropic directions), which "
               "pulls poorly measured events toward 0. Right: population curves (90% band for "
               "this project's GWTC-5.0 fit).", y=0.0)
    return ps.save(fig, FIG / "fig3_chi_eff")


# ---------------------------------------------------------------------------
# 4. Chirp mass vs distance, with detection horizons
# ---------------------------------------------------------------------------

def fig_horizon(R: dict) -> list:
    s = catalogue.pe_summary()
    hz = _curves("horizons_GWTC-5.0")
    fig, ax = plt.subplots(figsize=(7.4, 5.0))
    _mass_axis(ax, "x", ticks=[1, 2, 5, 10, 20, 50, 100])
    ax.set_yscale("log")
    ax.set_ylim(25, 15000)
    ax.set_xlim(0.9, 130)
    ax.yaxis.set_major_locator(FixedLocator([30, 100, 300, 1000, 3000, 10000]))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_locator(NullLocator())
    for group, runs in RUN_GROUPS.items():
        sel = s["run"].isin(runs) & (s["m2"] >= NS_LIKE)
        col = RUN_COLOURS[group]
        ax.errorbar(s["mc"][sel], s["dl"][sel], yerr=[s["dl"][sel] - s["dl_p05"][sel],
                                                       s["dl_p95"][sel] - s["dl"][sel]],
                    fmt="none", ecolor=ps.lighten(col, 0.6), elinewidth=0.6, zorder=1)
        ax.scatter(s["mc"][sel], s["dl"][sel], s=12, color=col, lw=0.4,
                   edgecolor=ps.SURFACE, zorder=3, label=f"{group} ({int(sel.sum())})")
    light = s["m2"] < NS_LIKE
    ax.scatter(s["mc"][light], s["dl"][light], s=22, marker="D", color=ORANGE, lw=0.4,
               edgecolor=ps.SURFACE, zorder=3, label=f"a component < 3 Msun ({int(light.sum())})")
    if hz is not None:
        mc = hz["mc_mid"]
        for run, group, what in (("O1", "O1-O2", "O1"), ("O3a", "O3", "O3a, both LIGO on"),
                                 ("O4b", "O4", "O4b, both LIGO on")):
            h = hz[f"horizon_HL_{run}"]
            ok = np.isfinite(h) & (mc < 80)          # fewer injections, noisier, beyond
            ax.plot(mc[ok], h[ok], color=RUN_COLOURS[group], lw=1.7, zorder=2,
                    label=f"{what}: 50% horizon")
        h = hz["horizon_O4b"]
        ok = np.isfinite(h) & (mc < 80)
        ax.plot(mc[ok], h[ok], color=RUN_COLOURS["O4"], lw=1.4, ls=":", zorder=2,
                label="O4b, whole run")
        ok = mc < 80
        ax.plot(mc[ok], hz["inspiral_law_HL_O4b"][ok], color=INK_SECONDARY, lw=0.9, ls="--",
                zorder=2, label="if only the inspiral counted")
    ax.set_xlabel("chirp mass Mc, source frame (solar masses)")
    ax.set_ylabel("luminosity distance (Mpc)")
    ax.legend(loc="lower right", fontsize=7.2, ncol=2, title="mergers by observing run "
              "(number), and horizons", title_fontsize=7.2, columnspacing=1.2)
    ax.set_title("Chirp mass and distance of every merger, with detection horizons")
    ps.caption(fig, "Dots: medians, bars: 90% distance intervals. Lines: the distance at which "
               "half of randomly oriented binaries of that chirp mass were found by the real "
               "searches while both LIGO detectors were taking data (LVK injection campaigns; "
               "O1 semi-analytic). Dotted: O4b averaged over the whole run, when both were on "
               "together only 38% of the time, so it reaches no farther than O3a. Dashed: "
               "distance growing as [(1+z) Mc]^(5/6), the loudness of a pure inspiral, set to "
               "O4b's light binaries. Well-oriented binaries are seen beyond the lines.", y=0.0)
    return ps.save(fig, FIG / "fig4_horizon")


# ---------------------------------------------------------------------------
# 5. The textbook selection correction
# ---------------------------------------------------------------------------

def fig_selection(R: dict) -> list:
    cr = _curves("crude_GWTC-5.0")
    nb = _numbers("crude_GWTC-5.0")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.2, 4.4),
                                 gridspec_kw={"width_ratios": [1, 1.35], "wspace": 0.3})
    mc, vt, err = cr["vt_mc"], cr["vt"], cr["vt_rel_err"]
    _mass_axis(a1, "x", ticks=[5, 10, 20, 50, 100])
    a1.set_yscale("log")
    a1.fill_between(mc, vt * (1 - 2 * err), vt * (1 + 2 * err), color=ps.RAMPS[BLUE][0], lw=0)
    tb = np.interp(analysis.MC_ANCHOR, mc, vt) * (mc / analysis.MC_ANCHOR) ** 2.5
    law = cr["vt_inspiral_law"] * (np.interp(analysis.MC_ANCHOR, mc, vt)
                                   / np.interp(analysis.MC_ANCHOR, mc, cr["vt_inspiral_law"]))
    a1.plot(mc, tb, color=INK, lw=1.2, ls="--", label="textbook: VT ~ Mc^(5/2)")
    a1.plot(mc, law, color=INK_SECONDARY, lw=1.2, ls=":",
            label="the same inspiral law\nin an expanding universe")
    a1.plot(mc, vt, color=BLUE, lw=1.8, label="from the injections (all runs)")
    a1.scatter([analysis.MC_ANCHOR], [np.interp(analysis.MC_ANCHOR, mc, vt)], s=18, color=INK,
               zorder=4)
    a1.set_xlabel("chirp mass Mc (solar masses)")
    a1.set_ylabel("sensitive volume x time VT (Gpc^3 yr)")
    a1.legend(loc="upper left", fontsize=7.5)
    r = nb["vt_ratio_heaviest_to_anchor"]
    a1.text(0.97, 0.05, f"VT(60) / VT(10):\ntextbook {r['textbook']:.0f}x\n"
            f"expanding universe {r['inspiral_law_in_the_expanding_universe']:.0f}x\n"
            f"injections {r['injections']:.0f}x", transform=a1.transAxes, ha="right",
            fontsize=7.5, color=INK_SECONDARY)
    a1.set_title("Space-time volume searched, VT")

    mid, edges = cr["m_mid"], cr["m_edges"]
    dm = np.diff(edges)

    def norm(y):
        return y / np.sum(y * dm)

    _mass_axis(a2, "x", ticks=[3, 5, 10, 20, 50, 100, 200])
    a2.set_yscale("log")
    a2.set_xlim(3, 250)
    a2.set_ylim(1e-5, 0.5)
    a2.axvspan(*cfg.PISN_GAP, color=ps.GAP_WASH, lw=0, zorder=0)
    pop5 = _curves("ours_GWTC-5.0")
    if pop5 is not None:
        g = pop5["m_grid"]
        a2.fill_between(g, pop5["p_m1_p05"], pop5["p_m1_p95"], color=ps.RAMPS[BLUE][0], lw=0)
        a2.plot(g, pop5["p_m1_median"], color=BLUE, lw=1.8, label="hierarchical fit (this project)")
    a2.stairs(norm(cr["observed"]), edges, color=MUTED, lw=1.3, label="detected events (stacked)")
    k = np.sum(cr["inverse_vt"] * dm)
    a2.stairs(cr["inverse_vt"] / k, edges, color=AQUA, lw=1.5,
              label="weighted by 1 / VT(Mc), injections")
    a2.stairs(norm(cr["textbook"]), edges, color=INK, lw=1.1, ls="--",
              label="weighted by Mc^(-5/2), textbook")
    a2.set_xlabel("primary mass m1 (solar masses)")
    a2.set_ylabel("fraction of binaries per solar mass")
    # the histograms rise steeply through this corner: a filled legend keeps them off the text
    a2.legend(loc="lower left", fontsize=7.2, frameon=True, facecolor=ps.SURFACE,
              edgecolor="none", framealpha=0.95)
    f = nb["frac_m1_8_15"]
    a2.text(0.98, 0.97, f"share with 8 < m1 < 15 Msun:\ndetected {100 * f['observed']:.0f}%, "
            f"1/VT {100 * f['inverse_vt']:.0f}%, textbook {100 * f['textbook']:.0f}%",
            transform=a2.transAxes, ha="right", va="top", fontsize=7.5, color=INK_SECONDARY)
    a2.set_title("Primary masses: detected vs approximately corrected")
    ps.caption(fig, "Approximate by design: each event's m1 posterior is stacked with one weight "
               "from its median chirp mass. This ignores measurement-prior effects, spin and "
               "distance dependence of detectability, and redshift evolution. Left: all three "
               "lines meet at Mc = 10 solar masses (dot); the band is the +-2 sigma Monte Carlo "
               "error of VT. The hierarchical fit (blue band, 90%) handles all of these.", y=0.0)
    return ps.save(fig, FIG / "fig5_selection")


# ---------------------------------------------------------------------------
# 6. The mass spectrum
# ---------------------------------------------------------------------------

def fig_mass_spectrum(R: dict) -> list:
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.2, 4.4),
                                 gridspec_kw={"width_ratios": [1.6, 1], "wspace": 0.3})
    _mass_axis(a1, "x", ticks=[3, 5, 10, 20, 50, 100, 200])
    a1.set_yscale("log")
    a1.set_xlim(3, 250)
    a1.set_ylim(3e-4, 30)
    a1.axvspan(*cfg.PISN_GAP, color=ps.GAP_WASH, lw=0, zorder=0)
    a1.text(math.sqrt(cfg.PISN_GAP[0] * cfg.PISN_GAP[1]), 15, "pair-instability\ngap?",
            ha="center", va="top", fontsize=7.2, color=INK_SECONDARY)
    for label, c, colour, style in _populations():
        _band(a1, c["m_grid"], c, "dRdm1", colour, label, **style)
        _band(a2, c["q_grid"], c, "p_q", colour, label, **style)
    a1.set_xlabel("primary mass m1 (solar masses)")
    a1.set_ylabel("merger rate density dR/dm1 at z = 0.2\n(per Gpc^3 per yr per solar mass)")
    # below the curves between the 10 Msun peak and the gap: the one empty corner
    a1.legend(loc="lower center", bbox_to_anchor=(0.46, 0.0), fontsize=7.2)
    a1.set_title("Merger rate per unit primary mass")
    for m, y, text, ha in ((12.5, 9.0, "peak near 10 Msun", "left"),
                           (34.0, 1.2, "feature near\n35 Msun", "center")):
        a1.text(m, y, text, ha=ha, va="bottom", fontsize=7.2, color=INK_SECONDARY)
    a2.set_yscale("log")
    a2.set_ylim(3e-3, 10)
    a2.set_xlim(0, 1)
    a2.set_xlabel("mass ratio q = m2 / m1")
    a2.set_ylabel("probability density p(q)")
    a2.set_title("Mass-ratio distribution")
    ps.caption(fig, "Lines: medians; shaded or outlined: 90% bands, from the broken power law + "
               "two peaks model of the LVK papers. The model has no gap built in: the steep fall "
               "above ~35 solar masses is a power law, and the data allow mergers throughout "
               "50-130. Bands are model-dependent, especially where few events are (m1 > 80, "
               "q < 0.3).", y=0.0)
    return ps.save(fig, FIG / "fig6_mass_spectrum")


# ---------------------------------------------------------------------------
# 7. Spins and the redshift evolution of the rate
# ---------------------------------------------------------------------------

def fig_spins_rate(R: dict) -> list:
    fig, axs = plt.subplots(1, 3, figsize=(10.4, 3.7), gridspec_kw={"wspace": 0.3})
    a1, a2, a3 = axs
    for label, c, colour, style in _populations():
        _band(a1, c["a_grid"], c, "p_a", colour, label, **style)
        _band(a2, c["ct_grid"], c, "p_ct", colour, label, **style)
        _band(a3, c["z_grid"], c, "R_z", colour, label, **style)
    a1.set_xlabel("spin magnitude chi (1 = maximal)")
    a1.set_ylabel("probability density")
    a1.set_xlim(0, 1)
    a1.set_ylim(bottom=0)
    a1.set_title("Spin magnitudes")
    a2.set_xlabel("cos(spin tilt), +1 = along the orbit")
    a2.set_xlim(-1, 1)
    a2.set_ylim(bottom=0)
    a2.set_title("Spin tilts")
    a3.set_yscale("log")
    a3.set_xlim(0, 1.5)
    a3.set_ylim(2, 400)                          # room for the legend below the curves
    a3.set_xlabel("redshift z")
    a3.set_ylabel("merger rate R(z) (per Gpc^3 per yr)")
    a3.set_title("Merger rate vs redshift")
    pub = R.get("gwtc5_published", {}).get("rate_z02")
    if pub:
        a3.errorbar([0.2], [pub["median"]], yerr=[[pub["median"] - pub["p05"]],
                                                   [pub["p95"] - pub["median"]]],
                    fmt="D", ms=4, mfc=ps.SURFACE, mec=INK, ecolor=INK, elinewidth=1, zorder=5,
                    label="LVK, GWTC-5.0 published R(0.2)")
    a3.legend(loc="lower right", fontsize=6.6)
    ps.caption(fig, "Same three fits as the mass figure (lines: medians; bands: 90%). Spin "
               "magnitudes follow a truncated Gaussian, tilts a mixture of an isotropic part and a "
               "Gaussian part, and the rate R(z) ~ (1 + z)^kappa; the curves inherit those "
               "shapes. Beyond z ~ 1 the rate is extrapolated: few detected mergers are that "
               "far.", y=0.0)
    return ps.save(fig, FIG / "fig7_spins_rate")


# ---------------------------------------------------------------------------
# 8. Hyperparameters: ours vs the LVK's
# ---------------------------------------------------------------------------

def _prior_range(name: str) -> tuple[float, float]:
    kind, a, b = dict((p[0], p[1]) for p in pop.PARAMS)[name]
    if kind in ("uniform", "triangle"):
        return a, b
    if kind == "dirichlet":
        return 0.0, 1.0
    if name == "m2_low":
        return 3.0, 10.0
    raise ValueError(name)


def fig_hyperparameters(R: dict) -> list:
    sets = []
    for key, label, colour, marker in (
            ("ours_GWTC-4.0", "this project, GWTC-4.0", AQUA, "o"),
            ("lvk_GWTC-4.0", "LVK samples, GWTC-4.0", INK, "o"),
            ("ours_GWTC-5.0", "this project, GWTC-5.0", BLUE, "o")):
        n = _numbers(key)
        if n is not None:
            sets.append((label, n["hyper"], colour, marker))
    pub5 = R.get("gwtc5_published", {})
    names = pop.NAMES
    fig, ax = plt.subplots(figsize=(7.6, 8.2))
    k = len(sets) + 1
    for i, name in enumerate(names):
        lo, hi = _prior_range(name)
        y0 = len(names) - 1 - i
        for j, (label, h, colour, marker) in enumerate(sets):
            v = h[name]
            y = y0 + 0.28 - 0.56 * j / (k - 1)
            f = lambda t: (t - lo) / (hi - lo)  # noqa: E731
            ax.plot([f(v["p05"]), f(v["p95"])], [y, y], color=colour, lw=2.0,
                    solid_capstyle="round")
            ax.scatter([f(v["median"])], [y], s=16, color=colour, zorder=3, lw=0.5,
                       edgecolor=ps.SURFACE, label=label if i == 0 else None)
        if name in pub5 and pub5[name]:
            v = pub5[name]
            y = y0 - 0.28
            f = lambda t: (t - lo) / (hi - lo)  # noqa: E731
            ax.plot([f(v["p05"]), f(v["p95"])], [y, y], color=INK, lw=1.0)
            ax.scatter([f(v["median"])], [y], s=20, marker="D", facecolor=ps.SURFACE,
                       edgecolor=INK, zorder=3,
                       label="LVK, GWTC-5.0 published" if name == "alpha_1" else None)
        ax.text(-0.02, y0, pop.LABELS[i], ha="right", va="center", fontsize=9, color=INK)
        ax.text(1.02, y0, f"{lo:g} .. {hi:g}", ha="left", va="center", fontsize=6.8,
                color=MUTED)
        if i % 2 == 0:
            ax.axhspan(y0 - 0.5, y0 + 0.5, color="#f4f3ef", lw=0, zorder=0)
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.6, len(names) - 0.4)
    ax.set_yticks([])
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1])
    ax.set_xticklabels(["prior\nminimum", "", "middle", "", "prior\nmaximum"])
    ax.grid(axis="y", visible=False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.07), ncol=2, fontsize=7.5)
    ax.set_title("The 20 population hyperparameters, each within its prior range", pad=10)
    ps.caption(fig, "Dots: medians; bars: 90% intervals, scaled to each parameter's prior range "
               "(printed on the right; m₂,low lies below m₁,low, the lambdas share a "
               "Dirichlet prior). Parameters whose bars fill the whole row are not constrained "
               "by the data.", y=-0.035)
    return ps.save(fig, FIG / "fig8_hyperparameters")


# ---------------------------------------------------------------------------
# 9. The gaps, event by event
# ---------------------------------------------------------------------------

def fig_gaps(R: dict) -> list:
    s = catalogue.pe_summary()
    ns = catalogue.neutron_stars()
    bh = catalogue.em_black_holes()
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.4, 5.6), gridspec_kw={"wspace": 0.42})
    # lower gap: every GW component with a median below 6 Msun
    rows = []
    for _, r in s.iterrows():
        for comp in ("m1", "m2"):
            if r[comp] < 6.0:
                rows.append((r["gwosc_name"].split("_")[0] + (" primary" if comp == "m1"
                                                               else " secondary"),
                             r[comp], r[comp + "_p05"], r[comp + "_p95"]))
    rows.sort(key=lambda t: t[1])
    _mass_axis(a1, "x", ticks=[1, 1.5, 2, 3, 4, 5, 7, 10])
    a1.set_xlim(1, 11)
    a1.axvspan(*cfg.LOWER_GAP, color=ps.GAP_WASH, lw=0, zorder=0)
    yy = np.arange(len(rows)) + 2
    for y, (lab, m, lo, hi) in zip(yy, rows):
        col = ORANGE if m < NS_LIKE else BLUE
        a1.plot([lo, hi], [y, y], color=ps.RAMPS[col][1], lw=1.6, solid_capstyle="round")
        a1.scatter([m], [y], s=14, color=col, zorder=3)
        a1.text(1.03, y, lab, fontsize=6.6, va="center", color=INK_SECONDARY,
                transform=a1.get_yaxis_transform())
    a1.scatter(ns["m"], np.full(len(ns), 0.0), marker="|", s=60, color=ORANGE, lw=1.0)
    a1.scatter(bh["m"], np.full(len(bh), 1.0), marker="|", s=60, color=VIOLET, lw=1.0)
    a1.text(1.03, 0.0, f"pulsars ({len(ns)})", fontsize=6.6, va="center", color=INK_SECONDARY,
            transform=a1.get_yaxis_transform())
    a1.text(1.03, 1.0, f"BHs weighed by light ({len(bh)})", fontsize=6.6, va="center",
            color=INK_SECONDARY, transform=a1.get_yaxis_transform())
    a1.set_ylim(-0.8, yy[-1] + 0.8)
    a1.set_yticks([])
    a1.grid(axis="y", visible=False)
    a1.set_xlabel("component mass (solar masses)")
    a1.text(math.sqrt(cfg.LOWER_GAP[0] * cfg.LOWER_GAP[1]), yy[-1] + 0.6, "lower gap?",
            ha="center", va="top", fontsize=7.5, color=INK_SECONDARY)
    a1.set_title("The lower gap: components lighter than 6 Msun")

    # upper gap: events whose primary is more likely than not inside 50-130
    n_likely = int((s["p_m1_pisn_gap"] > 0.5).sum())
    u = s[(s["p_m1_pisn_gap"] > 0.9) | (s["p_m1_above_gap"] > 0.2)].sort_values("m1")
    inf = _curves("informed_GWTC-5.0")
    m1_pop = dict(zip(inf["names"], inf["m1"][:, 0])) if inf is not None else {}
    _mass_axis(a2, "x", ticks=[10, 20, 50, 100, 200])
    a2.set_xlim(10, 300)
    a2.axvspan(*cfg.PISN_GAP, color=ps.GAP_WASH, lw=0, zorder=0)
    yy2 = np.arange(len(u))
    for y, (_, r) in zip(yy2, u.iterrows()):
        a2.plot([r["m2_p05"], r["m2_p95"]], [y - 0.18, y - 0.18], color=ps.RAMPS[BLUE][0], lw=1.4,
                solid_capstyle="round")
        a2.plot([r["m1_p05"], r["m1_p95"]], [y + 0.18, y + 0.18], color=ps.RAMPS[BLUE][1], lw=1.4,
                solid_capstyle="round")
        a2.scatter([r["m1"]], [y + 0.18], s=10, color=BLUE, zorder=3)
        a2.scatter([r["m2"]], [y - 0.18], s=10, color=BLUE, marker="s", zorder=3)
        if r["name"] in m1_pop:
            a2.scatter([m1_pop[r["name"]]], [y + 0.18], s=15, marker="D", facecolor=ps.SURFACE,
                       edgecolor=INK, lw=0.8, zorder=4)
        if np.isfinite(r["mf"]):
            a2.scatter([r["mf"]], [y], s=12, facecolor=ps.SURFACE, edgecolor=INK_SECONDARY,
                       lw=0.6, zorder=3)
        a2.text(10.5, y, r["gwosc_name"].split("_")[0], fontsize=5.6, va="center", color=MUTED)
    a2.set_ylim(-0.8, len(u) + 0.9)
    a2.set_yticks([])
    a2.grid(axis="y", visible=False)
    a2.set_xlabel("mass (solar masses)")
    a2.text(math.sqrt(cfg.PISN_GAP[0] * cfg.PISN_GAP[1]), len(u) + 0.6, "pair-instability gap?",
            ha="center", va="top", fontsize=7.5, color=INK_SECONDARY)
    handles = [Line2D([], [], marker="o", color=ps.RAMPS[BLUE][1], mfc=BLUE, mec=BLUE, ms=3.5,
                      lw=1.4, label="primary m1"),
               Line2D([], [], marker="D", ls="", mfc=ps.SURFACE, mec=INK, ms=3.8,
                      label="m1, fitted population as prior"),
               Line2D([], [], marker="s", color=ps.RAMPS[BLUE][0], mfc=BLUE, mec=BLUE, ms=3.5,
                      lw=1.4, label="secondary m2"),
               Line2D([], [], marker="o", ls="", mfc=ps.SURFACE, mec=INK_SECONDARY, ms=4,
                      label="remnant")]
    a2.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.105), ncol=4,
              fontsize=7, handletextpad=0.5, columnspacing=1.4)
    a2.set_title(f"The upper gap: {len(u)} mergers with a primary\n"
                 f"inside it (> 90%) or above it")
    n_pop = int((inf["p_m1_gap"] > 0.5).sum()) if inf is not None else 0
    ps.caption(fig, "Dots: medians; bars: 90% intervals of each event's own posterior, with the "
               "LVK's default prior. Left, bottom rows: neutron stars from pulsar timing and "
               "black holes weighed by light (project I4). Right: diamonds show the same primary "
               "with this project's fitted population as the prior, in which heavy black holes "
               f"are rare. Of all mergers, {n_likely} have a primary more likely inside 50-130 "
               f"than not with the default prior, {n_pop} with the population as the prior. Gap "
               "edges are theoretical and uncertain: the pair-instability lower edge is "
               "predicted anywhere from ~40 to ~65 solar masses.", y=-0.03)
    return ps.save(fig, FIG / "fig9_gaps")


FIGURES = [fig_graveyard, fig_m1_m2, fig_chi_eff, fig_horizon, fig_selection, fig_mass_spectrum,
           fig_spins_rate, fig_hyperparameters, fig_gaps]


def make_all(R: dict, only: list[str] | None = None) -> list:
    ps.use_style()
    written = []
    for f in FIGURES:
        if only and not any(o in f.__name__ for o in only):
            continue
        written += f(R)
    return written


if __name__ == "__main__":
    import json
    import sys

    R = json.loads(cfg.RESULTS_PATH.read_text()) if cfg.RESULTS_PATH.exists() else {}
    if "gwtc5_published" not in R:
        R["gwtc5_published"] = analysis.gwtc5_published()
    print("\n".join(make_all(R, sys.argv[1:] or None)))
