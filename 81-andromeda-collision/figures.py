"""All figures of the project (PNG + SVG in figures/).

    python figures.py

Reads the summaries written by analysis.py and runs a few small extra simulations (cached)
whose orbits it draws. Every panel that shows orbits is labelled as a simulation.
"""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Ellipse

import analysis
import config as cfg
import inputs
import montecarlo as mc
import orbits
import timing
from plotstyle import (AQUA, AXIS, BLUE, GRID, INK, INK_SECONDARY, MUTED, ORANGE, SURFACE, WASH, caption,
                       lighten, save, use_style)

FIG = cfg.FIGURE_DIR
SIM_NOTE = "Simulation: measured initial conditions, modelled physics (rigid NFW haloes with dynamical friction)."


def load():
    res = json.loads(analysis.OUT_PATH.read_text())
    with np.load(analysis.CURVES_PATH, allow_pickle=False) as z:
        curves = {k.replace("__", "|"): z[k] for k in z.files}
    with np.load(cfg.DERIVED_DIR / "pm_maps.npz", allow_pickle=False) as z:
        maps = {k: z[k] for k in z.files}
    return res, curves, maps


def _pct(p):
    return f"{100 * p:.0f}%"


# --- 1. the timing argument -------------------------------------------------------------------

def fig_timing(res):
    T = res["timing"]
    co = T["central_orbit"]
    age = T["age"]["t"]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.2, 4.1), gridspec_kw=dict(width_ratios=[1.15, 1]))
    t, r = timing.radial_orbit_curve(co["mass"], co["a"])
    ax.plot(t, r, color=INK, lw=1.6)
    past = t <= age
    ax.fill_between(t[past], 0, r[past], color=WASH, lw=0)
    ax.plot([age], [co["r"]], "o", color=ORANGE, ms=6, zorder=5)
    ax.annotate(f"today: {co['r']:.0f} kpc apart,\napproaching at {-co['v_rad']:.0f} km/s",
                (age, co["r"]), (age - 7.2, co["r"] - 330), fontsize=7.5, color=INK_SECONDARY,
                arrowprops=dict(arrowstyle="-", color=INK_SECONDARY, lw=0.7))
    ia = np.argmax(r)
    ax.annotate(f"furthest apart: {r[ia]:.0f} kpc,\n{t[ia]:.1f} Gyr after the Big Bang", (t[ia], r[ia]),
                (t[ia] - 8.0, r[ia] + 30), fontsize=7.5, color=INK_SECONDARY,
                arrowprops=dict(arrowstyle="-", color=INK_SECONDARY, lw=0.7))
    ax.annotate(f"point masses meet\n{co['t_until_collision']:.1f} Gyr from now", (t[-1], 0),
                (t[-1] - 6.6, 90), fontsize=7.5, color=INK_SECONDARY,
                arrowprops=dict(arrowstyle="-", color=INK_SECONDARY, lw=0.7))
    ax.set_xlim(0, t[-1] + 0.6)
    ax.set_ylim(0, 1200)
    ax.set_xlabel("time since the Big Bang (Gyr)")
    ax.set_ylabel("Milky Way-M31 separation (kpc)")
    ax.set_title(f"a  A head-on Kepler orbit that fits: {co['mass'] / 1e12:.2f} × 10$^{{12}}$ Msun")

    mcd = T["monte_carlo"]["dr4_wu"]
    rows = [
        ("Kahn & Woltjer 1959 (lower limit)", T["kahn_woltjer_1959"]["mass"], None, MUTED, "lim"),
        ("Li & White 2008", 5.32e12, (0.48e12, 0.48e12), MUTED, "pub"),
        ("van der Marel et al. 2012", 4.23e12, (0.45e12, 0.45e12), MUTED, "pub"),
        ("this work: head-on orbit", mcd["mass_radial"][1], mcd["mass_radial"], BLUE, "ours"),
        ("  + measured sideways motion (DR4)", mcd["mass_tangential"][1], mcd["mass_tangential"], BLUE, "ours"),
        ("  + cosmological constant", mcd["mass_lambda"][1], mcd["mass_lambda"], BLUE, "ours"),
        ("  seen from the MW + LMC centre of mass", mcd["mass_lmc_barycentre"][1], mcd["mass_lmc_barycentre"], BLUE, "ours"),
        ("Penarrubia et al. 2016 (with the LMC)", 2.64e12, (0.38e12, 0.42e12), MUTED, "pub"),
        ("Sawala et al. 2023 (simulation-calibrated)", 3.2e12, (0.9e12, 1.2e12), MUTED, "pub"),
    ]
    hs = T["halo_sum"]
    y = np.arange(len(rows))[::-1]
    bx.axvspan((hs["mean"] - hs["sigma"]) / 1e12, (hs["mean"] + hs["sigma"]) / 1e12, color=WASH, lw=0)
    bx.axvline(hs["mean"] / 1e12, color=MUTED, lw=1)
    bx.text((hs["mean"] + hs["sigma"]) / 1e12 + 0.12, len(rows) + 0.05, "sum of the MW and M31 halo\nmasses in the merger model",
            ha="left", va="center", fontsize=7, color=INK_SECONDARY)
    for yy, (lab, m, err, col, kind) in zip(y, rows):
        if kind == "lim":
            bx.annotate("", (m / 1e12 + 1.0, yy), (m / 1e12, yy),
                        arrowprops=dict(arrowstyle="-|>", color=col, lw=1.2))
            bx.plot(m / 1e12, yy, "|", color=col, ms=8, mew=1.6)
        elif kind == "ours":
            bx.errorbar(m / 1e12, yy, xerr=[[(m - err[0]) / 1e12], [(err[2] - m) / 1e12]], fmt="o", color=col,
                        ms=5, capsize=0, lw=1.6)
        else:
            bx.errorbar(m / 1e12, yy, xerr=[[err[0] / 1e12], [err[1] / 1e12]], fmt="s", color=col, ms=4.5,
                        capsize=0, lw=1.2)
        bx.text(-0.05, yy, lab, transform=bx.get_yaxis_transform(), ha="right", va="center", fontsize=7.6,
                color=INK if kind == "ours" else INK_SECONDARY)
    bx.set_yticks([])
    bx.set_ylim(-0.7, len(rows) + 0.9)
    bx.set_xlim(0, 7)
    bx.set_xlabel("mass of the Milky Way + M31 pair (10$^{12}$ Msun)")
    bx.set_title("b  Timing masses then and now")
    bx.grid(axis="y", visible=False)
    caption(fig, f"Timing argument (Kahn & Woltjer 1959): two point masses that left each other at the Big Bang "
                 f"{age:.2f} Gyr ago (D3) and are now {co['r']:.0f} kpc apart and approaching. Error bars: 16-84% "
                 f"over the measured distance, velocities and age (Gaia DR4 proper motion). The timing mass is about "
                 f"twice the halo masses Sawala et al. assume; allowing for the LMC's pull on the Milky Way removes about two "
                 f"thirds of the excess.", y=-0.03)
    fig.tight_layout()
    return save(fig, FIG / "fig1_timing_argument")


# --- 2. the proper-motion plane -------------------------------------------------------------

LADDER_STYLE = {"hst_sats2012": ("s", MUTED), "hst2012": ("s", INK_SECONDARY), "dr2": ("v", MUTED),
                "dr2hst": ("D", INK_SECONDARY), "edr3": ("o", INK), "dr3": ("^", MUTED),
                "dr3_5p": ("p", INK_SECONDARY), "dr4_wu": ("o", BLUE)}


PROB_RAMP = ["#efedf9", "#d6d0f1", "#aa9fe3", "#7867c9", "#4a3aa7"]     # one violet hue, light to dark


def _prob_cmap():
    return LinearSegmentedColormap.from_list("p", PROB_RAMP)


def fig_pm_map(res, maps):
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.9), sharey=True)
    ladder = res["ladder"]
    cm = _prob_cmap()
    for ax, key, title in zip(axes, ("sawala", "j7"), ("a  Other inputs as Sawala et al. 2025",
                                                       "b  Other inputs: Gaia DR4 era (this work)")):
        ex, ey = maps[f"{key}_edges_ra"], maps[f"{key}_edges_dec"]
        num, den = maps[f"{key}_merged"], maps[f"{key}_total"]
        p = np.where(den > 0, num / np.maximum(den, 1), np.nan)
        im = ax.pcolormesh(ex, ey, p.T, cmap=cm, vmin=0, vmax=1, shading="flat", rasterized=True)
        cx, cy = 0.5 * (ex[1:] + ex[:-1]), 0.5 * (ey[1:] + ey[:-1])
        vt = maps[f"{key}_tvt"]
        ax.contour(cx, cy, vt.T, levels=[50, 100, 150], colors=INK_SECONDARY, linewidths=0.6, linestyles=":")
        ax.plot(*res["merging_disc"][key]["head_on"], "+", color=INK, ms=9, mew=1.2)
        for k, row in ladder.items():
            mk, col = LADDER_STYLE.get(k, ("o", INK))
            (ra, sra), (dec, sdec) = row["pmra"], row["pmdec"]
            ax.add_patch(Ellipse((ra, dec), 2 * sra, 2 * sdec, fill=False, ec=col,
                                 lw=1.6 if k == "dr4_wu" else 0.9))
            ax.plot(ra, dec, mk, color=col, ms=5, mec=SURFACE, mew=0.7, zorder=6,
                    label=row["label"] if key == "sawala" else None)
        ax.set_xlim(ex[0], ex[-1])
        ax.set_ylim(ey[0], ey[-1])
        ax.set_aspect("equal")
        ax.set_xlabel(r"M31 proper motion $\mu_{\alpha*}$ ($\mu$as/yr)")
        ax.set_title(title)
        ax.grid(False)
    axes[0].set_ylabel(r"M31 proper motion $\mu_\delta$ ($\mu$as/yr)")
    fig.subplots_adjust(left=0.08, right=0.88, bottom=0.27, top=0.93, wspace=0.1)
    axes[1].apply_aspect()
    pos = axes[1].get_position()
    cax = fig.add_axes([pos.x1 + 0.015, pos.y0, 0.014, pos.height])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label("chance of a merger within 10 Gyr", color=INK_SECONDARY)
    cb.outline.set_visible(False)
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=4, bbox_to_anchor=(0.48, 0.06), fontsize=7.4, handletextpad=0.3,
               columnspacing=1.4)
    caption(fig, "Each pixel: fraction of simulated futures (MW, M31, M33, LMC; all other inputs drawn from their "
                 "measured uncertainties) in which the Milky Way and M31 merge within 10 Gyr with M31's proper motion "
                 "fixed there. Ellipses: 1-sigma measurements (Gaia DR4's is the small blue ring; Sawala et al. used EDR3, "
                 "black). +: no sideways motion, M31 falling straight at us; dotted circles: sideways speed 50, 100 "
                 "and 150 km/s. Simulation.", y=0.0)
    return save(fig, FIG / "fig2_proper_motion_map")


# --- 3. ladder of measurements --------------------------------------------------------------

def fig_ladder(res):
    lad = res["ladder"]
    grid = res["grid"]
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    rows = [(v["label"], v["p"], v["p_lo"], v["p_hi"], LADDER_STYLE.get(k, ("o", INK))[1], LADDER_STYLE.get(k, ("o", INK))[0])
            for k, v in lad.items()]
    full = [("Sawala et al. 2025 inputs", "sawala", INK), ("Wu et al. 2026 inputs (DR3)", "wu2026", INK_SECONDARY),
            ("Wu et al. 2026 inputs (DR4)", "wu_dr4", lighten(BLUE, 0.35)), ("J7 inputs (DR4 + Cepheid M33 distance)", "j7", BLUE)]
    y = 0
    yt, yl = [], []
    for lab, p, lo, hi, col, mk in rows:
        ax.errorbar(p * 100, y, xerr=[[100 * (p - lo)], [100 * (hi - p)]], fmt=mk, color=col, ms=5, capsize=0)
        yt.append(y)
        yl.append(lab)
        y -= 1
    y -= 0.6
    ax.axhline(y + 0.8, color=GRID, lw=0.8)
    for lab, key, col in full:
        g = grid[f"{key}|MW-M31-M33-LMC|true_time"]
        ax.errorbar(g["p"] * 100, y, xerr=[[100 * (g["p"] - g["p_lo"])], [100 * (g["p_hi"] - g["p"])]], fmt="o",
                    color=col, ms=6, capsize=0)
        yt.append(y)
        yl.append(lab)
        y -= 1
    ax.set_yticks(yt, yl, fontsize=7.8)
    ax.tick_params(axis="y", colors=INK_SECONDARY)
    ax.set_xlim(0, 100)
    ax.set_xlabel("chance that the Milky Way and M31 merge within 10 Gyr (%)")
    ax.set_title("Each new proper motion of M31, and what it predicts")
    ax.grid(axis="y", visible=False)
    caption(fig, "Top: one M31 proper-motion measurement at a time, every other input as Sawala et al. 2025. Bottom: "
                 "complete input sets. Four galaxies, true 10 Gyr, 10,000-50,000 simulated futures each; the Monte Carlo "
                 "noise (68%: 0.1-0.5 points) is smaller than the markers. Simulation.", y=-0.02)
    fig.tight_layout()
    return save(fig, FIG / "fig3_measurement_ladder")


# --- 4. distance against time ---------------------------------------------------------------

def _traj_run(sc, gal, n=100):
    return mc.simulate(sc, orbits.TRUE_TIME, n, galaxies=gal, traj_every=10, n_traj=n, tag="traj")


def fig_distances(res):
    fig, axes = plt.subplots(2, 4, figsize=(11.5, 5.4), sharex=True, sharey=True)
    for r, (sc, name) in enumerate(((inputs.SAWALA, "Sawala et al. 2025 inputs (Gaia EDR3)"),
                                    (inputs.J7_INPUTS, "J7 inputs (Gaia DR4)"))):
        for c, (gname, gal) in enumerate(analysis.GALAXY_SETS.items()):
            ax = axes[r, c]
            run = _traj_run(sc, gal)
            tr = run["traj"]
            tt = np.arange(tr.shape[1]) * 10 * float(run["dt"]) * cfg.CODE_TIME_GYR
            d = np.linalg.norm(tr[:, :, 1] - tr[:, :, 0], axis=-1)
            for s in range(tr.shape[0]):
                ax.plot(tt, d[s], color=ORANGE, lw=0.45, alpha=0.35)
            g = res["grid"][f"{sc.name}|{gname}|true_time"]
            ax.text(0.97, 0.95, f"merge: {_pct(g['p'])}", transform=ax.transAxes, ha="right", va="top",
                    fontsize=8.5, color=INK, fontweight="bold")
            if r == 0:
                ax.set_title(gname.replace("-", ", ").replace("MW", "Milky Way"), fontsize=9)
            if c == 0:
                ax.set_ylabel(f"{name.split(' (')[0]}\nMW-M31 distance (kpc)", fontsize=8)
            ax.set_xlim(0, 10)
            ax.set_ylim(0, 1000)
            if r == 1:
                ax.set_xlabel("time from now (Gyr)")
    caption(fig, "100 simulated futures per panel (true 10 Gyr). A line ending is a merger (centres within 20 kpc). "
                 "Top: Sawala et al.'s inputs; bottom: J7's inputs (Gaia DR4 proper motions of M31 and M33 as in "
                 "Wu et al. 2026, with the Cepheid distance to M33). The few bottom-row lines that climb back towards "
                 "1,000 kpc after a close passage were flung apart by the model's friction reversal (see text). " + SIM_NOTE, y=-0.0)
    fig.tight_layout()
    return save(fig, FIG / "fig4_distance_vs_time")


# --- 5. probability against time ------------------------------------------------------------

def end_labels(ax, items, *, x_text=1.03, min_gap=0.06, fontsize=7.2):
    """Labels in the right margin, one per line end (y in data units), pushed apart symmetrically
    until none overlap, each tied to its line end by a thin leader in the line's colour."""
    tr = ax.transData + ax.transAxes.inverted()
    pts = sorted(((tr.transform((x, y))[1], x, y, text, col) for x, y, text, col in items), reverse=True)
    ys = [p[0] for p in pts]
    for _ in range(500):
        moved = False
        for i in range(1, len(ys)):
            gap = ys[i - 1] - ys[i]
            if gap < min_gap - 1e-9:
                d = (min_gap - gap) / 2
                ys[i - 1] += d
                ys[i] -= d
                moved = True
        ys[0] = min(ys[0], 1.0)
        ys[-1] = max(ys[-1], 0.0)
        if not moved:
            break
    for (ya, x, y, text, col), yt in zip(pts, ys):
        ax.annotate(text, (x, y), xytext=(x_text, yt), textcoords="axes fraction", ha="left", va="center",
                    fontsize=fontsize, color=INK_SECONDARY, annotation_clip=False,
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.7, shrinkA=2, shrinkB=1, relpos=(0, 0.5)))


def fig_survival(res, curves):
    t = np.asarray(res["t_grid"])
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.6, 4.2), gridspec_kw=dict(width_ratios=[1.3, 1]))
    sets = [("sawala", "Sawala et al. 2025", INK, "-"), ("wu2026", "Wu et al. 2026, DR3", MUTED, "-"),
            ("dr4_sawala_rest", "Sawala's, DR4 motions", BLUE, "--"),
            ("wu_dr4", "Wu et al. 2026, DR4", lighten(BLUE, 0.45), "-"), ("j7", "J7 inputs", BLUE, "-")]
    items = []
    for key, lab, col, ls in sets:
        y = 100 * curves[f"{key}|MW-M31-M33-LMC|true_time"]
        ax.plot(t, y, color=col, ls=ls, lw=1.9 if key in ("j7", "sawala") else 1.3)
        items.append((t[-1], y[-1], f"{lab}: {y[-1]:.0f}%", col))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 100)
    end_labels(ax, items)
    ax.set_xlabel("time from now (Gyr)")
    ax.set_ylabel("chance the Milky Way and M31 have merged (%)")
    ax.set_title("a  Merger odds over time (all four galaxies)")
    gsets = [("MW-M31", "Milky Way and M31 only"), ("MW-M31-M33", "with M33"), ("MW-M31-LMC", "with the LMC"),
             ("MW-M31-M33-LMC", "with M33 and the LMC")]
    for i, (g, lab) in enumerate(gsets):
        y = -i
        a = 100 * res["grid"][f"sawala|{g}|true_time"]["p"]
        b = 100 * res["grid"][f"j7|{g}|true_time"]["p"]
        bx.text(0, y + 0.3, lab, ha="left", va="bottom", fontsize=7.8, color=INK_SECONDARY)
        bx.plot([a, b], [y, y], color=AXIS, lw=2.2, zorder=1, solid_capstyle="round")
        bx.plot(a, y, "s", color=INK, ms=6, zorder=3, label="Sawala et al. 2025 inputs" if i == 0 else None)
        bx.plot(b, y, "o", color=BLUE, ms=7, zorder=3, label="J7 inputs (Gaia DR4)" if i == 0 else None)
        bx.text(a, y - 0.22, f"{a:.0f}%", ha="center", va="top", fontsize=7.2, color=INK_SECONDARY)
        bx.text(b, y - 0.22, f"{b:.0f}%", ha="center", va="top", fontsize=7.2, color=INK_SECONDARY)
    bx.set_yticks([])
    bx.spines["left"].set_visible(False)
    bx.set_ylim(-len(gsets) + 0.35, 1.25)
    bx.set_xlim(0, 100)
    bx.set_xlabel("merged within 10 Gyr (%)")
    bx.set_title("b  Which galaxies are included")
    bx.grid(axis="y", visible=False)
    bx.legend(loc="upper left", bbox_to_anchor=(0, 1.0), fontsize=7.2, ncol=2, frameon=False,
              handletextpad=0.3, columnspacing=1.2)
    caption(fig, "Fraction of simulated futures in which the Milky Way and M31 have merged by a given time (10,000 or "
                 "50,000 futures per curve). With Sawala et al.'s inputs M33 raises the odds and the LMC lowers them; "
                 "with Gaia DR4's nearly head-on orbit all four choices give 89-95%. " + SIM_NOTE, y=-0.03)
    fig.tight_layout()
    fig.subplots_adjust(wspace=0.42)
    return save(fig, FIG / "fig5_probability_vs_time")


# --- 6. physics variants --------------------------------------------------------------------

def fig_variants(res):
    v = res["variants"]
    names = [ph.name for ph in analysis.PHYSICS_VARIANTS]
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    for i, nm in enumerate(names):
        y = -i
        for key, col, mk in (("sawala", INK, "s"), ("j7", BLUE, "o")):
            r = v[f"{key}|{nm}"]
            ax.errorbar(100 * r["p"], y, xerr=[[100 * (r["p"] - r["p_lo"])], [100 * (r["p_hi"] - r["p"])]],
                        fmt=mk, color=col, ms=5, capsize=0)
        ax.axhline(y, color=GRID, lw=0.5, zorder=0)
    labels = {ph.name: ph.label for ph in analysis.PHYSICS_VARIANTS}
    ax.set_yticks([-i for i in range(len(names))],
                  ["Sawala et al.'s model, true 10 Gyr" if n == "true_time" else labels[n] for n in names],
                  fontsize=7.8)
    ax.tick_params(axis="y", colors=INK_SECONDARY)
    ax.set_xlim(0, 101)
    ax.set_xticks(range(0, 101, 20))
    ax.set_xlabel("chance of a Milky Way-M31 merger within 10 Gyr (%)")
    ax.set_title("How much the answer depends on the modelled physics")
    ax.plot([], [], "s", color=INK, label="Sawala et al. 2025 inputs")
    ax.plot([], [], "o", color=BLUE, label="J7 inputs (Gaia DR4)")
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.0), ncol=1, frameon=False)
    ax.grid(axis="y", visible=False)
    caption(fig, "One change at a time to the orbit model (4 galaxies, 10,000 futures each). Friction matters most: "
                 "without it 3% of the futures merge with Sawala et al.'s inputs and 60% with J7's. With Gaia DR4 most "
                 "mergers happen at the first close passage, so the merger distance comes next. Simulation.",
            y=-0.02)
    fig.tight_layout()
    return save(fig, FIG / "fig6_physics_variants")


# --- 7. what decides the outcome --------------------------------------------------------------

PRETTY = {"m": "mass", "c": "concentration", "dmod": "distance", "pm_ra_cosdec": "proper motion east",
          "pm_dec": "proper motion north", "vr": "line-of-sight velocity"}


def _pretty(name):
    q, g = name.rsplit("_", 1)
    return f"{'Milky Way' if g == 'MW' else g} {PRETTY[q]}"


def fig_tornado(res):
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.6))
    for ax, key, col, title, xlim in zip(axes, ("sawala", "j7"), (INK, BLUE),
                                         ("a  Sawala et al. 2025 inputs", "b  J7 inputs (Gaia DR4)"),
                                         ((0, 101), (80, 100.6))):
        rows = res["tornado"][key][:10]
        for i, r in enumerate(rows):
            lo, hi = 100 * r["p_low"], 100 * r["p_high"]
            ax.plot([lo, hi], [-i, -i], color=AXIS, lw=2.2, zorder=1, solid_capstyle="round")
            ax.plot(lo, -i, "o", color=MUTED, ms=6.5, mec=SURFACE, mew=0.8, zorder=3,
                    label="lowest third" if i == 0 else None)
            ax.plot(hi, -i, "o", color=col, ms=6.5, mec=SURFACE, mew=0.8, zorder=3,
                    label="highest third" if i == 0 else None)
        ax.set_yticks([-i for i in range(len(rows))], [_pretty(r["name"]) for r in rows], fontsize=7.8)
        ax.tick_params(axis="y", colors=INK_SECONDARY)
        g = res["grid"][f"{key}|MW-M31-M33-LMC|true_time"]
        ax.axvline(100 * g["p"], color=MUTED, lw=0.8, ls=":")
        ax.set_xlim(*xlim)
        ax.set_xticks(range(0, 101, 20) if xlim[0] == 0 else range(80, 101, 5))
        ax.set_title(title)
        ax.set_xlabel("chance of a merger within 10 Gyr (%)")
        ax.grid(axis="y", visible=False)
        ax.legend(loc="lower right" if key == "sawala" else "lower left", fontsize=7, frameon=False)
    caption(fig, "For each measured input, the merger chance among the third of the 50,000 simulated futures with the "
                 "lowest value of that input (grey) and the third with the highest (black or blue). Wide gaps decide the "
                 "outcome; dotted: the overall chance. Note the zoomed scale of panel b, where the Milky Way's "
                 "concentration leads partly through the friction formula: it sets the distance inside which the "
                 "friction reverses, and half its effect goes when that reversal is switched off. Simulation.", y=-0.02)
    fig.tight_layout()
    return save(fig, FIG / "fig7_what_decides")


# --- 8. orbits in the orbital plane -----------------------------------------------------------

def _orbit_frame(run, s):
    """Rotation into the MW-M31 orbital plane at t = 0: x along the separation, y along the
    sideways motion, z out of the plane; origin at the centre of mass."""
    p0, v0, m0 = run["pos0"][s], run["vel0"][s], run["mass0"][s]
    vcom = (m0[:, None] * v0).sum(0) / m0.sum()
    x = p0[1] - p0[0]
    v = (v0[1] - vcom) - (v0[0] - vcom)
    e1 = x / np.linalg.norm(x)
    e3 = np.cross(x, v)
    e3 /= np.linalg.norm(e3)
    e2 = np.cross(e3, e1)
    com = (m0[:, None] * p0).sum(0) / m0.sum()
    return np.array([e1, e2, e3]), com


def fig_orbits(res):
    run = _traj_run(inputs.J7_INPUTS, analysis.GALAXY_SETS["MW-M31-M33-LMC"])
    tr = run["traj"]
    bodies = list(run["bodies"])
    col = {"MW": BLUE, "M31": ORANGE, "M33": AQUA, "LMC": AQUA}
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 5.0))
    for s in range(tr.shape[0]):
        R, com = _orbit_frame(run, s)
        q = (tr[s] - com) @ R.T
        for b, g in enumerate(bodies):
            if g not in ("MW", "M31"):
                continue
            axes[0].plot(q[:, b, 0], q[:, b, 1], color=col[g], lw=0.4, alpha=0.35)
            axes[1].plot(q[:, b, 0], q[:, b, 2], color=col[g], lw=0.4, alpha=0.35)
    starts = []
    for s in range(tr.shape[0]):
        R, com = _orbit_frame(run, s)
        starts.append(((tr[s, 0] - com) @ R.T)[[bodies.index("MW"), bodies.index("M31")], 0])
    starts = np.array(starts)
    x_lo = 100 * np.floor((starts.min() - 120) / 100)
    x_hi = 100 * np.ceil((starts.max() + 40) / 100)
    for ax, yl, t in zip(axes, ("sideways (kpc)", "out of the plane (kpc)"),
                         ("a  Seen face-on", "b  Seen edge-on")):
        ax.set_aspect("equal")
        ax.set_xlim(x_lo, x_hi)
        ax.set_ylim(-450, 450)
        ax.set_xlabel("along today's MW-M31 line (kpc)")
        ax.set_ylabel(yl)
        ax.set_title(t)
    axes[0].text(x_lo + 40, 400, "Milky Way", color=BLUE, fontsize=8, fontweight="bold")
    axes[0].text(260, 400, "M31", color=ORANGE, fontsize=8, fontweight="bold")
    caption(fig, "100 simulated futures (J7 inputs, 10 Gyr), each drawn in its own MW-M31 orbital plane at the "
                 "start, centred on the centre of mass. At a merger the lighter galaxy's track ends and the heavier "
                 "one carries on as the remnant. The few tracks that leave the frame passed just outside the 20 kpc merger "
                 "distance, where the model's friction term reverses sign and flings the pair apart. " + SIM_NOTE, y=-0.01)
    fig.tight_layout()
    return save(fig, FIG / "fig8_orbits")


def main():
    use_style()
    res, curves, maps = load()
    out = []
    for f, args in ((fig_timing, (res,)), (fig_pm_map, (res, maps)), (fig_ladder, (res,)),
                    (fig_distances, (res,)), (fig_survival, (res, curves)), (fig_variants, (res,)),
                    (fig_tornado, (res,)), (fig_orbits, (res,))):
        out += f(*args)
        print("  wrote", out[-2], flush=True)
    return out


if __name__ == "__main__":
    main()
