"""Every figure of the project, drawn from data/derived and the raw catalogues.

    python figures.py              # all figures
    python figures.py rotation     # the figures whose name contains 'rotation'

Colour follows the entity (plotstyle.py): this work blue; the main
published comparison orange (Eilers et al. 2019 in the rotation-curve
figures, the Gaia DR2 reproduction of Deason et al. 2019 in the escape-speed
figures, the northern hemisphere in the vertical-Jeans figure); the 'light
halo' of the 2023 rotation-curve papers violet; a fourth series aqua, always
named in words; other published values grey.
"""

from __future__ import annotations

import json
import math
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.ticker import NullFormatter  # noqa: E402

import config as cfg  # noqa: E402
import plotstyle as ps  # noqa: E402

FIG = cfg.FIGURE_DIR
DER = cfg.DERIVED_DIR
PUB = cfg.RAW_DIR / "published"
H2_DIR = cfg.ATLAS_DIR / "18-milky-way-rotation" / "data" / "products"
R0 = cfg.R0_KPC


# --------------------------------------------------------------------------
# Shared pieces
# --------------------------------------------------------------------------

def _json(name: str) -> dict:
    return json.loads((DER / name).read_text())


def _pub(name: str) -> np.ndarray:
    return np.loadtxt(PUB / f"{name}_vc.txt")


def _line_fit() -> dict:
    return _json("rotation_results.json")["linear_fits"]["with_systematics"]


def h2_tangent_curve(r_min: float = 4.0) -> dict | None:
    """Project H2's 21-cm tangent-point curve (HI4PI), first and fourth
    quadrants, moved to this project's frame. The tangent-point relation is
    v_c(R) = v_t + Theta0 sin l with R = R0 sin l, so a change of R0 and
    Theta0 rescales R by R0'/R0 and adds (Theta0' - Theta0) R/R0. H2 used
    R0 = 8.15 kpc, Theta0 = 236 km/s and V_sun = 10.7 km/s; keeping H2's
    V_sun, the Sun's total 245.6 km/s here gives Theta0' = 234.9 km/s."""
    path = H2_DIR / "rotation.npz"
    if not path.exists():
        return None
    z = np.load(path)
    r0_h2, th0_h2, vsun_h2 = 8.15, 236.0, 10.7
    th0_new = cfg.V_SUN_KMS[1] - vsun_h2
    out = {}
    for q in ("Q1", "Q4"):
        R, th, n = z[f"{q}_bin_centres"], z[f"{q}_bin_median"], z[f"{q}_bin_n"]
        m = np.isfinite(th) & (n >= 5) & (R >= r_min)
        out[q] = (R[m] * R0 / r0_h2, th[m] + (th0_new - th0_h2) * R[m] / r0_h2)
    return out


def _legend(ax, handles, **kw):
    kw.setdefault("loc", "lower left")
    kw.setdefault("handlelength", 1.6)
    return ax.legend(handles=handles, **kw)


# --------------------------------------------------------------------------
# Route 1: the rotation curve
# --------------------------------------------------------------------------

def fig_rotation_curve() -> list:
    z = np.load(DER / "rotation_curve.npz")
    R, vc, n = z["R"], z["vc"], z["n"]
    stat = np.vstack([z["stat_minus"], z["stat_plus"]])
    sys_ = z["sys"]
    rr = _json("rotation_results.json")
    lf = rr["linear_fits"]["with_systematics"]
    line = lambda r: lf["v0"] + lf["slope"] * (np.asarray(r) - R0)  # noqa: E731
    eil, ou, jiao = _pub("eilers19"), _pub("ou24"), _pub("jiao23")
    h2 = h2_tangent_curve()

    fig, (ax, axr) = plt.subplots(2, 1, figsize=(7.2, 6.0), sharex=True,
                                  gridspec_kw={"height_ratios": [3.0, 1.35], "hspace": 0.06})
    few = n < 20
    for a, f in ((ax, lambda r, v: v), (axr, lambda r, v: v - line(r))):
        a.fill_between(R, f(R, vc - sys_), f(R, vc + sys_), color=ps.lighten(ps.BLUE, 0.8), lw=0, zorder=1)
        if h2:
            Rg = np.linspace(4.0, 7.55, 60)
            q1 = np.interp(Rg, *h2["Q1"])
            q4 = np.interp(Rg, *h2["Q4"])
            a.fill_between(Rg, f(Rg, np.minimum(q1, q4)), f(Rg, np.maximum(q1, q4)),
                           color=ps.lighten(ps.AQUA, 0.55), lw=0, zorder=2)
        a.errorbar(jiao[:, 0], f(jiao[:, 0], jiao[:, 1]), yerr=jiao[:, 2], fmt="s", ms=3.6, color=ps.VIOLET,
                   mfc=ps.SURFACE, mew=1.0, elinewidth=0.8, capsize=0, zorder=3)
        a.errorbar(ou[:, 0], f(ou[:, 0], ou[:, 1]), yerr=ou[:, 2:4].T, fmt="D", ms=3.4, color=ps.VIOLET,
                   mew=0, elinewidth=0.8, capsize=0, zorder=3)
        a.errorbar(eil[:, 0], f(eil[:, 0], eil[:, 1]), yerr=eil[:, 2:4].T, fmt="o", ms=4.0, color=ps.ORANGE,
                   mfc=ps.SURFACE, mew=1.0, elinewidth=0.8, capsize=0, zorder=4)
        a.errorbar(R[~few], f(R[~few], vc[~few]), yerr=stat[:, ~few], fmt="o", ms=4.6, color=ps.BLUE,
                   mec=ps.SURFACE, mew=0.6, elinewidth=1.0, capsize=0, zorder=5)
        a.errorbar(R[few], f(R[few], vc[few]), yerr=stat[:, few], fmt="o", ms=4.6, color=ps.BLUE,
                   mfc=ps.SURFACE, mew=1.1, elinewidth=1.0, capsize=0, zorder=5)
        a.axvline(R0, color=ps.AXIS, lw=0.8, ls=":", zorder=0)

    Rl = np.linspace(4.0, 26.5, 10)
    ax.plot(Rl, line(Rl), color=ps.BLUE, lw=0.9, ls="--", zorder=4)
    axr.axhline(0.0, color=ps.BLUE, lw=0.9, ls="--", zorder=4)
    ax.set_ylim(150, 275)
    axr.set_ylim(-42, 32)
    ax.set_xlim(3.6, 27.6)
    ax.set_ylabel("circular speed $v_c$ (km/s)")
    axr.set_ylabel("minus the line\n(km/s)")
    axr.set_xlabel("Galactocentric radius R (kpc)")
    ax.text(R0 + 0.15, 271, "Sun", fontsize=7.5, color=ps.INK_SECONDARY, va="top")
    ps.annotate(ax, f"$v_c$ = {lf['v0']:.1f} − {abs(lf['slope']):.2f} (R − R$_0$) km/s\n"
                f"(± {math.hypot(lf['v0_stat'], lf['v0_sys']):.1f} at R$_0$, slope ± "
                f"{math.hypot(lf['slope_stat'], lf['slope_sys']):.2f})",
                xy=(12.0, line(12.0)), xytext=(9.2, 258), ha="left")
    ps.annotate(ax, "17 and 6 stars", xy=(R[few][0] + 0.2, vc[few][0] + 5), xytext=(21.0, 262), ha="left")
    handles = [
        Line2D([], [], color=ps.BLUE, marker="o", ls="", ms=4.6, mec=ps.SURFACE,
               label=f"this work: {rr['n_stars']:,} APOGEE DR17 red giants + Gaia DR3 (Jeans)"),
        Patch(color=ps.lighten(ps.BLUE, 0.8), label="   its systematic error (band)"),
        Line2D([], [], color=ps.ORANGE, marker="o", ls="", ms=4.0, mfc=ps.SURFACE, mew=1.0,
               label="Eilers et al. 2019 (APOGEE DR14, formal errors)"),
        Line2D([], [], color=ps.VIOLET, marker="D", ls="", ms=3.4, label="Ou et al. 2024 (APOGEE DR17)"),
        Line2D([], [], color=ps.VIOLET, marker="s", ls="", ms=3.6, mfc=ps.SURFACE, mew=1.0,
               label="Jiao et al. 2023 (Gaia DR3)"),
    ]
    if h2:
        handles.append(Patch(color=ps.lighten(ps.AQUA, 0.55),
                             label="project H2: 21-cm tangent points (north–south spread)"))
    _legend(ax, handles, fontsize=7.4)
    ax.set_title("Route 1 · The Milky Way's rotation curve from red giants")
    ps.caption(fig, "Points: statistical errors (bootstrap). Band: correlated systematics (Jeans-model choices, R₀, "
               "solar motion, distance scale, sample splits). Open blue circles: rings with fewer than 20 stars. "
               "Published curves as published (Eilers R₀ = 8.122, Ou 8.178, Jiao 8.34 kpc); H2 moved to this frame. "
               "Lower panel: each curve minus this work's straight-line fit.", y=0.0)
    return ps.save(fig, FIG / "rotation_curve")


def fig_eilers_check() -> list:
    er = _json("rotation_results.json")["eilers_reproduction"]
    rows = er["rows"]
    Rp = np.array([r["R_pub"] for r in rows])
    vp = np.array([r["vc_pub"] for r in rows])
    v_t = np.array([r["vc_their_slope"] for r in rows])
    v_c = np.array([r["vc_consistent_slope"] for r in rows])
    st = np.array([r["stat"] for r in rows])
    eil = _pub("eilers19")
    e_pub = 0.5 * (eil[:, 2] + eil[:, 3])
    e_map = dict(zip(np.round(eil[:, 0], 2), e_pub))
    ep = np.array([e_map.get(round(r, 2), np.nan) for r in Rp])

    fig, (ax, axd) = plt.subplots(2, 1, figsize=(6.6, 5.4), sharex=True,
                                  gridspec_kw={"height_ratios": [2.2, 1.6], "hspace": 0.06})
    ax.errorbar(Rp, vp, yerr=ep, fmt="o", ms=5.0, color=ps.ORANGE, mfc=ps.SURFACE, mew=1.1, elinewidth=0.8,
                capsize=0, zorder=3, label="Eilers et al. 2019, Table 1 (published)")
    ax.plot(Rp, v_t, "o", ms=2.8, color=ps.BLUE, zorder=4,
            label=f"rebuilt here: their {er['n_stars']:,} stars, distances, frame and recipe")
    ax.set_ylim(165, 250)
    ax.set_ylabel("$v_c$ (km/s)")
    ax.legend(loc="lower left", fontsize=7.6)
    ax.set_title("Reproducing Eilers et al. (2019) from their own data release")
    d = v_t - vp
    axd.axhspan(-er["rms_diff_R_lt_20"], er["rms_diff_R_lt_20"], color=ps.WASH, lw=0, zorder=0)
    axd.errorbar(Rp, d, yerr=np.hypot(st, 0) * 0 + ep, fmt="o", ms=3.4, color=ps.BLUE, elinewidth=0.8,
                 capsize=0, zorder=3)
    axd.plot(Rp, v_c - v_t, color=ps.INK_SECONDARY, lw=1.3, zorder=4)
    axd.axhline(0.0, color=ps.AXIS, lw=0.8)
    axd.set_ylim(-7, 7)
    axd.set_xlim(4.6, 23.4)
    axd.set_ylabel("difference (km/s)")
    axd.set_xlabel("Galactocentric radius R (kpc)")
    axd.text(4.8, -6.2, f"rebuilt − published: median {er['median_diff_R_lt_20']:+.2f} km/s, "
             f"rms {er['rms_diff_R_lt_20']:.2f} km/s inside 20 kpc (grey band)",
             fontsize=7.3, color=ps.INK_SECONDARY)
    ps.annotate(axd, "grey line: the same stars with the slope done consistently,\n"
                f"+{er['lift_range_R_lt_21'][0]:.1f} to +{er['lift_range_R_lt_21'][1]:.1f} km/s "
                f"(+{er['lift_at_R0']:.2f} at R$_0$). Their code fits an exponential\n"
                "to √⟨v$_R^2$⟩ and uses its scale length for ⟨v$_R^2$⟩",
                xy=(11.0, float(np.interp(11.0, Rp, v_c - v_t))), xytext=(4.9, 6.6), ha="left", va="top")
    ps.caption(fig, "Bars on the lower points: Eilers et al.'s own errors, for scale. The radial Jeans term uses "
               "d ln⟨v_R²⟩/d ln R; an exponential with scale h in √⟨v_R²⟩ is one with scale h/2 in ⟨v_R²⟩.",
               y=0.01)
    return ps.save(fig, FIG / "eilers_check")


BUDGET_LABELS = {
    "tracer scale length 2 kpc": "tracer density scale 2 kpc (3 adopted)",
    "tracer scale length 4 kpc": "tracer density scale 4 kpc",
    "power-law <v_R^2>(R)": "power law for ⟨v_R²⟩(R), not exponential",
    "cross term R d<v_R v_z>/dz (measured)": "tilt term R ∂⟨v_R v_z⟩/∂z included",
    "R0 = 8.275 kpc (GRAVITY 2021)": "R₀ = 8.275 kpc (GRAVITY 2021)",
    "Sgr A* motion 6.411 mas/yr (Reid & Brunthaler 2020)": "Sun's speed from Sgr A* (Reid & Brunthaler)",
    "distances 4% shorter": "distances 4 % shorter",
    "distances 4% longer": "distances 4 % longer",
    "astroNN network-only distances": "astroNN network-only distances",
    "|z| < 1 kpc (Ou et al. 2024)": "|z| < 1 kpc (as Ou et al. 2024)",
    "sigma_d/d < 10 %": "distance errors < 10 %",
    "wedge halves (phi > 0 vs < 0)": "split: the two halves of the wedge (±)",
    "north vs south of the plane": "split: north vs south of the plane (±)",
    "StarHorse distances (no parallax zero point)": "StarHorse distances (no zero point)",
    "no [alpha/M] cut": "no [α/M] cut (thick disc kept)",
    "no error deconvolution": "measurement errors not subtracted",
    "Eilers et al.'s slope arithmetic": "Eilers et al.'s slope arithmetic",
}


def fig_rc_budget() -> list:
    rr = _json("rotation_results.json")
    lad = rr["ladder"]
    z = np.load(DER / "rotation_curve.npz")
    R, stat = z["R"], 0.5 * (z["stat_minus"] + z["stat_plus"])
    sys_ = z["sys"]
    radii = (("at_R0", R0, "at R₀ = 8.1 kpc"), ("at_15", 15.0, "at 15 kpc"), ("at_20", 20.0, "at 20 kpc"))
    budget = [k for k, v in lad.items() if v["kind"] != "info"]
    info = [k for k, v in lad.items() if v["kind"] == "info"]
    names = ["statistical (bootstrap, ±)", "total systematic (±)"] + budget + info
    fig, axes = plt.subplots(1, 3, figsize=(8.6, 5.4), sharey=True, gridspec_kw={"wspace": 0.08})
    y = np.arange(len(names))[::-1].astype(float)
    y[2:] -= 0.6  # a gap after the totals
    y[2 + len(budget):] -= 0.6  # and before the information-only rows
    for ax, (key, r_at, title) in zip(axes, radii):
        s_at, sys_at = float(np.interp(r_at, R, stat)), float(np.interp(r_at, R, sys_))
        ax.barh(y[0], 2 * s_at, left=-s_at, height=0.62, color=ps.INK_SECONDARY, lw=0)
        ax.barh(y[1], 2 * sys_at, left=-sys_at, height=0.62, color=ps.lighten(ps.BLUE, 0.35), lw=0)
        for i, k in enumerate(budget + info, start=2):
            v = lad[k][key]
            kind = lad[k]["kind"]
            col = ps.lighten(ps.MUTED, 0.3) if kind == "info" else ps.BLUE
            if kind == "split":
                ax.barh(y[i], 2 * abs(v), left=-abs(v), height=0.62, color=ps.lighten(ps.BLUE, 0.55), lw=0)
            else:
                ax.barh(y[i], v, height=0.62, color=col, lw=0)
            if abs(v) > 7.5:
                ax.text(7.3 * np.sign(v), y[i], f"{v:+.0f}", ha="right" if v > 0 else "left", va="center",
                        fontsize=7, color=ps.SURFACE, fontweight="bold")
        ax.axvline(0, color=ps.INK_SECONDARY, lw=0.8)
        ax.set_xlim(-8, 8)
        ax.set_title(title, fontsize=9.5)
        ax.grid(axis="y", visible=False)
        ax.set_xlabel("change in $v_c$ (km/s)")
        for yy, val in ((y[1], sys_at), (y[0], s_at)):
            ax.text(7.8, yy + 0.42, f"±{val:.1f}", ha="right", va="bottom", fontsize=7, color=ps.INK,
                    path_effects=ps.halo())
        ax.tick_params(axis="y", length=0)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels([names[0], names[1]] + [BUDGET_LABELS.get(k, k) for k in budget + info], fontsize=7.6)
    axes[0].tick_params(axis="y", length=0)
    for lab in axes[0].get_yticklabels()[2 + len(budget):]:
        lab.set_color(ps.MUTED)
    fig.suptitle("Rotation curve: what each choice is worth", x=0.02, ha="left", y=0.99, fontsize=10.5)
    ps.caption(fig, "Blue bars: in the systematic budget (pairs enter as half their difference; splits as the "
               "scatter beyond the statistical errors). Grey rows: shown for information, not in the budget "
               "(StarHorse distances lack the Gaia parallax zero point; without the [α/M] cut the thick disc's "
               "lag enters). Bars beyond ±8 km/s are clipped and labelled.", y=0.0)
    return ps.save(fig, FIG / "rc_error_budget")


# --------------------------------------------------------------------------
# Route 2: the escape speed
# --------------------------------------------------------------------------

def _hpd_levels(logp: np.ndarray, levels=(0.68, 0.95)) -> list:
    """Density thresholds enclosing the given posterior mass on a grid."""
    p = np.exp(logp - np.nanmax(logp))
    p = np.where(np.isfinite(p), p, 0.0)
    flat = np.sort(p.ravel())[::-1]
    c = np.cumsum(flat) / flat.sum()
    return [float(flat[np.searchsorted(c, lv)]) for lv in levels], p


def _predicted_counts(speeds, errors, r, vesc0, k, gamma, edges, vmin=300.0, n_draw=400, seed=11):
    """Expected histogram of observed speeds for a tail model, each star
    contributing its own conditional distribution (its radius and error)."""
    rng = np.random.default_rng(seed)
    out = np.zeros(len(edges) - 1)
    ve = vesc0 * (r / R0) ** (-gamma / 2.0)
    for vi, si, vei in zip(speeds, np.maximum(errors, 0.5), ve):
        lo = min(vmin - 5 * si, vei - 1.0)
        u = vei - (vei - lo) * rng.uniform(size=n_draw) ** (1.0 / (k + 1.0))
        v = u + si * rng.standard_normal(n_draw)
        v = v[v > vmin]
        if v.size:
            out += np.histogram(v, edges)[0] / v.size
    return out


def fig_escape_tail() -> list:
    z = np.load(DER / "escape_main.npz")
    res = _json("escape_results.json")
    main = res["main"]
    v, e, r = z["speeds"], z["errors"], z["r"]
    gamma = float(z["gamma"]) if "gamma" in z.files else main["gamma"]
    fig, (ax, axp) = plt.subplots(1, 2, figsize=(8.6, 3.9), gridspec_kw={"width_ratios": [1.25, 1.0], "wspace": 0.28})
    edges = np.arange(300.0, 571.0, 10.0)
    cnt = np.histogram(v, edges)[0]
    mid = 0.5 * (edges[1:] + edges[:-1])
    ax.bar(mid, np.where(cnt > 0, cnt, np.nan), width=8.4, color=ps.lighten(ps.BLUE, 0.55), lw=0, zorder=2)
    best = _predicted_counts(v, e, r, main["vesc"]["median"], main["k"]["median"], gamma, edges)
    ax.step(edges, np.r_[best, best[-1]], where="post", color=ps.BLUE, lw=1.6, zorder=3)
    kw = res["variants"].get("k prior 0.5-6 (wide)")
    if kw:
        alt = _predicted_counts(v, e, r, kw["vesc"]["median"], kw["k"]["median"], kw["gamma"], edges)
        ax.step(edges, np.r_[alt, alt[-1]], where="post", color=ps.INK_SECONDARY, lw=1.0, ls="--", zorder=3)
    ax.set_yscale("log")
    ax.set_ylim(0.3, 600)
    ax.set_xlim(300, 570)
    ax.axvline(main["vesc"]["median"], color=ps.BLUE, lw=0.9, ls=":", zorder=1)
    ax.text(main["vesc"]["median"] + 3, 40, f"v$_{{esc}}$ = {main['vesc']['median']:.0f} km/s", color=ps.INK,
            fontsize=7.6, va="center", ha="left", path_effects=ps.halo())
    ax.set_xlabel("speed in the Galactic rest frame (km/s)")
    ax.set_ylabel("stars per 10 km/s")
    ax.set_title("The fastest counter-rotating halo stars", fontsize=9.8)
    handles = [Patch(color=ps.lighten(ps.BLUE, 0.55), label=f"Gaia DR3: {main['n']:,} stars within 3 kpc"),
               Line2D([], [], color=ps.BLUE, lw=1.6,
                      label=f"tail fit, k = {main['k']['median']:.2f} (prior 1–2.5)")]
    if kw:
        handles.append(Line2D([], [], color=ps.INK_SECONDARY, lw=1.0, ls="--",
                              label=f"k free: v$_{{esc}}$ = {kw['vesc']['median']:.0f}, k = {kw['k']['median']:.1f}"))
    ax.legend(handles=handles, loc="upper right", fontsize=7.2)
    fast = res["fastest"][0]
    ax.annotate(f"fastest star kept:\n{fast['speed']:.0f} ± {fast['speed_err']:.0f} km/s",
                xy=(fast["speed"] + 2, 1.05), xytext=(522, 3.2), fontsize=7.2, color=ps.INK_SECONDARY,
                arrowprops={"arrowstyle": "-", "color": ps.INK_SECONDARY, "lw": 0.7})

    if "logpost_wide" in z.files:
        vg, kg, lpw = z["vesc_grid"], z["k_grid_wide"], z["logpost_wide"]
        lev, pw = _hpd_levels(lpw)
        axp.contourf(vg, kg, pw.T, levels=[lev[1], lev[0], pw.max() * 1.01],
                     colors=[ps.lighten(ps.MUTED, 0.75), ps.lighten(ps.MUTED, 0.45)], zorder=1)
        axp.text(560, 4.6, "k free\n(68 %, 95 %)", fontsize=7.2, color=ps.INK_SECONDARY, ha="left")
    kg0, lp0 = z["k_grid"], z["logpost"]
    lev0, p0 = _hpd_levels(lp0)
    axp.contour(z["vesc_grid"], kg0, p0.T, levels=[lev0[1], lev0[0]], colors=[ps.BLUE, ps.BLUE],
                linewidths=[0.9, 1.6], zorder=3)
    axp.axhspan(1.0, 2.5, color=ps.lighten(ps.BLUE, 0.88), lw=0, zorder=0)
    axp.text(405, 1.12, "prior of Deason et al. 2019\n(Auriga haloes): 1 < k < 2.5", fontsize=7.0,
             color=ps.INK_SECONDARY, va="bottom")
    m0 = _json("escape_results.json")["main"]["vesc"]
    ps.annotate(axp, f"with the prior:\n{m0['median']:.0f} ± {0.5 * (m0['plus'] + m0['minus']):.0f} km/s",
                xy=(m0["median"], 2.45), xytext=(425, 3.6), ha="left")
    axp.set_xlim(400, 640)
    axp.set_ylim(0.5, 6.0)
    axp.set_xlabel("escape speed at the Sun, v$_{esc}$ (km/s)")
    axp.set_ylabel("tail exponent k")
    axp.set_title("v$_{esc}$ and k trade off", fontsize=9.8)
    ps.caption(fig, "Left: observed speeds (bars) and what the fitted tail predicts for these stars, with each "
               "star's speed error and radius (lines). Right: the posterior (blue: with the k prior; grey: k free). "
               "A steeper tail (larger k) needs a larger v_esc to put the same stars below it.", y=0.0)
    return ps.save(fig, FIG / "escape_tail")


ESC_LABELS = {
    "k prior 2.3-3.7 (Piffl et al. 2014)": "k prior 2.3–3.7 (Piffl et al. 2014)",
    "k prior 0.5-6 (wide)": "k prior 0.5–6 (almost free)",
    "constant v_esc over the sample (gamma = 0)": "v_esc constant across the 3-kpc sphere",
    "flat prior on v_esc": "flat prior on v_esc (not 1/v_esc)",
    "outlier fraction 1%": "1 % outlier term",
    "v_min = 350 km/s": "only stars faster than 350 km/s",
    "all directions (not only counter-rotating)": "all directions, not only counter-rotating",
    "RV S/N >= 5 (Marchetti et al. 2022's cut)": "radial-velocity S/N ≥ 5 (not 10)",
    "RV S/N >= 5 with a 1% outlier term": "S/N ≥ 5 with a 1 % outlier term",
    "no radial-velocity quality cuts": "no radial-velocity quality cuts",
    "speed error < 5 %": "speed errors < 5 %",
    "parallax/error > 5, within 2 kpc": "parallax/error > 5, within 2 kpc",
    "watch-list stars removed": "possibly unbound stars removed",
    "no parallax zero-point correction": "no parallax zero-point correction",
    "Bailer-Jones photogeometric distances": "Bailer-Jones distances",
}


def fig_escape_compare() -> list:
    import literature as L

    res = _json("escape_results.json")
    main = res["main"]["vesc"]
    var = [(k, v) for k, v in res["variants"].items() if k != "main"]
    d19 = (DER / "escape_d19.json")
    d19 = json.loads(d19.read_text()) if d19.exists() else None
    rows = [("this work (Gaia DR3)", main, "main")]
    rows += [(ESC_LABELS.get(k, k), v["vesc"], "variant") for k, v in var]
    rebuilt = []
    if d19:
        labels = {"main": "halo-prior distances, like theirs",
                  "plx_mcmillan": "1/parallax, McMillan's zero point and error floor",
                  "plx_zp": "1/parallax, zero point only",
                  "plx_raw": "1/parallax, raw parallaxes"}
        rebuilt = [(labels[k], d19["recipes"][k]["mc_bootstrap"], "d19" if k == "main" else "d19_alt")
                   for k in labels]
        ours_on_d19 = {labels[k]: d19["recipes"][k]["our_likelihood"] for k in labels}
    lit = [(f"{lab} ({data})", {"median": val, "minus": lo, "plus": hi}, "lit") for lab, val, lo, hi, data, _ in L.VESC]
    allrows = rows + rebuilt + lit
    n = len(allrows)
    y = -np.arange(n, dtype=float)
    headers = []
    if rebuilt:
        y[len(rows):] -= 0.8
        headers.append((y[len(rows) - 1] - 0.85, "Deason et al. (2019) rebuilt on their Gaia DR2 data"))
    y[len(rows) + len(rebuilt):] -= 0.8
    headers.append((y[len(rows) + len(rebuilt) - 1] - 0.85, "published"))
    fig, ax = plt.subplots(figsize=(7.4, 0.25 * n + 1.6 + 0.2 * len(headers)))
    ax.axvspan(main["median"] - main["minus"], main["median"] + main["plus"], color=ps.lighten(ps.BLUE, 0.82),
               lw=0, zorder=0)
    for yy, (lab, v, kind) in zip(y, allrows):
        col = {"main": ps.BLUE, "variant": ps.BLUE, "d19": ps.ORANGE, "d19_alt": ps.ORANGE,
               "lit": ps.MUTED}[kind]
        if kind in ("d19", "d19_alt"):
            o = ours_on_d19[lab]
            ax.errorbar(o["median"], yy - 0.17, xerr=[[o["minus"]], [o["plus"]]], fmt="D", ms=3.4,
                        color=ps.BLUE, mfc=ps.SURFACE, mew=1.0, elinewidth=1.0, capsize=0, zorder=3)
            yy = yy + 0.13
        x = v["median"]
        clipped = x > 640
        xp = min(x, 638)
        ax.errorbar(xp, yy, xerr=[[min(v["minus"], xp - 420)], [0 if clipped else v["plus"]]], fmt="o",
                    ms=5.2 if kind == "main" else 3.8, color=col,
                    mfc=ps.SURFACE if kind in ("variant", "d19_alt") else col,
                    mew=1.0, elinewidth=1.0, capsize=0, zorder=3)
        if clipped:
            ax.annotate("", xy=(645, yy), xytext=(630, yy),
                        arrowprops={"arrowstyle": "-|>", "color": col, "lw": 1.0})
            ax.text(628, yy + 0.32, f"{x:.0f}", fontsize=6.8, color=ps.INK_SECONDARY, ha="right")
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in allrows], fontsize=7.3)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="y", visible=False)
    ax.set_xlim(420, 650)
    ax.set_xlabel("escape speed near the Sun (km/s)")
    for yh, text in headers:
        ax.text(422, yh, text, fontsize=7.6, color=ps.INK_SECONDARY, fontweight="bold", va="center")
    ax.set_title("Route 2 · The local escape speed: choices and published values")
    ps.caption(fig, "Filled blue: this work's fit (band: its 68 % interval); open blue: one choice changed.\n"
               "Orange: Deason et al.'s cuts, fit and error draws on Gaia DR2, with four distance treatments;\n"
               "blue diamonds: this work's likelihood on the same stars. Published: 68 % errors except "
               "Smith+07 and Piffl+14 (90 %).\nWithout the radial-velocity quality cuts, spurious "
               "600–800 km/s velocities of faint stars dominate the tail.", y=0.0)
    return ps.save(fig, FIG / "escape_compare")


# --------------------------------------------------------------------------
# Route 4: the local dark-matter density
# --------------------------------------------------------------------------

def fig_local_profiles() -> list:
    z = np.load(DER / "local_profiles_giants.npz")
    res = _json("local_results.json")
    g = res["populations"]["giants"]
    zz = z["z_grid"]
    fig, axes = plt.subplots(1, 3, figsize=(9.2, 3.6), gridspec_kw={"wspace": 0.34})
    cols = {"S": ps.BLUE, "N": ps.ORANGE}
    names = {"S": "south", "N": "north"}
    for hem in ("S", "N"):
        c = cols[hem]
        zm, nu, enu = z[f"{hem}_z_mid"], z[f"{hem}_nu"], z[f"{hem}_nu_err"]
        ok = nu > 0
        axes[0].errorbar(zm[ok], nu[ok] / 1e3, yerr=enu[ok] / 1e3, fmt="o", ms=3.0, color=c, elinewidth=0.8,
                         capsize=0, zorder=3)
        lm = z[f"{hem}_lognu_model"]
        sel = (zz >= 0.1) & (zz <= 1.75)
        axes[0].plot(zz[sel], np.exp(lm[sel]) / 1e3, color=c, lw=1.0, zorder=2)
        s2, es2 = z[f"{hem}_s2z"], z[f"{hem}_s2z_err"]
        ok2 = np.isfinite(s2) & (zm > 0.1)
        axes[1].errorbar(zm[ok2], np.sqrt(np.clip(s2[ok2], 0, None)),
                         yerr=0.5 * es2[ok2] / np.sqrt(np.clip(s2[ok2], 1, None)), fmt="o", ms=3.0, color=c,
                         elinewidth=0.8, capsize=0, zorder=3)
        axes[1].plot(z[f"{hem}_z_fit"], np.sqrt(z[f"{hem}_s2_model"]), color=c, lw=1.2, zorder=2)
        sig = z[f"{hem}_sigma_model"]
        inside = (zz >= 0.2) & (zz <= 1.6)
        axes[2].plot(zz[inside], sig[inside], color=c, lw=1.6, zorder=3)
        axes[2].plot(zz[zz <= 0.2], sig[zz <= 0.2], color=c, lw=1.0, ls=":", zorder=3)
        h = g[hem]
        axes[2].errorbar(1.1 + (0.025 if hem == "N" else -0.025), h["Sigma_1.1"], yerr=h["Sigma_1.1_err"], fmt="o",
                         ms=4.0, color=c, mec=ps.SURFACE, mew=0.6, elinewidth=1.1, capsize=0, zorder=4)
    sb = z["sigma_baryons"]
    axes[2].fill_between(zz, sb - 3.4 * sb / sb[np.argmin(abs(zz - 1.1))], sb + 3.4 * sb / sb[np.argmin(abs(zz - 1.1))],
                         color=ps.WASH, lw=0, zorder=1)
    axes[2].plot(zz, sb, color=ps.INK_SECONDARY, lw=1.2, ls="--", zorder=2)
    axes[2].text(1.62, float(np.interp(1.6, zz, sb)) - 7.5, "stars + gas\n(McKee et al. 2015)", fontsize=7.0,
                 color=ps.INK_SECONDARY, ha="right", va="top")
    s_avg = 0.5 * (g["N"]["Sigma_1.1"] + g["S"]["Sigma_1.1"])
    ps.annotate(axes[2], f"the gap at 1.1 kpc is the dark\nmatter, 2 × 1.1 kpc × ρ$_{{DM}}$:\nρ$_{{DM}}$ = "
                f"{res['rho_dm']:.4f} M$_\\odot$/pc$^3$",
                xy=(1.1, 0.5 * (s_avg + 43.8)), xytext=(0.33, 9), ha="left", va="center")
    axes[2].annotate("", xy=(1.1, s_avg - 2.0), xytext=(1.1, 43.8 + 2.0),
                     arrowprops={"arrowstyle": "<->", "color": ps.INK_SECONDARY, "lw": 0.8})
    axes[0].set_yscale("log")
    axes[0].set_xlabel("height |z| (kpc)")
    axes[0].set_ylabel("tracer density (10$^3$ stars/kpc$^3$)")
    axes[0].set_title("density falls with height", fontsize=9.5)
    axes[1].set_xlabel("height |z| (kpc)")
    axes[1].set_ylabel("vertical velocity dispersion σ$_z$ (km/s)")
    axes[1].set_title("…while the stars move faster", fontsize=9.5)
    axes[2].set_xlabel("height |z| (kpc)")
    axes[2].set_ylabel("mass per area within ±|z| (M$_\\odot$/pc$^2$)")
    axes[2].set_title("Jeans equation → mass", fontsize=9.5)
    axes[2].set_xlim(0, 1.7)
    axes[2].set_ylim(0, 92)
    for a in axes[:2]:
        a.set_xlim(0, 1.75)
    handles = [Line2D([], [], color=ps.BLUE, marker="o", ms=3, lw=1, label="south of the plane"),
               Line2D([], [], color=ps.ORANGE, marker="o", ms=3, lw=1, label="north of the plane")]
    axes[1].legend(handles=handles, loc="lower right", fontsize=7.2)
    fig.suptitle(f"Route 4 · Weighing the disc with {g['n_stars']:,} red giants within 1 kpc of the Sun's vertical axis",
                 x=0.01, ha="left", y=1.03, fontsize=10.5)
    ps.caption(fig, "Lines: smooth fits; Σ(z) from the integrated vertical Jeans equation with a Kuijken–Gilmore force law "
               "(fit range 0.2–1.6 kpc; dotted outside), including the tilt and rotation-curve terms. "
               "Grey band: the baryon census's ±3.4 M$_\\odot$/pc$^2$. The lowest density bin (|z| < 0.05 kpc) sees only "
               "a narrow cone above the |b| > 20° cut and is not used.", y=-0.02)
    return ps.save(fig, FIG / "local_profiles")


def fig_local_density() -> list:
    import literature as L

    res = _json("local_results.json")
    gev = res["gev_per_msun_pc3"]
    f = res["populations"]["fstars"]
    joint = (_joint() or {}).get("all_nfw")
    local = [("this work: red giants (Gaia DR3)", res["rho_dm"], res["rho_dm_stat"], res["rho_dm_err"], "ours"),
             ("this work: F dwarfs (a check, not combined)", f["rho_dm"], f["rho_dm_stat"], None, "ours_alt")]
    glob = []
    if joint:
        d = joint["derived"]["rho_dm_r0"]
        glob.append(("this work: halo fitted to all four routes", d["median"], 0.5 * (d["plus"] + d["minus"]), None,
                     "ours_glob"))
    for lab, v, e, how in L.RHO_DM:
        detail = how.split(" (", 1)[1].rstrip(")") if "(" in how else ""
        (local if how.startswith("local") else glob).append((f"{lab}: {detail}", v, e, None, "lit"))
    allrows = local + glob
    y = -np.arange(len(allrows), dtype=float)
    y[len(local):] -= 1.1
    fig, ax = plt.subplots(figsize=(7.6, 0.27 * len(allrows) + 2.0))
    blocks = ((0, len(local), 0.4, 0.6, "local analyses"), (len(local), len(allrows), 0.3, 0.5, "global analyses"))
    for i0, i1, g0, g1, name in blocks:
        ytop, ybot = y[i0] + 0.5, y[i1 - 1] - 0.5
        ax.fill_betweenx([ybot, ytop], g0 / gev, g1 / gev, color=ps.lighten(ps.MUTED, 0.8), lw=0, zorder=0)
        ax.text(g1 / gev + 0.00015, ybot + 0.05, f"review range,\n{name}: {g0:.1f}–{g1:.1f} GeV/cm³",
                fontsize=6.9, color=ps.INK_SECONDARY, va="bottom")
    for yy, (lab, v, e, etot, kind) in zip(y, allrows):
        if kind == "ours":
            ax.errorbar(v, yy, xerr=etot, fmt="none", ecolor=ps.BLUE, elinewidth=1.0, capsize=0, zorder=3)
            ax.errorbar(v, yy, xerr=e, fmt="o", ms=5.5, color=ps.BLUE, elinewidth=3.0, capsize=0, zorder=4)
        elif kind == "ours_alt":
            ax.errorbar(v, yy, xerr=e, fmt="o", ms=4.2, color=ps.BLUE, mfc=ps.SURFACE, mew=1.1, elinewidth=1.0,
                        capsize=0, zorder=3)
        elif kind == "ours_glob":
            ax.errorbar(v, yy, xerr=e, fmt="D", ms=4.4, color=ps.BLUE, elinewidth=1.0, capsize=0, zorder=3)
        else:
            ax.errorbar(v, yy, xerr=e, fmt="o", ms=3.8, color=ps.MUTED, elinewidth=1.0, capsize=0, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels([r[0] for r in allrows], fontsize=7.3)
    for lab, row in zip(ax.get_yticklabels(), allrows):
        if row[4].startswith("ours"):
            lab.set_color(ps.INK)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="y", visible=False)
    ax.set_xlim(0.0, 0.0215)
    ax.set_ylim(y[-1] - 0.7, y[0] + 1.2)
    ax.text(0.0002, y[0] + 0.75, "local: vertical motions near the Sun", fontsize=7.6, color=ps.INK_SECONDARY,
            fontweight="bold")
    ax.text(0.0002, y[len(local)] + 0.75, "global: rotation curve and mass models", fontsize=7.6,
            color=ps.INK_SECONDARY, fontweight="bold")
    ax.set_xlabel("dark-matter density near the Sun (M$_\\odot$/pc$^3$)")
    top = ax.secondary_xaxis("top", functions=(lambda x: x * gev, lambda x: x / gev))
    top.set_xlabel("GeV/cm$^3$ (a proton's mass is 0.94 GeV)")
    top.tick_params(colors=ps.MUTED, labelcolor=ps.INK_SECONDARY, labelsize=8)
    ax.set_title("Route 4 · The local dark-matter density", pad=8, y=1.12)
    ps.caption(fig, f"This work: thick bar = statistical, thin bar = total ({res['rho_dm']:.4f} ± {res['rho_dm_err']:.4f} "
               f"M$_\\odot$/pc$^3$ = {res['rho_dm'] * gev:.2f} ± {res['rho_dm_err'] * gev:.2f} GeV/cm³). Grey bands: "
               "de Salas & Widmark (2021)'s summary ranges. Published values as quoted (1σ).", y=0.0)
    return ps.save(fig, FIG / "local_density")


# --------------------------------------------------------------------------
# Route 3, joint fits and the light halo
# --------------------------------------------------------------------------

def _joint() -> dict | None:
    p = DER / "joint_results.json"
    return json.loads(p.read_text()) if p.exists() else None


def _models(key: str, n: int = 160, seed: int = 5) -> list:
    import halo_fit as H

    jr = _joint()
    path = DER / f"chain_{key}.npz"
    if jr is None or key not in jr or not path.exists():
        return []
    z = np.load(path)
    names = [str(x) for x in z["names"]]
    ch = z["chain"]
    idx = np.random.default_rng(seed).choice(len(ch), size=min(n, len(ch)), replace=False)
    return [H.build_model(jr[key]["profile"], dict(zip(names, ch[i]))) for i in idx]


def _band(models, fn, x) -> np.ndarray:
    vals = np.array([fn(m, x) for m in models])
    return np.percentile(vals, [16, 50, 84], axis=0)


def _tracer_points():
    import tracers as T

    used = T.default_sample()
    g, s = T.load_gcs(), T.load_satellites()
    out = {"used": used}
    lmc = np.isin(s.name, T.LMC_GROUP) | (s.name == "sagittarius_1") | np.isin(s.name, T.DOUBTFUL)
    sgr_gc = np.isin(g.name, T.SGR_GCS)
    out["left_out"] = T.Tracers.concat(g.subset(sgr_gc & (g.r > 10)), s.subset(lmc & (s.r > 10)))
    return out


def _speed(t):
    sp = np.linalg.norm(t.v, axis=1)
    err = np.sqrt(np.einsum("ni,nij,nj->n", t.v, t.cov, t.v)) / np.maximum(sp, 1e-9)
    return sp, err


def fig_tracers() -> list:
    pts = _tracer_points()
    rr = np.geomspace(10.0, 320.0, 80)
    vesc = lambda m, r: np.sqrt(-2.0 * m.potential_far(r))  # noqa: E731
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    for key, col, lab in (("all_nfw", ps.BLUE, "escape speed, halo fitted to all four routes"),
                          ("ou_einasto_free", ps.VIOLET, "escape speed, light halo fitted to Ou et al.'s curve")):
        ms = _models(key)
        if not ms:
            continue
        lo, mid, hi = _band(ms, vesc, rr)
        ax.fill_between(rr, lo, hi, color=ps.lighten(col, 0.75), lw=0, zorder=1)
        ax.plot(rr, mid, color=col, lw=1.4, zorder=2, label=lab)
    t = pts["used"]
    sp, er = _speed(t)
    gc = t.kind == "gc"
    ax.errorbar(t.r[gc], sp[gc], yerr=er[gc], fmt="o", ms=3.6, color=ps.BLUE, mec=ps.SURFACE, mew=0.5,
                elinewidth=0.7, capsize=0, zorder=4, label=f"globular clusters beyond 15 kpc ({gc.sum()})")
    ax.errorbar(t.r[~gc], sp[~gc], yerr=er[~gc], fmt="D", ms=3.8, color=ps.AQUA, mec=ps.SURFACE, mew=0.5,
                elinewidth=0.7, capsize=0, zorder=4, label=f"satellite galaxies, 30–300 kpc ({(~gc).sum()})")
    lo_t = pts["left_out"]
    sp2, er2 = _speed(lo_t)
    ax.errorbar(lo_t.r, sp2, yerr=er2, fmt="o", ms=3.4, color=ps.lighten(ps.MUTED, 0.2), mfc=ps.SURFACE, mew=0.9,
                elinewidth=0.6, capsize=0, zorder=3,
                label="left out: the LMC group, Sagittarius and its clusters, doubtful dwarfs")
    for nm, txt, dx, dy in (("leo_1", "Leo I", 0.96, -24), ("lmc", "LMC", 1.05, 10), ("crater_2", "Crater II", 0.97, -26),
                            ("NGC_2419", "NGC 2419", 1.04, -18), ("leo_2", "Leo II", 0.95, -26)):
        for tt, s_ in ((t, sp), (lo_t, sp2)):
            m = tt.name == nm
            if m.any():
                ax.text(float(tt.r[m][0]) * dx, float(s_[m][0]) + dy, txt, fontsize=7.0, color=ps.INK_SECONDARY,
                        ha="right" if dx < 1 else "left", path_effects=ps.halo())
    ax.set_xscale("log")
    ax.set_xlim(10, 330)
    ax.set_ylim(0, 620)
    ax.set_xticks([10, 20, 50, 100, 200, 300])
    ax.set_xticklabels(["10", "20", "50", "100", "200", "300"])
    ax.set_xlabel("distance from the Galactic Centre r (kpc)")
    ax.set_ylabel("3D speed in the Galactic rest frame (km/s)")
    ax.legend(loc="upper right", fontsize=7.2)
    ax.set_title("Route 3 · Distant tracers: anything above a curve would be unbound")
    ps.caption(fig, "Clusters: Vasiliev & Baumgardt (2021) proper motions, Baumgardt et al. distances and velocities; "
                    "satellites: Local Volume Database (Pace 2024). Bands: 68 % ranges of the escape speed sqrt(−2Φ). "
                    "A halo that cannot hold Leo I and the other fast satellites is too light.", y=0.0)
    return ps.save(fig, FIG / "tracers")


def _measured() -> dict:
    """The four routes' own numbers, for the scorecards: (value, minus, plus)."""
    lf = _line_fit()
    esc = _json("escape_results.json")["main"]["vesc"]
    loc = _json("local_results.json")
    jr = _joint() or {}
    out = {"vc_r0": (lf["v0"], math.hypot(lf["v0_stat"], lf["v0_sys"]), math.hypot(lf["v0_stat"], lf["v0_sys"])),
           "vesc_2r200": (esc["median"], esc["minus"], esc["plus"]),
           "rho_dm_r0": (loc["rho_dm"], loc["rho_dm_err"], loc["rho_dm_err"])}
    if "tr_reflex" in jr:
        for k in ("m50", "m100"):
            d = jr["tr_reflex"]["derived"][k]
            out[k] = (d["median"], d["minus"], d["plus"])
    return out


SCORE_ROWS = (("vc_r0", "circular speed at the Sun\n(route 1: rotation curve)"),
              ("vesc_2r200", "escape speed at the Sun\n(route 2: fastest stars)"),
              ("m50", "mass inside 50 kpc\n(route 3: clusters + satellites)"),
              ("m100", "mass inside 100 kpc\n(route 3: clusters + satellites)"),
              ("rho_dm_r0", "dark-matter density at the Sun\n(route 4: vertical motions)"))


def fig_light_halo() -> list:
    jr = _joint()
    if jr is None or "ou_einasto_free" not in jr:
        return []
    heavy, light = "all_nfw", "ou_einasto_free"
    m_heavy, m_light, m_tr = _models(heavy), _models(light), _models("tr_reflex")
    z = np.load(DER / "rotation_curve.npz")
    ou = _pub("ou24")
    fig = plt.figure(figsize=(9.6, 8.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 0.9], hspace=0.38, wspace=0.26)
    ax, axm = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    axs = fig.add_subplot(gs[1, :].subgridspec(1, 2, width_ratios=[0.27, 0.73])[0, 1])
    R = np.linspace(4.5, 30.0, 120)
    vcf = lambda m, x: m.vc(x)  # noqa: E731
    for ms, col in ((m_heavy, ps.BLUE), (m_light, ps.VIOLET)):
        lo, mid, hi = _band(ms, vcf, R)
        ax.fill_between(R, lo, hi, color=ps.lighten(col, 0.72), lw=0, zorder=1)
        ax.plot(R, mid, color=col, lw=1.5, zorder=2)
    ax.errorbar(ou[:, 0], ou[:, 1], yerr=ou[:, 2:4].T, fmt="D", ms=3.0, color=ps.VIOLET, elinewidth=0.7, capsize=0,
                zorder=3)
    good = z["n"] >= 20
    ax.errorbar(z["R"][good], z["vc"][good], yerr=np.hypot(0.5 * (z["stat_minus"] + z["stat_plus"]), z["sys"])[good],
                fmt="o", ms=3.4, color=ps.BLUE, mec=ps.SURFACE, mew=0.5, elinewidth=0.7, capsize=0, zorder=4)
    ax.set_xlim(4.5, 30)
    ax.set_ylim(150, 260)
    ax.set_xlabel("R (kpc)")
    ax.set_ylabel("circular speed (km/s)")
    ax.set_title("a · inside 25 kpc both fit…", fontsize=9.5)
    ax.text(29.5, 252, "points: this work (stat. ⊕ sys.)\ndiamonds: Ou et al. 2024", fontsize=7, ha="right", va="top",
            color=ps.INK_SECONDARY)

    r = np.geomspace(5.0, 300.0, 120)
    msf = lambda m, x: m.mass_sphere(x) / 1e12  # noqa: E731
    for ms, col, lab in ((m_tr, ps.AQUA, "clusters + satellites alone"), (m_heavy, ps.BLUE, "all four routes"),
                         (m_light, ps.VIOLET, "light halo (Ou et al.'s curve)")):
        if not ms:
            continue
        lo, mid, hi = _band(ms, msf, r)
        axm.fill_between(r, lo, hi, color=ps.lighten(col, 0.72), lw=0, zorder=1)
        axm.plot(r, mid, color=col, lw=1.5, zorder=2, label=lab)
    import literature as L
    for lab, rr_, v, lo_, hi_ in L.ENCLOSED:
        axm.errorbar(rr_, v, yerr=[[lo_], [hi_]], fmt="o", ms=2.8, color=ps.MUTED, elinewidth=0.7, capsize=0, zorder=3)
    axm.set_xscale("log")
    axm.set_xlim(5, 300)
    axm.set_ylim(0, 1.45)
    axm.set_xticks([5, 10, 20, 50, 100, 200])
    axm.set_xticklabels(["5", "10", "20", "50", "100", "200"])
    axm.set_xlabel("r (kpc)")
    axm.set_ylabel("mass inside r (10$^{12}$ M$_\\odot$)")
    axm.set_title("b · …beyond, they part ways", fontsize=9.5)
    axm.legend(loc="upper left", fontsize=7.0)
    axm.text(290, 0.05, "grey: published enclosed masses", fontsize=6.8, color=ps.INK_SECONDARY, ha="right")

    meas = _measured()
    rows = [(k, lab) for k, lab in SCORE_ROWS if k in meas]
    y = -np.arange(len(rows), dtype=float)
    axs.axvline(1.0, color=ps.INK_SECONDARY, lw=0.8, zorder=1)
    for yy, (k, lab) in zip(y, rows):
        v, lo_, hi_ = meas[k]
        axs.barh(yy, (hi_ + lo_) / v, left=1 - lo_ / v, height=0.42, color=ps.lighten(ps.MUTED, 0.6), lw=0, zorder=0)
        for key, col, off, mk in ((heavy, ps.BLUE, 0.14, "o"), (light, ps.VIOLET, -0.14, "D"),
                                  ("jiao_einasto_free", ps.VIOLET, -0.14, "s")):
            if key not in jr:
                continue
            d = jr[key]["derived"][k]
            x = d["median"] / v
            mfc = ps.SURFACE if key.startswith("jiao") else col
            axs.errorbar(x, yy + off, xerr=[[d["minus"] / v], [d["plus"] / v]], fmt=mk, ms=4.2, color=col, mfc=mfc,
                         mew=1.0, elinewidth=0.9, capsize=0, zorder=3)
        dl = jr[light]["derived"][k]
        err = math.hypot(hi_ if dl["median"] > v else lo_, 0.5 * (dl["plus"] + dl["minus"]))
        pull = (dl["median"] - v) / err
        axs.text(2.12, yy - 0.14, f"{pull:+.0f}σ" if abs(pull) >= 2 else f"{pull:+.1f}σ", fontsize=7.4,
                 color=ps.VIOLET if abs(pull) >= 3 else ps.INK_SECONDARY, va="center", ha="left",
                 fontweight="bold" if abs(pull) >= 3 else "normal", clip_on=False)
    axs.set_xscale("log")
    axs.set_xlim(0.18, 2.0)
    axs.set_xticks([0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0])
    axs.set_xticklabels(["0.2", "0.3", "0.5", "0.7", "1", "1.5", "2"])
    axs.xaxis.set_minor_formatter(NullFormatter())
    axs.set_yticks(y)
    axs.set_yticklabels([lab for _, lab in rows], fontsize=7.2)
    axs.tick_params(axis="y", length=0)
    axs.grid(axis="y", visible=False)
    axs.set_ylim(y[-1] - 0.6, y[0] + 0.6)
    axs.set_xlabel("model ÷ measurement")
    axs.set_title("c · …and the light halo fails the other routes", fontsize=9.5)
    handles = [Line2D([], [], color=ps.BLUE, marker="o", ls="", ms=4.2, label="halo fitted to all four routes"),
               Line2D([], [], color=ps.VIOLET, marker="D", ls="", ms=4.2, label="light halo: Ou et al.'s curve"),
               Line2D([], [], color=ps.VIOLET, marker="s", ls="", ms=4.2, mfc=ps.SURFACE, mew=1.0,
                      label="light halo: Jiao et al.'s curve"),
               Patch(color=ps.lighten(ps.MUTED, 0.6), label="measurement ± 1σ")]
    axs.legend(handles=handles, loc="lower center", fontsize=7.0, bbox_to_anchor=(0.4, -0.33), ncol=4,
               handletextpad=0.4, columnspacing=1.2)
    axs.text(2.12, y[0] + 0.42, "light halo\nvs measured", fontsize=6.8, color=ps.INK_SECONDARY, ha="left",
             va="bottom", clip_on=False)
    lh = jr[light]["derived"]
    fig.suptitle("Can a light halo fit everything?  The 2023 rotation-curve fits, confronted with the other routes",
                 x=0.06, ha="left", y=0.955, fontsize=10.5)
    ps.caption(fig, f"Light halo: an Einasto halo with a free shape (plus this project's baryons) fitted to Ou et al.'s "
               f"curve with their statistical errors, as in the 2023 fits: M200 = {lh['m200_tot']['median'] / 1e12:.2f} "
               f"× 10¹² M$_\\odot$ (Ou et al.: 0.18 for the halo alone). Bands: 68 %. The escape speed is measured to "
               "2 R200, as Deason et al. (2019) calibrated; σ combines the measurement's and the model's spread. "
               "In (a) the all-routes fit runs below the points within their correlated systematics, which can move "
               "the whole curve together.", y=-0.005)
    return ps.save(fig, FIG / "light_halo")


M200_ROUTE_ORDER = ("escape speed", "distant tracers", "rotation curve", "halo stars", "all four routes")


def _lit_route(route: str) -> str:
    if route.startswith("escape"):
        return "escape speed"
    if "rotation" in route:
        return "rotation curve"
    if route.startswith("halo stars"):
        return "halo stars"
    return "distant tracers"


def fig_m200() -> list:
    import literature as L

    jr = _joint()
    if jr is None:
        return []
    esc = _json("escape_results.json")["mass_d19"]
    ours = {
        "escape speed": [("vesc", "this work: NFW + baryons, with v$_c$(R$_0$)", "ours")],
        "distant tracers": [("gc", "this work: clusters beyond 15 kpc", "ours"),
                            ("sat", "this work: satellites", "ours"),
                            ("tr_reflex", "this work: both, LMC reflex fitted", "ours")],
        "rotation curve": [("rc_nfw", "this work: our curve, NFW", "ours"),
                           ("rc_einasto_free", "this work: our curve, Einasto free shape", "ours"),
                           ("eilers_einasto_free", "Eilers et al.'s curve + systematics, Einasto free", "ours"),
                           ("ou_einasto_free", "Ou et al.'s curve, their errors, Einasto free", "light"),
                           ("jiao_einasto_free", "Jiao et al.'s curve, their errors, Einasto free", "light")],
        "halo stars": [],
        "all four routes": [("all_nfw", "this work: NFW", "joint"), ("all_einasto", "this work: Einasto", "joint"),
                            ("all_burkert", "this work: Burkert (cored)", "joint"),
                            ("all_gnfw", "this work: generalised NFW", "joint"),
                            ("all_einasto_free", "this work: Einasto, free shape", "joint"),
                            ("all_nfw_widek", "this work: NFW, escape-tail power k free", "joint_alt")],
    }
    rows = []
    for route in M200_ROUTE_ORDER:
        block = []
        for key, lab, kind in ours[route]:
            if key in jr:
                d = jr[key]["derived"]["m200_tot"]
                block.append((lab, d["median"] / 1e12, d["minus"] / 1e12, d["plus"] / 1e12, kind))
        if route == "escape speed":
            for k, lab in (("m200_tot_vc230", "this work's v$_{esc}$ in Deason et al.'s model (v$_c$ = 230)"),
                           ("m200_tot_dm14", "this work's v$_{esc}$ in Deason et al.'s model (D&M14 c)")):
                m, lo, hi = esc["median"][k] / 1e12, esc["lo"][k] / 1e12, esc["hi"][k] / 1e12
                block.append((lab, m, m - lo, hi - m, "ours_alt"))
        for lab, v, lo, hi, rt, defn in L.M200:
            if _lit_route(rt) == route:
                extra = "" if defn == "total" else f" [{defn}]"
                block.append((f"{lab}{extra}", v, lo, hi, "lit"))
        if block:
            rows.append((route, block))
    labels, vals, y, kinds = [], [], [], []
    yy = 0.0
    heads = []
    for route, block in rows:
        heads.append((yy + 0.2, route))
        yy -= 0.9
        for lab, v, lo, hi, kind in block:
            labels.append(lab); vals.append((v, lo, hi)); y.append(yy); kinds.append(kind)
            yy -= 1.0
        yy -= 0.35
    y = np.array(y)
    fig, ax = plt.subplots(figsize=(7.8, 0.235 * len(y) + 2.2))
    jn = jr["all_nfw"]["derived"]["m200_tot"]
    ax.axvspan((jn["median"] - jn["minus"]) / 1e12, (jn["median"] + jn["plus"]) / 1e12,
               color=ps.lighten(ps.BLUE, 0.82), lw=0, zorder=0)
    for yi, (v, lo, hi), kind in zip(y, vals, kinds):
        col = {"ours": ps.BLUE, "ours_alt": ps.BLUE, "joint": ps.BLUE, "joint_alt": ps.BLUE, "light": ps.VIOLET,
               "lit": ps.MUTED}[kind]
        mk = "D" if kind in ("joint", "joint_alt") else "o"
        mfc = ps.SURFACE if kind in ("ours_alt", "joint_alt") else col
        ax.errorbar(v, yi, xerr=[[lo], [hi]], fmt=mk, ms=4.6 if kind in ("joint", "joint_alt", "light") else 3.8,
                    color=col, mfc=mfc,
                    mew=1.0, elinewidth=1.0, capsize=0, zorder=3)
    for yh, route in heads:
        ax.text(0.105, yh - 0.45, route, fontsize=7.8, fontweight="bold", color=ps.INK_SECONDARY, va="center")
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.0)
    for lab, kind in zip(ax.get_yticklabels(), kinds):
        lab.set_color(ps.INK if kind != "lit" else ps.INK_SECONDARY)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="y", visible=False)
    ax.set_xscale("log")
    ax.set_xlim(0.1, 3.0)
    ax.set_xticks([0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 3.0])
    ax.set_xticklabels(["0.1", "0.2", "0.3", "0.5", "1", "2", "3"])
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("M200: mass inside the radius where the mean density is 200× critical (10$^{12}$ M$_\\odot$)")
    ax.set_ylim(y[-1] - 0.8, heads[0][0] + 0.4)
    ax.set_title("What does the Milky Way weigh?")
    ps.caption(fig, "Blue: this work (total mass, dark matter + baryons; diamonds: all four routes together, band = "
               "NFW case; open symbols: one choice changed). Violet: the 'light halo' fits. Grey: published, with their definition in brackets where it "
               "is not total M200 (M_vir is typically 15–25 % above M200).", y=0.0)
    return ps.save(fig, FIG / "m200_compilation")


# --------------------------------------------------------------------------

FIGURES = {
    "rotation_curve": fig_rotation_curve,
    "eilers_check": fig_eilers_check,
    "rc_error_budget": fig_rc_budget,
    "escape_tail": fig_escape_tail,
    "escape_compare": fig_escape_compare,
    "local_profiles": fig_local_profiles,
    "local_density": fig_local_density,
    "tracers": fig_tracers,
    "light_halo": fig_light_halo,
    "m200": fig_m200,
}


def main(argv=None) -> list:
    argv = sys.argv[1:] if argv is None else argv
    ps.use_style()
    written = []
    for name, fn in FIGURES.items():
        if argv and not any(a in name for a in argv):
            continue
        written += fn()
    return written


if __name__ == "__main__":
    for w in main():
        print(w)
