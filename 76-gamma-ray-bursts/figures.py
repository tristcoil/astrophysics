"""All figures, drawn from data/results.json and data/derived/ (PNG + SVG)."""

from __future__ import annotations

import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.patches import Ellipse  # noqa: E402

import catalogs  # noqa: E402
import isotropy  # noqa: E402
from config import CUTOFF_LABEL, DERIVED_DIR, FIGURE_DIR, LITERATURE, NAMED_BURSTS, RESULTS_PATH  # noqa: E402
from plotstyle import (  # noqa: E402
    AXIS,
    C_BATSE,
    C_LONG,
    C_SHORT,
    INK,
    INK_SECONDARY,
    MUTED,
    SURFACE,
    WASH,
    annotate,
    caption,
    halo,
    lighten,
    save,
    use_style,
)

use_style()
LOG2 = np.log10(2.0)


def _save(fig, name):
    return save(fig, str(FIGURE_DIR / name))


def _seconds_axis(ax, lo=-2, hi=3, axis="x"):
    ticks = np.arange(lo, hi + 1)
    labels = [f"{10.0 ** t:g}" for t in ticks]
    if axis == "x":
        ax.set_xticks(ticks, labels)
    else:
        ax.set_yticks(ticks, labels)


def _fmt_s(t):
    return f"{t:.1f} s" if t < 10 else f"{t:.0f} s"


def _signed(v, fmt="+.0f"):
    """Signed number with a true minus sign."""
    return format(v, fmt).replace("-", "\u2212")


_YEAR, _MONTH, _DAY = CUTOFF_LABEL.split()
CUTOFF_MONTH = f"{_MONTH} {_YEAR}"          # 'November 2026'
CUTOFF_DATE = f"{int(_DAY)} {_MONTH} {_YEAR}"  # '30 November 2026'


def _sci(x, d=1):
    e = int(np.floor(np.log10(abs(x))))
    m = x / 10 ** e
    sup = str(e).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return f"{m:.{d}f}×10{sup}"


# ---------------------------------------------------------------------------
# 1. Durations
# ---------------------------------------------------------------------------


def fig_durations(R):
    cur = np.load(DERIVED_DIR / "duration_curves.npz")
    grid = cur["grid_log10_t90"]
    g = catalogs.load_gbm()
    b = catalogs.load_batse()
    sw = catalogs.load_swift()
    D = R["durations"]
    panels = [
        ("gbm_4th_catalog", "Fermi GBM, first ten years", g.loc[g["in_4th_catalog"], "log_t90"]),
        ("gbm_all", f"Fermi GBM, July 2008 to {CUTOFF_MONTH}", g["log_t90"]),
        ("batse", "BATSE (CGRO), 1991–2000", b["log_t90"]),
        ("swift_bat", "Swift BAT, 2004 onward", np.log10(sw["bat_t90"].where(sw["bat_t90"] > 0))),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.8), sharex=True)
    bins = np.arange(-2.5, 3.61, 0.1)
    for ax, (key, title, x) in zip(axes.flat, panels):
        x = np.asarray(x, float)
        x = x[np.isfinite(x)]
        h, e = np.histogram(x, bins)
        ax.bar(0.5 * (e[1:] + e[:-1]), h / (len(x) * 0.1), width=0.1, color=WASH, edgecolor=SURFACE,
               linewidth=0.4)
        ax.plot(grid, cur[f"{key}__short"], color=C_SHORT, lw=1.6, label="short component")
        ax.plot(grid, cur[f"{key}__long"], color=C_LONG, lw=1.6, label="long component")
        ax.plot(grid, cur[f"{key}__total"], color=INK, lw=1.0, label="two-component fit")
        d = D[key]["plain"]
        xc, xd = np.log10(d["crossover_s"]), d.get("dip_s")
        top = 1.2 * max(np.max(h) / (len(x) * 0.1), np.max(cur[f"{key}__total"]))
        ax.set_ylim(0, top)
        ax.axvline(xc, color=INK, lw=0.8)
        ax.text(xc + 0.05, top * 0.97, f"equal odds\n{_fmt_s(d['crossover_s'])}", fontsize=7.5,
                color=INK, va="top")
        if xd:
            ax.axvline(np.log10(xd), color=INK, lw=0.8, ls=":")
            ax.text(np.log10(xd) - 0.05, top * 0.97, f"dip\n{_fmt_s(xd)}", fontsize=7.5, color=INK,
                    va="top", ha="right")
        n = D[key]["n"]
        k2 = d["k2"]
        txt = (f"{n:,} bursts\nshort: {k2['weights'][0]:.0%}, median {k2['medians_s'][0]:.2g} s\n"
               f"long: {k2['weights'][1]:.0%}, median {k2['medians_s'][1]:.2g} s\n"
               f"3rd hump: ΔBIC {_signed(d['delta_bic_3_minus_2'])}")
        if not xd:
            txt += "\nthe fitted curve has no dip"
        ax.text(0.015, 0.97, txt, transform=ax.transAxes, fontsize=7.2, va="top", color=INK_SECONDARY)
        if key == "gbm_4th_catalog":
            pub = R["durations"]["published_gbm_check"]
            ax.text(0.015, 0.50, f"published fit (von Kienlin+2020):\nequal odds "
                    f"{pub['crossover_s_reading_sigma_column_as_variance']:.1f} s",
                    transform=ax.transAxes, fontsize=7.2, va="top", color=INK_SECONDARY)
        ax.set_title(title)
        ax.set_xlim(-2.5, 3.5)
        ax.set_ylabel("bursts per decade (fraction)")
        _seconds_axis(ax, -2, 3)
    for ax in axes[1]:
        ax.set_xlabel("T90: time to collect 90% of the counts (s)")
    fig.suptitle("Gamma-ray burst durations: two humps in every instrument", x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0.035, 1, 1))
    hs, ls = axes[0, 0].get_legend_handles_labels()
    fig.legend(hs, ls, loc="lower center", bbox_to_anchor=(0.5, -0.005), ncol=3, frameon=False)
    caption(fig, "Grey: histograms of T90 (log scale). Lines: two log-normal components fitted by maximum "
                 "likelihood. 'Equal odds': a burst this long is equally likely to belong to either "
                 "component; 'dip': the minimum of the fitted curve. ΔBIC > 0 means a third component is "
                 "not supported; ΔBIC < 0 (Swift) means it is. T90 depends on each instrument's band and sensitivity (BAT: 15–150 keV; "
                 "BATSE: all four channels, above ~20–25 keV; GBM: 50–300 keV).")
    return _save(fig, "fig1_durations")


# ---------------------------------------------------------------------------
# 2. Hardness
# ---------------------------------------------------------------------------


def _ellipse(ax, mean, cov, n_sig, color, **kw):
    vals, vecs = np.linalg.eigh(np.asarray(cov))
    ang = np.degrees(np.arctan2(vecs[1, 1], vecs[0, 1]))
    w, h = 2 * n_sig * np.sqrt(vals[1]), 2 * n_sig * np.sqrt(vals[0])
    ax.add_patch(Ellipse(mean, w, h, angle=ang, fill=False, color=color, **kw))


def fig_hardness(R):
    gh = pd.read_csv(DERIVED_DIR / "gbm_hardness.csv")
    b = catalogs.load_batse()
    bok = ((b["fluence_2"] > 2 * b["fluence_2_err"]) & (b["fluence_3"] > 2 * b["fluence_3_err"])
           & np.isfinite(b["log_t90"]))
    H = R["hardness"]
    sets = [("gbm", "Fermi GBM: hardness from each burst's fitted spectrum", gh["log_t90"],
             np.log10(gh["hr32"])),
            ("batse", "BATSE: hardness from the catalogue's channel fluences", b.loc[bok, "log_t90"],
             np.log10(b.loc[bok, "hr32"]))]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.4), sharey=True)
    for ax, (key, title, lt, lh) in zip(axes, sets):
        lt, lh = np.asarray(lt, float), np.asarray(lh, float)
        ok = np.isfinite(lt) & np.isfinite(lh)
        lt, lh = lt[ok], lh[ok]
        s = lt <= LOG2
        ax.scatter(lt[~s], lh[~s], s=3, color=lighten(C_LONG, 0.45), lw=0, rasterized=True)
        ax.scatter(lt[s], lh[s], s=3, color=lighten(C_SHORT, 0.3), lw=0, rasterized=True)
        k2 = H[key]["k2"]
        for j, col in enumerate((C_SHORT, C_LONG)):
            mean = (np.log10(k2["median_t90_s"][j]), np.log10(k2["median_hr"][j]))
            for ns, ls in ((1, "-"), (2, "--")):
                _ellipse(ax, mean, k2["covariances"][j], ns, col, lw=1.3, ls=ls)
            ax.plot(*mean, "o", color=col, ms=5, mec=SURFACE, mew=1.0)
        hs, hl = H[key]["median_hr_short"], H[key]["median_hr_long"]
        ax.text(0.02, 0.97, f"{H[key]['n']:,} bursts\nmedian HR32: short {hs:.2f}, long {hl:.2f}\n"
                f"3 groups vs 2 (2 drawn): ΔBIC {_signed(H[key]['bic']['3'] - H[key]['bic']['2'])}",
                transform=ax.transAxes, fontsize=7.4, va="top", color=INK_SECONDARY)
        ax.axvline(LOG2, color=MUTED, lw=0.7, ls="--")
        ax.set_title(title, fontsize=9.5)
        ax.set_xlim(-2.2, 3.2)
        _seconds_axis(ax, -2, 3)
        ax.set_xlabel("T90 (s)")
    yt = np.log10([0.3, 1, 3, 10, 30])
    axes[0].set_yticks(yt, ["0.3", "1", "3", "10", "30"])
    axes[0].set_ylim(np.log10(0.15), np.log10(70))
    axes[0].set_ylabel("hardness ratio HR32\n(energy 100–300 keV ÷ 50–100 keV)")
    axes[0].plot([], [], "o", color=C_SHORT, label="short group (fit)")
    axes[0].plot([], [], "o", color=C_LONG, label="long group (fit)")
    axes[0].legend(loc="lower left")
    fig.suptitle("Short bursts are harder: more of their energy comes out at high photon energies",
                 x=0.01, ha="left")
    fig.tight_layout()
    caption(fig, "Points: bursts, shaded by the classic 2-s cut (dashed). Ellipses: 1σ (solid) and 2σ (dashed) "
                 "contours of a two-component Gaussian mixture in log T90 and log HR32. GBM's HR32 integrates "
                 "the catalogue's best-fitting spectral model over the two bands; BATSE's uses its "
                 "deconvolved fluences in channels 3 and 2 (bursts with both above 2σ). A third group (T90 ≈ 12–13 s, a little softer "
                 "than the long bursts) lowers BIC (ΔBIC < 0) a lot for GBM and barely for BATSE; whether it "
                 "is a real class is still argued.")
    return _save(fig, "fig2_hardness")


# ---------------------------------------------------------------------------
# 3. Sky maps
# ---------------------------------------------------------------------------


def _galactic_exposure_grid(decs, eps):
    lon = np.linspace(-180, 180, 361)
    lat = np.linspace(-90, 90, 181)
    L, B = np.meshgrid(lon, lat)
    v_gal = isotropy.unit_vectors(L, B)
    v_icrs = v_gal @ isotropy.rotation_matrix("galactic")
    dec = np.degrees(np.arcsin(np.clip(v_icrs[..., 2], -1, 1)))
    return L, B, np.interp(dec, decs, eps), dec


def _mollweide_axis(ax):
    ticks = np.arange(-150, 151, 30)
    # Longitude labels drawn by hand on top of the data (the axis' own sit under it).
    ax.set_xticks(np.radians(ticks), [""] * len(ticks))
    for t in (-120, -60, 60, 120):
        ax.text(np.radians(t), np.radians(-1.5), f"{(-t) % 360:.0f}°", fontsize=6.5, color=INK_SECONDARY,
                ha="center", va="top", zorder=6, path_effects=halo())
    ax.set_yticks(np.radians([-60, -30, 0, 30, 60]), ["−60°", "−30°", "0°", "30°", "60°"],
                  fontsize=7, color=MUTED)
    ax.grid(True, color=GRID_SKY, lw=0.5)


GRID_SKY = "#d6d5ce"


def _sky_panel(ax, l, b, short, decs, eps, title, vmin, vmax):
    L, B, E, dec = _galactic_exposure_grid(decs, eps)
    cmap = LinearSegmentedColormap.from_list("expo", [SURFACE, "#c9c8c2"])
    ax.pcolormesh(-np.radians(L), np.radians(B), E, cmap=cmap, vmin=vmin, vmax=vmax, shading="auto",
                  rasterized=True, zorder=0)
    ax.contour(-np.radians(L), np.radians(B), dec, levels=[0], colors=[MUTED], linewidths=0.6,
               linestyles="--")
    lw = (np.asarray(l) + 180) % 360 - 180
    x, y = -np.radians(lw), np.radians(np.asarray(b))
    ax.scatter(x[~short], y[~short], s=2.2, color=C_LONG, lw=0, alpha=0.75, rasterized=True)
    ax.scatter(x[short], y[short], s=3.0, color=C_SHORT, lw=0, alpha=0.9, rasterized=True)
    ax.plot(0, 0, "+", color=INK, ms=7, mew=1.2)
    ax.set_title(title, fontsize=9.5, pad=12)
    _mollweide_axis(ax)


def fig_sky(R):
    g = catalogs.load_gbm()
    b = catalogs.load_batse()
    ex = json.loads((DERIVED_DIR / "gbm_exposure.json").read_text())
    bx = json.loads((DERIVED_DIR / "batse_exposure.json").read_text())
    fig = plt.figure(figsize=(9.6, 9.2))
    ax1 = fig.add_subplot(211, projection="mollweide")
    ax2 = fig.add_subplot(212, projection="mollweide")
    fig.subplots_adjust(left=0.03, right=0.97, top=0.92, bottom=0.13, hspace=0.24)
    gl, gb = isotropy.galactic_lb(g["ra"], g["dec"])
    I = R["isotropy"]
    _sky_panel(ax1, gl, gb, g["short_2s"].to_numpy(bool), np.array(ex["dec_deg"]), np.array(ex["exposure"]),
               f"Fermi GBM: {len(g):,} bursts, July 2008 – {CUTOFF_DATE}", 0.4, 0.8)
    bl, bb = isotropy.galactic_lb(b["ra"], b["dec"])
    _sky_panel(ax2, bl, bb, b["short_2s"].to_numpy(bool), np.array(bx["dec_deg"]), np.array(bx["4B"]),
               f"BATSE: {len(b):,} bursts, 1991–2000", 0.3, 0.7)
    for nb in NAMED_BURSTS:
        if nb.gbm and nb.gbm in set(g["name"]) and nb.name in ("GRB 221009A", "GRB 170817A", "GRB 090423"):
            r = g[g["name"] == nb.gbm].iloc[0]
            ll, bbb = isotropy.galactic_lb(r["ra"], r["dec"])
            xx, yy = -np.radians((ll + 180) % 360 - 180), np.radians(bbb)
            ax1.plot(xx, yy, "o", ms=6, mfc="none", mec=INK, mew=1.0)
            t = annotate(ax1, nb.name.replace("GRB ", ""), (xx, yy), (xx + 0.25, yy + 0.22), color=INK)
            t.set_path_effects(halo())
            t.set_zorder(6)
    for ax in (ax1, ax2):
        ax.text(0.0, -0.1, "Galactic centre", fontsize=7, color=INK_SECONDARY, ha="center", va="top",
                transform=ax.transData, zorder=6, path_effects=halo())
    for ax, key, null, note in ((ax1, "gbm_all", "vs_weighted", "GBM's effective exposure"),
                                (ax2, "batse_4b", "vs_exposure", "the 4B catalogue's exposure")):
        v = I[key][null]
        c, s2 = v["cos_theta"], v["sin2b"]
        ax.text(1.0, -0.06, f"⟨cos θ⟩ = {_signed(c['observed'], '+.3f')} (expected {_signed(c['expected'], '+.3f')} "
                f"± {c['sigma']:.3f});  ⟨sin² b⟩ − ⅓ = {_signed(s2['observed'], '+.4f')} "
                f"(expected {_signed(s2['expected'], '+.4f')} ± {s2['sigma']:.4f}), for {note}",
                transform=ax.transAxes, ha="right", fontsize=7.2, color=INK_SECONDARY)
    ax1.scatter([], [], s=12, color=C_LONG, label="long (T90 > 2 s)")
    ax1.scatter([], [], s=12, color=C_SHORT, label="short (T90 ≤ 2 s)")
    ax1.legend(loc="lower right", bbox_to_anchor=(1.02, -0.02), fontsize=7.5)
    fig.suptitle("Where gamma-ray bursts come from on the sky (Galactic coordinates)", x=0.01, ha="left")
    caption(fig, "Mollweide projection centred on the Galactic centre (+), Galactic longitude increasing to the "
                 "left. Grey shading: each instrument's exposure, the fraction of time a direction was in view "
                 "(darker = more); dashed line: the celestial equator. A Galactic population would crowd "
                 "toward the centre and the plane. GBM's own positions are uncertain by ~5° (median, "
                 "statistical) plus ~3.7° systematic; a fifth of the GBM positions shown come from Swift, the "
                 "LAT and other instruments. The BATSE statistics use the 1,637 bursts of the 4B catalogue.",
            y=0.075)
    return _save(fig, "fig3_sky")


# ---------------------------------------------------------------------------
# 4. Exposure
# ---------------------------------------------------------------------------


def fig_exposure(R):
    ex = json.loads((DERIVED_DIR / "gbm_exposure.json").read_text())
    bx = json.loads((DERIVED_DIR / "batse_exposure.json").read_text())
    decs = np.array(ex["dec_deg"])
    E = R["exposure"]
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.0), gridspec_kw={"width_ratios": [1.15, 0.9, 1.0]})
    ax = axes[0]
    ax.fill_between(decs, ex["per_day_min"], ex["per_day_max"], color=WASH, lw=0,
                    label="GBM, single days (range)")
    for h in ("0", "140"):
        ax.plot(decs, ex[f"exposure_h{h}"], color=MUTED, lw=0.8, ls=":")
    ax.plot(decs, ex["exposure"], color=INK, lw=1.8, label="GBM geometric: Earth + SAA")
    ax.plot(decs, ex["orbit_model"], color=INK_SECONDARY, lw=1.0, ls="--", label="same, circular-orbit model")
    ax.plot(decs, ex["weighted_all"], color=INK, lw=1.2, ls="-.", label="GBM effective (all bursts)")
    ax.plot(np.array(bx["dec_deg"]), bx["4B"], color=C_BATSE, lw=1.6, label="BATSE 4B (published)")
    i60 = int(np.argmin(abs(decs - 60)))
    annotate(ax, "limb 0 / 140 km up", (60, ex["exposure_h0"][i60]), (8, 0.84), color=MUTED)
    ax.text(-87, 0.86, f"GBM geometric sky average {E['sky_mean']:.2f}\n(SAA: {E['saa_fraction']:.0%} of the time)",
            fontsize=7.2, color=INK_SECONDARY, va="top")
    ax.set_xlim(-90, 90)
    ax.set_ylim(0.25, 0.9)
    ax.set_xticks([-90, -60, -30, 0, 30, 60, 90])
    ax.set_xlabel("declination (°)")
    ax.set_ylabel("fraction of time in view (× efficiency)")
    ax.set_title("Exposure vs declination", fontsize=9.5)
    ax.legend(loc="lower left", fontsize=6.8)

    ax = axes[1]
    Z = E["zenith_efficiency"]
    edges = np.array(Z["edges_deg"])
    mid = 0.5 * (edges[1:] + edges[:-1])
    for key, col, mk, lab, off in (("bright", INK, "o", "bright (P ≥ 5)", -1.2), ("faint", INK_SECONDARY, "s",
                                                                                     "faint (P < 1.5)", 1.2)):
        d = Z["samples"][key]
        ax.errorbar(mid + off, d["efficiency"], yerr=d["error"], fmt=mk, color=col, ms=4.5,
                    mfc=col if key == "bright" else SURFACE, lw=0.9, capsize=0, label=f"{lab}: {d['n']:,}")
    # The other end of the bracket: position errors push bursts past the limb,
    # so the last bins look emptier than they are (upper bound, see README).
    # Drawn from 70 deg on; nearer the zenith the correction is 1 within its noise.
    k70 = int(np.searchsorted(edges, 70.0))
    ax.stairs(np.asarray(Z["samples"]["faint"]["blur_corrected"])[k70:], edges[k70:], color=INK_SECONDARY,
              lw=1.0, ls="--", baseline=None, label="faint, corrected for position errors")
    ax.axhline(1, color=AXIS, lw=0.8)
    ax.axvline(Z["limb_deg"], color=MUTED, lw=0.8, ls="--")
    ax.text(108, 0.15, "Earth's\nlimb", fontsize=7, color=MUTED, ha="right")
    ax.set_xlim(0, 115)
    top = max(max(np.max(np.add(Z["samples"][k]["efficiency"], Z["samples"][k]["error"])) for k in ("bright", "faint")),
              np.max(Z["samples"]["faint"]["blur_corrected"]))
    ax.set_ylim(0, max(1.6, 1.25 * top))
    ax.set_xlabel("angle from Fermi's zenith (°)")
    ax.set_ylabel("relative detection efficiency")
    ax.set_title("Faint bursts are missed near the limb", fontsize=9.5)
    ax.legend(loc="upper left", fontsize=7)

    ax = axes[2]
    t = R["isotropy"]["gbm_all"]["dec_histogram_test"]
    tw = R["isotropy"]["gbm_all"]["dec_histogram_test_weighted"]
    nb = t["n_bins"]
    e2 = np.linspace(-1, 1, nb + 1)
    m2 = 0.5 * (e2[1:] + e2[:-1])
    obs = np.array(t["observed"])
    flat = np.full(nb, obs.sum() / nb)
    ax.stairs(t["expected"], e2, color=INK_SECONDARY, lw=1.2, baseline=None, label="× geometric exposure")
    ax.stairs(tw["expected"], e2, color=INK, lw=1.2, ls="-.", baseline=None, label="× effective exposure")
    ax.stairs(flat, e2, color=MUTED, lw=1.0, ls=":", baseline=None, label="uniform exposure")
    ax.errorbar(m2, obs, yerr=np.sqrt(obs), fmt="o", color=INK, ms=3.5, lw=1, capsize=0,
                label=f"GBM bursts ({obs.sum():,})")
    ax.set_xlabel("sin(declination): equal-area bins")
    ax.set_ylabel("bursts per bin")
    ax.set_title("GBM bursts vs an isotropic sky", fontsize=9.5)
    ax.text(0.02, 0.03, f"χ²/19: geometric {t['chi2']:.1f} (p {t['p_value']:.2f}),\neffective {tw['chi2']:.1f} "
            f"(p {tw['p_value']:.2f}), uniform {t['chi2_uniform_exposure']:.1f} "
            f"(p {t['p_value_uniform_exposure']:.2f})", transform=ax.transAxes, fontsize=7, color=INK_SECONDARY)
    ax.legend(loc="upper center", fontsize=6.8, ncol=2)
    ax.set_ylim(100, obs.max() * 1.3)
    ax.set_xlim(-1.05, 1.05)
    fig.suptitle("Where GBM can see: Earth, the South Atlantic Anomaly, and sensitivity", x=0.01, ha="left",
                 y=1.03)
    fig.tight_layout()
    caption(fig, "Left: GBM's exposure from 90 sampled days of Fermi's recorded positions and SAA flags (limb 70 km "
                 "up; dotted: 0 and 140 km), from an idealized circular orbit, and including the measured "
                 "efficiency (middle) for all bursts; BATSE's published 4B exposure. Middle: bursts per unit solid "
                 "angle vs zenith angle, relative to below 60°, for all bursts with a position and Fermi's location "
                 "(peak flux P in photons cm⁻² s⁻¹). Dashed: the faint bursts' efficiency corrected for position "
                 "errors, which push bursts past the limb; with GBM's quoted errors this is an upper bound. "
                 "Right: the declinations of all GBM bursts against the predictions (y axis starts at 100).")
    return _save(fig, "fig4_exposure")


# ---------------------------------------------------------------------------
# 5. Isotropy
# ---------------------------------------------------------------------------

STAT_ORDER = ["cos_theta", "sin2b", "watson", "bingham", "sin_dec", "sin2dec", "cos_sun", "sin2beta"]
STAT_SHORT = {
    "cos_theta": "⟨cos θ⟩  Galactic-centre dipole",
    "sin2b": "⟨sin² b⟩ − ⅓  Galactic-plane quadrupole",
    "watson": "Watson W  dipole, any direction",
    "bingham": "Bingham B  quadrupole, any axis",
    "sin_dec": "⟨sin δ⟩  equatorial dipole",
    "sin2dec": "⟨sin² δ⟩ − ⅓  equatorial quadrupole",
    "cos_sun": "⟨cos φ⟩  dipole toward the Sun",
    "sin2beta": "⟨sin² β⟩ − ⅓  ecliptic quadrupole",
}


def fig_isotropy(R):
    I = R["isotropy"]
    nulls = np.load(DERIVED_DIR / "isotropy_nulls.npz")
    fig = plt.figure(figsize=(10.4, 5.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.45, 1], hspace=0.55, wspace=0.10,
                          left=0.255, right=0.985, top=0.86, bottom=0.12)
    ax = fig.add_subplot(gs[:, 0])
    y = np.arange(len(STAT_ORDER))[::-1]
    for k, c in ((3, "#f1f0eb"), (2, "#e9e8e3"), (1, "#dfded8")):
        ax.axvspan(-k, k, color=c, lw=0)
    for off, key, null, col, mfc, lab in (
            (0.2, "gbm_all", "vs_exposure", INK, SURFACE, "GBM, geometric exposure"),
            (0.0, "gbm_all", "vs_weighted", INK, INK, "GBM, effective exposure"),
            (-0.2, "batse_4b", "vs_exposure", C_BATSE, C_BATSE, "BATSE 4B")):
        z = [I[key][null][s]["deviation_sigma"] for s in STAT_ORDER]
        ax.plot(z, y + off, "o", color=col, mfc=mfc, ms=6, mew=1.1, label=lab)
    ax.axvline(0, color=AXIS, lw=0.8)
    ax.set_yticks(y, [STAT_SHORT[s] for s in STAT_ORDER], fontsize=7.8)
    ax.set_xlim(-4, 4)
    ax.set_ylim(y.min() - 0.6, y.max() + 0.9)
    ax.set_xlabel("observed − expected, in standard deviations of an isotropic sky")
    ax.set_title("Eight statistics against an isotropic sky", fontsize=9.5, loc="left")
    ax.legend(loc="upper left", fontsize=7, borderaxespad=0.3)
    ax.grid(axis="y", visible=False)
    for k in (1, 2, 3):
        ax.text(k - 0.05, y.max() + 0.55, f"{k}σ", fontsize=6.8, color=MUTED, ha="right")

    for row, (stat, label) in enumerate((("sin2dec", "⟨sin² δ⟩ − ⅓: the exposure shows"),
                                         ("cos_theta", "⟨cos θ⟩: no Galactic-centre excess"))):
        a = fig.add_subplot(gs[row, 1])
        s = nulls[f"gbm_all__weighted__{stat}"]
        sg = nulls[f"gbm_all__exposure__{stat}"]
        obs = I["gbm_all"]["observed"][stat]
        lo = min(0.0, obs, np.percentile(s, 0.1), np.percentile(sg, 0.1))
        hi = max(0.0, obs, np.percentile(s, 99.9), np.percentile(sg, 99.9))
        pad = 0.06 * (hi - lo)
        bins = np.linspace(lo - pad, hi + pad, 61)
        hs_, _, _ = a.hist(s, bins=bins, color=WASH, edgecolor=SURFACE, lw=0.3,
                           label="skies through the effective exposure")
        hh, ee = np.histogram(sg, bins=bins)
        a.stairs(hh * (len(s) / len(sg)), ee, color=MUTED, lw=0.8, baseline=None,
                 label="skies through the geometric exposure")
        a.axvline(obs, ymax=0.64, color=INK, lw=1.6, label="GBM bursts")
        a.axvline(0, ymax=0.64, color=MUTED, lw=1.0, ls="--", label="expected with uniform exposure")
        a.set_xlim(bins[0], bins[-1])
        a.set_ylim(0, 1.75 * max(hs_.max(), (hh * (len(s) / len(sg))).max()))
        a.set_title(label, fontsize=8.6, loc="left")
        a.set_yticks([])
        a.grid(False)
        a.spines["left"].set_visible(False)
        a.tick_params(axis="x", labelsize=7)
        if row == 0:
            a.legend(loc="upper left", fontsize=6.4, ncol=1, borderaxespad=0.2, handlelength=1.6,
                     frameon=True, facecolor=SURFACE, edgecolor="none", framealpha=1.0)
    fig.suptitle("Gamma-ray bursts are spread evenly over the sky", x=0.01, ha="left", y=0.985)
    caption(fig, f"Left: each statistic's deviation from its expectation for an isotropic sky, in units of the "
                 f"spread of 4,000 simulated isotropic skies drawn through the instrument's exposure (bands: 1, "
                 f"2, 3σ). GBM ({I['gbm_all']['n']:,} bursts) is shown twice: with the purely geometric exposure "
                 f"(Earth and SAA; open) and with the effective exposure that also includes the measured fall of "
                 f"sensitivity toward the Earth's limb (filled). BATSE: the {I['batse_4b']['n']:,} bursts of the "
                 f"4B catalogue. Right: GBM's value among the simulated skies. ⟨sin² δ⟩ − ⅓ is not zero because "
                 f"GBM sees the poles more than the equator.", y=0.03)
    return _save(fig, "fig5_isotropy")


# ---------------------------------------------------------------------------
# 6. Brightness
# ---------------------------------------------------------------------------


def fig_brightness(R):
    import intensity

    g = catalogs.load_gbm()
    Iy = R["intensity"]
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.9), gridspec_kw={"width_ratios": [1.25, 1, 0.8]})
    ax = axes[0]
    for col, sel, fcol, lab in ((C_LONG, g["t90"] > 2, "flux_batse_1024", "long (1.024-s peak flux)"),
                                (C_SHORT, g["t90"] <= 2, "flux_batse_64", "short (64-ms peak flux)")):
        p, n = intensity.cumulative_counts(g.loc[sel, fcol])
        ax.step(p, n, where="post", color=col, lw=1.5, label=lab)
        # -3/2 law through the count above 20 (long) or 10 (short) photons cm^-2 s^-1.
        p0 = 20.0 if col == C_LONG else 10.0
        n0 = np.sum(p >= p0)
        pp = np.geomspace(0.3, 300, 50)
        ax.plot(pp, n0 * (pp / p0) ** -1.5, color=col, lw=0.8, ls="--")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.3, 300)
    ax.set_ylim(0.8, 6000)
    ax.set_xlabel("peak flux P, 50–300 keV (photons cm⁻² s⁻¹)")
    ax.set_ylabel("number of bursts brighter than P")
    ax.set_title("GBM: N(>P) and the $P^{-3/2}$ law (dashed)", fontsize=9.5)
    ax.legend(loc="lower left", fontsize=7.2)

    ax = axes[1]
    for key, col, mfc, lab in (("gbm_long_1024ms", C_LONG, C_LONG, "GBM long"),
                               ("gbm_short_64ms", C_SHORT, C_SHORT, "GBM short"),
                               ("batse_long_1024ms", C_LONG, SURFACE, "BATSE long"),
                               ("batse_short_64ms", C_SHORT, SURFACE, "BATSE short")):
        rows = [r for r in Iy["slopes"][key] if r.get("alpha") is not None and r["n"] >= 15]
        pm = np.array([r["p_min"] for r in rows]) * (1.06 if "batse" in key else 1.0)
        al = np.array([r["alpha"] for r in rows])
        er = np.array([r["error"] for r in rows])
        ax.errorbar(pm, al, yerr=er, fmt="o-" if "gbm" in key else "s--", color=col, mfc=mfc, ms=4.5,
                    lw=0.9, capsize=0, label=lab)
    ax.axhline(1.5, color=INK_SECONDARY, lw=0.9, ls="--")
    ax.text(0.45, 1.53, "uniform, Euclidean: 3/2", fontsize=7, color=INK_SECONDARY)
    ax.set_xscale("log")
    ax.set_xlabel("brightest bursts only: P above (photons cm⁻² s⁻¹)")
    ax.set_ylabel(r"slope α of N(>P) ∝ $P^{-\alpha}$")
    ax.set_title("Faint bursts are too few", fontsize=9.5)
    ax.legend(loc="lower right", fontsize=7, ncol=2)

    ax = axes[2]
    vv = Iy["batse_vvmax"]["all"]
    items = [("all", vv["max"]), ("long", vv["long_1024"]), ("short", vv["short_64"])]
    cols = [INK, C_LONG, C_SHORT]
    for i, ((lab, d), c) in enumerate(zip(items, cols)):
        ax.errorbar(i, d["mean"], yerr=d["error"], fmt="o", color=c, ms=7, capsize=0, lw=1.2)
        ax.text(i, d["mean"] - 0.03, f"{d['mean']:.3f}\n±{d['error']:.3f}\n({d['n']})", ha="center",
                va="top", fontsize=6.8, color=INK_SECONDARY)
    ax.axhline(0.5, color=INK_SECONDARY, lw=0.9, ls="--")
    ax.text(-0.4, 0.505, "uniform in space: 1/2", fontsize=7, color=INK_SECONDARY, va="bottom")
    ax.set_xticks([0, 1, 2], ["all", "long\n(1024 ms)", "short\n(64 ms)"])
    ax.set_xlim(-0.6, 2.6)
    ax.set_ylim(0.15, 0.6)
    ax.set_ylabel("⟨V/Vmax⟩")
    ax.set_title("BATSE ⟨V/Vmax⟩", fontsize=9.5)
    ax.grid(axis="x", visible=False)
    fig.suptitle("Brightness distributions: fewer faint bursts than a uniform population predicts", x=0.01,
                 ha="left", y=1.03)
    fig.tight_layout()
    caption(fig, "Left: cumulative counts of GBM bursts brighter than each peak flux; dashed lines show the "
                 "$P^{-3/2}$ law of a uniform population in ordinary space, matched at the bright end. Middle: the "
                 "maximum-likelihood slope above each flux. Right: BATSE's V/Vmax = (Cmax/Cmin)$^{-3/2}$, all bursts "
                 "on their most sensitive timescale, long bursts on 1.024 s and short on 0.064 s; the 4B "
                 f"catalogue alone gives {R['intensity']['batse_vvmax']['4b']['max']['mean']:.3f} ± "
                 f"{R['intensity']['batse_vvmax']['4b']['max']['error']:.3f} (published: 0.330 ± 0.010).")
    return _save(fig, "fig6_brightness")


# ---------------------------------------------------------------------------
# 7. MODEL: the halo squeeze
# ---------------------------------------------------------------------------


def fig_halo(R):
    hz = np.load(DERIVED_DIR / "halo_grid.npz")
    H = R["halo"]
    r_c, d_max = hz["r_c"], hz["d_max"]
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.8))
    pick = [3.0, 30.0, 300.0]
    idx = [int(np.argmin(np.abs(np.log(r_c / p)))) for p in pick]
    shades = [lighten(INK, 0.6), lighten(INK, 0.3), INK]
    obs = H["observed_excess"]
    for ax, key, ylab, title in ((axes[0], "cos_theta", "⟨cos θ⟩ excess over isotropy",
                                  "Dipole toward the Galactic centre"),
                                 (axes[1], "v_vmax", "⟨V/Vmax⟩", "Brightness distribution"),
                                 (axes[2], "cos_m31", "⟨cos θ_M31⟩ excess over isotropy",
                                  "Dipole toward Andromeda (M31)")):
        v, s = obs[key]
        ax.axhspan(v - 2 * s, v + 2 * s, color=WASH, lw=0)
        ax.axhline(v, color=C_BATSE, lw=1.2)
        for i, c, p in zip(idx, shades, pick):
            ax.plot(d_max, hz[key][i], color=c, lw=1.4, label=f"core radius {r_c[i]:.0f} kpc")
        ax.set_xscale("log")
        ax.set_xlabel("how deep BATSE sees: d_max (kpc)")
        ax.set_ylabel(ylab)
        ax.set_title(title, fontsize=9.5)
        ax.axvline(H["m31_kpc"], color=MUTED, lw=0.7, ls=":")
        ax.text(H["m31_kpc"] * 0.9, 0.98, "M31's\ndistance", transform=ax.get_xaxis_transform(), fontsize=6.6,
                color=MUTED, ha="right", va="top")
    axes[1].text(0.03, 0.04, "violet line: BATSE 4B\nshaded: its ±2σ band", transform=axes[1].transAxes,
                 fontsize=6.8, color=INK_SECONDARY, va="bottom")
    axes[0].legend(loc="center left", fontsize=7)
    n_ok = H["allowed_points"]
    msg = (f"{n_ok} of {H['grid_points']:,} model halos pass all four tests (Galactic dipole and quadrupole, "
           f"the M31 dipole, ⟨V/Vmax⟩)"
           + (f": cores of {H['allowed_r_c_kpc'][0]:.0f}–{H['allowed_r_c_kpc'][1]:.0f} kpc seen "
              f"{H['allowed_d_max_kpc'][0]:.0f}–{H['allowed_d_max_kpc'][1]:.0f} kpc deep." if n_ok else "."))
    fig.suptitle("MODEL: could the bursts come from a giant halo around the Milky Way?", x=0.01, ha="left",
                 y=1.03)
    fig.tight_layout()
    caption(fig, "A toy model, not a fit: standard-candle bursts in a halo with density ∝ 1/(r_c² + r²) around "
                 "the Galactic centre (8.2 kpc from the Sun) and an identical halo around M31 (765 kpc), seen "
                 "through BATSE's 4B exposure out to the depth d_max. " + msg + " Redshifts later put the bursts at "
                 "billions of light-years, ruling the halo out.")
    return _save(fig, "fig7_halo_model")


# ---------------------------------------------------------------------------
# 8. Redshifts
# ---------------------------------------------------------------------------


def fig_redshifts(R):
    zs = pd.read_csv(DERIVED_DIR / "redshift_sample.csv")
    Z = R["redshifts"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.0))
    ax = axes[0]
    bins = np.linspace(0, 9, 37)
    for cls, col in (("long", C_LONG), ("short", C_SHORT)):
        z = zs.loc[zs["class"] == cls, "z"].to_numpy()
        h, e = np.histogram(z, bins)
        ax.stairs(h / (len(z) * np.diff(e)), e, color=col, lw=1.6,
                  label=f"{cls} ({len(z)}; median z = {Z[cls]['median']:.2f})")
    ax.set_xlabel("redshift z")
    ax.set_ylabel("fraction per unit z")
    ax.set_xlim(0, 9)
    ax.set_title("Redshift distributions", fontsize=9.5)
    ax.legend(loc="upper right", fontsize=7.5)
    ax = axes[1]
    for cls, col in (("long", C_LONG), ("short", C_SHORT)):
        z = np.sort(zs.loc[zs["class"] == cls, "z"].to_numpy())
        ax.step(z, np.arange(1, len(z) + 1) / len(z), where="post", color=col, lw=1.6, label=cls)
    ax.set_xscale("log")
    ax.set_xlim(0.007, 10)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("redshift z")
    ax.set_ylabel("fraction of bursts nearer than z")
    ax.set_title("Cumulative, with three famous bursts", fontsize=9.5)
    from astropy.cosmology import Planck18

    for name, zz, dy, side in (("GRB 170817A\n(GW170817)", 0.009783, 0.08, "left"),
                               ("GRB 221009A", 0.151, 0.52, "right"), ("GRB 090423", 8.26, 0.80, "left")):
        ax.axvline(zz, color=MUTED, lw=0.7, ls=":")
        lb = Planck18.lookback_time(zz).value
        ax.text(zz * (1.08 if side == "left" else 1 / 1.08), dy, f"{name}\nz = {zz:g}\n{lb:.2g} Gyr ago",
                fontsize=6.8, color=INK_SECONDARY, ha=side, path_effects=halo())
    boat = Z.get("grb221009a")
    if boat:
        ax.text(0.02, 0.98, f"Only {boat['n_long_nearer']} of {Z['long']['n']} long bursts with a redshift "
                f"({boat['fraction_of_long_bursts_nearer']:.1%})\nare nearer than GRB 221009A,\nthe brightest "
                "burst ever seen", transform=ax.transAxes, ha="left", va="top", fontsize=7, color=INK_SECONDARY,
                path_effects=halo(3.0), zorder=6)
    fig.suptitle("Short bursts are nearer: median z ≈ "
                 f"{Z['short']['median']:.2f} against {Z['long']['median']:.2f} for long bursts",
                 x=0.01, ha="left", y=1.03)
    fig.tight_layout()
    caption(fig, f"Spectroscopic (afterglow or host) redshifts from J. Greiner's compilation, or the Swift team's "
                 f"table where Greiner has none: {Z['long']['n'] + Z['short']['n']} bursts. 'Short': marked "
                 f"short by Greiner (including short bursts with extended emission) or T90 ≤ 2 s. "
                 f"KS test p = {_sci(Z['ks_pvalue'])}. Redshifts exist only for bursts with bright, "
                 "well-localized afterglows, so both samples are biased toward easy targets.")
    return _save(fig, "fig8_redshifts")


# ---------------------------------------------------------------------------
# 9. Energetics
# ---------------------------------------------------------------------------


def fig_energetics(R):
    en = pd.read_csv(DERIVED_DIR / "gbm_energetics.csv")
    th = np.load(DERIVED_DIR / "eiso_threshold.npz")
    E = R["energetics"]
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.4))
    ax = axes[0]
    # Named bursts are drawn as labelled diamonds, not dots, whichever rule matched them.
    ok = np.isfinite(en["e_iso"]) & (en["match_rule"] != "named") \
        & ~en["gbm_name"].isin({nb.gbm for nb in NAMED_BURSTS if nb.gbm})
    for cls, col in (("long", C_LONG), ("short", C_SHORT)):
        s = ok & (en["class"] == cls)
        ax.plot(en.loc[s, "z"], en.loc[s, "e_iso"], "o", color=col, ms=4, mec=SURFACE, mew=0.5,
                label=f"{cls} ({int(s.sum())})")
    ax.plot(th["z"], th["e_iso"], color=MUTED, lw=1.0, ls="--")
    ax.text(0.02, 2.5e48, "GBM's faintest 5%\nof fluences", fontsize=7, color=MUTED)
    named = E["named"]
    for name, d in named.items():
        if d.get("e_iso_erg") and d.get("z"):
            ax.plot(d["z"], d["e_iso_erg"], "D", ms=5.5, mfc="none", mec=INK, mew=1.0)
            ax.annotate(name.replace("GRB ", ""), (d["z"], d["e_iso_erg"]), xytext=(4, 3),
                        textcoords="offset points", fontsize=6.8, color=INK, path_effects=halo(), zorder=6)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.006, 12)
    ax.set_ylim(1e45, 3e55)
    ax.set_xlabel("redshift z")
    ax.set_ylabel("E_iso, 1–10,000 keV (erg)")
    ax.set_title("Energy vs distance (GBM bursts with a redshift)", fontsize=9.5)
    ax.legend(loc="lower right", fontsize=7.4)

    ax = axes[1]
    A = E["amati"]
    good = ok & en["epeak_ok"] & (en["peak_model_flag"].fillna("") == "")
    for cls, col in (("long", C_LONG), ("short", C_SHORT)):
        s = good & (en["class"] == cls)
        ax.plot(en.loc[s, "e_iso"], en.loc[s, "ep_rest"], "o", color=col, ms=4, mec=SURFACE, mew=0.5, zorder=3)
        if cls in A:
            f = A[cls]
            xx = 1e52 * np.logspace(*f["x_range_log10"], 50)   # only where there are bursts
            yy = 10 ** (f["log10_K_keV"] + f["slope"] * np.log10(xx / 1e52))
            ax.plot(xx, yy, color=col, lw=1.4, zorder=2)
            if cls == "long":
                ax.fill_between(xx, yy / 10 ** f["sigma_int_dex"], yy * 10 ** f["sigma_int_dex"],
                                color=lighten(col, 0.82), lw=0, zorder=1)
                ax.plot(xx, f["K_keV_bisector"] * (xx / 1e52) ** f["slope_bisector"], color=col, lw=1.2,
                        ls="--", zorder=2)
    am = LITERATURE["amati"]["amati2006_variance"]
    xx = np.geomspace(1e50, 3e55, 50)   # roughly the range of Amati's sample
    ax.plot(xx, am["K_keV"] * (xx / 1e52) ** am["m"], color=INK_SECONDARY, lw=1.0, ls=":", zorder=2)
    fl, fs = A["long"], A.get("short")
    ax.text(0.02, 0.98,
            f"long ({fl['n']}): slope {fl['slope']:.2f} ± {fl['slope_err']:.2f} (solid: fit with scatter),\n"
            f"    {fl['slope_bisector']:.2f} ± {fl['slope_bisector_err']:.2f} (dashed: bisector of the two "
            f"regressions)\n"
            + (f"short ({fs['n']}): slope {fs['slope']:.2f} ± {fs['slope_err']:.2f}\n" if fs else "")
            + f"Amati 2006 (dotted): slope {am['m']:.2f} ± {am['m_err']:.2f}",
            transform=ax.transAxes, ha="left", va="top", fontsize=6.6, color=INK_SECONDARY)
    # Label offsets (points) chosen so neighbouring diamonds keep their own labels.
    offsets = {"GRB 230307A": (-6, 4, "right"), "GRB 090423": (7, -3, "left")}
    for name, d in named.items():
        if d.get("e_iso_erg") and d.get("ep_rest_kev"):
            ax.plot(d["e_iso_erg"], d["ep_rest_kev"], "D", ms=5.5, mfc="none", mec=INK, mew=1.0, zorder=5)
            dx, dy, ha = offsets.get(name, (5, -10, "left"))
            ax.annotate(name.replace("GRB ", ""), (d["e_iso_erg"], d["ep_rest_kev"]), xytext=(dx, dy),
                        textcoords="offset points", fontsize=6.8, color=INK, ha=ha, path_effects=halo(),
                        zorder=6)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e45, 3e55)
    ax.set_ylim(8, 2.5e4)
    ax.set_xlabel("E_iso (erg)")
    ax.set_ylabel("E_peak in the burst's rest frame (keV)")
    ax.set_title("The Amati relation: more energetic bursts peak at higher energy", fontsize=9.5)
    fig.suptitle("How much energy? Isotropic-equivalent energies of GBM bursts with redshifts", x=0.01,
                 ha="left", y=1.03)
    fig.tight_layout()
    caption(fig, "E_iso from each burst's GBM fluence and best-fitting spectrum, moved to the rest-frame 1–10,000 keV "
                 "band (Planck 2018 cosmology). Right: bursts whose E_peak is measured to better than a factor of "
                 "two; solid lines: fits of E_peak on E_iso with intrinsic scatter (shaded: ±1σ for long bursts). With this "
                 "much scatter the slope depends on the method, so the symmetric bisector is shown too. Diamonds: named bursts; "
                 "GRB 221009A saturated GBM, so its values are from the literature. 'E_iso' assumes the burst "
                 "shines equally in all directions; real bursts are jets, so true energies are 10–1000 times "
                 "smaller.")
    return _save(fig, "fig9_energetics")


# ---------------------------------------------------------------------------


def make_all(R: dict | None = None) -> list:
    R = R if R is not None else json.loads(RESULTS_PATH.read_text())
    out = []
    for f in (fig_durations, fig_hardness, fig_sky, fig_exposure, fig_isotropy, fig_brightness, fig_halo,
              fig_redshifts, fig_energetics):
        out += f(R)
    return out


if __name__ == "__main__":
    for p in make_all():
        print(p)
