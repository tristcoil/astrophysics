"""Figures for C4: GW170817 and GRB 170817A.

Each figure function reads the cached products (data/derived, data/results.json)
and writes PNG + SVG into figures/. Colours carry one meaning throughout:
blue = LIGO Hanford, orange = LIGO Livingston, aqua = Virgo, violet = a
published result, ink = this project's main result, grey = context.

Run: python figures.py
"""

from __future__ import annotations

import json

import contourpy
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
from matplotlib.projections.geo import MollweideAxes  # noqa: E402

import config  # noqa: E402
import plotstyle as ps  # noqa: E402
import waveforms as wf  # noqa: E402

ps.use_style()
D = config.DERIVED_DIR
OUT = config.FIGURE_DIR
C_JET = ps.GREEN          # the jet-constrained result (not a detector colour)
BAND = "#ecebe6"          # light neutral fill for comparison bands
BAND_DARK = "#d3d2ca"     # a darker neutral, for the part of a band that matters most
Q_VMAX = 10.0             # Q-transform colour scale: noise averages 1, the chirp's tiles reach ~10-30


def _json(name):
    return json.loads((D / name).read_text())


def _results():
    return json.loads(config.RESULTS_PATH.read_text())


def _tag(ax, ifo, x=0.012, y=0.9, extra=""):
    """Detector name in ink, with a colour chip: identity never rests on colour alone."""
    ax.text(x + 0.022, y, ps.DETECTOR_NAME[ifo] + extra, transform=ax.transAxes, color=ps.INK,
            fontsize=8.5, va="center", ha="left", fontweight="bold",
            bbox=dict(facecolor=ps.SURFACE, edgecolor="none", alpha=0.85, pad=1.5))
    ax.plot([x + 0.004], [y], marker="s", ms=7, color=ps.DETECTOR_COLOUR[ifo], transform=ax.transAxes,
            clip_on=False, mec=ps.SURFACE, mew=1.0)


def _qpanel(ax, qt, key, *, vmax=20.0, xlim=None, ylim=(24, 512)):
    t, f, e = qt[f"{key}_t"], qt[f"{key}_f"], qt[f"{key}_e"]
    sel = slice(None) if xlim is None else (t >= xlim[0] - 0.5) & (t <= xlim[1] + 0.5)
    m = ax.pcolormesh(t[sel], f, e[:, sel], shading="nearest", cmap=ps.sequential_cmap(), vmin=0, vmax=vmax,
                      rasterized=True)
    ax.set_yscale("log")
    ax.set_ylim(*ylim)
    ax.set_yticks([30, 50, 100, 200, 500] if ylim[1] <= 600 else [30, 100, 300, 1000])
    ax.set_yticklabels([str(v) for v in ([30, 50, 100, 200, 500] if ylim[1] <= 600 else [30, 100, 300, 1000])])
    ax.minorticks_off()
    ax.grid(False)
    if xlim:
        ax.set_xlim(*xlim)
    return m


def _chirp_track(mc, eta, t_lo=-60.0):
    m1, m2 = wf.masses_from_mchirp_eta(mc, eta)
    f = np.geomspace(24.0, 512.0, 400)
    t = -wf.time_to_merger(f, float(m1), float(m2))
    keep = t >= t_lo
    return t[keep], f[keep]


# --------------------------------------------------------------------------- 1. the chirp

def figure_chirp():
    qt = np.load(D / "qtransforms.npz")
    res = _results()
    best = res["search"]["clean"]["best_template"]
    snr = res["search"]["clean"]["detectors"]
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 6.4), sharex=True)
    xlim = (-30.0, 1.0)
    for ax, ifo in zip(axes, config.DETECTORS):
        m = _qpanel(ax, qt, ifo, xlim=xlim, vmax=Q_VMAX)
        _tag(ax, ifo, extra=f"   matched-filter SNR {snr[ifo]['snr']:.1f}")
        ax.set_ylabel("Frequency (Hz)")
    t, f = _chirp_track(best["mchirp"], best["eta"])
    axes[2].plot(t, f * 1.12, color=ps.INK, lw=0.9, ls=(0, (4, 3)))
    ps.annotate(axes[2], "where Virgo's chirp would sit\n(best-fit template, drawn 12% high)",
                xy=(-12.0, 1.12 * float(np.interp(-12.0, t, f))), xytext=(-27.5, 215.0), va="top",
                bbox=dict(facecolor=ps.SURFACE, edgecolor="none", alpha=0.85, pad=1.5))
    axes[-1].set_xlabel("Time relative to the merger in each detector (s)")
    cb = fig.colorbar(m, ax=axes, pad=0.015, fraction=0.03)
    cb.set_label("Q-transform tile energy (noise averages 1)", color=ps.INK_SECONDARY)
    cb.outline.set_visible(False)
    fig.suptitle("GW170817's last 30 seconds: a chirp in both LIGO detectors, nothing visible in Virgo",
                 x=0.02, ha="left")
    ps.caption(fig, "Whitened strain, Q = 32, final (C02) calibration with noise subtraction; Livingston with "
               "BayesWave's glitch model subtracted (DCC T1700406-v3). Data: GWOSC / LIGO DCC.")
    return ps.save(fig, OUT / "fig1_chirp_three_detectors")


# --------------------------------------------------------------------------- 2. the glitch

def figure_glitch():
    qt = np.load(D / "qtransforms.npz")
    g = np.load(D / "glitch_timeseries.npz")
    fig = plt.figure(figsize=(7.4, 7.2))
    gs = GridSpec(3, 2, figure=fig, height_ratios=[1, 1, 1.05], hspace=0.42, wspace=0.2,
                  width_ratios=[1.35, 1])
    cells = [("L1_glitch", (-30.0, 1.0), (24, 512), "with the glitch"),
             ("L1_glitch_zoom", (-3.0, 0.5), (24, 1024), "with the glitch, last 3 s"),
             ("L1", (-30.0, 1.0), (24, 512), "glitch subtracted"),
             ("L1_clean_zoom", (-3.0, 0.5), (24, 1024), "glitch subtracted, last 3 s")]
    axes = []
    for i, (key, xl, yl, title) in enumerate(cells):
        ax = fig.add_subplot(gs[i // 2, i % 2])
        m = _qpanel(ax, qt, key, xlim=xl, ylim=yl, vmax=Q_VMAX)
        ax.set_title(title, fontsize=9, fontweight="normal", color=ps.INK_SECONDARY, loc="left", pad=4)
        if i % 2 == 0:
            ax.set_ylabel("Frequency (Hz)")
        axes.append(ax)
    axes[0].text(-29.5, 420, "Q = 32", color=ps.INK_SECONDARY, fontsize=7.5)
    axes[1].text(-2.9, 800, "Q = 8", color=ps.INK_SECONDARY, fontsize=7.5)
    ps.annotate(axes[1], "glitch: tile energy\nfar above the scale", xy=(-1.11, 60), xytext=(-2.85, 150),
                bbox=dict(facecolor=ps.SURFACE, edgecolor="none", alpha=0.85, pad=1.5))
    ax = fig.add_subplot(gs[2, :])
    t = g["t"]
    gate = g["gate"]
    lo, hi = np.min(g["raw"]) * 1.1, np.max(g["raw"]) * 1.1
    ax.fill_between(t, lo, hi, where=gate < 0.999, color=BAND, lw=0, step="mid")
    ax.fill_between(t, lo, hi, where=gate < 1e-6, color=BAND_DARK, lw=0, step="mid")
    ax.plot(t, g["raw"], color=ps.C_L1, lw=0.7)
    ax.plot(t, g["glitch"], color=ps.INK, lw=0.8)
    ax.set_ylim(lo, hi)
    ax.set_xlim(t[0], t[-1])
    t_g = float(g["glitch_gps"] - g["t_l1"])
    ax.text(t_g + 0.62, hi * 0.72, "the 2017 searches' gate:\nzeroed for \u00b10.1 s (dark),\ntapered over 0.5 s",
            color=ps.INK_SECONDARY, fontsize=7.5, va="top")
    ps.annotate(ax, "Livingston strain", xy=(-2.0, float(np.interp(-2.0, t, g["raw"]))), xytext=(-2.35, hi * 0.6),
                color=ps.INK_SECONDARY)
    ps.annotate(ax, "BayesWave glitch model", xy=(t_g + 0.004, float(np.interp(t_g + 0.004, t, g["glitch"]))),
                xytext=(t_g - 0.95, lo * 0.65), color=ps.INK_SECONDARY)
    ax.set_xlabel("Time relative to the merger at Livingston (s)")
    ax.set_ylabel("Strain, 30 Hz-2 kHz")
    ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    cb = fig.colorbar(m, ax=axes, pad=0.015, fraction=0.03)
    cb.set_label("Tile energy (noise = 1)", color=ps.INK_SECONDARY)
    cb.outline.set_visible(False)
    fig.suptitle("A glitch 1.1 s before the merger, and Livingston after BayesWave subtracted it",
                 x=0.02, ha="left", y=0.995)
    ps.caption(fig, "LIGO Livingston, final calibration. Top: GWTC-1 strain (glitch in); middle: the glitch-"
               "subtracted frame (DCC T1700406-v3). The streaks at 25-45 Hz either side of the glitch are the "
               "glitch itself, spread over seconds by the whitening filter (its noise spectrum has 1/16-Hz "
               "resolution). Bottom: band-passed strain and glitch model, as in Abbott et al. 2017, PRL 119, "
               "161101, Fig. 2.")
    return ps.save(fig, OUT / "fig2_livingston_glitch")


# --------------------------------------------------------------------------- 3. matched filter

def figure_matched_filter():
    ser = np.load(D / "search_series.npz")
    res = _results()
    srch = res["search"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 3.4), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=0.32))
    fs = config.SAMPLE_RATE
    t_l1 = srch["clean"]["detectors"]["L1"]["gps"]
    t0 = float(ser["clean_t0_gps"])
    for ifo in config.DETECTORS:
        y = ser[f"clean_{ifo}_snr"]
        t = (t0 + np.arange(len(y)) / fs - t_l1) * 1e3
        a1.plot(t, y, color=ps.DETECTOR_COLOUR[ifo], lw=1.2 if ifo != "V1" else 1.0)
        k = int(np.argmax(np.where(np.abs(t) < 40, y, 0)))
        lab = {"H1": "Hanford", "L1": "Livingston", "V1": "Virgo"}[ifo]
        txt = f"{lab} {srch['clean']['detectors'][ifo]['snr']:.1f}"
        if ifo == "V1":       # Virgo's peak sits under Livingston's shoulder: label it from the side
            ps.annotate(a1, txt, xy=(t[k], y[k]), xytext=(-56, 10.5), color=ps.INK)
        else:
            a1.text(t[k] + 2.5, y[k] + 0.6, txt, fontsize=8, color=ps.INK, va="bottom")
    a1.set_xlim(-60, 60)
    a1.set_ylim(0, 36)
    a1.set_xlabel("Time relative to the Livingston peak (ms)")
    a1.set_ylabel("Matched-filter SNR")
    a1.set_title("Our template bank finds it", fontsize=10)
    a1.text(0.02, 0.97, f"network SNR {srch['clean']['network_snr']:.1f} (published 32.4)", transform=a1.transAxes,
            fontsize=8, color=ps.INK_SECONDARY, va="top")
    rows = srch["pn_orders"]
    order = np.array([r["pn_order"] / 2 for r in rows])
    mc = np.array([r["mchirp"] for r in rows])
    snr = np.array([r["snr"] for r in rows])
    a2.plot(order, snr, color=ps.C_CONTEXT, lw=0.8, zorder=1)
    a2.scatter(order, snr, s=36, color=ps.INK, zorder=2, edgecolor=ps.SURFACE, linewidth=1.2)
    for o, s_, m in zip(order, snr, mc):
        if o in (0.0, 1.0, 3.5):
            a2.text(o + 0.12, s_ - 0.4, f"Mc {m:.4f}", fontsize=7.5, color=ps.INK_SECONDARY, va="top")
    a2.set_xticks([0, 1, 1.5, 2, 2.5, 3, 3.5])
    a2.set_xticklabels(["0", "1", "1.5", "2", "2.5", "3", "3.5"])
    a2.set_xlabel("Post-Newtonian order of the template phase")
    a2.set_ylabel("Best network SNR (H1+L1)")
    a2.set_ylim(10, 36)
    a2.set_title("Templates need the high orders", fontsize=10)
    fig.suptitle("Matched filtering: SNR peaks and how template accuracy matters", x=0.02, ha="left", y=1.03)
    ps.caption(fig, "Cleaned data, 23 Hz to the innermost stable orbit; the template is our TaylorF2 (verified "
               "against LALSuite). Right: each truncated template refitted (Mc, eta), non-spinning.")
    return ps.save(fig, OUT / "fig3_matched_filter")


# --------------------------------------------------------------------------- 4. source parameters

def _hist(ax, x, *, weights=None, bins=60, color=ps.INK, lw=1.4, rng=None, label=None):
    h, e = np.histogram(x, bins=bins, range=rng, weights=weights, density=True)
    ax.stairs(h, e, color=color, lw=lw, label=label)
    return h, e


def figure_parameters():
    z = np.load(D / "pe_fixed_sky.npz")
    res = _results()
    prx = config.PRX
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.4), gridspec_kw=dict(hspace=0.55, wspace=0.28))
    # (a) chirp mass
    ax = axes[0, 0]
    _hist(ax, z["mchirp"], rng=(1.1971, 1.1981))
    mid, up, dn = prx["mchirp_det_low_spin"]
    lo, hi = mid - dn, mid + up
    ax.axvspan(lo, hi, color=ps.C_PAPER, alpha=0.15, lw=0)
    ax.text(hi + 0.00002, ax.get_ylim()[1] * 0.85, "PRX 2019\n90% range", color=ps.INK_SECONDARY, fontsize=7.5,
            va="top")
    ax.set_xlabel("Chirp mass, detector frame (Msun)")
    ax.set_title("Chirp mass: 1 part in 10,000", fontsize=10)
    ax.ticklabel_format(axis="x", useOffset=False)
    ax.set_xticks([1.1972, 1.1974, 1.1976, 1.1978, 1.1980])
    ax.set_yticks([])
    # (b) component masses
    ax = axes[0, 1]
    _hist(ax, z["m1_det"], rng=(1.0, 2.0), color=ps.INK)
    h2, e2 = _hist(ax, z["m2_det"], rng=(1.0, 2.0), color=ps.C_CONTEXT)
    top = ax.get_ylim()[1]
    k = int(np.argmax(h2))
    ax.text(1.62, top * 0.55, "heavier star", fontsize=8, color=ps.INK)
    ax.text(e2[k + 1] + 0.035, top * 0.93, "lighter star", fontsize=8, color=ps.INK_SECONDARY, va="top")
    ax.set_xlabel("Component mass, detector frame (Msun)")
    ax.set_title("Two neutron-star masses", fontsize=10)
    ax.set_yticks([])
    # (c) tidal deformability
    ax = axes[1, 0]
    import analysis
    import pe

    w = 1.0 / analysis.lambda_tilde_prior_density(z["lambda_tilde"], z["m1_det"], z["m2_det"], pe.LAMBDA_MAX)
    h0, e0 = _hist(ax, z["lambda_tilde"], rng=(0, 2000), bins=40, color=ps.C_CONTEXT, lw=1.0)
    h1, e1 = _hist(ax, z["lambda_tilde"], weights=w, rng=(0, 2000), bins=40, color=ps.INK)
    top = ax.get_ylim()[1]
    mid, up, dn = prx["lambda_tilde_taylorf2_low_spin_hpd"]
    ax.axvspan(mid - dn, mid + up, color=ps.C_PAPER, alpha=0.12, lw=0)
    ax.text(mid + up + 30, top * 0.72, "PRX TaylorF2\n90% HPD", fontsize=7.5, color=ps.INK_SECONDARY, va="top")
    # name each curve: the reweighted one beside its peak, the sampled one at its tail
    k = int(np.argmax(h1))
    ax.text(e1[k + 1] + 80, top * 0.98, "flat prior in\nLambda-tilde", fontsize=8, color=ps.INK, va="top")
    j = int(np.searchsorted(e0, 900))
    ps.annotate(ax, "flat prior in\nLambda1, Lambda2", xy=(e0[j] + 25, h0[j]), xytext=(1000, top * 0.30), va="bottom")
    ax.set_xlabel("Tidal deformability Lambda-tilde")
    ax.set_title("Tides: soft-ish neutron stars", fontsize=10)
    ax.set_yticks([])
    # (d) effective spin
    ax = axes[1, 1]
    _hist(ax, z["chi_eff"], rng=(-0.05, 0.05), bins=50)
    mid, up, dn = prx["chi_eff_low_spin"]
    ax.axvspan(mid - dn, mid + up, color=ps.C_PAPER, alpha=0.12, lw=0)
    ax.text(0.021, ax.get_ylim()[1] * 0.9, "PRX low spin\n90% range", fontsize=7.5, color=ps.INK_SECONDARY, va="top")
    ax.set_xlabel("Effective aligned spin chi_eff")
    ax.set_title("Spins: small, as assumed", fontsize=10)
    ax.set_yticks([])
    fig.suptitle("What the waveform says about the two stars (posterior, sky fixed to the kilonova)",
                 x=0.02, ha="left", y=1.0)
    lt = res.get("lambda_tilde_flat_prior", {})
    ps.caption(fig, "dynesty nested sampling, TaylorF2 with 6PN tides and aligned spins |chi| < 0.05, H1+L1+V1, "
               f"23 Hz-ISCO. Lambda-tilde reweighted to a flat prior as in PRX 9, 011001: median "
               f"{lt.get('median', float('nan')):.0f}; PRX TaylorF2 low spin "
               f"{prx['lambda_tilde_taylorf2_low_spin_symmetric'][0]:.0f}. Shaded: published ranges.")
    return ps.save(fig, OUT / "fig4_source_parameters")


# --------------------------------------------------------------------------- 5. the gamma rays

def figure_gamma_rays():
    gb = _json("gbm.json")
    cur = np.load(D / "gbm_curves.npz")
    qt = np.load(D / "qtransforms.npz")
    res = _results()
    t_gw = res.get("pe_summary", {}).get("t_geocentre_gps", [config.GRB_PAPER["t0_gw_gps"]])[0]
    lead = gb["onset"]["50-300keV"]["fermi_lead_s"]
    off = gb["trigger_gps"] + lead - t_gw          # trigger (at Fermi) -> seconds after merger
    t_l1 = res["search"]["clean"]["detectors"]["L1"]["gps"]
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 6.2), sharex=True,
                             gridspec_kw=dict(height_ratios=[1.0, 1, 1], hspace=0.12))
    xl = (-8.0, 6.0)
    ax = axes[0]
    tq = qt["L1_t"] + (t_l1 - t_gw)
    sel = (tq >= xl[0] - 1) & (tq <= xl[1] + 1)
    ax.pcolormesh(tq[sel], qt["L1_f"], qt["L1_e"][:, sel], shading="nearest", cmap=ps.sequential_cmap(),
                  vmin=0, vmax=Q_VMAX, rasterized=True)
    ax.set_yscale("log")
    ax.set_ylim(30, 512)
    ax.set_yticks([50, 100, 200, 500])
    ax.set_yticklabels(["50", "100", "200", "500"])
    ax.minorticks_off()
    ax.grid(False)
    ax.set_ylabel("Frequency (Hz)")
    _tag(ax, "L1", extra=": gravitational waves")
    onset = gb["onset"]["50-300keV"]["onset_geocentre_gps"] - t_gw
    err = gb["onset"]["50-300keV"]["onset_err_s"]
    for k, (band, label) in enumerate((("10-50keV", "10-50 keV"), ("50-300keV", "50-300 keV"))):
        ax = axes[k + 1]
        e = cur[f"display_{band}_edges"] + off
        c = cur[f"display_{band}_counts"]
        b = cur[f"display_{band}_bkg"]
        dt = np.diff(cur[f"display_{band}_edges"])
        ax.stairs(c / dt, e, color=ps.INK_SECONDARY, lw=0.9, baseline=None)
        ax.stairs(b / dt, e, color=ps.C_CONTEXT, lw=0.9, baseline=None)
        ax.set_ylim(*{"10-50keV": (1300, 2350), "50-300keV": (600, 1750)}[band])
        bg_at = float(np.interp(xl[1], 0.5 * (e[1:] + e[:-1]), b / dt))
        ax.text(xl[1] + 0.08, bg_at, "background", ha="left", va="center", fontsize=7.5,
                color=ps.INK_SECONDARY, clip_on=False)
        if band == "50-300keV":
            # the fitted pulse + background (32 ms bins), averaged over 256 ms so that it is
            # the rate a 256-ms bin centred at each time should show: like-for-like with the data
            fe = cur["50-300keV_edges"] + off
            box = np.ones(int(round(0.256 / float(np.diff(fe)[0]))))
            box /= box.size
            smooth = np.convolve(cur["50-300keV_model"] / np.diff(fe), box, mode="valid")
            pulse = np.convolve((cur["50-300keV_model"] - cur["50-300keV_bkg"]) / np.diff(fe), box, mode="valid")
            tm = fe[box.size // 2:box.size // 2 + len(smooth)]
            on = pulse > 0.003 * pulse.max()             # draw the model where the pulse is, not the background
            ax.plot(tm[on], smooth[on], color=ps.INK, lw=1.5)
            kp = int(np.argmax(smooth))
            ps.annotate(ax, "pulse fit (Norris et al. 1996 shape),\naveraged over 256 ms like the data",
                        xy=(tm[kp] + 0.12, smooth[kp] - 60), xytext=(2.9, 1450), color=ps.INK)
        ax.set_ylabel("Counts / s")
        ax.text(0.012, 0.9, f"Fermi GBM, NaI n1+n2+n5, {label}", transform=ax.transAxes, fontsize=8.5,
                fontweight="bold", color=ps.INK, va="center")
    for ax in axes:
        ax.axvline(0.0, color=ps.INK, lw=0.9)
        ax.axvline(onset, color=ps.INK, lw=0.9, ls=(0, (3, 2)))
    ax = axes[2]
    y = ax.get_ylim()[0] + 0.1 * (ax.get_ylim()[1] - ax.get_ylim()[0])
    ax.annotate("", xy=(onset, y), xytext=(0.0, y), arrowprops=dict(arrowstyle="<->", color=ps.INK, lw=0.9))
    ax.text(onset + 0.15, y, f"{onset:.2f} \u00b1 {err:.2f} s", ha="left", va="center", fontsize=8.5,
            color=ps.INK, fontweight="bold")
    box_kw = dict(facecolor=ps.SURFACE, edgecolor="none", alpha=0.85, pad=1.5)
    axes[0].text(0.1, 420, "merger", fontsize=7.5, color=ps.INK, bbox=box_kw)
    axes[0].text(onset + 0.1, 420, "gamma-ray onset", fontsize=7.5, color=ps.INK, bbox=box_kw)
    ax.set_xlim(*xl)
    ax.set_xlabel("Seconds after the merger (both signals referred to the Earth's centre)")
    fig.suptitle("Gamma rays from GRB 170817A arrived 1.7 s after the gravitational waves", x=0.02, ha="left",
                 y=0.995)
    ps.caption(fig, "GBM time-tagged events (HEASARC, bn170817529), 256 ms bins; background from a quadratic "
                    "fit to 5-40 s either side of the trigger; onset = 10% of the fitted pulse peak (Goldstein et al. 2017). "
                    "Merger time from our parameter estimation; Fermi's light-travel lead (3.2 ms) removed.")
    return ps.save(fig, OUT / "fig5_gamma_rays")


# --------------------------------------------------------------------------- 6. distance-inclination

def _contour_levels(h, levels=(0.5, 0.9)):
    flat = np.sort(h.ravel())[::-1]
    cum = np.cumsum(flat) / flat.sum()
    return sorted(float(flat[np.searchsorted(cum, lv)]) for lv in levels)


def figure_distance_inclination():
    import siren
    from scipy.ndimage import gaussian_filter

    s_ours = siren.load_samples("ours_amp")
    s_pub = siren.load_samples("gwtc1_low_spin")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 3.6), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=0.3))
    xe = np.linspace(0, 90, 91)
    ye = np.linspace(5, 70, 131)
    for s, color, lw in ((s_ours, ps.INK, 1.4), (s_pub, ps.C_PAPER, 1.1)):
        th = np.degrees(siren.viewing_angle(s["cos_theta_jn"]))
        h, _, _ = np.histogram2d(th, s["d"], bins=(xe, ye))
        h = gaussian_filter(h, 1.5)
        a1.contour(0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1]), h.T, levels=_contour_levels(h),
                   colors=[color], linewidths=[lw * 0.7, lw])
    th = np.linspace(1, 90, 300)
    d_lo = config.JET_THETA_D_BAND[0] * config.JET_D_REF_MPC / np.radians(th)
    d_hi = config.JET_THETA_D_BAND[1] * config.JET_D_REF_MPC / np.radians(th)
    a1.fill_between(th, d_lo, d_hi, color=BAND, lw=0, zorder=0)
    a1.set_xlim(0, 90)
    a1.set_ylim(5, 70)
    a1.set_xlabel("Viewing angle from the orbit's axis (deg)")
    a1.set_ylabel("Luminosity distance (Mpc)")
    a1.text(27, 62, "jet seen by VLBI:\n0.25 < \u03b8 \u00d7 d / 41 Mpc < 0.45 rad", fontsize=7.5,
            color=ps.INK_SECONDARY)
    from matplotlib.lines import Line2D

    a1.legend(handles=[Line2D([], [], color=ps.INK, lw=1.4, label="this project (50%, 90%)"),
                       Line2D([], [], color=ps.C_PAPER, lw=1.1, label="GWTC-1 low spin (LIGO-Virgo)")],
              loc="lower right", fontsize=7.5, handlelength=1.8, borderaxespad=0.3)
    a1.set_title("Face-on and far, or tilted and near?", fontsize=10)
    # marginal distance with and without the jet
    jw = siren.jet_weights(s_ours["d"], s_ours["cos_theta_jn"])
    rng = (5, 70)
    _hist(a2, s_ours["d"], rng=rng, bins=65, color=ps.INK)
    _hist(a2, s_ours["d"], weights=jw, rng=rng, bins=65, color=C_JET)
    a2.set_xlabel("Luminosity distance (Mpc)")
    a2.set_yticks([])
    h_gw, e_gw = np.histogram(s_ours["d"], bins=65, range=rng, density=True)
    kg = int(np.argmin(np.abs(e_gw[:-1] - 30.0)))
    ps.annotate(a2, "GW only", xy=(e_gw[kg], h_gw[kg]), xytext=(12, h_gw[kg] * 1.9), color=ps.INK)
    h_jet, e_jet = np.histogram(s_ours["d"], bins=65, range=rng, weights=jw, density=True)
    k = int(np.argmax(h_jet))
    a2.text(e_jet[k + 1] + 3.0, h_jet[k] * 0.9, "with the jet's\nviewing angle", color=ps.INK, fontsize=8,
            va="top")
    a2.set_title("The jet sharpens the distance", fontsize=10)
    fig.suptitle("Distance and inclination trade off; radio imaging of the jet breaks the tie", x=0.02, ha="left",
                 y=1.03)
    ps.caption(fig, "Our distances divided by 1.028, TaylorF2's amplitude offset from PhenomPNRT (see README). "
               "Jet band: Hotokezaka et al. 2019 from Mooley et al. 2018. GWTC-1 samples: GWOSC.")
    return ps.save(fig, OUT / "fig6_distance_inclination")


# --------------------------------------------------------------------------- 7. H0

def figure_hubble():
    cur = np.load(D / "siren_curves.npz")
    si = _json("siren.json")
    g = cur["h0_grid"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.4, 4.0), gridspec_kw=dict(width_ratios=[1.0, 0.85], wspace=0.75))
    bands = si["comparison_bands"]
    for key, b in bands.items():
        for ax in (a1, a2):
            ax.axvspan(b["value"] - b["error"], b["value"] + b["error"], color=BAND, lw=0, zorder=0)
    a1.plot(g, cur["paper_canonical"], color=ps.C_PAPER, lw=1.2)
    a1.plot(g, cur["ours_amp_canonical"], color=ps.INK, lw=1.5)
    a1.plot(g, cur["ours_amp_jet"], color=C_JET, lw=1.5)
    peak = float(cur["ours_amp_jet"].max())
    a1.set_xlim(40, 140)
    a1.set_ylim(0, 1.12 * peak)
    a1.set_yticks([])
    a1.set_xlabel("Hubble constant H0 (km/s/Mpc)")
    a1.set_ylabel("Posterior density")
    top = a1.get_ylim()[1]
    k = int(np.argmax(cur["ours_amp_jet"]))
    a1.text(g[k] + 4.0, 0.97 * peak, "adding the jet's\nviewing angle", fontsize=8, color=ps.INK, va="top")
    k2 = int(np.argmin(np.abs(g - 95)))
    a1.text(96, cur["ours_amp_canonical"][k2] + 0.05 * peak, "GW + galaxy\nvelocity only", fontsize=8,
            color=ps.INK)
    k3 = int(np.argmin(np.abs(g - 76)))
    ps.annotate(a1, "Abbott et al. 2017\n(Nature 551, 85)", xy=(g[k3], float(cur["paper_canonical"][k3])),
                xytext=(97, 0.6 * peak))
    # the comparison bands are named above the frame, where no curve runs
    a1.text(bands["D3"]["value"] - 0.8, top * 1.01, "D3 CMB", fontsize=7, color=ps.INK_SECONDARY, ha="right",
            va="bottom", clip_on=False)
    a1.text(bands["D1"]["value"] + 0.8, top * 1.01, "D1 Cepheids + SNe", fontsize=7, color=ps.INK_SECONDARY,
            ha="left", va="bottom", clip_on=False)
    a1.set_title("The standard siren", fontsize=10, pad=16)
    # forest plot: estimates from published samples and ours, labels in their own column
    sets = si["sets"]
    groups = [("GW distance + galaxy velocity",
               [("Nature 2017 (published H0 samples)", si["paper_samples"]["canonical"], ps.C_PAPER),
                ("PRX 2019 high spin", sets["prx_high_spin"]["h0"]["canonical"], ps.C_PAPER),
                ("PRX 2019 low spin", sets["prx_low_spin"]["h0"]["canonical"], ps.C_PAPER),
                ("GWTC-1 low spin", sets["gwtc1_low_spin"]["h0"]["canonical"], ps.C_PAPER),
                ("this project", sets["ours"]["h0"]["canonical"], ps.INK),
                ("this project, distances / 1.028", sets["ours_amp"]["h0"]["canonical"], ps.INK)]),
              ("adding the jet's viewing angle",
               [("PRX 2019 high spin", sets["prx_high_spin"]["h0"]["jet"], ps.C_PAPER),
                ("GWTC-1 low spin", sets["gwtc1_low_spin"]["h0"]["jet"], ps.C_PAPER),
                ("this project, distances / 1.028", sets["ours_amp"]["h0"]["jet"], C_JET)])]
    y, ticks, labels, headers = 0, [], [], []
    for title, rows in groups[::-1]:
        for label, s_, col in rows[::-1]:
            a2.errorbar(s_["map"], y, xerr=[[s_["map_minus_68"]], [s_["map_plus_68"]]], fmt="o", ms=5, color=col,
                        mec=ps.SURFACE, mew=1.0, elinewidth=1.2, capsize=0)
            ticks.append(y)
            labels.append(label)
            y += 1
        ticks.append(y - 0.15)
        labels.append(title)
        headers.append(len(labels) - 1)
        y += 1.2
    a2.set_yticks(ticks)
    a2.set_yticklabels(labels, fontsize=7.5, color=ps.INK)
    for i in headers:
        a2.get_yticklabels()[i].set_fontweight("bold")
        a2.get_yticklabels()[i].set_color(ps.INK_SECONDARY)
    a2.tick_params(axis="y", length=0)
    a2.set_xlim(40, 105)
    a2.set_ylim(-0.7, y - 1.0)
    a2.set_xlabel("H0: peak and minimal 68% interval")
    a2.set_title("Published samples vs ours", fontsize=10, pad=16)
    a2.grid(axis="y", visible=False)
    fig.suptitle("H0 from GW170817, with and without the jet's viewing angle, against this atlas's D1 and D3",
                 x=0.02, ha="left", y=1.03)
    ps.caption(fig, f"Recipe of Abbott et al. 2017 (p(H0) \u221d 1/H0, v_r = 3327 \u00b1 72 km/s, <v_p> = 310 \u00b1 150). "
               f"Grey bands: this atlas's D1 ({bands['D1']['value']:.1f} \u00b1 {bands['D1']['error']:.1f}) and "
               f"D3 ({bands['D3']['value']:.1f} \u00b1 {bands['D3']['error']:.1f}). Violet: published samples; "
               f"black: ours; green: ours with the jet (Hotokezaka et al. 2019 band). Left: our curves "
               f"use distances / 1.028, TaylorF2's amplitude offset (README).")
    return ps.save(fig, OUT / "fig7_hubble_constant")


# --------------------------------------------------------------------------- 8. sky

def _credible_threshold(mp, level):
    """Pixel value bounding the smallest region holding ``level`` of a sky map's probability."""
    srt = np.sort(mp)[::-1]
    return float(srt[np.searchsorted(np.cumsum(srt), level)])


def _halo(width=2.4):
    from matplotlib import patheffects

    return [patheffects.withStroke(linewidth=width, foreground=ps.SURFACE)]


SKY_STYLES = {  # 90% (and 50%) regions: with Virgo solid black, LIGO alone dashed grey
    "free_sky": dict(color=ps.INK, ls="-", lw=1.3, label="with Virgo (H1 + L1 + V1)"),
    "free_sky_hl": dict(color=ps.INK_SECONDARY, ls=(0, (4, 2)), lw=1.1, label="LIGO alone (H1 + L1)"),
}
ZOOM = dict(ra=(158.0, 214.0), dec=(-34.0, 30.0))     # degrees: NGC 4993 and the whole LIGO-only arc


def figure_sky():
    import healpy as hp
    from matplotlib.lines import Line2D

    resp = np.load(D / "sky_response.npz")
    res = _results()
    sky = res.get("sky_localisation", {})
    maps = np.load(D / "skymaps.npz") if (D / "skymaps.npz").exists() else {}
    tags = [t for t in ("free_sky_hl", "free_sky") if t in getattr(maps, "files", [])]
    fig = plt.figure(figsize=(8.6, 4.0))
    # the zoom is 1.24 times taller than wide; this column ratio makes it as tall as the sky map
    gs = GridSpec(1, 2, figure=fig, width_ratios=[2.5, 1], wspace=0.06, top=0.9, bottom=0.25)
    ax = fig.add_subplot(gs[0, 0], projection="mollweide")
    ax.set_anchor("N")                                # level with the zoom panel's top
    ra, dec = resp["ra"], resp["dec"]
    cmap = ps.sequential_cmap()
    x = np.pi - ra                                    # RA increases to the left
    order = np.argsort(x)
    m = ax.pcolormesh(x[order], dec, resp["V1"][:, order], shading="nearest", cmap=cmap, vmin=0, vmax=1,
                      rasterized=True)
    ax.set_axisbelow(False)                           # the grid goes over the colour
    ax.grid(True, color=ps.SURFACE, lw=0.4, alpha=0.6)
    xx, yy = np.meshgrid(np.linspace(-np.pi, np.pi, 1441), np.linspace(-np.pi / 2, np.pi / 2, 721))
    # Mollweide axes cut every path segment into 75 before projecting it (GeoAxes.RESOLUTION).
    # Contours from a 0.25-degree grid are dense already, so project them here without that:
    # the SVG shrinks from 5.5 MB to about 0.5 MB and looks the same.
    proj = MollweideAxes.MollweideTransform(1)
    on_sky = ax.transAffine + ax.transAxes
    for tag in tags:
        mp = maps[tag].astype(float)
        val = hp.get_interp_val(mp, 0.5 * np.pi - yy, (np.pi - xx) % (2 * np.pi))
        st = SKY_STYLES[tag]
        for seg in contourpy.contour_generator(xx[0], yy[:, 0], val).lines(_credible_threshold(mp, 0.9)):
            xy = proj.transform(seg)
            ax.plot(xy[:, 0], xy[:, 1], transform=on_sky, color=st["color"], lw=st["lw"], ls=st["ls"],
                    path_effects=_halo())
    x0, y0 = np.pi - np.radians(config.SOURCE_RA_DEG), np.radians(config.SOURCE_DEC_DEG)
    ax.plot([x0], [y0], marker="*", ms=10, color=ps.SURFACE, mec=ps.INK, mew=0.9, zorder=5)
    # the zoom window
    r0, r1 = np.radians(ZOOM["ra"])
    d0, d1 = np.radians(ZOOM["dec"])
    tt = np.linspace(0, 1, 50)
    box_ra = np.concatenate([r0 + (r1 - r0) * tt, np.full(50, r1), r1 - (r1 - r0) * tt, np.full(50, r0)])
    box_de = np.concatenate([np.full(50, d0), d0 + (d1 - d0) * tt, np.full(50, d1), d1 - (d1 - d0) * tt])
    xy = proj.transform(np.column_stack([np.pi - box_ra, box_de]))
    ax.plot(xy[:, 0], xy[:, 1], transform=on_sky, color=ps.INK, lw=0.8, path_effects=_halo(2.0))
    ax.set_xticks(np.radians(np.arange(-150, 151, 30)))
    ax.set_xticklabels([f"{int(((180 - v) % 360) / 15)}h" for v in range(-150, 151, 30)], fontsize=7,
                       color=ps.INK)
    for lab in ax.get_xticklabels():
        lab.set_path_effects(_halo(2.0))
    ax.tick_params(axis="y", labelsize=7, colors=ps.MUTED)
    ax.set_title("The whole sky (right ascension, declination)", fontsize=9, color=ps.INK_SECONDARY,
                 fontweight="normal", pad=6)
    cax = ax.inset_axes([0.0, -0.1, 1.0, 0.045])
    cb = fig.colorbar(m, cax=cax, orientation="horizontal")
    cb.set_label(f"Virgo's sensitivity |F| at 12:41:04 UTC (0 = blind, 1 = best; sky average "
                 f"{res['response_at_source']['V1']['sky_rms']:.2f})", color=ps.INK_SECONDARY)
    cb.outline.set_visible(False)
    # zoom on NGC 4993
    az = fig.add_subplot(gs[0, 1])
    az.set_anchor("N")
    rd = np.degrees(ra)
    dd = np.degrees(dec)
    si = (rd >= ZOOM["ra"][0] - 1) & (rd <= ZOOM["ra"][1] + 1)
    sj = (dd >= ZOOM["dec"][0] - 1) & (dd <= ZOOM["dec"][1] + 1)
    az.pcolormesh(rd[si], dd[sj], resp["V1"][np.ix_(sj, si)], shading="nearest", cmap=cmap, vmin=0, vmax=1,
                  rasterized=True)
    gr = np.linspace(*ZOOM["ra"], 581)
    gd = np.linspace(*ZOOM["dec"], 521)
    rr, de = np.meshgrid(np.radians(gr), np.radians(gd))
    for tag in tags:
        mp = maps[tag].astype(float)
        val = hp.get_interp_val(mp, 0.5 * np.pi - de, rr)
        st = SKY_STYLES[tag]
        cs = az.contour(gr, gd, val, levels=[_credible_threshold(mp, 0.9)], colors=[st["color"]],
                        linewidths=[st["lw"]], linestyles=[st["ls"]])
        cs.set_path_effects(_halo())
    az.plot([config.SOURCE_RA_DEG], [config.SOURCE_DEC_DEG], marker="*", ms=12, color=ps.SURFACE, mec=ps.INK,
            mew=0.9, zorder=5)
    az.set_xlim(ZOOM["ra"][1], ZOOM["ra"][0])
    az.set_ylim(*ZOOM["dec"])
    az.set_aspect(1.0 / np.cos(np.radians(config.SOURCE_DEC_DEG)))
    az.grid(False)
    az.set_xlabel("Right ascension (deg)")
    az.set_ylabel("Declination (deg)")
    az.yaxis.set_label_position("right")
    az.yaxis.tick_right()
    az.set_title("Around NGC 4993 (star)", fontsize=9, color=ps.INK_SECONDARY, fontweight="normal", pad=6)
    handles = [Line2D([], [], color=SKY_STYLES[t]["color"], ls=SKY_STYLES[t]["ls"], lw=SKY_STYLES[t]["lw"],
                      label=SKY_STYLES[t]["label"]) for t in tags[::-1]]
    if handles:
        leg = az.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.2), fontsize=7.5,
                        title="90% credible regions", title_fontsize=7.5, handlelength=2.4)
        leg.get_title().set_color(ps.INK_SECONDARY)
    r = res["response_at_source"]
    txt = (f"AT 2017gfo (star): Virgo |F| = {r['V1']['response']:.2f}, poorer than at "
           f"{100 * (1 - r['V1']['fraction_of_sky_worse']):.0f}% of the sky; Hanford {r['H1']['response']:.2f}, "
           f"Livingston {r['L1']['response']:.2f}.")
    if "free_sky" in sky:
        txt += f"\n90% regions: with Virgo {sky['free_sky']['area_90_deg2']:.0f} deg\u00b2"
        if "free_sky_hl" in sky:
            txt += f", LIGO alone {sky['free_sky_hl']['area_90_deg2']:.0f} deg\u00b2"
        txt += " (our sampling; sky isotropic, the event's other parameters free)."
    fig.text(0.06, 0.045, txt, fontsize=8, color=ps.INK, va="top", ha="left")
    fig.suptitle("Virgo's sensitivity across the sky at the merger, and where the source could be", x=0.02,
                 ha="left", y=1.0)
    return ps.save(fig, OUT / "fig8_sky_and_virgo")


def make_all():
    out = []
    for fn in (figure_chirp, figure_glitch, figure_matched_filter, figure_parameters, figure_gamma_rays,
               figure_distance_inclination, figure_hubble, figure_sky):
        out += fn()
        print(f"  {fn.__name__}")
    return out


if __name__ == "__main__":
    make_all()
