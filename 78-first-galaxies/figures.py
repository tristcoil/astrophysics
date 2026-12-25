"""J8 figures. Each ``fig_*`` function writes one PNG + SVG pair to figures/.

    python figures.py            # all figures
    python figures.py lf colour  # only those whose names contain these words
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

import config as C  # noqa: E402
import plotstyle as P  # noqa: E402
from cosmology import COSMO, planck18  # noqa: E402

FIG = C.FIGURE_DIR
LIT = C.PROJECT_DIR / "literature"
DER = C.DERIVED_DIR
WINDOW_LABEL = {"F115W": "F115W dropouts", "F150W": "F150W dropouts", "F200W": "F200W dropouts"}


def _json(name: str):
    return json.loads((DER / name).read_text())


def _out(name: str) -> Path:
    FIG.mkdir(parents=True, exist_ok=True)
    return FIG / name


def _sep(ra1, de1, ra2, de2):
    d = np.radians
    c = (np.sin(d(de1)) * np.sin(d(de2)) + np.cos(d(de1)) * np.cos(d(de2)) * np.cos(d(ra1 - ra2)))
    return np.degrees(np.arccos(np.clip(c, -1, 1))) * 3600


def _nearest_row(cat, ra, dec):
    r = np.asarray(cat["RA"])
    d = np.asarray(cat["DEC"])
    near = np.flatnonzero((np.abs(d - dec) < 2 / 3600) & (np.abs(r - ra) < 3 / 3600))
    if near.size == 0:
        return None, np.inf
    s = _sep(r[near], d[near], ra, dec)
    return int(near[np.argmin(s)]), float(s.min())


# --- 1. The Lyman break -------------------------------------------------------------------

def fig_lyman_break():
    """How a z > 10 galaxy disappears from the blue filters."""
    import catalog as K
    import completeness as CM
    import filters as F
    import igm
    from completeness import BANDS
    P.use_style()
    fig, (ax, axf) = plt.subplots(2, 1, figsize=(7.2, 5.0), sharex=True,
                                  gridspec_kw={"height_ratios": [3.2, 1.0], "hspace": 0.06})
    lam = np.linspace(0.6, 5.2, 4000)
    shades = {10.0: P.SEQ_BLUE[3], 12.5: P.SEQ_BLUE[5], 14.1796: P.SEQ_BLUE[7]}
    beta = -2.3
    cat = K.catalog("goods-s")
    row, sep = _nearest_row(cat, 53.082937, -27.855632)
    pts = np.array([(F.pivot_um(b), float(cat.flux(b)[row]), float(cat.err(b)[row])) for b in BANDS])

    def model(z, f1500):
        fnu = f1500 * (lam / (0.15 * (1 + z))) ** (beta + 2) * igm.inoue14(lam * 1e4, z)
        fnu[lam < 0.0912 * (1 + z)] = 0.0
        return fnu

    # normalise the z = 14.18 model to the three wide red bands, then keep its M_UV
    z14 = 14.1796
    unit = model(z14, 1.0)
    red = [i for i, b in enumerate(BANDS) if b in ("F277W", "F356W", "F444W")]
    mb = np.array([F.band_flux(lam, unit, BANDS[i]) for i in red])
    amp = float(np.sum(mb * pts[red, 1] / pts[red, 2] ** 2) / np.sum(mb ** 2 / pts[red, 2] ** 2))
    f15 = amp
    m1500 = 31.4 - 2.5 * np.log10(f15)
    muv = m1500 - COSMO.distance_modulus(z14) + 2.5 * np.log10(1 + z14)
    for z, col in shades.items():
        fz = model(z, float(CM.f1500_njy(muv, z)))
        lbl = (f"same galaxy at z = {z:g}" if z != z14 else
               f"model at z = {z14:.2f}, M$_{{UV}}$ = {muv:.1f}")
        ax.plot(lam, fz, color=col, lw=1.4, zorder=2, label=lbl)
        lya = 0.121567 * (1 + z)
        ax.axvline(lya, color=col, lw=0.8, ls=":", zorder=1)
        ax.text(lya - 0.025, 7.5, f"Lyman-α at z = {z:.1f}: {lya:.2f} μm", rotation=90,
                ha="right", va="bottom", fontsize=6.6, color=P.INK_SECONDARY, path_effects=P.halo())
    mz = model(z14, f15)
    bf = np.array([F.band_flux(lam, mz, b) for b in BANDS])
    ax.plot(pts[:, 0], bf, "s", ms=6.5, mfc="none", mec=shades[z14], mew=1.2, zorder=3,
            label="that model averaged over each filter")
    ax.errorbar(pts[:, 0], pts[:, 1], yerr=pts[:, 2], fmt="o", ms=5, color=P.C_OURS, lw=1.0,
                capsize=0, zorder=4, label="JADES-GS-z14-0 in JADES DR5 (0.1\" aperture)")
    for (x, f, e), b in zip(pts, BANDS):
        ax.text(x, max(f + e, f) + 1.4, b, ha="center", va="bottom", fontsize=6.4,
                color=P.INK_SECONDARY, path_effects=P.halo())
    ax.axhline(0, color=P.AXIS, lw=0.8)
    ax.set_ylabel("flux density f$_ν$ (nJy)")
    ax.set_ylim(-2.5, 1.18 * max(np.nanmax(model(10.0, float(CM.f1500_njy(muv, 10.0)))), 40))
    ax.legend(loc="lower right", fontsize=6.8, bbox_to_anchor=(1.0, 0.04))
    ax.set_title("The Lyman break: a z > 10 galaxy vanishes from the blue filters")
    for j, b in enumerate(("F090W", "F115W", "F150W", "F200W", "F277W", "F356W", "F410M", "F444W")):
        w, t = F.curve(b)
        axf.fill_between(w, 0, t / t.max(), color=P.lighten(P.MUTED, 0.55), lw=0)
        axf.plot(w, t / t.max(), color=P.MUTED, lw=0.8)
        axf.text(F.pivot_um(b), 1.04 + 0.2 * (j % 2 if b in ("F090W", "F115W", "F410M", "F444W") else 0),
                 b, ha="center", va="bottom", fontsize=6.2, color=P.INK_SECONDARY)
    axf.set_ylim(0, 1.5)
    axf.set_yticks([])
    axf.set_ylabel("filters", labelpad=14)
    axf.set_xlabel("observed wavelength (μm)")
    axf.set_xlim(0.6, 5.2)
    P.caption(fig, "Model: f_λ ∝ λ^β with β = −2.3 (blue, dust-free young stars) cut off by "
              "intergalactic hydrogen (Inoue et al. 2014); bluer than Lyman-α almost no light gets "
              "through. The same galaxy at lower redshift is brighter and drops out of bluer filters. "
              "F200W straddles GS-z14-0's break; its measured flux falls below the model there, the "
              "sign of the damped absorption in Fig. 3. The neighbour 0.4\" away adds a little "
              "light to the bluest bands.", y=-0.01)
    return P.save(fig, _out("fig01_lyman_break"))


# --- 2. Record-holder spectra --------------------------------------------------------------

RECORD_SPECTRA = (
    # (name, spectrum id substring, label)
    ("MoM-z14", "mom-cos04", "MoM-z14 (DJA; CAPERS/MoM)"),
    ("GS-z14-0", "deepjwst_183348", "JADES-GS-z14-0 (JADES DR4)"),
    ("GS-z14-1", "deepjwst_20018044", "JADES-GS-z14-1 (JADES DR4)"),
    ("GS-z13-1-LA", "deepjwst_20013731", "JADES-GS-z13-1-LA (JADES DR4)"),
    ("GS-z13-0", "ultradeep_20128771", "JADES-GS-z13-0 (JADES DR4)"),
    ("GS-z12-0", "ultradeep_20096216", "JADES-GS-z12-0 (JADES DR4)"),
    ("GN-z11", "mediumhst_3991", "GN-z11 (JADES DR4)"),
)


def _line_z(name):
    """(z, short method) of the line redshift used in break_vs_lines, or None."""
    b = _json("break_vs_lines.json")
    for r in b["spectra"]:
        if r["name"] == name:
            m = r["z_line_method"]
            short = ("ALMA [O III] 88 μm" if "ALMA" in m else "our grating lines" if "this project" in m
                     else "emission lines")
            return r["z_line"], short
    return None


#: Literature redshifts that are not from a break fit, for the panels without a line z.
OTHER_Z_METHOD = {"GS-z13-1-LA": "Lyman-α emission + DLA model", "GS-z14-1": "break",
                  "GS-z13-0": "break"}


def fig_record_spectra():
    """Prism spectra of the redshift record holders with the break fits."""
    fits = _json("break_fits.json")
    arr = np.load(DER / "break_fits_models.npz")
    P.use_style()
    n = len(RECORD_SPECTRA)
    fig, axes = plt.subplots(n, 1, figsize=(7.2, 1.25 * n + 0.8), sharex=True,
                             gridspec_kw={"hspace": 0.12})
    fig.subplots_adjust(top=0.965, bottom=0.075)
    for ax, (name, sid, label) in zip(axes, RECORD_SPECTRA):
        f = next((x for x in fits if x["name"] == name and sid in str(x["spectrum"])), None)
        if f is None:
            ax.text(0.5, 0.5, f"{label}: spectrum not found", transform=ax.transAxes)
            continue
        i = f["index"]
        w, fl, er = arr[f"{i}:data_wave"], arr[f"{i}:data_fnu"], arr[f"{i}:data_err"]
        ok = np.isfinite(fl) & np.isfinite(er) & (er > 0)
        w, fl, er = w[ok], fl[ok], er[ok]
        ax.fill_between(w, fl - er, fl + er, step="mid", color=P.lighten(P.MUTED, 0.7), lw=0)
        ax.step(w, fl, where="mid", color=P.C_OURS, lw=0.6)
        mw, mm = arr[f"{i}:break_wave"], arr[f"{i}:break_model"]
        ax.plot(mw, mm, color=P.C_HALO, lw=1.4, label="break fit (IGM only)")
        zl = _line_z(name)
        zb = f["break_z"]
        if zl is not None:
            zl, zmeth = zl
        ytop = np.nanpercentile(fl[(w > 1.2 * 0.1216 * (1 + zb)) & (w < 3.5)], 97) if np.any(
            (w > 1.2 * 0.1216 * (1 + zb)) & (w < 3.5)) else np.nanmax(fl)
        ax.set_ylim(-0.7 * ytop, 2.4 * ytop)
        ax.axvline(0.121567 * (1 + zb), color=P.C_HALO, lw=0.8, ls="--")
        txt = f"{label}\nour break fit: z = {zb:.2f}"
        if zl is not None:
            ax.axvline(0.121567 * (1 + zl), color=P.C_CONFIRMED, lw=0.8, ls=":")
            txt += f"\n{zmeth}: z = {zl:.3f}"
        else:
            txt += f"\nliterature ({OTHER_Z_METHOD.get(name, 'break')}): z = {f['z_spec']:.2f}"
        ax.text(0.01, 0.95, txt, transform=ax.transAxes, ha="left", va="top", fontsize=6.8,
                color=P.INK, path_effects=P.halo(3), linespacing=1.25)
        ax.set_yticks([0])
        ax.tick_params(axis="y", labelsize=6.5)
        ax.grid(axis="y", visible=False)
    axes[-1].set_xlim(0.7, 5.3)
    axes[-1].set_xlabel("observed wavelength (μm)")
    fig.text(0.04, 0.5, "f$_ν$ (nJy, each panel scaled)", rotation=90, va="center", ha="center",
             color=P.INK_SECONDARY)
    axes[0].set_title("NIRSpec prism spectra of the redshift record holders")
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=P.C_OURS, lw=0.8, label="spectrum (±1σ shaded)"),
               Line2D([], [], color=P.C_HALO, lw=1.4, label="our break fit (aqua); dashed: its Lyman-α"),
               Line2D([], [], color=P.C_CONFIRMED, lw=0.8, ls=":", label="Lyman-α at the emission-line redshift")]
    fig.legend(handles=handles, loc="upper center", ncol=3, fontsize=7, bbox_to_anchor=(0.5, 0.024))
    la = next((x for x in fits if x["name"] == "GS-z13-1-LA" and x["source"] == "JADES DR4"), None)
    la_txt = (f" GS-z13-1-LA's Lyman-α emission line, which the model lacks, fills in the break and "
              f"pulls the fit blueward, to z = {la['break_z']:.2f} against the published 13.01."
              if la else "")
    P.caption(fig, "The break fit is a power law cut off by the mean intergalactic absorption "
              "(Inoue et al. 2014), convolved to the prism resolution, with z, β and the line-spread "
              "scale free. Damped absorption in and around the galaxies pushes the fitted break "
              "redward of the true Lyman-α (fig03)." + la_txt, y=-0.008)
    return P.save(fig, _out("fig02_record_spectra"))


# --- 3. Break redshift vs line redshift ----------------------------------------------------

def _synthetic_break_shift(z=11.0, lognhis=(19.0, 20.0, 20.5, 21.0, 21.5, 22.0, 22.5, 23.0)):
    """Apparent-break shift that an IGM-only fit reports for a noiseless prism spectrum
    (GS-z11-0's pixel grid, the prism's resolution) with a DLA of column N_HI at the
    galaxy's own redshift."""
    import breakfit as B
    import igm
    import spectra as S
    arr = np.load(DER / "break_fits_models.npz")
    fits = _json("break_fits.json")
    f = next(x for x in fits if x["name"] == "GS-z11-0" and "ultradeep" in str(x["spectrum"]))
    wave = arr[f"{f['index']}:data_wave"]
    fine = np.arange(wave.min() - 0.15, wave.max() + 0.15, 0.0005)
    L = B.lsf_matrix(wave, fine, 1.0)
    out = []
    for ln in lognhis:
        lam_a = fine * 1e4
        fnu = (fine / 2.0) ** -0.3 * igm.inoue14(lam_a, z) * igm.dla(lam_a, z, ln)
        data = 10.0 * (L @ fnu)
        sp = S.Spectrum(wave, data, np.full_like(wave, 0.2), "prism", "synthetic", "", {})
        r = B.fit(sp, z, model="break", dz=1.0, step=0.005)
        out.append(r.z_best - z)
    return np.array(lognhis), np.array(out)


def fig_break_vs_lines():
    b = _json("break_vs_lines.json")
    P.use_style()
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.8, 3.5), gridspec_kw={"wspace": 0.52})
    objs = b["objects"]
    zl = np.array([o["z_line"] for o in objs])
    dz = np.array([o["dz_break"] for o in objs])
    de = np.array([o["dz_break_err"] for o in objs])
    nh = np.array([o["lognhi_median"] for o in objs])
    a1.axhline(0, color=P.AXIS, lw=0.9)
    a1.axhline(b["dz_break_median"], color=P.C_OURS, lw=0.9, ls="--")
    a1.text(12.9, b["dz_break_median"] + 0.015, f"median +{b['dz_break_median']:.2f}",
            fontsize=7, color=P.INK_SECONDARY, va="bottom")
    cmap = matplotlib.colors.ListedColormap(P.SEQ_BLUE[2:])
    norm = matplotlib.colors.Normalize(19.0, 23.0)
    a1.errorbar(zl, dz, yerr=de, fmt="none", ecolor=P.MUTED, lw=0.8, zorder=1)
    sc = a1.scatter(zl, dz, c=nh, cmap=cmap, norm=norm, s=36, edgecolor=P.INK, lw=0.6, zorder=3)
    offsets = {"GS-z14-0": (-5, 6, "right"), "MoM-z14": (-5, 6, "right"), "Maisie's Galaxy": (4, -9, "left"),
               "GHZ9": (5, -2, "left")}
    for o in objs:
        if o["name"] in ("GS-z14-0", "MoM-z14", "GN-z11", "GS-z11-0", "Maisie's Galaxy", "GHZ2",
                         "MACS0647-JD", "GS-z12-0", "GHZ9"):
            dx, dy, ha = offsets.get(o["name"], (4, 5, "left"))
            a1.annotate(o["name"].replace("Maisie's Galaxy", "Maisie's"), (o["z_line"], o["dz_break"]),
                        xytext=(dx, dy), textcoords="offset points", fontsize=6.5, ha=ha,
                        color=P.INK_SECONDARY, path_effects=P.halo())
    a1.set_xlim(9.2, 14.8)
    a1.set_xlabel("redshift from emission lines (or ALMA [O III])")
    a1.set_ylabel("Δz = z(break fit) − z(lines)")
    a1.set_title("Lyman-break redshifts run high", fontsize=10)
    cb = fig.colorbar(sc, ax=a1, pad=0.02, fraction=0.05)
    cb.set_label("log N$_{HI}$ (cm$^{-2}$) at the line redshift", fontsize=7)
    cb.ax.tick_params(labelsize=7)
    # right: per spectrum, dz vs N_HI, with the expected shift of a DLA
    sp = [r for r in b["spectra"] if r["good"]]
    a2.scatter([r["dla_lognhi"] for r in sp], [r["dz_break"] for r in sp], s=14,
               color=P.C_OURS, alpha=0.75, lw=0,
               label=f"{len(sp)} prism spectra ({b['n_objects']} galaxies)")
    try:
        ln, shift = _synthetic_break_shift()
        a2.plot(ln, shift, color=P.C_HALO, lw=1.6, label="noiseless model spectrum at z = 11")
    except Exception as err:  # noqa: BLE001
        print("  (synthetic shift curve skipped:", err, ")")
    a2.axhline(0, color=P.AXIS, lw=0.9)
    a2.set_xlabel("log N$_{HI}$ fitted at the line redshift (cm$^{-2}$)")
    a2.set_ylabel("Δz (break − lines)")
    a2.set_title("…because of dense neutral gas", fontsize=10)
    a2.legend(loc="upper left", fontsize=7)
    P.caption(fig, f"{b['n_objects']} galaxies at z > 9.4 with a redshift from emission lines and "
              f"{b['n_spectra_good']} good prism fits (JADES DR4, DJA v4). A fit with intergalactic "
              f"absorption alone puts the break a median Δz = +{b['dz_break_median']:.2f} too far "
              f"red ({100 * b['frac_positive']:.0f}% of galaxies high), because dense neutral gas "
              "in and around the galaxy (a damped Lyman-α absorber, log N_HI ≳ 21) eats into the "
              "continuum redward of Lyman-α. Aqua: the shift such a fit makes on a noiseless model "
              "spectrum with a known column.", y=-0.03)
    return P.save(fig, _out("fig03_break_vs_lines"))


# --- 4. GN-z11's emission lines ------------------------------------------------------------

GNZ11_PANELS = (("Lya", "Lyman-α 1216"), ("NIV]1483,1486", "N IV] 1483,86"),
                ("CIV1548,1550", "C IV 1548,51"), ("HeII1640", "He II 1640"),
                ("NIII]1750", "N III] 1750"), ("CIII]1907,1909", "C III] 1907,09"),
                ("[OII]3726,3729", "[O II] 3726,29"), ("[NeIII]3869", "[Ne III] 3869"))


def _bunker_fluxes():
    import literature
    return literature.bunker2023_gnz11_fluxes()


def fig_gnz11():
    g = _json("gnz11_lines.json")
    arr = np.load(DER / "gnz11_line_models.npz")
    tier = "mediumhst-00003991"
    zs = g["z_sys"]
    P.use_style()
    fig = plt.figure(figsize=(7.4, 6.4))
    gs = fig.add_gridspec(3, 4, height_ratios=[1, 1, 1.25], hspace=0.55, wspace=0.3)
    for k, (line, label) in enumerate(GNZ11_PANELS):
        ax = fig.add_subplot(gs[k // 4, k % 4])
        keys = [f for f in arr.files if f.startswith(f"{tier}:{line}:") and f.endswith(":wave")]
        if not keys:
            ax.set_visible(False)
            continue
        key = keys[0][:-len(":wave")]
        w, d, e, m = (arr[f"{key}:{x}"] for x in ("wave", "data", "err", "model"))
        rest = w / (1 + zs) * 1e4
        ax.fill_between(rest, d - e, d + e, step="mid", color=P.lighten(P.MUTED, 0.6), lw=0)
        ax.step(rest, d, where="mid", color=P.C_OURS, lw=0.8)
        ax.plot(rest, m, color=P.C_HALO, lw=1.3)
        ax.set_title(f"{label}  ({key.split(':')[-1].upper()})", fontsize=7.5, loc="left")
        ax.tick_params(labelsize=6.5)
        ax.set_yticks([])
        ax.grid(axis="y", visible=False)
        if k // 4 == 1:
            ax.set_xlabel("rest wavelength (Å)", fontsize=7)
    # flux comparison with Bunker et al. 2023 (5-pixel grating extraction, same data)
    ax = fig.add_subplot(gs[2, :])
    bun = _bunker_fluxes()
    t3991 = g["tiers"][tier]["combined"]
    names = [k for k in t3991 if k in bun]
    y = np.arange(len(names))[::-1]
    for yi, k in zip(y, names):
        ours = t3991[k]
        bf, be = bun[k]
        if np.isfinite(bf):
            ax.errorbar(bf / 10, yi + 0.16, xerr=be / 10, fmt="o", ms=4.5, mfc="white",
                        mec=P.MUTED, ecolor=P.MUTED, lw=1, capsize=0)
        else:
            ax.errorbar(be / 10, yi + 0.16, xerr=0.25, xuplims=True, fmt="none", ecolor=P.MUTED,
                        color=P.MUTED)
        ax.errorbar(ours["flux"] / 10, yi - 0.16, xerr=ours["flux_err"] / 10, fmt="o", ms=4.5,
                    color=P.C_OURS, lw=1, capsize=0)
    ax.set_yticks(y)
    ax.set_yticklabels([k.replace("1483,1486", " 1483,86").replace("Lya", "Lyman-α")
                        .replace("CIV1548,1550", "CIV 1548,50 (net)") for k in names], fontsize=6.8)
    ax.set_xlabel("line flux (10$^{-19}$ erg s$^{-1}$ cm$^{-2}$)")
    ax.axvline(0, color=P.AXIS, lw=0.8, zorder=0)
    ax.set_xlim(left=-4)
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=P.C_OURS, label="this project (tier 3991 gratings)"),
                       Line2D([], [], marker="o", ls="", mfc="white", mec=P.MUTED,
                              label="Bunker et al. 2023 (same data, 5-pixel extraction)")],
              loc="lower right", fontsize=7)
    fig.suptitle(f"GN-z11: emission lines in the NIRSpec gratings, systemic z = {zs:.4f}",
                 x=0.02, ha="left", fontsize=10.5)
    P.caption(fig, "Top: JADES DR4 G140M/G235M/G395M spectra (5-pixel extraction) around each "
              "line, rest frame, with our Gaussian fits (aqua; multiplet ratios tied where fixed by "
              "atomic physics). The nitrogen lines N IV] and N III] are unusually strong for a "
              "galaxy, the puzzle Bunker et al. and Cameron et al. (2023) raised. Bottom: fluxes "
              "against Bunker et al.'s; C IV is emission plus absorption (a P Cygni profile), so "
              "the net is compared.", y=0.0)
    return P.save(fig, _out("fig04_gnz11_lines"))


# --- 5. Records and cosmic time -------------------------------------------------------------

def _record_table():
    import pandas as pd
    t = pd.read_csv(LIT / "redshift_record_history.csv")
    rows = []
    for _, r in t.iterrows():
        m = re.match(r"\s*([0-9.]+)", str(r["z"]))
        if not m:
            continue
        z = float(m.group(1))
        st = str(r["status"])
        kind = ("refuted" if ("UNCONFIRMED" in st or "PHOTOMETRIC" in st or "refut" in st.lower())
                and "refutes" not in st else "record" if st.startswith("record") else "other")
        if "refutes" in st or "superseded" in st:
            kind = "other"
        yr = pd.Timestamp(r["date"])
        rows.append({"year": yr.year + (yr.dayofyear - 0.5) / 365.25, "z": z, "object": r["object"],
                     "kind": kind, "status": st, "method": r["method"]})
    return rows


def fig_records():
    rows = _record_table()
    d3, p18 = COSMO, planck18()
    P.use_style()
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 3.6), gridspec_kw={"wspace": 0.62,
                                                                       "width_ratios": [1.35, 1]})
    rec = sorted([r for r in rows if r["kind"] == "record"], key=lambda r: r["year"])
    ys = [r["year"] for r in rec]
    zs = [r["z"] for r in rec]
    # staircase of the record
    best, stx, sty = 0, [], []
    for x, z in zip(ys, zs):
        if z > best:
            stx += [x, x]
            sty += [best if best else z, z]
            best = z
    stx.append(2026.95)
    sty.append(best)
    a1.plot(stx, sty, color=P.C_CONFIRMED, lw=1.2, drawstyle="default")
    a1.scatter(ys, zs, s=26, color=P.C_CONFIRMED, zorder=3, label="spectroscopic record")
    bad = [r for r in rows if r["kind"] == "refuted"]
    a1.scatter([r["year"] for r in bad], [r["z"] for r in bad], s=34, facecolor="white",
               edgecolor=P.C_INTERLOPER, lw=1.2, marker="D", zorder=3,
               label="claim later refuted or never confirmed")
    lab = {("GN-z11", "record"): ("GN-z11", (-34, 4)),
           ("JADES-GS-z13-0", "record"): ("GS-z13-0", (5, -12)),
           ("JADES-GS-z14-0", "record"): ("GS-z14-0", (-48, 2)),
           ("MoM-z14", "record"): ("MoM-z14", (-20, 7)),
           ("CEERS-93316", "refuted"): ("CEERS-93316 (z = 4.9)", (-100, -3)),
           ("HD1", "refuted"): ("HD1 (z = 4.0)", (-62, 3)),
           ("GHZ2 (GLASS-z12)", "refuted"): ("GHZ2 ALMA claim (true z = 12.34)", (-150, -3)),
           ("lensed galaxy behind Abell 1835", "refuted"): ("Abell 1835 claim", (6, -3)),
           ("UDFy-38135539 (HUDF-YD3)", "refuted"): ("UDFy-38135539", (-26, -11)),
           ("IOK-1", "record"): ("IOK-1", (-20, 6)),
           ("EGSY8p7 (EGSY-2008532660)", "record"): ("EGSY8p7", (5, -10))}
    done = set()
    for r in rows:
        k = (r["object"], r["kind"])
        if k in lab and k not in done:
            done.add(k)
            text, off = lab[k]
            a1.annotate(text, (r["year"], r["z"]), xytext=off, textcoords="offset points",
                        fontsize=6.4, color=P.INK_SECONDARY, path_effects=P.halo())
    a1.set_xlim(1995.5, 2027.2)
    a1.set_ylim(4, 17)
    a1.set_xlabel("year of the claim (arXiv)")
    a1.set_ylabel("redshift")
    a1.set_title("The galaxy redshift record", fontsize=10)
    a1.legend(loc="lower right", fontsize=6.8)
    sec = a1.secondary_yaxis("right", functions=(lambda z: np.interp(z, ZG, AGE),
                                                 lambda t: np.interp(t, AGE[::-1], ZG[::-1])))
    sec.set_ylabel("cosmic age (Myr)", fontsize=8)
    sec.set_yticks([250, 300, 400, 500, 700, 1000, 1500])
    # right: redshift -> time
    z = np.linspace(6, 25, 400)
    a2.plot(z, d3.age_myr(z), color=P.C_OURS, lw=1.6, label="D3 fit (this atlas)")
    a2.plot(z, p18.age_myr(z), color=P.MUTED, lw=1.2, ls="--", label="Planck 2018")
    marks = [("MoM-z14", 14.44, (8, -11)), ("GS-z14-0", 14.1796, (9, 3)),
             ("GS-z13-0", 13.20, (8, 4)), ("GN-z11", 10.6013, (8, 4))]
    for name, zz, off in marks:
        t = float(d3.age_myr(zz))
        a2.plot(zz, t, "o", ms=5, color=P.C_CONFIRMED, zorder=3)
        a2.annotate(f"{name}: {t:.0f} Myr", (zz, t), xytext=off, textcoords="offset points",
                    fontsize=6.6, color=P.INK_SECONDARY, path_effects=P.halo())
    a2.set_xlabel("redshift z")
    a2.set_ylabel("age of the universe (Myr)")
    a2.set_yscale("log")
    a2.set_yticks([100, 200, 300, 500, 1000])
    a2.set_yticklabels(["100", "200", "300", "500", "1000"])
    a2.set_title("Redshift → cosmic time", fontsize=10)
    a2.legend(loc="upper right", fontsize=7)
    P.caption(fig, "Left: records from the literature compilation (literature/redshift_record_"
              "history.csv). Right: age t(z) = ∫ dz / [(1+z) H(z)] with D3's Planck fit "
              f"(H0 = {d3.H0:.2f}); at z ~ 14 the two cosmologies differ by < 1%.", y=-0.03)
    return P.save(fig, _out("fig05_records_and_time"))


ZG = np.linspace(0.0, 40.0, 4001)
AGE = COSMO.age_myr(ZG)


# --- 6. Colour-colour selection ------------------------------------------------------------

def fig_colour_colour():
    import catalog as K
    import completeness as CM
    import selection as S
    import targets as T
    P.use_style()
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 3.2), gridspec_kw={"wspace": 0.32})
    grid = CM.band_ratio_grid()
    specz = S.dr4_specz()
    sel = _json("selection.json")
    bds = [t for t in T.load_targets() if t["kind"] == "brown dwarf"]
    for ax, kind in zip(axes, S.ORDER):
        d = S.DROPOUTS[kind]
        x_all, y_all, xs, ys, xh, yh, xl, yl, xb, yb = ([] for _ in range(10))
        for field in C.FIELDS:
            cat = K.catalog(field)
            arrays = S.catalogue_arrays(cat)
            m = S.apply_cuts(*arrays, np.asarray(cat.col("FLAG_BN")), kind)
            c = m["criteria"]
            base = c["covered"] & c["detected"] & c["all_red_snr2"]
            brk, slp = m["break_colour"], m["slope_colour"]
            x_all.append(slp[base])
            y_all.append(brk[base])
            ids = np.asarray(cat["ID"])
            chosen = {o["id"] for o in sel["fields"][field]["objects"][kind]}
            pick = np.isin(ids, list(chosen))
            xs.append(slp[pick])
            ys.append(brk[pick])
            for (f, i), info in specz.items():
                if f != field:
                    continue
                j = np.searchsorted(ids, i)
                if j >= ids.size or ids[j] != i or not base[j]:
                    continue
                if info["z_spec"] >= d["z_lim"] + 0.5:
                    xh.append(slp[j]); yh.append(brk[j])
                elif info["z_spec"] < 7 and info.get("flag") in ("A", "B"):
                    xl.append(slp[j]); yl.append(brk[j])
            for t in bds:
                row, sep = _nearest_row(cat, t["ra"], t["dec"])
                if row is not None and sep < 0.3:
                    xb.append(slp[row]); yb.append(brk[row])
        xa, ya = np.concatenate(x_all), np.concatenate(y_all)
        ok = np.isfinite(xa) & np.isfinite(ya)
        ax.hexbin(xa[ok], ya[ok], gridsize=55, extent=(-1.5, 2.5, -1.5, 4.5), bins="log",
                  cmap=matplotlib.colors.ListedColormap(["#e9e8e3", "#d6d5ce", "#bebdb5", "#a3a29a",
                                                         "#87867f"]),
                  mincnt=1, lw=0, zorder=0)
        ax.scatter(xl, yl, s=3, color=P.C_INTERLOPER, lw=0, alpha=0.35, zorder=1,
                   label="spectroscopic z < 7 (JADES DR4)")
        ax.scatter(np.concatenate(xs), np.concatenate(ys), s=7, color=P.INK_SECONDARY, lw=0,
                   zorder=2, label="our selected candidates")
        ax.scatter(xh, yh, s=22, color=P.C_CONFIRMED, edgecolor="white", lw=0.5, zorder=4,
                   label="spectroscopic z inside the window")
        if xb:
            ax.scatter(xb, yb, s=40, marker="*", color=P.C_INTERLOPER, edgecolor=P.INK, lw=0.4,
                       zorder=5, label="brown dwarfs")
        # selection box
        sx = np.array([-1.5, d["slope_max"], d["slope_max"]])
        ax.plot([-1.5, d["break_min"] - d["break_min"], d["slope_max"], d["slope_max"]],
                [d["break_min"], d["break_min"], d["slope_max"] + d["break_min"], 4.5],
                color=P.INK, lw=1.0)
        del sx
        # model track: beta = -2.3 star-forming galaxy through the IGM
        bi = int(np.argmin(np.abs(grid["beta"] + 2.3)))
        bands = list(grid["bands"])
        r = {b: grid["ratio"][bands.index(b), :, bi] for b in (d["drop"], d["red1"], d["red2"])}
        with np.errstate(divide="ignore", invalid="ignore"):
            br = -2.5 * np.log10(np.maximum(r[d["drop"]], 1e-6) / r[d["red1"]])
            sl = -2.5 * np.log10(r[d["red1"]] / r[d["red2"]])
        zz = grid["z"]
        lo, hi = {"F115W": (7.0, 12.5), "F150W": (10.0, 16.5), "F200W": (14.0, 21.0)}[kind]
        mk = (zz >= lo) & (zz <= hi) & (br < 4.5)
        ax.plot(sl[mk], br[mk], color=P.C_CONFIRMED, lw=1.4, zorder=3)
        for zt in np.arange(np.ceil(lo), hi + 0.01, 1.0):
            j = int(np.argmin(np.abs(zz - zt)))
            if br[j] < 4.4:
                ax.plot(sl[j], br[j], "o", ms=2.5, color=P.C_CONFIRMED, zorder=3)
                if zt % 2 == 0:
                    ax.annotate(f"z={zt:.0f}", (sl[j], br[j]), xytext=(4, -2), textcoords="offset points",
                                fontsize=6, color=P.C_CONFIRMED, path_effects=P.halo())
        ax.set_xlim(-1.5, 2.5)
        ax.set_ylim(-1.5, 4.5)
        ax.set_xlabel(f"{d['red1']} − {d['red2']}")
        ax.set_ylabel(f"{d['drop']} − {d['red1']}")
        ax.set_title(WINDOW_LABEL[kind], fontsize=9)
    h, l = axes[0].get_legend_handles_labels()
    if xb:
        pass
    hb, lb = axes[1].get_legend_handles_labels()
    for hh, ll in zip(hb, lb):
        if ll not in l:
            h.append(hh)
            l.append(ll)
    fig.legend(h, l, loc="lower center", ncol=4, fontsize=7, markerscale=1.6,
               bbox_to_anchor=(0.5, -0.07), handletextpad=0.3)
    P.caption(fig, "Break colour (dropout band minus the next band) against the slope redward of "
              "the break, for every JADES DR5 source detected redward of the break (grey density). "
              "Black lines: Whitler et al. (2025)'s box; blue curve: a β = −2.3 galaxy moving through "
              "the window. Dropout-band fluxes below 1σ are set to 1σ, so many breaks are lower limits.",
              y=-0.13)
    return P.save(fig, _out("fig06_colour_colour"))


# --- 7. Photometric vs spectroscopic redshifts ---------------------------------------------

def fig_photoz():
    import selection as S
    P.use_style()
    pairs = S.photoz_specz_pairs()
    zs_all, za_all, insel = pairs["z_spec"], pairs["z_phot"], pairs["in_sample"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.5), gridspec_kw={"wspace": 0.3,
                                                                       "width_ratios": [1.3, 1]})
    a1.plot([0, 16], [0, 16], color=P.AXIS, lw=0.9)
    a1.scatter(zs_all[~insel], za_all[~insel], s=4, color=P.C_CANDIDATE, lw=0, alpha=0.5,
               label=f"all JADES DR4 spectra ({(~insel).sum()})")
    a1.scatter(zs_all[insel], za_all[insel], s=18, color=P.C_CONFIRMED, edgecolor="white", lw=0.4,
               label=f"in our dropout samples ({insel.sum()})")
    a1.set_xlim(0, 15)
    a1.set_ylim(0, 15)
    a1.set_xlabel("spectroscopic redshift (JADES DR4)")
    a1.set_ylabel("photometric redshift (DR5 EAZY z_a)")
    a1.set_title("JADES photometric redshifts", fontsize=10)
    a1.legend(loc="upper left", fontsize=7)
    hi = zs_all > 8
    d = (za_all[hi] - zs_all[hi]) / (1 + zs_all[hi])
    a2.hist(d, bins=np.arange(-0.3, 0.31, 0.02), color=P.C_CONFIRMED, alpha=0.85)
    st = S.photoz_stats(pairs, 8.0)
    med, nmad = st["median"], st["nmad"]
    a2.axvline(0, color=P.AXIS, lw=0.9)
    a2.axvline(med, color=P.INK, lw=1, ls="--")
    a2.set_xlabel("(z_phot − z_spec) / (1 + z_spec)")
    a2.set_ylabel("galaxies with z_spec > 8")
    a2.set_title("At z > 8", fontsize=10)
    a2.text(0.97, 0.95, f"N = {hi.sum()}\nmedian {med:+.3f}\nσ_NMAD {nmad:.3f}\n"
            f"catastrophic (>0.15): {np.mean(np.abs(d) > 0.15) * 100:.0f}%",
            transform=a2.transAxes, va="top", ha="right", fontsize=7.2, color=P.INK)
    P.caption(fig, "EAZY photometric redshifts from JADES DR5 (0.1\" apertures, Hainline et al. "
              "templates) against DR4 NIRSpec redshifts (flags A–C). At z > 8 the photometric "
              "redshifts run slightly high: the break of a galaxy with damped absorption or weak "
              "Lyman-α looks redder than the template's.", y=-0.03)
    return P.save(fig, _out("fig07_photoz_vs_specz"))


# --- 8. Completeness -----------------------------------------------------------------------

def fig_completeness():
    import completeness as CM
    import selection as S
    P.use_style()
    fig, axes = plt.subplots(2, 3, figsize=(7.6, 5.0), gridspec_kw={"hspace": 0.45, "wspace": 0.3,
                                                                    "height_ratios": [1.2, 1]})
    gs_, gn_ = CM.load("goods-s"), CM.load("goods-n")
    old = {f: dict(np.load(DER / f"completeness_pointsource_{f}.npz")) for f in C.FIELDS} \
        if (DER / "completeness_pointsource_goods-s.npz").exists() else None
    ze, me = gs_["z_edges"], gs_["m_edges"]
    zc, mc = 0.5 * (ze[1:] + ze[:-1]), 0.5 * (me[1:] + me[:-1])
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("seq", P.SEQ_BLUE)
    for k, kind in enumerate(S.ORDER):
        ax = axes[0, k]
        c = gs_[f"{kind}_c"]
        im = ax.pcolormesh(mc, zc, c, cmap=cmap, vmin=0, vmax=1, shading="auto", rasterized=True)
        cs = ax.contour(mc, zc, gn_[f"{kind}_c"], levels=[0.5], colors=[P.C_INTERLOPER],
                        linewidths=1.0)
        ax.contour(mc, zc, c, levels=[0.5], colors=[P.INK], linewidths=1.0)
        del cs
        ax.set_xlim(-22.5, -16.5)
        ax.set_ylim({"F115W": (7.5, 13), "F150W": (10.5, 17), "F200W": (14, 23)}[kind])
        ax.set_title(WINDOW_LABEL[kind], fontsize=9)
        ax.set_xlabel("M$_{UV}$ (total)", fontsize=8)
        if k == 0:
            ax.set_ylabel("redshift")
        ax.grid(False)
        ax2 = axes[1, k]
        v = gs_[f"{kind}_veff"] + gn_[f"{kind}_veff"]
        ax2.plot(mc, v / 1e5, color=P.C_OURS, lw=1.6, label="measured sizes")
        if old is not None:
            vo = old["goods-s"][f"{kind}_veff"] + old["goods-n"][f"{kind}_veff"]
            ax2.plot(mc, vo / 1e5, color=P.MUTED, lw=1.2, ls="--", label="point sources")
        ax2.set_xlim(-22.5, -16.5)
        ax2.set_ylim(0, None)
        ax2.set_xlabel("M$_{UV}$ (total)", fontsize=8)
        if k == 0:
            ax2.set_ylabel("V$_{eff}$ (10$^5$ Mpc$^3$)")
            ax2.legend(loc="lower left", fontsize=6.5, handlelength=1.6)
    cb = fig.colorbar(im, ax=axes[0, :], fraction=0.025, pad=0.015)
    cb.set_label("fraction recovered (GOODS-S)", fontsize=7.5)
    cb.ax.tick_params(labelsize=7)
    P.caption(fig, "Top: injection-recovery completeness for GOODS-S (black: 50%; orange: GOODS-N's "
              "50%, which is shallower). 2 million mock galaxies per field are given each cell's "
              "noise and the measured aperture losses, then put through the same cuts as the data. "
              "Bottom: the effective volume of both fields together, for galaxies with the measured "
              "sizes and if every galaxy were a point source.", y=-0.01)
    return P.save(fig, _out("fig08_completeness"))


# --- 9. The UV luminosity function -----------------------------------------------------------

PANELS = (("F115W", (9.0, 11.5), 10.0), ("F150W", (11.5, 15.0), 13.0), ("F200W", (15.0, 26.0), 16.0))


def _lit_binned():
    import literature
    return literature.lf_binned()


def _model_band(z_target, muv):
    """Range of the dust-attenuated pre-JWST predictions nearest z_target (per model)."""
    import pandas as pd
    import halo as H
    m = pd.read_csv(LIT / "lf_models_prejwst.csv")
    curves = []
    for key, g in m.groupby("model_key"):
        zs = sorted({float(z) for z in g.z if str(z) != "formula"})
        if not zs:
            continue
        zb = min(zs, key=lambda z: abs(z - z_target))
        if abs(zb - z_target) > 1.0:
            continue
        gz = g[g.z.astype(str) == (str(int(zb)) if zb == int(zb) else str(zb))]
        dust_ok = gz.dust.astype(str).str.contains("attenuated")
        if not dust_ok.any():
            continue
        gz = gz[dust_ok]
        bn = gz[gz.kind == "binned"].sort_values("muv")
        if len(bn) >= 3:
            curves.append(np.interp(muv, bn.muv, np.log10(bn.phi), left=np.nan, right=np.nan))
            continue
        ft = gz[gz.kind == "fit"]
        if ft.empty:
            continue
        form = str(ft.form.iloc[0])
        p = dict(zip(ft.parameter, ft.value.astype(float)))
        if "Schechter" in form and "modified" not in form and "M_star" in p:
            if "phi_star" in p:
                ps = p["phi_star"]
            elif "log10_phi_star" in p:
                ps = 10 ** p["log10_phi_star"]
            elif "log_phi_star_printed" in p:
                ps = np.exp(p["log_phi_star_printed"])           # natural log (README_models)
            else:
                continue
            curves.append(np.log10(H.schechter_mag(muv, p["M_star"], ps, p["alpha"])))
    if not curves:
        return None
    c = np.array(curves)
    nok = np.isfinite(c).sum(axis=0)
    with np.errstate(all="ignore"):
        lo, hi = np.nanmin(c, axis=0), np.nanmax(c, axis=0)
    lo[nok < 2] = np.nan
    hi[nok < 2] = np.nan
    return lo, hi, len(curves)


def fig_uvlf():
    import halo as H
    lf = _json("lf.json")
    lfp = _json("lf_pointsource.json") if (DER / "lf_pointsource.json").exists() else None
    lit = _lit_binned()
    P.use_style()
    fig, axes = plt.subplots(1, 3, figsize=(7.8, 3.9), sharey=True, gridspec_kw={"wspace": 0.06})
    muv = np.linspace(-23, -16, 141)
    lf8, _, z8 = H.bouwens21_lf("z~8")
    em = H.MatchedEfficiency(z8, lf8)
    eb = H.calibrate_eps(z8, -20.0, float(lf8(np.array([-20.0]))[0]), sigma_uv=H.SIGMA_UV_BURSTY)
    nmods = []
    for ax, (kind, (zlo, zhi), zmod) in zip(axes, PANELS):
        b = lf["bins"][kind]
        zmed = b["z_median"]
        band = _model_band(zmod, muv)
        nmods.append(band[2] if band is not None else 0)
        if band is not None:
            lo, hi, nmod = band
            ok = np.isfinite(lo) & np.isfinite(hi)
            ax.fill_between(muv[ok], 10 ** lo[ok], 10 ** hi[ok], color=P.lighten(P.C_PREJWST, 0.7),
                            lw=0, zorder=0, label=f"pre-JWST predictions, z = {zmod:g} ({nmod} models)")
        zh = zmed if kind != "F200W" else 17.0
        ax.plot(muv, H.lf_model(muv, zh, em), color=P.C_HALO, lw=1.6, zorder=2,
                label="halo model: ε(M$_h$) fixed at z ≈ 8")
        ax.plot(muv, H.lf_model(muv, zh, eb, H.SIGMA_UV_BURSTY), color=P.C_HALO, lw=1.2, ls="--",
                zorder=2, label="… with 1 mag bursty scatter")
        ax.plot(muv, H.lf_model(muv, zh, 1.0), color=P.C_HALO, lw=1.0, ls=":", zorder=2,
                label="ceiling: ε = 1")
        # literature
        sub = lit[(lit.zc >= zlo) & (lit.zc < zhi)]
        for key, g in sub.groupby("paper_key"):
            col = {"donnan2024": P.C_DONNAN, "finkelstein2024": P.C_FINKELSTEIN}.get(key, P.C_OTHER)
            zord = 3 if col != P.C_OTHER else 1
            for zl, gg in g.groupby("z_label"):
                det = gg[gg.limit_type.isna() | (gg.limit_type == "lower")]
                up = gg[gg.limit_type == "upper"]
                ph = det.phi.to_numpy(float)
                ax.errorbar(det.muv.to_numpy(float), ph,
                            yerr=[np.minimum(det.phi_err_lo.fillna(0).to_numpy(float), 0.9 * ph),
                                  det.phi_err_up.fillna(0).to_numpy(float)],
                            fmt="s" if col != P.C_OTHER else "o", ms=3.4 if col != P.C_OTHER else 2.6,
                            color=col, mfc=col if col != P.C_OTHER else "white", lw=0.8, capsize=0,
                            zorder=zord, alpha=1 if col != P.C_OTHER else 0.8)
                if len(up):
                    ax.errorbar(up.muv.to_numpy(float), up.phi.to_numpy(float),
                                yerr=0.4 * up.phi.to_numpy(float), uplims=True, fmt="none",
                                ecolor=col, lw=0.8, zorder=zord, alpha=0.8)
        # ours
        m = np.array(b["m_centres"])
        n = np.array(b["n"])
        phi = np.array(b["phi"])
        use = np.array(b["used"])
        el, eu = np.array(b["phi_err_lo"]), np.array(b["phi_err_up"])
        det = use & (n > 0)
        if kind != "F200W":
            ax.errorbar(m[det], phi[det], yerr=[np.minimum(el[det], 0.95 * phi[det]), eu[det]],
                        fmt="o", ms=5.5, color=P.C_OURS, lw=1.3, capsize=0, zorder=5,
                        label=f"this project (z ≈ {zmed:.1f})")
            if lfp is not None:
                bp = lfp["bins"][kind]
                mp, pp, up_ = np.array(bp["m_centres"]), np.array(bp["phi"]), np.array(bp["used"])
                dp = up_ & (np.array(bp["n"]) > 0)
                ax.plot(mp[dp], pp[dp], "o", ms=4, mfc="none", mec=P.C_OURS, mew=0.8, zorder=4,
                        label="same, if galaxies were point sources")
            empty = use & (n == 0) & (m < m[det].min() if det.any() else True)
            lims = np.array(b["phi_err_up"])[empty]
            ax.errorbar(m[empty], lims, yerr=0.4 * lims, uplims=True, fmt="none", ecolor=P.C_OURS,
                        lw=1.1, zorder=5)
        else:
            # six candidates, judged spurious or interlopers: show the limit if none is real
            lim = np.array(b["upper_limit_1obj"]) * 1.841
            keep = use & (m > -21.6)
            ax.errorbar(m[keep], lim[keep], yerr=0.4 * lim[keep], uplims=True, fmt="none",
                        ecolor=P.C_OURS, lw=1.1, zorder=5, label="this project: 1σ limit, no real "
                        "candidate")
            ax.plot(m[det], phi[det], "D", ms=4.5, mfc="none", mec=P.C_OURS, mew=1.0, zorder=5,
                    label="if all 6 candidates were real")
        ax.set_yscale("log")
        ax.set_xlim(-22.6, -17.0)
        ax.set_ylim(1e-8, 3e-3)
        ax.set_xlabel("M$_{UV}$")
        ttl = {"F115W": "z ≈ 9–11.5", "F150W": "z ≈ 11.5–15", "F200W": "z ≈ 15–25"}[kind]
        ax.set_title(f"{ttl} · {WINDOW_LABEL[kind]}", fontsize=8.2, pad=13)
        ax.text(0.5, 1.012, f"our sample: median z = {zmed:.1f}", transform=ax.transAxes,
                ha="center", va="bottom", fontsize=6.8, color=P.INK_SECONDARY)
    axes[0].set_ylabel("φ (Mpc$^{-3}$ mag$^{-1}$)")
    # one legend for everything, below
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    blank = Line2D([], [], ls="", label=" ")
    hs = [Line2D([], [], marker="o", ls="", color=P.C_OURS, ms=5, label="this project (JADES DR5)"),
          Line2D([], [], marker="o", ls="", mfc="none", mec=P.C_OURS, ms=4, label="… point-source assumption"),
          Line2D([], [], marker="D", ls="", mfc="none", mec=P.C_OURS, ms=4,
                 label="… F200W: if all 6 candidates were real"),
          blank,
          Line2D([], [], marker="s", ls="", color=P.C_DONNAN, ms=4, label="Donnan et al. 2024"),
          Line2D([], [], marker="s", ls="", color=P.C_FINKELSTEIN, ms=4, label="Finkelstein et al. 2024"),
          Line2D([], [], marker="o", ls="", mfc="white", mec=P.C_OTHER, ms=4, label="other JWST studies"),
          Patch(color=P.lighten(P.C_PREJWST, 0.7), label="pre-JWST models (range)"),
          Line2D([], [], color=P.C_HALO, lw=1.6, label="halo model, ε(M$_h$) from z ≈ 8"),
          Line2D([], [], color=P.C_HALO, lw=1.2, ls="--", label="… + 1 mag bursty scatter"),
          Line2D([], [], color=P.C_HALO, lw=1.0, ls=":", label="… ceiling ε = 1"),
          blank]
    fig.legend(handles=hs, loc="lower center", ncol=3, fontsize=6.8, bbox_to_anchor=(0.5, -0.17))
    fig.suptitle("The rest-UV luminosity function at z ≈ 10, 13 and 15+", x=0.02, ha="left",
                 fontsize=10.5, y=1.04)
    P.caption(fig, "Errors: Poisson (Gehrels) and cosmic variance. Literature: binned values from "
              f"{lit.paper_key.nunique()} JWST papers (literature/lf_jwst_binned.csv; arrows are upper "
              f"limits). Pre-JWST band: range of the dust-attenuated predictions at the nearest tabulated "
              f"z ({nmods[0]}, {nmods[1]} and {nmods[2]} papers; simulations and empirical models). Halo model (aqua): halos from the Yung et al. 2024 mass function convert a fixed "
              "fraction of their accreted gas into stars, calibrated on Bouwens et al. 2021 at z ≈ 8.",
              y=-0.21)
    return P.save(fig, _out("fig09_uv_luminosity_function"))


# --- 10. Deep field and filmstrips ---------------------------------------------------------

def _stamp_index():
    return json.loads((C.RAW_DIR / "mosaics" / "stamps_index.json").read_text())


def _field_dropouts(field: str):
    """All selected dropouts of a field: (window, id, ra, dec, z_a)."""
    import selection as S
    objs = json.loads(S.SELECTION_JSON.read_text())["fields"][field]["objects"]
    return [(k, o["id"], o["ra"], o["dec"], o["z_a"]) for k in ("F115W", "F150W", "F200W")
            for o in objs[k]]


def _offsets(ra, dec, ra0, dec0):
    """(east, north) offsets in arcsec, flat-sky (fine over 2')."""
    return ((np.asarray(ra) - ra0) * np.cos(np.radians(dec0)) * 3600,
            (np.asarray(dec) - dec0) * 3600)


def _north_up_east_left(w) -> None:
    pc = w.wcs.get_pc() * w.wcs.cdelt[:, None]
    assert pc[0, 0] < 0 < pc[1, 1] and abs(pc[0, 1]) < 1e-12 and abs(pc[1, 0]) < 1e-12, pc


def fig_deep_field():
    import cutouts as CU
    imgs, meta = CU.load_deep_field()
    P.use_style()
    rgb = CU.composite(imgs, noise_mult=2.0, sat_percentile=99.97)
    m0 = meta["F277W"]
    w = CU.deep_field_wcs(m0)
    _north_up_east_left(w)            # so pixel x grows westward: east is on the left
    ny, nx = rgb.shape[:2]
    pix = 0.03 * m0["bin"]
    ra0, dec0 = CU.DEEP_FIELD["ra"], CU.DEEP_FIELD["dec"]
    x0, y0 = w.all_world2pix([[ra0, dec0]], 0)[0]
    # axes in arcsec east of GS-z14-0 (x, increasing to the left) and north (y)
    ext = [(x0 + 0.5) * pix, (x0 - nx + 0.5) * pix, (-0.5 - y0) * pix, (ny - 0.5 - y0) * pix]
    fig = plt.figure(figsize=(7.4, 5.2))
    ax = fig.add_axes([0.0, 0.02, 0.66, 0.90])
    ax.imshow(rgb, origin="lower", extent=ext, interpolation="nearest")
    ax.set_xlim(ext[0], ext[1])
    ax.set_ylim(ext[2], ext[3])
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)
    half = 0.5 * min(nx, ny) * pix - 2.5
    # our dropout candidates (squares), drawn first so that the circle labels can avoid them
    sq = {"F115W": "#9ec5f4", "F150W": "white", "F200W": "#f6a585"}
    n_sq = {}
    squares = []
    for kind, oid, ra, dec, za in _field_dropouts("goods-s"):
        e, n = _offsets(ra, dec, ra0, dec0)
        if max(abs(e), abs(n)) > half:
            continue
        n_sq[kind] = n_sq.get(kind, 0) + 1
        squares.append(ax.add_patch(plt.Rectangle((e - 1.3, n - 1.3), 2.6, 2.6, fill=False,
                                                  color=sq[kind], lw=0.9)))
        if oid == 64101:
            ax.annotate(f"F150W dropout\nphoto-z {za:.1f}", (e + 1.3, n), xytext=(-4, 0),
                        textcoords="offset points", ha="right", va="center", fontsize=6.5,
                        color="white", path_effects=P.halo(2.2, "black"))
    # spectroscopically confirmed galaxies (circles, labelled with z)
    from targets import load_targets
    renderer = fig.canvas.get_renderer()
    for t in load_targets():
        if t["kind"] != "galaxy" or not (t["z_lit"] or 0) > 9:
            continue
        e, n = _offsets(t["ra"], t["dec"], ra0, dec0)
        if max(abs(e), abs(n)) > half:
            continue
        ax.add_patch(plt.Circle((e, n), 2.2, fill=False, color="white", lw=1.0))
        lab = f"GS-z14-0, z = {t['z_lit']:.2f}" if t["key"] == "gs_z14_0" else f"z = {t['z_lit']:.2f}"
        an = ax.annotate(lab, (e, n), xytext=(-9, 12), textcoords="offset points", fontsize=7.5,
                         color="white", ha="left", path_effects=P.halo(2.2, "black"))
        box = an.get_window_extent(renderer).expanded(1.05, 1.2)
        if any(box.overlaps(r.get_window_extent(renderer)) for r in squares):
            an.set_horizontalalignment("right")      # mirror the label to the circle's other side
            an.xyann = (9, 12)
    kpc10 = 10.0 / float(COSMO.arcsec_per_kpc_proper(14.18))
    ax.plot([-40, -50], [-54, -54], color="white", lw=2, solid_capstyle="butt")
    ax.text(-45, -55.5, f"10″ = {kpc10:.0f} kpc at z = 14.2", color="white", ha="center", va="top",
            fontsize=6.5, path_effects=P.halo(2, "black"))
    ax.text(57, 57, "N ↑  E ←", color="white", fontsize=7, va="top", ha="left",
            path_effects=P.halo(2, "black"))
    fig.text(0.01, 0.975, "2′ × 2′ of the JADES deep field around JADES-GS-z14-0", fontsize=10.5,
             fontweight="bold", color=P.INK, va="top")
    # zoom: the full-resolution 3" stamp
    st = {b: CU.load_stamp("gs_z14_0", b) for b in C.STAMP_BANDS}
    st = {b: a for b, a in st.items() if a is not None}
    axz = fig.add_axes([0.685, 0.50, 0.30, 0.40])
    z_rgb = CU.composite(st, noise_mult=2.0, sat_percentile=99.8)
    axz.imshow(z_rgb, origin="lower", extent=[1.5, -1.5, -1.5, 1.5], interpolation="nearest")
    axz.set_xlim(1.5, -1.5)
    axz.set_xticks([])
    axz.set_yticks([])
    axz.grid(False)
    axz.set_title("zoom: 3″ around GS-z14-0", fontsize=8, loc="left")
    for (e, n), lab, xy in (((0.0, 0.0), "GS-z14-0\nz = 14.18", (-0.55, 0.95)),
                            ((0.353, 0.029), "neighbour\nz = 3.48", (1.35, 0.95))):
        axz.annotate(lab, (e, n), xytext=xy, textcoords="data", fontsize=7, color="white",
                     ha="left", va="center", path_effects=P.halo(2, "black"),
                     arrowprops={"arrowstyle": "-", "color": "white", "lw": 0.8, "shrinkB": 3})
    axt = fig.add_axes([0.685, 0.02, 0.30, 0.42])
    axt.axis("off")
    txt = ("Colours: blue = F090W + F115W, green = F150W + F200W, red = F277W + F356W + F444W, "
           "each in f_ν, so a source with a flat spectrum looks white (Lupton et al. 2004 "
           "stretch, as in G1).\n\n"
           "A galaxy at z = 14 emits nothing we can see blueward of 1216 Å × 15.2 = 1.85 μm, so it "
           "shows only in the red channel.\n\n"
           "Circles: galaxies with spectroscopic z > 9. Squares: our dropout candidates, "
           f"{n_sq.get('F115W', 0)} at z ≈ 9–12 (blue) and {n_sq.get('F150W', 0)} at z ≈ 12–16 "
           "(white). "
           "GS-z14-0 itself fails our automated cuts: its neighbour adds a 2.2σ signal in F115W. "
           "Faint diagonal bands are seams where the exposure depth changes.")
    axt.text(0, 1, txt, va="top", fontsize=6.8, color=P.INK_SECONDARY, wrap=True,
             transform=axt.transAxes)
    return P.save(fig, _out("fig10_deep_field"))


#: (stamp key, label, note, kind) for the filmstrips; z from targets.load_targets
FILM_ROWS = (("gs_z14_0", "GS-z14-0", "z = 14.18 ([O III], ALMA)", "confirmed"),
             ("gs_z14_1", "GS-z14-1", "z = 13.86", "confirmed"),
             ("gs_z13_0", "GS-z13-0", "z = 13.2 (break)", "confirmed"),
             ("gs_z13_1_la", "GS-z13-1-LA", "z = 13.01 (Lyα)", "confirmed"),
             ("gs_z12_0", "GS-z12-0", "z = 12.48", "confirmed"),
             ("gs_z11_0", "GS-z11-0", "z = 11.12", "confirmed"),
             ("gn_z11", "GN-z11", "z = 10.60", "confirmed"),
             ("goods-s_386437", "candidate 386437", "photo-z 18.4", "candidate"),
             ("goods-s_406681", "candidate 406681", "photo-z 19.6", "candidate"),
             ("goods-n_1200210", "candidate 1200210", "best-fit z = 4.2", "candidate"),
             ("jades_gs_bd_5_jades_dr5_190413", "JADES-GS-BD-5", "brown dwarf", "star"))


def fig_filmstrips():
    import cutouts as CU
    idx = _stamp_index()
    keys = {v["key"] for v in idx.values()}
    rows = [r for r in FILM_ROWS if r[0] in keys]
    missing = [r[0] for r in FILM_ROWS if r[0] not in keys]
    if missing:
        print("  filmstrips: no stamps for", missing)
    bands = list(C.STAMP_BANDS)
    P.use_style()
    nr, nc = len(rows), len(bands) + 1
    s, gap, left, right, top, bottom = 0.74, 0.035, 1.75, 0.08, 0.74, 0.95
    W = left + nc * s + (nc - 1) * gap + right
    H = top + nr * s + (nr - 1) * gap + bottom
    fig = plt.figure(figsize=(W, H))
    axes = np.empty((nr, nc), dtype=object)
    for i in range(nr):
        for j in range(nc):
            x = (left + j * (s + gap)) / W
            y = 1 - (top + (i + 1) * s + i * gap) / H
            axes[i, j] = fig.add_axes([x, y, s / W, s / H])
    tick = dict(color=P.C_CONFIRMED, lw=1.0, solid_capstyle="butt")
    for i, (key, name, note, kind) in enumerate(rows):
        st = {b: CU.load_stamp(key, b) for b in bands}
        n = next(a.shape[0] for a in st.values() if a is not None)
        c = n // 2
        red = [st[b] for b in ("F277W", "F356W", "F444W") if st[b] is not None]
        core = max(np.nanpercentile(a[c - 8:c + 9, c - 8:c + 9], 99) for a in red)
        for j, b in enumerate(bands):
            ax = axes[i, j]
            a = st[b]
            if a is not None:
                sig = CU.robust_sigma(a)
                ax.imshow(-np.clip(a, -2 * sig, core), origin="lower", cmap="gray",
                          vmin=-core, vmax=2 * sig, interpolation="nearest",
                          extent=[1.5, -1.5, -1.5, 1.5])
        ok = {b: a for b, a in st.items() if a is not None}
        axes[i, -1].imshow(CU.composite(ok, noise_mult=2.0, sat_percentile=99.8), origin="lower",
                           interpolation="nearest", extent=[1.5, -1.5, -1.5, 1.5])
        for j in range(nc):
            ax = axes[i, j]
            ax.set_xlim(1.5, -1.5)
            ax.set_ylim(-1.5, 1.5)
            ax.set_xticks([])
            ax.set_yticks([])
            ax.grid(False)
            for sp in ax.spines.values():
                sp.set_color(P.AXIS)
                sp.set_linewidth(0.6)
            if j < nc - 1:            # ticks pointing at the catalogue position
                ax.plot([0.55, 0.28], [0, 0], **tick)
                ax.plot([0, 0], [-0.55, -0.28], **tick)
            if i == 0:
                ax.set_title(bands[j] if j < nc - 1 else "colour", fontsize=7.5, fontweight="normal",
                             loc="center", pad=3)
        col = P.INK if kind == "confirmed" else P.C_INTERLOPER
        axes[i, 0].text(-0.08, 0.5, f"{name}\n{note}", transform=axes[i, 0].transAxes, ha="right",
                        va="center", fontsize=7, color=col, linespacing=1.25)
    fig.text(0.01, 1 - 0.12 / H, "Dropping out: 3″ cut-outs from the JADES DR5 mosaics, blue to red",
             fontsize=10.5, fontweight="bold", color=P.INK, va="top")
    fig.text(0.01, 1 - 0.36 / H, "Each galaxy vanishes blueward of its Lyman break at "
             "1216 Å × (1 + z): 1.4 μm at z = 10.6, 1.85 μm at z = 14.2", fontsize=8,
             color=P.INK_SECONDARY, va="top")
    P.caption(fig, "Each row has one linear grey scale (dark = bright), so 'absent' means absent, "
              "not just faint; blue ticks mark the catalogue position. Black: spectroscopically "
              "confirmed. GS-z14-0 sits 0.35″ west of a z = 3.48 galaxy, which is what shows in "
              "its blue panels. Orange: what can fool a search. 386437 is our best F200W-dropout "
              "candidate (no spectrum); 406681 lies on a streak in the long-wavelength images; "
              "1200210 is in the glow of a bright galaxy and fits best at z = 4.2. JADES-GS-BD-5 is "
              "a cold brown dwarf in our Galaxy, faint below 2 μm and bright at 4.4 μm.",
              y=(bottom - 0.1) / H)
    return P.save(fig, _out("fig11_filmstrips"))


# --- 11. How many bright galaxies at each redshift -------------------------------------------

def _phi_at(m_target=-20.0, half=0.5):
    """Our phi in the 1-mag bin around m_target, per window (both fields), with the
    cosmic variance of the nearest LF bin."""
    import lf as L
    d = _json("lf.json")
    out = {}
    for kind in d["samples"]:
        o = L.phi_in_bin(kind, m_target - half, m_target + half)
        cv = np.array(d["bins"][kind]["sigma_cv"])
        mcen = np.array(d["bins"][kind]["m_centres"])
        near = np.abs(mcen - m_target) < 0.6
        o["sigma_cv"] = float(np.nanmax(cv[near])) if near.any() else 0.2
        o["veff"] = o["veff_mpc3"]
        if not o["n"]:
            o["z_median"] = float(d["bins"][kind]["z_median"])
        o["z"] = o["z_median"]
        out[kind] = o
    return out


def fig_phi_vs_z():
    import halo as H
    import literature as LT
    import warnings
    lit = _lit_binned()
    P.use_style()
    fig, ax = plt.subplots(figsize=(7.0, 4.3))
    zz = np.linspace(8.0, 20.0, 49)
    var = LT.halo_variants()
    styles = {"matched": ("-", 1.7, "halo model: ε(M$_h$) fixed at z ≈ 8"),
              "bursty": ("--", 1.2, "… plus 1 mag of bursty scatter"),
              "ceiling": (":", 1.2, "ceiling: ε = 1 (all gas → stars)")}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)   # colossus, far below the mass range used
        for k, (eps, sig) in var.items():
            ls, lw, lab = styles[k]
            ph = [H.lf_model([-20.0], z, eps, sig)[0] for z in zz]
            ax.plot(zz, ph, color=P.C_HALO, lw=lw, ls=ls, label=lab, zorder=2)
        ex = LT.excess_over_halo_model(-20.0)
    # pre-JWST models at M_UV = -20, model by model
    import pandas as pd
    m = pd.read_csv(LIT / "lf_models_prejwst.csv")
    first = True
    for key, g in m[(m.kind == "binned") & m.dust.astype(str).str.contains("attenuated")].groupby("model_key"):
        pts = []
        for z, gz in g.groupby("z"):
            gz = gz.sort_values("muv")
            if gz.muv.min() <= -20.0 <= gz.muv.max():
                pts.append((float(z), float(np.interp(-20.0, gz.muv, np.log10(gz.phi)))))
        if len(pts) >= 2:
            pts = np.array(sorted(pts))
            ax.plot(pts[:, 0], 10 ** pts[:, 1], color=P.C_PREJWST, lw=0.9, alpha=0.8, zorder=1,
                    label="pre-JWST models (one line per paper)" if first else None)
            first = False
    # literature JWST points near M_UV = -20
    sub = lit[(np.abs(lit.muv + 20.0) <= 0.3) & lit.zc.notna()]
    for key, g in sub.groupby("paper_key"):
        col = {"donnan2024": P.C_DONNAN, "finkelstein2024": P.C_FINKELSTEIN}.get(key, P.C_OTHER)
        det = g[g.limit_type.isna() | (g.limit_type == "lower")]
        up = g[g.limit_type == "upper"]
        ph = det.phi.to_numpy(float)
        ax.errorbar(det.zc.to_numpy(float), ph,
                    yerr=[np.minimum(det.phi_err_lo.fillna(0).to_numpy(float), 0.9 * ph),
                          det.phi_err_up.fillna(0).to_numpy(float)],
                    fmt="s" if col != P.C_OTHER else "o", ms=4 if col != P.C_OTHER else 3,
                    color=col, mfc=col if col != P.C_OTHER else "white", lw=0.8, capsize=0,
                    zorder=3 if col != P.C_OTHER else 2)
        if len(up):
            ax.errorbar(up.zc.to_numpy(float), up.phi.to_numpy(float), yerr=0.4 * up.phi.to_numpy(float),
                        uplims=True, fmt="none", ecolor=col, lw=0.8, zorder=2, alpha=0.8)
    ours = _phi_at()
    for kind, o in ours.items():
        if kind == "F200W":           # no secure F200W dropout: 1-sigma limit for zero objects
            lim = 1.841 / o["veff"]
            ax.errorbar(o["z"], lim, yerr=0.4 * lim, uplims=True, fmt="none", ecolor=P.C_OURS, lw=1.4,
                        zorder=5)
            continue
        e_lo = np.hypot(o["phi"] - o["phi_lo"], o["sigma_cv"] * o["phi"])
        e_up = np.hypot(o["phi_up"] - o["phi"], o["sigma_cv"] * o["phi"])
        ax.errorbar(o["z"], o["phi"], yerr=[[min(e_lo, 0.95 * o["phi"])], [e_up]], fmt="o", ms=6.5,
                    color=P.C_OURS, lw=1.4, capsize=0, zorder=5)
        if o["n"] < 5:                # the z ~ 12.4 point rests on very few galaxies: say so
            ax.annotate(f"{o['n']} galax{'y' if o['n'] == 1 else 'ies'}", (o["z"], o["phi"]),
                        xytext=(7, -2), textcoords="offset points", fontsize=6.5, color=P.INK,
                        va="top", path_effects=P.halo(2))
    from matplotlib.lines import Line2D
    h, _ = ax.get_legend_handles_labels()
    h = [Line2D([], [], marker="o", ls="", color=P.C_OURS, ms=6,
                label="this project (black arrow: no secure F200W dropout)"),
         Line2D([], [], marker="s", ls="", color=P.C_DONNAN, ms=4, label="Donnan et al. 2024"),
         Line2D([], [], marker="s", ls="", color=P.C_FINKELSTEIN, ms=4, label="Finkelstein et al. 2024"),
         Line2D([], [], marker="o", ls="", mfc="white", mec=P.C_OTHER, ms=4,
                label="other JWST studies (arrows: limits)")] + h
    ax.legend(handles=h, loc="lower left", fontsize=6.8, ncol=2)
    ax.set_yscale("log")
    ax.set_ylim(1e-9, 1e-2)
    ax.set_xlim(8, 20)
    ax.set_xlabel("redshift")
    ax.set_ylabel("φ(M$_{UV}$ ≈ −20)  (Mpc$^{-3}$ mag$^{-1}$)")
    ax.set_title("How common are bright (M$_{UV}$ ≈ −20) galaxies at each redshift?")
    sec = ax.secondary_xaxis("top", functions=(lambda z: np.interp(z, ZG, AGE),
                                               lambda t: np.interp(t, AGE[::-1], ZG[::-1])))
    sec.set_xticks([200, 250, 300, 400, 500, 600])
    sec.set_xlabel("cosmic age (Myr)", fontsize=8)
    b = ex["bins"]
    def fx(v):
        return f"{v:.1f}×" if v < 10 else f"{v:.0f}×"
    med = ", ".join(f"{fx(x['matched']['median'])} at z = {x['z_lo']:g}–{x['z_hi']:g}"
                    + (f" ({x['n_points']} points)" if x["n_points"] < 5 else "") for x in b)
    medb = ", ".join(fx(x["bursty"]["median"]) for x in b)
    spread = [x["matched"]["max"] / x["matched"]["min"] for x in b if x["n_points"] >= 3]
    cmax = max(x["ceiling"]["max"] for x in b)
    o115, o150 = ours["F115W"], ours["F150W"]
    r115 = o115["phi"] / H.lf_model([-20.0], o115["z"], *var["matched"])[0]
    r150 = o150["phi"] / H.lf_model([-20.0], o150["z"], *var["matched"])[0]
    P.caption(fig, "Galaxies with M_UV within ±0.3 mag (published bins) or ±0.5 mag (ours) of −20. "
              f"Published densities exceed the halo model by a median {med}; at each redshift "
              f"the studies differ by a factor of {min(spread):.0f}–{max(spread):.0f}. Ours: {r115:.1f}× at z = {o115['z']:.1f} and "
              f"{r150:.1f}× at z = {o150['z']:.1f} ({o115['n']} and {o150['n']} galaxies; the second is "
              "likely low, as our automated cuts reject several bright candidates). One magnitude of bursty scatter "
              f"lowers the medians to {medb}. Every point is below {100 * cmax:.0f}% of the ε = 1 "
              "ceiling.", y=-0.03)
    return P.save(fig, _out("fig12_bright_galaxies_vs_z"))


FIGURES = {
    "lyman_break": fig_lyman_break,
    "record_spectra": fig_record_spectra,
    "break_vs_lines": fig_break_vs_lines,
    "gnz11": fig_gnz11,
    "records": fig_records,
    "colour_colour": fig_colour_colour,
    "photoz": fig_photoz,
    "completeness": fig_completeness,
    "lf": fig_uvlf,
    "deep_field": fig_deep_field,
    "filmstrips": fig_filmstrips,
    "phi_vs_z": fig_phi_vs_z,
}


def main(argv=None) -> list:
    want = (argv if argv is not None else sys.argv[1:])
    written = []
    for name, fn in FIGURES.items():
        if want and not any(w in name for w in want):
            continue
        print(f"figure {name} ...", flush=True)
        written += fn()
    return written


if __name__ == "__main__":
    for p in main():
        print("  wrote", Path(p).name)
