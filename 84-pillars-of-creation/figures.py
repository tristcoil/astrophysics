"""The figures. Each `fig_*` function writes one PNG + SVG pair to figures/.

    python figures.py            # all figures
    python figures.py jet ring   # only those whose names contain these words
"""

from __future__ import annotations

import json
import sys
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.patheffects as pe  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from astropy.io import fits  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
from scipy import ndimage as ndi  # noqa: E402

import align as A  # noqa: E402
import changes as H  # noqa: E402
import colour as K  # noqa: E402
import combine as M  # noqa: E402
import config as C  # noqa: E402
import drift  # noqa: E402
import dust  # noqa: E402
import exposures as E  # noqa: E402
import grid  # noqa: E402
import jets  # noqa: E402
import layers  # noqa: E402
import literature as L  # noqa: E402
import mosaics  # noqa: E402
import plotstyle as P  # noqa: E402
import sources  # noqa: E402

FIG = C.FIGURES
LY_PER_ARCSEC = C.DISTANCE_PC / 206264.806 * 3.26156
GLOW = [pe.withStroke(linewidth=2.2, foreground="black")]


def _json(name: str) -> dict:
    return json.loads((C.WORK / name).read_text())


def _out(name: str):
    FIG.mkdir(parents=True, exist_ok=True)
    return FIG / name


# --- pieces ------------------------------------------------------------------------------------------------------

def stretch(img: np.ndarray, p=(1.0, 99.5), soft: float = 0.3, lim: tuple | None = None) -> np.ndarray:
    """Brightness -> 0..1 for display: straight for bright parts, faint parts lifted (asinh)."""
    lo, hi = lim if lim else np.nanpercentile(img, p)
    return K.level(img, lo, hi, soft)


def panel(ax, img: np.ndarray, box=None, title: str = "", cmap="gray", vmin=0.0, vmax=1.0, note: str = "") -> None:
    """An image without axes; `box` = (x0, x1, y0, y1) gives it grid coordinates."""
    ext = None if box is None else (box[0] - 0.5, box[1] - 0.5, box[2] - 0.5, box[3] - 0.5)
    m = matplotlib.colormaps[cmap].copy() if isinstance(cmap, str) else cmap
    m.set_bad("#3a3a38")
    ax.imshow(img, extent=ext, cmap=m, vmin=vmin, vmax=vmax, interpolation="nearest")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)
    if title:
        ax.set_title(title, fontsize=9, pad=4)
    if note:
        ax.text(0.03, 0.03, note, transform=ax.transAxes, color="white", fontsize=7.5, va="bottom", path_effects=GLOW)


def bar(ax, box, arcsec: float, label: str | None = None, where=(0.95, 0.06), color="white") -> None:
    """Scale bar with its length on the sky and in light-years."""
    n = arcsec / C.SCALE
    x1 = box[0] + where[0] * (box[1] - box[0])
    y = box[2] + where[1] * (box[3] - box[2])
    ax.plot([x1 - n, x1], [y, y], "-", color=color, lw=2, solid_capstyle="butt", path_effects=GLOW)
    ax.text(x1, y + 0.018 * (box[3] - box[2]), label or f"{arcsec:g}″ = {arcsec * LY_PER_ARCSEC:.2g} ly", color=color, ha="right", va="bottom", fontsize=7.5, path_effects=GLOW)


def compass(ax, box, where=(0.1, 0.8), size=0.09, color="white") -> None:
    x, y = box[0] + where[0] * (box[1] - box[0]), box[2] + where[1] * (box[3] - box[2])
    s = size * (box[3] - box[2])
    for lab, (e, n) in (("N", (0, 1)), ("E", (1, 0))):
        r, u = grid.rotate(e, n)
        ax.annotate("", (x + s * r, y + s * u), (x, y), arrowprops=dict(arrowstyle="-|>", color=color, lw=1.1, shrinkA=0, shrinkB=0, mutation_scale=7))
        ax.text(x + 1.32 * s * r, y + 1.32 * s * u, lab, color=color, ha="center", va="center", fontsize=7.5, path_effects=GLOW)


def cut(img: np.ndarray, box) -> np.ndarray:
    return img[box[2]:box[3], box[0]:box[1]]


def arrow(ax, x, y, dx, dy, color=P.YELLOW, lw=1.8, scale=11, gap: float = 0.0) -> None:
    """An arrow with a dark outline, starting `gap` pixels from (x, y) so that it does not hide what it belongs to."""
    n = max(float(np.hypot(dx, dy)), 1e-9)
    x, y = x + gap * dx / n, y + gap * dy / n
    ax.annotate("", (x + dx, y + dy), (x, y), annotation_clip=False, zorder=6,
                arrowprops=dict(arrowstyle="-|>", color=color, lw=lw, shrinkA=0, shrinkB=0, mutation_scale=scale, path_effects=[pe.withStroke(linewidth=lw + 2, foreground="black")]))


# --- 1. From raw exposures to an image ---------------------------------------------------------------------------------

def fig_chain() -> None:
    """The same 9 arcseconds of sky, from the raw read-out to the finished mosaic, for Hubble 1995 and Webb 2022."""
    P.use_style()
    box = (960, 1200, 2780, 3020)
    fig, ax = plt.subplots(2, 5, figsize=(11.2, 5.1), gridspec_kw=dict(wspace=0.05, hspace=0.2))

    def native(f: E.Frame, img: np.ndarray, pm: np.ndarray) -> np.ndarray:
        """A detector image looked up on the grid without any smoothing: every pixel keeps its square shape."""
        yy, xx = np.mgrid[box[2]:box[3]:0.5, box[0]:box[1]:0.5]
        # invert the pixel map: detector pixel as a quadratic function of the place on the grid
        j, i = np.where((pm[..., 0] > box[0] - 20) & (pm[..., 0] < box[1] + 20) & (pm[..., 1] > box[2] - 20) & (pm[..., 1] < box[3] + 20))
        s = max(1, len(i) // 4000)
        p = np.stack([pm[j, i, 0], pm[j, i, 1]], 1)[::s]
        G = np.concatenate([p, np.ones((len(p), 1)), p[:, :1] * p[:, 1:], p**2], 1)
        qx, qy = np.linalg.lstsq(G, i[::s].astype(float), rcond=None)[0], np.linalg.lstsq(G, j[::s].astype(float), rcond=None)[0]
        q = np.stack([xx, yy, np.ones_like(xx), xx * yy, xx**2, yy**2], -1)
        u, v = np.round(q @ qx).astype(int), np.round(q @ qy).astype(int)
        ok = (u >= 0) & (v >= 0) & (u < img.shape[1]) & (v < img.shape[0])
        out = np.full(xx.shape, np.nan)
        out[ok] = img[v[ok], u[ok]]
        return out

    # Hubble 1995, H-alpha
    ex = C.exposures("1995", "F656N")
    a, b = (next(f for f in E.load(e) if f.chip == 2) for e in ex)
    al, _ = mosaics.solve_1995("dr4")[1], None
    pm = M.pixmap(a, al["F656N", 2])
    with fits.open(C.RAW / "wfpc2" / "u2lx0501t_d0m.fits") as h:
        raw = h["SCI", 2].data.astype(float)
    pair = A.pair_1995(a, b)
    ims = [(native(a, raw, pm), "Raw: camera counts"), (native(a, a.data, pm), "Calibrated exposure"),
           (native(a, np.where(pair.bad, np.nan, pair.data), pm), "Cosmic rays removed"), (cut(M.load("1995", "F656N"), box), "Aligned on Gaia"),
           (cut(M.load("2014", "F657N"), box), "2014, 13 frames")]
    notes = ["still on top of the\nelectronic zero level", "white specks and streaks:\ncosmic rays", "by comparing two exposures;\ngrey line: a dead row", "0.1″ pixels placed on\nthe common grid", "the later camera,\ndrizzled to 0.04″"]
    lim = np.nanpercentile(ims[3][0], [2, 99.7])
    for k, (v, t) in enumerate(ims):
        q = stretch(v, (1.0, 98.5), 0.6) if k == 0 else stretch(v, soft=0.6, lim=tuple(lim) if k < 4 else tuple(np.nanpercentile(v, [2, 99.7])))
        panel(ax[0, k], q, box, t, note=notes[k])

    # Webb, Paschen-alpha
    e = next(e for e in C.exposures("2022", "F187N") if "02101_00002_nrcb4" in e.key and "1002" in e.key)
    f = E.load(e)[0]
    info = json.loads((C.WORK / "align" / "2022_F187N.json").read_text())["frames"]
    pm = M.pixmap(f, A.from_info(info[f.id], A.frame_centre(f)))
    with fits.open(C.RAW / "ramp" / "nrcb4_uncal_rows.fits") as h:
        ramp, r0 = h[0].data.astype(float), int(h[0].header["ROW0"])
    full = np.full(f.data.shape, np.nan)
    first, last = full.copy(), full.copy()
    first[r0:r0 + ramp.shape[1]] = ramp[0]
    last[r0:r0 + ramp.shape[1]] = ramp[-1] - ramp[0]
    model = M.blot(M.load("2022", "F187N"), pm)
    res = f.data - model
    st = M.stripes(res - np.nanmedian(res), f.bad | ~np.isfinite(res))
    ims = [(native(f, first, pm), "Raw: first read"), (native(f, last, pm), "Last read minus first"), (native(f, np.where(f.bad, np.nan, f.data), pm), "Calibrated exposure"),
           (native(f, st, pm), "Row noise removed"), (cut(M.load("2022", "F187N"), box), "2022, 37 frames")]
    notes = ["pixel-to-pixel\noffsets dominate", "the light collected\nin 4.5 minutes", "faint stripes along\nthe rows remain", "read-out noise, constant\nalong each row (×8)", "all aligned and\ndrizzled to 0.04″"]
    lim = np.nanpercentile(ims[4][0], [2, 99.6])
    for k, (v, t) in enumerate(ims):
        if k < 2:
            q = stretch(v, (1.0, 99.0), 0.6)
        elif k == 3:
            q = 0.5 + v / (lim[1] - lim[0]) * 8
        else:
            q = stretch(v, soft=0.5, lim=tuple(lim))
        panel(ax[1, k], q, box, t, note=notes[k])
    for r in (0, 1):
        bar(ax[r, 4], box, 2, "2″", (0.94, 0.9))
    for r, t in enumerate(("Hubble 1995–2014\nhydrogen, red light", "Webb 2022\nhydrogen, infrared")):
        ax[r, 0].text(-0.06, 0.5, t, transform=ax[r, 0].transAxes, rotation=90, ha="right", va="center", fontsize=9, color=P.INK_SECONDARY, multialignment="center")
    fig.suptitle("From raw read-out to science image: the head of the jet in the left pillar", x=0.08, ha="left", y=1.0)
    P.save(fig, _out("fig01_raw_to_image"))


# --- 2. Our mosaics against the official ones ------------------------------------------------------------------------

def fig_official() -> None:
    P.use_style()
    d = _json("compare.json")
    b = np.load(C.WORK / "compare_blocks.npz")
    fig = plt.figure(figsize=(11.2, 6.6))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 1.35], hspace=0.62, wspace=0.28)
    ax = fig.add_subplot(gs[0, :])
    names = list(d)
    label = {"Heritage 2014 F657N": "Hubble 2014, Hα\n(Heritage Team)", "MAST 1995 F656N": "Hubble 1995, Hα\n(archive pipeline)", "MAST 2022 F187N": "Webb 2022, 1.87 µm\n(archive pipeline)",
             "MAST 2022 F470N": "Webb 2022, 4.70 µm\n(archive pipeline)", "MAST 2022 F770W": "Webb 2022, 7.7 µm\n(archive pipeline)"}
    for i, n in enumerate(names):
        t, o = (float(np.hypot(*d[n][k]["offset"])) for k in ("theirs", "ours"))
        y = len(names) - 1 - i
        ax.plot([o, t], [y, y], "-", color=P.GRID, lw=3, zorder=1)
        ax.plot(o, y, "o", color=P.C_OURS, ms=8, zorder=3)
        ax.plot(t, y, "s", color=P.C_PUBLISHED, ms=8, zorder=3)
        ax.text(o / 1.12, y, f"{o:.1f}" if o < 10 else f"{o:.0f}", ha="right", va="center", fontsize=8, color=P.INK_SECONDARY)
        ax.text(t * 1.12, y, f"{t:.0f}", ha="left", va="center", fontsize=8, color=P.INK_SECONDARY)
    ax.set_xscale("log")
    ax.set_xlim(0.25, 3500)
    ax.set_ylim(-0.6, len(names) - 0.3)
    ax.set_yticks(range(len(names)), [label[n] for n in names][::-1], fontsize=8)
    ax.tick_params(axis="y", length=0, labelcolor=P.INK_SECONDARY)
    ax.set_xticks([1, 10, 100, 1000], ["1", "10", "100", "1000"])
    ax.grid(False, axis="y")
    ax.set_xlabel("median offset of the stars from their Gaia positions (milliarcseconds, log scale)")
    ax.plot([], [], "o", color=P.C_OURS, ms=8, label="our mosaic")
    ax.plot([], [], "s", color=P.C_PUBLISHED, ms=8, label="official mosaic")
    ax.legend(loc="lower right", ncols=2, bbox_to_anchor=(1.0, 1.0), borderaxespad=0.2)
    ax.set_title("Position: the official pictures sit up to 1.6 arcseconds away from Gaia", pad=20)
    texts = {"Heritage 2014 F657N": "Hubble 2014, Hα: same brightness", "MAST 1995 F656N": "Hubble 1995, Hα: a “sky” taken off", "MAST 2022 F770W": "Webb 7.7 µm: uneven tiles"}
    for i, (n, t) in enumerate(texts.items()):
        ax = fig.add_subplot(gs[1, i])
        a, c = (b[n][k].ravel() for k in (0, 1))
        k = np.isfinite(a) & np.isfinite(c)
        med = np.median(a[k])
        a, c = a[k] / med, c[k] / med
        hi = float(np.percentile(a, 98.5))
        lo = min(0.0, float(np.percentile(c, 0.5)))
        ax.hexbin(a, c, gridsize=70, extent=(0, hi, lo, hi), bins="log", cmap="Blues", mincnt=1, linewidths=0.1)
        ax.plot([0, hi], [0, hi], "-", color=P.INK, lw=0.9)
        q = d[n]["brightness"]
        ax.text(0.04, 0.95, f"slope {q['slope']:.3f}\nscatter {q['scatter_percent']:.1f}%", transform=ax.transAxes, va="top", fontsize=8, color=P.INK_SECONDARY)
        ax.set_xlim(0, hi)
        ax.set_ylim(lo, hi)
        ax.set_xlabel("our mosaic (1 = median nebula)")
        if i == 0:
            ax.set_ylabel("official mosaic (same unit)")
            ax.text(0.8 * hi, 0.72 * hi, "equal", fontsize=8, color=P.INK, rotation=39, ha="center", va="center")
        ax.set_title(t, fontsize=9)
    P.save(fig, _out("fig02_against_official"), dpi=170)


# --- 3. Photometry ------------------------------------------------------------------------------------------------------

def fig_photometry() -> None:
    P.use_style()
    d = _json("photometry.json")
    fig = plt.figure(figsize=(11.2, 3.2))
    gs = fig.add_gridspec(1, 5, width_ratios=[1, 1, 1, 0.16, 1], wspace=0.14)
    names = [("2014 F502N", "[O III], 5007 Å", [16, 17]), ("2014 F657N", "Hα, 6563 Å", [16, 16.5, 17]), ("2014 F673N", "[S II], 6724 Å", [16.8, 17, 17.2, 17.4])]
    for i, (n, t, ticks) in enumerate(names):
        a = fig.add_subplot(gs[0, i])
        ep, f = n.split()
        s = [q for q in d["stars"] if q["epoch"] == ep and q["filter"] == f]
        _ratio_panel(a, [q["g"] for q in s], [q["ours"] / q["gaia"] for q in s], d["summary"][n], t, ticks)
        if i == 0:
            a.set_ylabel("our flux / flux predicted\nfrom Gaia's spectrum")
        else:
            a.set_yticklabels([])
    m = d["between"]["F673N"]
    a = fig.add_subplot(gs[0, 4])
    _ratio_panel(a, m["g"], m["each"], m, "1995 against 2014, [S II]", [17, 18, 19])
    a.set_ylabel("flux in 1995 / flux in 2014")
    P.save(fig, _out("fig03_photometry"))


def _ratio_panel(a, g, ratio, m: dict, title: str, ticks: list[float]) -> None:
    a.axhspan(m["ratio"] - m["err"], m["ratio"] + m["err"], color=P.C_OURS, alpha=0.15, lw=0)
    a.axhline(m["ratio"], color=P.C_OURS, lw=1.4)
    a.axhline(1, color=P.INK, lw=0.8)
    a.plot(g, ratio, "o", color=P.C_OURS, ms=6, mec=P.SURFACE, mew=0.8)
    a.set_ylim(0.45, 1.6)
    a.set_xticks(ticks, [f"{t:g}" for t in ticks])
    a.set_xlabel("Gaia G magnitude")
    a.set_title(title, fontsize=9)
    a.text(0.04, 0.96, f"median {m['ratio']:.2f} ± {m['err']:.2f}", transform=a.transAxes, va="top", fontsize=8.5, color=P.INK_SECONDARY)


# --- 4. The epochs on one grid ------------------------------------------------------------------------------------------

SWATCH = {"1995": [("[S II]", (1, 0, 0)), ("Hα", (0, 1, 0)), ("[O III]", (0, 0, 1))], "2014": [("[S II]", (1, 0, 0)), ("Hα", (0, 1, 0)), ("[O III]", (0, 0, 1))],
          "2014 infrared": [("1.54 µm", (1, 0.45, 0)), ("1.15 µm", (0, 0.55, 1))],
          "2022 NIRCam": [("4.7", (1, 0, 0)), ("4.4", (1, 0.5, 0)), ("3.35", (1, 1, 0)), ("2.0", (0, 1, 1)), ("1.87", (0, 0, 1)), ("0.9 µm", (0.5, 0, 1))],
          "2022 MIRI": [("15", (1, 0, 0)), ("11.3", (0, 1, 0)), ("7.7 µm", (0, 0, 1))]}


def swatches(ax, items, y: float = -0.035, size: float = 0.028, x: float = 0.0, step: float | None = None) -> None:
    """Which filter was given which screen colour: small squares with labels under a picture."""
    step = step or 1.0 / len(items)
    for i, (t, c) in enumerate(items):
        ax.add_patch(Rectangle((x + i * step, y - size), size, size, transform=ax.transAxes, color=c, clip_on=False, lw=0))
        ax.text(x + i * step + size * 1.4, y - size / 2, t, transform=ax.transAxes, va="center", ha="left", fontsize=7.5, color=P.INK_SECONDARY)


def show_rgb(ax, rgb: np.ndarray, box, title: str = "") -> None:
    ax.imshow(np.where(np.isfinite(rgb), rgb, 0.23).clip(0, 1), extent=(box[0] - 0.5, box[1] - 0.5, box[2] - 0.5, box[3] - 0.5), interpolation="nearest")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    for s in ax.spines.values():
        s.set_visible(False)
    if title:
        ax.set_title(title, fontsize=9.5, pad=4)


def fig_epochs() -> None:
    """Hubble 1995, Hubble 2014, Webb 2022 in two cameras: our own mosaics in the released pictures' colours."""
    P.use_style()
    full = (0, C.NPIX, 0, C.NPIX)
    fig, ax = plt.subplots(2, 2, figsize=(10.4, 11.0), gridspec_kw=dict(wspace=0.04, hspace=0.15))
    for a, (n, t) in zip(ax.ravel(), (("1995", "Hubble, April 1995"), ("2014", "Hubble, September 2014"), ("2022 NIRCam", "Webb, August 2022: near infrared"), ("2022 MIRI", "Webb, August 2022: mid infrared"))):
        show_rgb(a, K.release(n, 4), full, t)
        swatches(a, SWATCH[n], step=0.28 if len(SWATCH[n]) == 3 else None)
    bar(ax[0, 0], full, 30, where=(0.96, 0.03))
    compass(ax[0, 0], full, where=(0.86, 0.86), size=0.07)
    P.save(fig, _out("fig04_three_epochs"), dpi=150)


# --- 5. The glowing skin ------------------------------------------------------------------------------------------------

LINE_COLOURS = {"[S II]": P.RED, "H-alpha": P.GREEN, "[O III]": P.BLUE}       # as in the famous picture: sulfur red, hydrogen green, oxygen blue
LINE_LABELS = {"[S II]": "[S II]", "H-alpha": "Hα", "[O III]": "[O III]"}


def fig_layers() -> None:
    """Sulfur, hydrogen and oxygen across the tip of the middle pillar, and the same at every clean edge."""
    P.use_style()
    d = _json("layers.json")
    box = (2306, 2596, 2476, 2766)
    fig = plt.figure(figsize=(9.2, 6.6))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.12, 1], hspace=0.2, wspace=0.05)
    x, y = layers.TIP
    for i, (line, f) in enumerate(layers.LINES["2014"].items()):
        a = fig.add_subplot(gs[0, i])
        img = cut(M.load("2014", f), box)
        panel(a, stretch(img, p=(0.5, 99.7), soft=0.5), box, title={"[S II]": "[S II], sulfur", "H-alpha": "Hα, hydrogen", "[O III]": "[O III], oxygen"}[line])
        a.add_patch(Rectangle((x - layers.HALF_TIP, y - 25), 2 * layers.HALF_TIP, 225, fill=False, ec=P.YELLOW, lw=1.0))
        if i == 0:
            bar(a, box, 2)
    a = fig.add_subplot(gs[1, :2])
    r = d["tip"]["2014"]
    t = np.array(r["arcsec"])
    for line, c in LINE_COLOURS.items():
        a.plot(t, ndi.gaussian_filter1d(r["profiles"][line], 1.0), color=c, lw=2)
    for line, tx, ty in (("[S II]", 0.27, 0.27), ("H-alpha", 1.62, 0.50), ("[O III]", 2.35, 0.87)):
        a.text(tx, ty, LINE_LABELS[line], color=P.INK, fontsize=9, ha="left", va="center")
    a.axvline(0, color=P.INK, lw=0.8)
    a.set_xlim(-1.0, 6)
    a.set_ylim(0, 1.1)
    a.set_xlabel("distance from the sulfur layer, outward (arcseconds)")
    a.set_ylabel("brightness (peak = 1)")
    a.set_title("Along the box: the middle pillar's tip, 2014", fontsize=9, pad=6)
    a.text(-0.95, 1.03, "inside\nthe pillar", color=P.INK_SECONDARY, fontsize=7.5, va="top")
    q = d["everywhere"]
    a = fig.add_subplot(gs[1, 2])
    p = a.get_position()
    a.set_position([p.x0 + 0.055, p.y0, p.width - 0.055, p.height])
    rng = np.random.default_rng(1)
    for row, line in enumerate(("[O III]", "H-alpha", "[S II]")):
        v, mid = np.array([e["further_out"][line] for e in q["each"]]), q["further_out"][line]["median"]
        a.plot(v, row + rng.uniform(-0.16, 0.16, len(v)), "o", color=LINE_COLOURS[line], ms=4.5, mec=P.SURFACE, mew=0.6)
        a.plot([mid] * 2, [row - 0.28, row + 0.28], "-", color=P.INK, lw=1.6)
        a.text(mid, row + 0.31, f"{mid:.2f}", fontsize=8, color=P.INK_SECONDARY, va="bottom", ha="center")
    a.axvline(1, color=P.INK, lw=0.8)
    a.set_yticks([0, 1, 2], ["[O III]", "Hα", "[S II]"], fontsize=9, color=P.INK)
    a.set_ylim(-0.5, 2.7)
    a.set_xlim(0.38, 1.62)
    a.set_xticks([0.5, 1.0, 1.5])
    a.grid(axis="y", visible=False)
    a.set_xlabel(f"brightness {layers.FURTHER}″ further out\n(1 = at the sulfur layer)")
    a.set_title(f"At {q['edges']} clean edges", fontsize=9, pad=6)
    P.save(fig, _out("fig05_glowing_skin"), dpi=170)


# --- 6. What changed ------------------------------------------------------------------------------------------------------

def fig_difference() -> None:
    P.use_style()
    fig, ax = plt.subplots(1, 2, figsize=(11.2, 5.9), gridspec_kw=dict(wspace=0.05))
    marks = {"jet": ((880, 1130, 2760, 3130), "left"), "counter-shock": ((1220, 1370, 2470, 2580), "right"), "second flow": ((1040, 1230, 2170, 2430), "left"), "ring": ((2310, 2500, 2170, 2340), "below"),
             "beside ES-2": ((2470, 2600, 2470, 2580), "top")}
    for a, (k, t) in zip(ax, (("F673N", "[S II], sulfur"), ("Halpha", "Hα, hydrogen"))):
        d, m = H.load(k), H.load(k, "MODEL")
        level = np.nanmedian(m)
        small = K.shrink(ndi.gaussian_filter(np.nan_to_num(d), 1.5), 4) / level
        seen = np.isfinite(K.shrink(d, 4))
        im = a.imshow(np.where(seen, small, np.nan), extent=(-0.5, C.NPIX - 0.5, -0.5, C.NPIX - 0.5), cmap=P.CMAP_DIVERGING, vmin=-0.6, vmax=0.6, interpolation="nearest")
        a.set_xticks([])
        a.set_yticks([])
        a.grid(False)
        for s in a.spines.values():
            s.set_visible(False)
        a.set_title(t, fontsize=10, pad=4)
        for n, (b, side) in marks.items():
            a.add_patch(Rectangle((b[0], b[2]), b[1] - b[0], b[3] - b[2], fill=False, ec=P.INK, lw=1.0))
            x, y = {"left": (b[0] - 40, (b[2] + b[3]) / 2), "right": (b[1] + 40, (b[2] + b[3]) / 2), "top": ((b[0] + b[1]) / 2, b[3] + 35), "below": ((b[0] + b[1]) / 2, b[2] - 35)}[side]
            a.text(x, y, n, ha={"left": "right", "right": "left"}.get(side, "center"), va={"top": "bottom", "below": "top"}.get(side, "center"), fontsize=8.5, color=P.INK,
                   path_effects=[pe.withStroke(linewidth=2.5, foreground="white")])
    cb = fig.colorbar(im, ax=ax, orientation="horizontal", fraction=0.04, pad=0.03, aspect=45)
    cb.outline.set_visible(False)
    cb.set_label("brightness in 1995 minus 2014, in units of the median nebula  (red: brighter in 1995, blue: brighter in 2014)", fontsize=8.5)
    P.save(fig, _out("fig06_what_changed"), dpi=170)


# --- 7. The jet ---------------------------------------------------------------------------------------------------------

JET_BOX = (930, 1130, 2800, 3010)
BEFORE, AFTER = P.MUTED, P.C_OURS                   # the two years in line plots


def fig_jet() -> None:
    P.use_style()
    d = _json("jets.json")
    fig = plt.figure(figsize=(11.2, 9.6))
    rows = fig.add_gridspec(2, 1, height_ratios=[2.1, 1], hspace=0.19)
    gs = rows[0].subgridspec(2, 4, width_ratios=[1, 1, 1, 1.15], wspace=0.07, hspace=0.1)
    prof, tip = d["profile"], d["features"]["jet, tip"]
    along = np.array(prof["along"])
    for r, (k, line, t) in enumerate((("F673N", "[S II]", "[S II]"), ("Halpha", "H-alpha", "Hα"))):
        diff, model = cut(H.load(k), JET_BOX), cut(H.load(k, "MODEL"), JET_BOX)
        lim = tuple(np.nanpercentile(model, [3, 99.6]))
        local = ndi.gaussian_filter(np.nan_to_num(diff), 14)                  # slow differences between the filters
        for i, (v, title) in enumerate(((diff + model, "1995"), (model, "2014, blurred like 1995"), (diff - local, "1995 minus 2014"))):
            a = fig.add_subplot(gs[r, i])
            if i < 2:
                panel(a, stretch(v, soft=0.5, lim=lim), JET_BOX, title if r == 0 else "")
            else:
                top = 0.22 * (lim[1] - lim[0])
                panel(a, ndi.gaussian_filter(np.nan_to_num(v), 1.0), JET_BOX, title if r == 0 else "", cmap=P.CMAP_DIVERGING, vmin=-top, vmax=top)
            if i == 0:
                a.text(-0.04, 0.5, t, transform=a.transAxes, rotation=90, ha="right", va="center", fontsize=10, color=P.INK_SECONDARY)
                bar(a, JET_BOX, 1, "1″ = 1,700 au" if r == 0 else "1″", (0.95, 0.05))
            if i == 2 and r == 0:
                a.text(0.04, 0.96, "red: here in 1995\nblue: here in 2014", transform=a.transAxes, va="top", fontsize=7.5, color=P.INK)
            if i == 1:
                (xa, ya), (xb, yb) = jets.JET_LINE
                a.plot([xa, xb], [ya, yb], ":", color="white", lw=1.0)
        a = fig.add_subplot(gs[r, 3])
        a.axhline(0, color=P.MUTED, lw=0.8)
        a.plot(along, prof[line]["early"], "-", color=BEFORE, lw=2, label="1995")
        a.plot(along, prof[line]["late"], "-", color=AFTER, lw=2, label="2014")
        a.set_yticks([])
        a.spines["left"].set_visible(False)
        a.grid(False, axis="y")
        hi = max(max(prof[line]["early"]), max(prof[line]["late"]))
        a.set_ylim(-0.25 * hi, 1.35 * hi)
        if r == 0:
            a.set_title("Brightness along the dotted line", fontsize=9, pad=4)
            a.legend(loc="upper right", bbox_to_anchor=(1.0, 0.92))
            a.set_xticklabels([])
        else:
            a.set_xlabel("position along the jet (arcseconds)")
        v = tip["lines"][line]["motion"]
        a.text(0.03, 0.97, f"tip moved {np.hypot(*v) / 1000:.2f}″: {float(drift.kms(np.hypot(*v), 19.425)):.0f} km/s", transform=a.transAxes, va="top", fontsize=8.5, color=P.INK_SECONDARY)
    _jet_tip_row(fig, rows[1].subgridspec(1, 4, width_ratios=[1, 1, 1, 1.15], wspace=0.07), tip, _json("webb.json"))
    P.save(fig, _out("fig07_the_jet"), dpi=170)


def _jet_tip_row(fig, gs, tip: dict, w: dict) -> None:
    """The jet's tip in three years, and how far it has come."""
    box = (985, 1055, 2900, 2970)
    (xa, ya), (xb, yb) = jets.JET_LINE
    n = float(np.hypot(xb - xa, yb - ya))
    u = np.array([xb - xa, yb - ya]) / n
    d = _json("jets.json")["profile"]
    s, early = np.array(d["along"]) / C.SCALE, np.array(d["H-alpha"]["early"])
    x, y = np.array([xa, ya]) + u * s[np.argmax(np.where((s > 40) & (s < 65), early, -1))]                 # the tip in 1995
    for i, (epoch, f, title) in enumerate((("1995", "F656N", "Tip, 1995 (Hα)"), ("2014", "F657N", "2014 (Hα)"), ("2022", "F187N", "2022, Webb (Paschen-α)"))):
        a = fig.add_subplot(gs[0, i])
        panel(a, stretch(cut(M.fill_gaps(M.load(epoch, f)), box), p=(2, 98.5), soft=0.7), box, title)
        for side in (-1, 1):
            a.plot(x - side * u[1] * np.array([5, 15]), y + side * u[0] * np.array([5, 15]), "-", color=P.YELLOW, lw=1.6)
        if i == 0:
            bar(a, box, 0.5, "0.5″", (0.95, 0.05))
            a.text(0.04, 0.05, "yellow: place\nof the tip in 1995", transform=a.transAxes, color="white", fontsize=7.5, va="bottom", path_effects=GLOW)
    a = fig.add_subplot(gs[0, 3])
    first, second = tip["mas"] / 1e3, w["knots"]["jet, tip"]["along_kms"] / drift.kms(1.0, w["years"]) / 1e3
    e1, e2 = float(np.mean(tip["err"])) / 1e3, w["quiet"]["error_mas"] / 1e3
    t = np.array([1995.25, 1995.25 + 19.425, 1995.25 + 19.425 + w["years"]])
    years = np.array([1994.0, 2025.0])
    press = L.NASA2015_JET["kms"] / L.PRESS_DISTANCE_PC / 4.740470463                                       # arcsec per year
    a.plot(years, (years - t[0]) * press, "--", color=P.C_PUBLISHED, lw=1.6)
    a.plot(years, (years - t[0]) * first / (t[1] - t[0]), "-", color=P.C_OURS, lw=1.2, alpha=0.5)
    a.errorbar(t[1:], [first, first + second], yerr=[e1, np.hypot(e1, e2)], fmt="o", color=P.C_OURS, ms=7, mec=P.SURFACE, mew=0.8, lw=1.4)
    a.plot(t[0], 0, "o", color=P.C_OURS, ms=7, mec=P.SURFACE, mew=0.8)
    a.text(2012.0, 0.44, "NASA's 450,000\nmiles per hour", ha="right", va="center", fontsize=8, color=P.INK_SECONDARY)
    a.text(2007.5, 0.10, f"{tip['kms']:.0f} km/s", ha="left", va="center", fontsize=8, color=P.INK_SECONDARY)
    a.set_xlim(1993, 2026)
    a.set_ylim(-0.04, 0.62)
    a.set_xticks([1995, 2014, 2022])
    a.yaxis.tick_right()
    a.spines["left"].set_visible(False)
    a.spines["right"].set_visible(True)
    a.set_title("Path of the tip (arcseconds)", fontsize=9, pad=4)


# --- 8. Everything that moves ----------------------------------------------------------------------------------------------

YEARS_AHEAD = 500.0


def fig_moving() -> None:
    P.use_style()
    d = _json("jets.json")
    img = M.load("2014", "F657N")
    dt = _json("drift.json")["pairs"]["[S II] 1995-2014"]["library"]["years"]
    k = YEARS_AHEAD / dt / 1e3 / C.SCALE            # mas moved -> grid pixels in the next 500 years
    fig = plt.figure(figsize=(11.2, 7.0))
    gs = fig.add_gridspec(2, 3, width_ratios=[2.0, 1, 1], wspace=0.05, hspace=0.12)
    full = (150, 3900, 100, 3900)
    ax = fig.add_subplot(gs[:, 0])
    panel(ax, 0.8 * stretch(K.shrink(cut(img, full), 3), (1, 99.7), 0.35), full, "Gas that moved by itself, 1995–2014")
    zooms = [((760, 1160, 2830, 3230), f"A. The jet, {d['features']['jet, tip']['kms']:.0f} km/s", "E23"), ((2290, 2510, 2150, 2350), f"C. The ring as a whole, {d['ring']['speed_kms']:.0f} km/s", "ring"),
             ((990, 1450, 2130, 2590), "B. Counter-shock, second flow", "second"), ((2480, 2620, 2470, 2590), "D. Beside the star ES-2", "ES-2")]
    for i, (b, t, g) in enumerate(zooms):
        a = fig.add_subplot(gs[i // 2, 1 + i % 2])
        w = max(b[1] - b[0], b[3] - b[2]) / 2
        cx, cy = (b[0] + b[1]) / 2, (b[2] + b[3]) / 2
        b = tuple(int(v) for v in (cx - w, cx + w, cy - w, cy + w))
        z = cut(M.load("2014", "F673N"), b)
        panel(a, 0.85 * stretch(z, (1, 99.6), 0.4), b, t)
        for n, f in d["features"].items():
            x, y = (f["box"][0] + f["box"][1]) / 2, (f["box"][2] + f["box"][3]) / 2
            if b[0] < x < b[1] and b[2] < y < b[3] and f["mas"] > 12 and g != "ring":
                arrow(a, x, y, f["motion"][0] * k, f["motion"][1] * k, gap=0.04 * w)
        if g == "ring":                             # its single arcs are measured too poorly for arrows of their own
            arrow(a, jets.RING_CENTRE[0] + 8, 2196, d["ring"]["drift"][0] * k, d["ring"]["drift"][1] * k)
        bar(a, b, 1 if w < 130 else 2)
        ax.add_patch(Rectangle((b[0], b[2]), b[1] - b[0], b[3] - b[2], fill=False, ec="white", lw=1.0))
        ax.text(b[0] - 25, b[3], t[0], color="white", fontsize=10, fontweight="bold", ha="right", va="top", path_effects=GLOW)
    bar(ax, full, 30, where=(0.96, 0.03))
    compass(ax, full, where=(0.88, 0.9), size=0.06)
    fig.text(0.13, 0.07, "Arrows: the way each knot will travel in the next 500 years at its measured speed.", fontsize=8.5, color=P.INK_SECONDARY)
    P.save(fig, _out("fig08_what_moves"), dpi=170)


# --- 9. Two hidden sources ---------------------------------------------------------------------------------------------------

FOOT_BOX, RING_BOX = (900, 1140, 2812, 3122), (2290, 2530, 2170, 2480)


def fig_hidden() -> None:
    """What drives the moving gas? Two sources that only Webb sees: at the foot of the jet, and above the ring."""
    P.use_style()
    d, found = _json("jets.json"), _json("sources.json")["sources"]
    years = _json("drift.json")["pairs"]["[S II] 1995-2014"]["library"]["years"]
    k = YEARS_AHEAD / years / 1e3 / C.SCALE
    fig, ax = plt.subplots(2, 4, figsize=(11.2, 7.9), gridspec_kw=dict(width_ratios=[1, 1, 1, 1.12], wspace=0.07, hspace=0.1))

    def ring_mark(a, xy):
        a.add_patch(plt.Circle(xy, 11, fill=False, ec=P.YELLOW, lw=1.4))

    def zoom(a, xy, where, axis, half=14):
        """The source at 4.4 micrometres, 1.1 arcsec of sky; short lines: the direction of the jet or outflow (position angle)."""
        x, y = xy
        b = (int(x) - half, int(x) + half + 1, int(y) - half, int(y) + half + 1)
        i = a.inset_axes(where)
        panel(i, stretch(cut(M.load("2022", "F444W"), b), (5, 99.9), 0.8), b, "")
        for s in i.spines.values():
            s.set(visible=True, color="white", lw=1.0)
        u = np.array(grid.rotate(np.sin(np.radians(axis)), np.cos(np.radians(axis))))
        for s in (-1, 1):
            i.plot(*np.array([np.array(xy) + s * 8.5 * u, np.array(xy) + s * 12.5 * u]).T, "-", color="white", lw=1.4)
        return i

    b, xy = FOOT_BOX, sources.PLACES["jet"]                                     # the left pillar
    for a, img, title, soft in ((ax[0, 0], M.load("2014", "F657N"), "Hubble 2014, Hα", 0.5), (ax[0, 1], M.load("2022", "F335M"), "Webb 2022, 3.35 µm", 0.5), (ax[0, 2], M.load("2022", "F470N"), "Webb 2022, 4.7 µm", 0.35)):
        panel(a, stretch(cut(M.fill_gaps(img), b), (1, 99.6), soft), b, title)
        ring_mark(a, xy)
    bar(ax[0, 0], b, 2)
    for n, (dx, dy) in {"jet, tip": (12, 4), "jet, far knot": (14, 0)}.items():
        q = d["features"][n]["box"]
        ax[0, 0].text(0.5 * (q[0] + q[1]) + dx, 0.5 * (q[2] + q[3]) + dy, n.split(", ")[1], color="white", fontsize=8, va="center", path_effects=GLOW)
    q = d["features"]["jet, far knot"]["box"]
    far = np.array([0.5 * (q[0] + q[1]), 0.5 * (q[2] + q[3])])
    u = (np.array(xy) - far) / np.hypot(*(np.array(xy) - far))
    ax[0, 2].plot(*np.array([far, np.array(xy) - 13 * u]).T, ":", color="white", lw=1.0)
    ax[0, 2].text(xy[0] - 14, xy[1] - 12, "hidden\nsource", color="white", fontsize=8, ha="right", va="top", path_effects=GLOW)
    everything = _json("sources.json")
    zoom(ax[0, 2], xy, (0.55, 0.45, 0.43, 0.33), everything["jet"]["axis_pa"])
    ax[0, 2].text(0.98, 0.79, "enlarged; lines:\nway of the jet", transform=ax[0, 2].transAxes, color="white", fontsize=7, ha="right", va="bottom", path_effects=GLOW)

    b, xy = RING_BOX, sources.PLACES["middle pillar"]                           # the middle pillar
    s2 = cut(M.load("2014", "F673N"), b)
    panel(ax[1, 0], stretch(s2, (1, 99.7), 0.5), b, "Hubble 2014, [S II]")
    arrow(ax[1, 0], jets.RING_CENTRE[0] + 8, 2200, d["ring"]["drift"][0] * k, d["ring"]["drift"][1] * k)
    bar(ax[1, 0], b, 2)
    top = 0.35 * float(np.nanpercentile(s2, 99.5))
    panel(ax[1, 1], ndi.gaussian_filter(np.nan_to_num(cut(H.load("F673N"), b)), 1.0), b, "1995 minus 2014, [S II]", cmap=P.CMAP_DIVERGING, vmin=-top, vmax=top)
    ax[1, 1].text(0.03, 0.03, "red: here in 1995\nblue: here in 2014", transform=ax[1, 1].transAxes, fontsize=7.5, color=P.INK)
    panel(ax[1, 2], stretch(cut(M.load("2022", "F470N"), b), (2, 99.7), 0.35), b, "Webb 2022, 4.7 µm")
    ring_mark(ax[1, 0], xy)
    ring_mark(ax[1, 2], xy)
    ax[1, 2].text(xy[0] + 14, xy[1] - 12, "hidden\nsource", color="white", fontsize=8, ha="left", va="top", path_effects=GLOW)
    i = zoom(ax[1, 2], xy, (0.55, 0.13, 0.43, 0.33), L.MCLEOD2015_FLOWS["axis_pa"])
    i.plot(*everything["middle pillar"]["maser_mean_place"], "+", color=P.YELLOW, ms=9, mew=1.8)
    ax[1, 2].text(0.98, 0.47, "enlarged; +: maser;\nlines: HH 1176", transform=ax[1, 2].transAxes, color="white", fontsize=7, ha="right", va="bottom", path_effects=GLOW)

    for a, n, b in ((ax[0, 3], "jet", FOOT_BOX), (ax[1, 3], "middle pillar", RING_BOX)):
        for f, v in found[n]["flux"].items():
            lam = C.FILTER_INFO[f]["wave"]
            if v["flux"] > 3 * v["err"]:
                a.errorbar(lam, v["flux"], v["err"], fmt="o", color=P.C_OURS, ms=6, lw=1.4, mec=P.SURFACE, mew=0.6)
            else:
                a.plot(lam, max(v["flux"], 0) + 2 * v["err"], "v", color=P.MUTED, ms=6)
        a.set_xscale("log")
        a.set_yscale("log")
        a.set_xlim(0.78, 18)
        a.set_ylim(0.05, 4000)
        a.set_xticks([1, 2, 5, 10, 15], ["1", "2", "5", "10", "15"])
        a.set_xticks([], minor=True)
        a.yaxis.tick_right()
        a.yaxis.set_label_position("right")
        a.spines["right"].set_visible(True)
        a.spines["left"].set_visible(False)
        a.set_ylabel("flux of the source (microjansky)")
        a.set_title("Nothing below 4 µm", fontsize=9, pad=4)
        a.set_box_aspect((b[3] - b[2]) / (b[1] - b[0]) / 1.12)
    ax[0, 3].text(0.05, 0.95, "triangles: upper limits", transform=ax[0, 3].transAxes, va="top", fontsize=7.5, color=P.INK_SECONDARY)
    ax[1, 3].set_xlabel("wavelength (µm)")
    for a, t in ((ax[0, 0], "Left pillar: the jet"), (ax[1, 0], "Middle pillar: the ring")):
        a.text(-0.04, 0.5, t, transform=a.transAxes, rotation=90, ha="right", va="center", fontsize=10, color=P.INK_SECONDARY)
    P.save(fig, _out("fig09_hidden_sources"), dpi=170)


# --- 10. Do the pillars shrink? ------------------------------------------------------------------------------------------------

def _edge_table(kind: str, name: str) -> dict:
    f = np.load(drift.OUT / f"fit_{drift._file(name, kind).name}")
    return {k: f[k] for k in f.files}


def fig_retreat() -> None:
    P.use_style()
    d = _json("drift.json")["pairs"]
    sim = _json("simulate.json")
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.2, 4.4), gridspec_kw=dict(width_ratios=[1.35, 1], wspace=0.12))
    f = _edge_table("library", "[S II] 1995-2014")
    r = d["[S II] 1995-2014"]["library"]
    use = f["use"].astype(bool)
    n = f["N"][use] / np.hypot(*f["N"][use].T)[:, None]
    m, e, chip = f["m"][use], f["err"][use], f["chip"][use]
    V0 = np.array(r["V"])
    own = np.array([r["chips"].get(str(c), {"V": r["V"]})["V"] for c in chip])
    along = ((m - own + V0) * n).sum(1)
    ang = np.degrees(np.arctan2(n[:, 1], n[:, 0])) % 360
    a.errorbar(ang, along, e, fmt="o", color="#a9c8ef", ms=3, lw=0.6, zorder=1)
    t = np.arange(0, 361)
    wave = V0[0] * np.cos(np.radians(t)) + V0[1] * np.sin(np.radians(t))
    a.plot(t, wave - r["r"], "-", color=P.C_OURS, lw=2.2, zorder=3)
    a.plot(t, wave - 47, "--", color=P.INK, lw=1.4, zorder=3)
    bins = np.arange(0, 361, 45)
    for lo, hi in zip(bins[:-1], bins[1:]):
        k = (ang >= lo) & (ang < hi)
        if k.sum() >= 4:
            w = 1 / (e[k] ** 2 + r["scatter"] ** 2)
            a.errorbar(np.average(ang[k], weights=w), np.average(along[k], weights=w), 1 / np.sqrt(w.sum()), fmt="o", color=P.INK, ms=6, lw=1.6, mec=P.SURFACE, mew=0.8, zorder=4)
    a.axhline(0, color=P.MUTED, lw=0.8)
    a.set_xlim(0, 360)
    a.set_xticks([0, 90, 180, 270, 360], ["right", "up", "left", "down", "right"])
    a.set_xlabel("direction the edge faces, from the pillar into the open")
    a.set_ylabel("outward shift of the edge, 1995–2014 (mas)")
    a.set_ylim(-115, 75)
    a.text(98, 14, "measured: a wave around zero,\nso the whole nebula shifted", fontsize=8, color=P.INK_SECONDARY, ha="left", va="bottom")
    a.text(212, -84, "expected if every surface\nretreated at 20 km/s", fontsize=8, color=P.INK_SECONDARY, ha="left")
    rows = [("[S II], 1995–2014", d["[S II] 1995-2014"]["library"], P.C_OURS), ("Hα, 1995–2021 (nearly pure Hα filters)", d["H-alpha 1995-2021"]["library"], P.C_OURS),
            ("Hα, 1995–2014, nitrogen left in", d["H-alpha 1995-2014"]["library"], P.MUTED), ("Hα, 1995–2014, half of the nitrogen removed", d["H-alpha 1995-2014, half the [N II] removed"]["library"], P.MUTED),
            ("Hα, 1995–2014, all of the nitrogen removed", d["H-alpha 1995-2014, all the [N II] removed"]["library"], P.MUTED)]
    if "starlit" in r:
        rows.insert(1, ("[S II], 1995–2014, only edges that face the stars", r["starlit"], P.C_OURS))
    b.axvline(0, color=P.INK, lw=0.8)
    behind = dict(facecolor=P.SURFACE, edgecolor="none", pad=1.2)
    for i, (t, q, c) in enumerate(rows):
        y = len(rows) + 1 - i
        b.errorbar(q["r_kms"], y, xerr=2 * q["r_err_kms"], fmt="o", color=c, ms=7, lw=2)
        b.text(-3.9, y + 0.24, t, fontsize=8, color=P.INK_SECONDARY, va="bottom", bbox=behind)
    s = sim["kernels"]["library"]
    y0 = 0.7
    k = float(drift.kms(1, 19.425))
    b.errorbar(s["r"] * k, y0, xerr=2 * s["r_err"] * k, fmt="s", color=P.C_OURS, ms=7, lw=2, mfc=P.SURFACE)
    b.plot([sim["truth"]["retreat"] * k] * 2, [y0 - 0.22, y0 + 0.22], "-", color=P.INK, lw=2)
    b.text(-3.9, y0 + 0.24, "made-up night: found, and (black) what was built in", fontsize=8, color=P.INK_SECONDARY, va="bottom", bbox=behind)
    b.set_yticks([])
    b.spines["left"].set_visible(False)
    b.grid(False, axis="y")
    b.set_xlim(-4, 5.4)
    b.set_xlabel("retreat of the surfaces (km/s), bars: ±2σ")
    b.set_ylim(0.2, len(rows) + 1.7)
    a.set_title("Every edge of the nebula, [S II]", fontsize=10)
    b.set_title("The same test, repeated", fontsize=10)
    P.save(fig, _out("fig10_do_they_shrink"))


# --- 11. The nitrogen trap -----------------------------------------------------------------------------------------------------

def fig_nitrogen() -> None:
    P.use_style()
    fig, ax = plt.subplots(1, 3, figsize=(11.2, 3.9), gridspec_kw=dict(width_ratios=[1.25, 1, 1], wspace=0.12))
    a = ax[0]
    for f, c, t in (("WFPC2-PC.F656N", BEFORE, "1995"), ("UVIS.F657N", AFTER, "2014"), ("UVIS.F656N", P.VIOLET, "2021")):
        d = np.loadtxt(C.FILTERS / f"{f}.dat")
        a.plot(d[:, 0], d[:, 1] / d[:, 1].max(), "-", color=c, lw=2, label=t)
    a.legend(loc="lower left", bbox_to_anchor=(0.6, 0.22), fontsize=9)
    for lam, t, s in ((dust.VACUUM["NII6548"], "[N II]", "center"), (dust.VACUUM["Ha"], "Hα", "center"), (dust.VACUUM["NII6583"], "[N II]", "center")):
        a.plot([lam * (1 + dust.V_LINE / dust.C_KMS)] * 2, [0, 1.04], ":", color=P.INK, lw=0.9)
        a.text(lam, 1.06, t, fontsize=8.5, ha=s, va="bottom")
    a.set_xlim(6520, 6640)
    a.set_ylim(0, 1.16)
    a.set_yticks([0, 0.5, 1])
    a.set_xlabel("wavelength (ångström)")
    a.set_ylabel("sensitivity of the filter (peak = 1)")
    a.set_title("Three “Hα” filters", fontsize=10, pad=8)
    b = (300, 1750, 2350, 3500)
    n2 = np.clip(dust.load("n2") / dust.load("ha"), 0, None)
    small = lambda v: K.shrink(cut(v, b), 4)  # noqa: E731
    m = matplotlib.colormaps["Blues"].copy()
    m.set_bad("white")
    im = ax[1].imshow(small(n2), extent=(b[0], b[1], b[2], b[3]), cmap=m, vmin=0, vmax=0.5, interpolation="nearest")
    ax[1].set_title("Nitrogen / hydrogen", fontsize=10, pad=8)
    d, mo = H.load("Halpha"), H.load("Halpha", "MODEL")
    jm = ax[2].imshow(small(ndi.gaussian_filter(np.nan_to_num(d), 1.5)) / np.nanmedian(mo), extent=(b[0], b[1], b[2], b[3]), cmap=P.CMAP_DIVERGING, vmin=-0.6, vmax=0.6, interpolation="nearest")
    ax[2].set_title("Fake “change” in Hα, 1995–2014", fontsize=10, pad=8)
    for q, i, t in ((ax[1], im, "[N II] 6583 / Hα"), (ax[2], jm, "1995 minus 2014 (1 = median nebula)")):
        q.set_xticks([])
        q.set_yticks([])
        q.grid(False)
        for s in q.spines.values():
            s.set_visible(False)
        cb = fig.colorbar(i, ax=q, orientation="horizontal", fraction=0.05, pad=0.04, aspect=30)
        cb.outline.set_visible(False)
        cb.set_label(t, fontsize=8.5)
    P.save(fig, _out("fig11_nitrogen_trap"), dpi=170)


# --- 12. Dust -----------------------------------------------------------------------------------------------------------------

def fig_dust() -> None:
    P.use_style()
    q = _json("dust.json")
    ha, pa, av = dust.load("ha"), dust.load("paa"), dust.load("av")
    y, x = np.where(np.isfinite(av))
    b = (int(x.min()), int(x.max()), int(y.min()), int(y.max()))
    small = lambda v: K.shrink(cut(v, b), 4)  # noqa: E731
    fig, ax = plt.subplots(1, 3, figsize=(11.2, 4.6), gridspec_kw=dict(wspace=0.05))
    for a, v, t in ((ax[0], ha, "Hα, red (0.656 µm)"), (ax[1], pa, "Paschen-α, infrared (1.875 µm)")):
        lim = np.nanpercentile(ha, [1, 99.6]) if a is ax[0] else np.nanpercentile(ha, [1, 99.6]) / q["ratio_median"]
        panel(a, stretch(small(v), soft=0.5, lim=tuple(lim)), b, t)
    m = matplotlib.colormaps["Blues"].copy()
    m.set_bad("white")
    im = ax[2].imshow(small(av), extent=(b[0], b[1], b[2], b[3]), cmap=m, vmin=1.5, vmax=4.5, interpolation="nearest")
    ax[2].set_xticks([])
    ax[2].set_yticks([])
    ax[2].grid(False)
    for s in ax[2].spines.values():
        s.set_visible(False)
    ax[2].set_title("Dust in front of the glow", fontsize=9, pad=4)
    c = ax[2].inset_axes([0.0, -0.07, 1.0, 0.03])
    cb = fig.colorbar(im, cax=c, orientation="horizontal", extend="both")
    cb.outline.set_visible(False)
    cb.set_label("visual extinction A$_V$ (magnitudes)", fontsize=8.5)
    P.save(fig, _out("fig12_dust"), dpi=170)


# --- 13. Honest colour ----------------------------------------------------------------------------------------------------------

def fig_colour() -> None:
    """The same three images of 2014 in four colour schemes and stretches."""
    P.use_style()
    step = 5
    full = (0, C.NPIX, 0, C.NPIX)
    keys = [k for k, _ in K.RELEASES["2014"]]
    im = {k: K.shrink(K.picture(*k), step) for k in keys}
    lay = {}
    for k in keys:
        p0, p1, soft, w = K.LEVELS[k]
        lo, hi = K.bounds(im[k], (p0, p1))
        lay[k] = (lo, hi, soft, w)
    seen = np.all([np.isfinite(im[k]) for k in keys], 0)

    def scheme(cols, straight=False):
        gas = {k: float(np.nanpercentile(im[k], 99.9)) for k in keys}
        out = K.compose([(np.clip(im[k] / gas[k], 0, 1) if straight else lay[k][3] * K.level(im[k], *lay[k][:3]), c) for k, c in zip(keys, cols)])
        return np.where(seen[..., None], out, np.nan)

    maps = K.line_maps()
    rgb, info = K.true_colour(maps, step)
    white = float(np.nanpercentile(info["luminance"], 98.5))
    true = K.gamma(rgb / np.nanpercentile(rgb, 98.5))
    pal = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    red = [(0.75, 0, 0.08), (1, 0.12, 0.1), (0.05, 0.75, 0.6)]
    fig, ax = plt.subplots(2, 2, figsize=(9.6, 10.4), gridspec_kw=dict(wspace=0.04, hspace=0.17))
    names = ("[S II]", "Hα", "[O III]")
    show_rgb(ax[0, 0], scheme(pal), full, "The released recipe: Hubble palette")
    swatches(ax[0, 0], list(zip(names, pal)), step=0.25)
    show_rgb(ax[0, 1], scheme(pal, straight=True), full, "Same colours, straight scale from zero")
    swatches(ax[0, 1], list(zip(names, pal)), step=0.25)
    show_rgb(ax[1, 0], scheme(red), full, "Each line in roughly its own hue")
    swatches(ax[1, 0], list(zip(names, red)), step=0.25)
    show_rgb(ax[1, 1], true, full, f"The light itself, brightened {round(200 / white, -4):,.0f} times")
    ax[1, 1].text(0.0, -0.035, "computed from the strengths of the lines and the starlight\n(for a screen of 200 cd/m²)", transform=ax[1, 1].transAxes, va="top", fontsize=7.5, color=P.INK_SECONDARY)
    P.save(fig, _out("fig13_honest_colour"), dpi=150)


# --- 14. Tests on made-up and on scrambled data -----------------------------------------------------------------------------------

def fig_controls() -> None:
    P.use_style()
    s, d, w = _json("simulate.json"), _json("jets.json"), _json("flow.json")
    fig, ax = plt.subplots(2, 2, figsize=(10.4, 7.2), gridspec_kw=dict(wspace=0.42, hspace=0.42))
    ax = ax.ravel()
    a = ax[0]
    k, true = s["knots"]["each"], s["truth"]["knot_motion"]
    wrong = {q["n"] for q in s["knots"]["wrong"]}
    a.axhline(0, color=P.MUTED, lw=0.8)
    a.axvline(0, color=P.MUTED, lw=0.8)
    a.plot(true, 0, "+", color=P.INK, ms=13, mew=1.6, zorder=5)
    a.plot([q["along"] for q in k if q["n"] not in wrong], [q["across"] for q in k if q["n"] not in wrong], "o", color=P.C_OURS, ms=5.5, mec=P.SURFACE, mew=0.8, alpha=0.85)
    for q in (q for q in k if q["n"] in wrong and q["found"]):
        a.errorbar(q["along"], q["across"], xerr=max(q["err"]), yerr=max(q["err"]), fmt="X", color=P.C_PUBLISHED, ms=8, mec=P.SURFACE, mew=0.8, lw=1.4)
        a.annotate("one came out wrong,\nwith the same small error", (q["along"], q["across"]), (-12, -14), textcoords="offset points", ha="left", va="top", fontsize=8, color=P.INK_SECONDARY)
    a.annotate("built in", (true, 0), (0, -26), textcoords="offset points", ha="center", va="top", fontsize=8, color=P.INK_SECONDARY)
    a.set_xlim(-640, 400)
    a.set_ylim(-330, 330)
    a.set_xlabel("found along the true direction (mas)")
    a.set_ylabel("found across it (mas)")
    a.set_title(f"{s['knots']['tried']} made-up knots", fontsize=9.5)
    a = ax[1]
    rows = [("library", "library of\nstar images"), ("stars", "stars in\nthe field"), ("round", "round blur")]
    for i, (n, t) in enumerate(rows):
        e = np.array(s["kernels"][n]["drift_error"])
        a.barh(2 - i, np.hypot(*e), height=0.5, color=P.C_OURS)
        a.text(np.hypot(*e) + 0.25, 2 - i, f"{np.hypot(*e):.1f} mas", va="center", fontsize=8.5, color=P.INK_SECONDARY)
    a.set_yticks([2, 1, 0], [t for _, t in rows])
    a.tick_params(axis="y", length=0, labelcolor=P.INK_SECONDARY)
    a.grid(False, axis="y")
    a.set_xlim(0, 12)
    a.set_xlabel("false drift of the whole nebula (mas)")
    a.set_title("Which blur for the 2014 image?", fontsize=9.5)
    a = ax[2]
    h = d["search"]
    v = [h["hits"]] + h["control_hits"]
    a.bar(range(len(v)), v, width=0.62, color=[P.C_OURS] + [P.MUTED] * (len(v) - 1))
    for i, q in enumerate(v):
        a.text(i, q + 0.8, str(q), ha="center", fontsize=8.5, color=P.INK_SECONDARY)
    a.set_xticks([0, 3], ["real", "lines paired with\na wrong place"])
    a.tick_params(axis="x", length=0, labelcolor=P.INK_SECONDARY)
    a.grid(False, axis="x")
    a.set_ylabel("patches that move")
    a.set_title(f"Blind search, {h['patches']:,} patches", fontsize=9.5)
    a = ax[3]
    q = w["lines"]["H-alpha 1995-2014"]["left pillar"]["single_patches"]
    a.axvline(0, color=P.MUTED, lw=0.8)
    a.axvline(w["carried_along_mas"], color=P.INK, lw=1.2, ls="--")
    a.text(w["carried_along_mas"] + 1.5, 3.72, f"gas at {w['sound_kms']:.0f} km/s", fontsize=8, color=P.INK_SECONDARY, va="center")
    rows = [("each patch alone,\nstarted at rest", *q["start at rest"]), ("each patch alone,\nstarted with the edges", *q["start with the edges"]),
            ("each patch alone,\nstarted further on", *q["start at twice their motion"]), ("all patches together,\nevery shift tried", w["up"], w["up_err"])]
    for i, (t, v, e) in enumerate(rows):
        a.errorbar(v, 3 - i, xerr=e, fmt="o", color=P.C_OURS if i == 3 else P.MUTED, ms=7, lw=2)
    a.set_yticks([3, 2, 1, 0], [r[0] for r in rows])
    a.tick_params(axis="y", length=0, labelcolor=P.INK_SECONDARY)
    a.grid(False, axis="y")
    a.set_ylim(-0.6, 4.0)
    a.set_xlim(-48, 62)
    a.set_xlabel("outward motion of the glow above the heads (mas)")
    a.set_title("A motion that follows the start", fontsize=9.5)
    P.save(fig, _out("fig14_controls"))


ALL = {k[4:]: v for k, v in list(globals().items()) if k.startswith("fig_")}


def run(only: list[str] | None = None, log=print) -> None:
    for name, f in ALL.items():
        if only and not any(w in name for w in only):
            continue
        f()
        log(f"figure: {name}")


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    run(sys.argv[1:], log=lambda s: print(s, flush=True))
