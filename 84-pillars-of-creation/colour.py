"""Colour: which filter became which colour, and what the stretch does.

Every astronomical picture is three choices made by a person: which filters, which screen colour stands for each
filter, and how brightness is squeezed into the 0-255 a screen can show. All three are explicit here.

`true_colour` makes the fourth picture nobody releases: the colour the light itself has, from the measured
strengths of the emission lines and the standard eye (CIE 1931).
"""

from __future__ import annotations

import json
import warnings

import numpy as np
from scipy import ndimage as ndi

import combine as M
import config as C
import dust

# release: [(filter image, screen colour)]; colours as the release notes name them
RELEASES = {
    "1995": [(("1995", "F673N"), (1, 0, 0)), (("1995", "F656N"), (0, 1, 0)), (("1995", "F502N"), (0, 0, 1))],
    "2014": [(("2014", "F673N"), (1, 0, 0)), (("2014", "F657N"), (0, 1, 0)), (("2014", "F502N"), (0, 0, 1))],
    "2014 infrared": [(("2014", "F160W"), (1.0, 0.45, 0.0)), (("2014", "F110W"), (0.0, 0.55, 1.0))],
    "2022 NIRCam": [(("2022", "F470N"), (1.0, 0.0, 0.0)), (("2022", "F444W"), (1.0, 0.5, 0.0)), (("2022", "F335M"), (1.0, 1.0, 0.0)),
                    (("2022", "F200W"), (0.0, 1.0, 1.0)), (("2022", "F187N"), (0.0, 0.0, 1.0)), (("2022", "F090W"), (0.5, 0.0, 1.0))],
    "2022 MIRI": [(("2022", "F1500W"), (1, 0, 0)), (("2022", "F1130W"), (0, 1, 0)), (("2022", "F770W"), (0, 0, 1))],
}
# stretch per image: (percentile shown as black, percentile shown as full, softening, weight in the sum)
LEVELS = {
    ("1995", "F673N"): (1.0, 99.75, 0.22, 1.0), ("1995", "F656N"): (0.5, 99.6, 0.35, 0.92), ("1995", "F502N"): (0.5, 99.6, 0.5, 1.0),
    ("2014", "F673N"): (1.0, 99.75, 0.22, 1.0), ("2014", "F657N"): (0.5, 99.6, 0.35, 0.92), ("2014", "F502N"): (0.5, 99.6, 0.5, 1.0),
    ("2014", "F160W"): (0.5, 99.3, 0.08, 1.0), ("2014", "F110W"): (0.5, 99.3, 0.08, 1.0),
    ("2022", "F470N"): (2.0, 99.6, 0.12, 0.75), ("2022", "F444W"): (2.0, 99.6, 0.10, 0.75), ("2022", "F335M"): (2.0, 99.7, 0.16, 0.62),
    ("2022", "F200W"): (2.0, 99.4, 0.10, 0.50), ("2022", "F187N"): (1.0, 99.6, 0.30, 0.85), ("2022", "F090W"): (1.0, 99.4, 0.15, 0.35),
    ("2022", "F1500W"): (1.0, 99.7, 0.15, 1.0), ("2022", "F1130W"): (1.0, 99.7, 0.15, 0.95), ("2022", "F770W"): (1.0, 99.7, 0.15, 1.0),
}


def picture(epoch: str, filt: str, reach: int = 10) -> np.ndarray:
    """A mosaic prepared for display only: gaps filled, burnt-out star cores set to the brightest value around."""
    img = M.load(epoch, filt)
    out = M.fill_gaps(img, reach)
    lab, n = ndi.label(~np.isfinite(out))
    top, bright = np.nanpercentile(img, 99.99), np.nanpercentile(img, 98)
    for k, box in enumerate(ndi.find_objects(lab), 1):
        b = tuple(slice(max(0, q.start - 6), q.stop + 6) for q in box)
        hole = lab[b] == k
        if hole.sum() > 6000:                                    # the edge of the field, not a gap in it
            continue
        ring = ndi.binary_dilation(hole, iterations=4) & np.isfinite(out[b])
        if ring.any():
            v = float(np.median(out[b][ring]))
            out[b][hole] = top if v > bright else v               # a burnt-out star, or a dead spot of the detector
    return out


def level(img: np.ndarray, lo: float, hi: float, soft: float) -> np.ndarray:
    """Brightness -> 0..1. soft -> infinity is a straight line; small values lift the faint parts (asinh)."""
    v = np.clip((img - lo) / (hi - lo), 0, 1)
    return np.arcsinh(v / soft) / np.arcsinh(1 / soft)


def bounds(img: np.ndarray, p: tuple[float, float]) -> tuple[float, float]:
    f = img[::3, ::3]
    lo, hi = np.nanpercentile(f[np.isfinite(f)], p)
    return float(lo), float(hi)


def compose(layers: list[tuple[np.ndarray, tuple[float, float, float]]]) -> np.ndarray:
    """Coloured layers projected on one screen, as with several slide projectors: 1 - product(1 - layer)."""
    out = np.ones(layers[0][0].shape + (3,), np.float32)
    for v, c in layers:
        out *= 1 - np.nan_to_num(v)[..., None] * np.array(c, np.float32)
    return 1 - out


def release(name: str, step: int = 2, images: dict | None = None) -> np.ndarray:
    """Our version of a released picture (float RGB, 0-1), from our own mosaics; `step`: average n x n pixels."""
    layers = []
    for key, col in RELEASES[name]:
        img = picture(*key) if images is None else images[key]
        p0, p1, soft, w = LEVELS[key]
        lo, hi = bounds(img, (p0, p1))
        layers.append((w * level(shrink(img, step), lo, hi, soft), col))
    rgb = compose(layers)
    seen = np.all([np.isfinite(v) for v, _ in layers], 0)
    return np.where(seen[..., None], rgb, np.nan).astype(np.float32)


def shrink(img: np.ndarray, n: int) -> np.ndarray:
    if n == 1:
        return img
    h, w = img.shape[0] // n * n, img.shape[1] // n * n
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return np.nanmean(img[:h, :w].reshape(h // n, n, w // n, n, *img.shape[2:]), (1, 3))


# --- the colour of the light itself ------------------------------------------------------------------------------

def eye(lam: float) -> np.ndarray:
    """CIE 1931 colour-matching functions x, y, z (Wyman, Sloan & Shirley 2013, multi-lobe fit); lam in nm."""
    g = lambda a, m, s1, s2: a * np.exp(-0.5 * ((lam - m) * (s1 if lam < m else s2)) ** 2)  # noqa: E731
    return np.array([g(1.056, 599.8, 0.0264, 0.0323) + g(0.362, 442.0, 0.0624, 0.0374) + g(-0.065, 501.1, 0.0490, 0.0382),
                     g(0.821, 568.8, 0.0213, 0.0247) + g(0.286, 530.9, 0.0613, 0.0322),
                     g(1.217, 437.0, 0.0845, 0.0278) + g(0.681, 459.0, 0.0385, 0.0725)])


ZODIACAL = 4.5e-18                  # sunlight scattered by dust in the solar system, V = 22.3 mag/arcsec2 (WFC3 handbook, table 9.4)
XYZ_TO_RGB = np.array([[3.2406, -1.5372, -0.4986], [-0.9689, 1.8758, 0.0415], [0.0557, -0.2040, 1.0570]])


def line_maps(size: float = 1.5) -> dict[str, np.ndarray]:
    """Surface brightness of the visible lines on our 2014 images (erg/s/cm2/arcsec2), starlight included.

    H-alpha + [N II] is measured as one sum (their colours are the same to the eye); H-beta, which no filter
    covers, follows from H-alpha, the intrinsic ratio 2.86 and the dust we measured.
    """
    raw = picture("1995", "F547M")
    gone = ~np.isfinite(raw)
    smooth = ndi.gaussian_filter(np.nan_to_num(dust.starless(raw)), 8) / np.maximum(ndi.gaussian_filter((~gone).astype(float), 8), 1e-3)
    sharp = ndi.gaussian_filter(np.nan_to_num(raw), 1.0)
    f547 = np.where(sharp > 1.6 * smooth + 1e-17, sharp, smooth) - ZODIACAL          # short, noisy exposure: smooth all but the stars
    f547 = np.where(gone, np.nan, np.clip(f547, 0, None))
    s = {f: ndi.gaussian_filter(np.nan_to_num(picture("2014", f)), size) for f in ("F657N", "F673N", "F502N")}
    ha = np.clip(s["F657N"] - f547, 0, None) / dust.response("F657N", "Ha")
    s2 = np.clip(s["F673N"] - f547, 0, None) / _resp("UVIS.F673N", 6725.0)
    o3 = np.clip(s["F502N"] - f547, 0, None) / _resp("UVIS.F502N", 5008.2)
    q = dust.load("av")
    av = float(np.nanmedian(q))
    hb = ha * 0.88 / 2.86 * 10 ** (-0.4 * av * (dust.ccm(0.4861) - dust.ccm(0.6563)))
    return dict(ha=ha, s2=s2, o3=o3, hb=hb, star=f547)


def _resp(curve: str, lam: float) -> float:
    d = np.loadtxt(C.FILTERS / f"{curve}.dat")
    return float(np.interp(lam, d[:, 0], d[:, 1]) * lam / np.trapezoid(d[:, 1] * d[:, 0], d[:, 0]))


def true_colour(maps: dict[str, np.ndarray], step: int = 2) -> tuple[np.ndarray, dict]:
    """The nebula as light, not as filters: every line gets the colour of its own wavelength, in its measured
    strength. Returns linear RGB (peak not yet scaled) and the luminance in cd/m2."""
    lines = {"ha": [(656.5, 1.0)], "s2": [(672.5, 1.0)], "o3": [(500.8, 1.0), (496.0, 1 / 2.98)], "hb": [(486.3, 1.0)]}
    xyz = 0.0
    for k, parts in lines.items():
        m = shrink(maps[k], step)[..., None]
        for lam, w in parts:
            xyz = xyz + m * w * eye(lam)
    # starlight: a flat spectrum from 380 to 780 nm at the level F547M measures
    lam = np.arange(380, 781, 5.0)
    xyz = xyz + shrink(maps["star"], step)[..., None] * np.sum([eye(v) for v in lam], 0) * 50.0
    # 1 erg/s/cm2/arcsec2 = 1e-3 W/m2 / 2.3504e-11 sr
    lum = 683.0 * xyz[..., 1] * 1e-3 / 2.3504e-11
    rgb = np.clip(xyz @ XYZ_TO_RGB.T, 0, None)
    return rgb, dict(luminance=lum)


def gamma(rgb: np.ndarray) -> np.ndarray:
    """Linear light -> sRGB screen values."""
    v = np.clip(rgb, 0, 1)
    return np.where(v <= 0.0031308, 12.92 * v, 1.055 * v ** (1 / 2.4) - 0.055)


def facts(log=print) -> dict:
    """The nebula as an eye would receive it: how bright, which colour, and what makes up its light."""
    maps = line_maps()
    rgb, info = true_colour(maps, 5)
    lum = info["luminance"]
    med = float(np.nanmedian(lum))
    v = np.nanmedian(rgb.reshape(-1, 3), 0)
    parts = {}
    for name in ("ha", "s2", "o3", "hb", "star"):
        one = {k: (q if k == name else np.where(np.isfinite(q), 0.0, np.nan)) for k, q in maps.items()}
        parts[name] = float(np.nanmedian(true_colour(one, 5)[1]["luminance"]))
    total = sum(parts.values())
    out = dict(luminance_cd_m2=float(f"{med:.2g}"), brightest_1_percent=float(f"{np.nanpercentile(lum, 99):.2g}"),
               screen_colour=[round(float(q), 3) for q in gamma(v / v.max())], share_of_brightness={k: round(q / total, 3) for k, q in parts.items()})
    log(f"light of the nebula: median {out['luminance_cd_m2']} cd/m2 (below about 0.001 the eye sees no colour at all); as a screen colour {out['screen_colour']}; "
        f"brightness made of {out['share_of_brightness']}")
    (C.WORK / "colour.json").write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    facts(lambda s: print(s, flush=True))
