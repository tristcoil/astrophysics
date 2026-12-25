"""How much dust lies in front of the glowing hydrogen? H-alpha (0.656 um) against Paschen-alpha (1.875 um).

Recombining hydrogen emits both lines in a fixed ratio, about 8.4 to 1. Dust dims the red line much more than the
infrared one, so wherever the measured ratio is lower, dust stands in front of (part of) the glow.

    python dust.py
"""

from __future__ import annotations

import json
import warnings

import numpy as np
from astropy.io import fits
from scipy import ndimage as ndi

import combine as M
import config as C

C_KMS = 299792.458
VACUUM = {"Ha": 6564.61, "NII6583": 6585.27, "NII6548": 6549.86, "Paa": 18756.13, "SII6716": 6718.29, "SII6731": 6732.67, "OIII5007": 5008.24}
INTRINSIC = 8.45                    # H-alpha / Paschen-alpha energy ratio, case B, 10^4 K, 10^3 cm^-3 (Storey & Hummer 1995)
CURVE = {"F656N95": "WFPC2-PC.F656N", "F657N": "UVIS.F657N", "F656N21": "UVIS.F656N", "F187N": "NIRCam.F187N", "F200W": "NIRCam.F200W"}
V_LINE = 10.0                       # heliocentric speed of the gas, km/s (only matters for the narrowest filters)
# Extinction relative to V: Cardelli, Clayton & Mathis (1989) with R_V = 3.75 (McLeod et al. 2015 for these pillars)
R_V = 3.75


def ccm(wave_um: float, rv: float = R_V) -> float:
    """A(lambda)/A(V) after Cardelli, Clayton & Mathis 1989 (0.3-3.3 um)."""
    x = 1 / wave_um
    if x < 1.1:
        a, b = 0.574 * x**1.61, -0.527 * x**1.61
    else:
        y = x - 1.82
        a = 1 + 0.17699 * y - 0.50447 * y**2 - 0.02427 * y**3 + 0.72085 * y**4 + 0.01979 * y**5 - 0.77530 * y**6 + 0.32999 * y**7
        b = 1.41338 * y + 2.28305 * y**2 + 1.07233 * y**3 - 5.38434 * y**4 - 0.62251 * y**5 + 5.30260 * y**6 - 2.09002 * y**7
    return a + b / rv


def response(name: str, line: str, v: float = V_LINE) -> float:
    """Surface brightness (per A) that 1 erg/s/cm2/arcsec2 of a line gives in a filter: its sensitivity at the
    line over the area under its curve."""
    d = np.loadtxt(C.FILTERS / f"{CURVE[name]}.dat")
    lam = VACUUM[line] * (1 + v / C_KMS)
    return float(np.interp(lam, d[:, 0], d[:, 1]) * lam / np.trapezoid(d[:, 1] * d[:, 0], d[:, 0]))


def starless(img: np.ndarray, size: int = 21, k: float = 4.0) -> np.ndarray:
    """Replace stars by their surroundings: pixels far above the local median, and their neighbours."""
    f = M.fill_gaps(img, 8)
    ok = np.isfinite(f)
    f = np.where(ok, f, np.nanmedian(f)).astype(np.float32)
    small = f[::2, ::2]
    med = ndi.zoom(ndi.median_filter(small, size // 2 | 1), 2, order=1)[: f.shape[0], : f.shape[1]]
    d = f - med
    s = 1.4826 * np.median(np.abs(d[ok]))
    star = ndi.binary_dilation(d > k * s + 0.12 * np.abs(med), iterations=2)
    return np.where(ok, np.where(star, med, f), np.nan).astype(np.float32)


def lines(size: float = 4.0) -> dict:
    """H-alpha, [N II] and Paschen-alpha surface brightness (erg/s/cm2/arcsec2) at about 0.4" resolution."""
    s = {n: ndi.gaussian_filter(np.nan_to_num(starless(M.load(e, f)), nan=0.0), size) / np.maximum(
        ndi.gaussian_filter(np.isfinite(M.fill_gaps(M.load(e, f), 8)).astype(np.float32), size), 1e-3)
        for n, e, f in (("F656N95", "1995", "F656N"), ("F657N", "2014", "F657N"), ("F547M", "1995", "F547M"),
                        ("F187N", "2022", "F187N"), ("F200W", "2022", "F200W"))}
    ok = np.isfinite(M.fill_gaps(M.load("1995", "F656N"), 8)) & np.isfinite(M.fill_gaps(M.load("2022", "F187N"), 8)) & np.isfinite(M.fill_gaps(M.load("2014", "F657N"), 8))
    # two filters, two unknowns: H-alpha and [N II] (the two [N II] lines have a fixed 1:3 ratio); starlight from F547M
    A = np.array([[response(n, "Ha"), response(n, "NII6583") + response(n, "NII6548") / 3.05] for n in ("F656N95", "F657N")])
    y = np.stack([s["F656N95"] / CAL_1995 - s["F547M"], s["F657N"] - s["F547M"]], -1)
    ha, n2 = np.moveaxis(np.einsum("ij,...j->...i", np.linalg.inv(A), y), -1, 0)
    # Paschen-alpha is inside F187N and inside the 20 times wider F200W; everything else is smooth
    a, b = response("F187N", "Paa"), response("F200W", "Paa")
    paa = (s["F187N"] - s["F200W"]) / (a - b)
    m = lambda q: np.where(ok, q, np.nan).astype(np.float32)  # noqa: E731
    return dict(ha=m(ha), n2=m(n2), paa=m(paa), cont=m(s["F200W"] - b * paa))


CAL_1995 = 0.93                     # our 1995 fluxes run 7 % below those of 2014 (stars and nebula agree: photometry.py)
TIPS = {"left pillar": (946, 2763), "middle pillar": (2435, 2209), "right pillar": (3190, 1360)}       # grid pixels; circles of 3 arcsec, as in McLeod et al. (2015)


def extinction(q: dict) -> np.ndarray:
    """A(V) that a dust screen would need to turn the intrinsic ratio into the measured one."""
    with np.errstate(all="ignore"):
        d = 2.5 * np.log10(INTRINSIC / (q["ha"] / q["paa"]))
    return np.where((q["ha"] > 0) & (q["paa"] > 0), d / (ccm(0.6563) - ccm(1.8751)), np.nan).astype(np.float32)


def run(log=print) -> dict:
    q = lines()
    q["av"] = extinction(q)
    p = C.WORK / "dust.fits"
    hdus = [fits.PrimaryHDU()] + [fits.ImageHDU(v, name=k.upper()) for k, v in q.items()]
    fits.HDUList(hdus).writeto(p, overwrite=True)
    f = np.isfinite(q["av"])
    pc = np.nanpercentile(q["av"][f], [5, 25, 50, 75, 95])
    out = dict(av_percentiles=dict(zip(("5", "25", "50", "75", "95"), pc.round(2).tolist())), ratio_median=round(float(np.nanmedian(q["ha"] / q["paa"])), 3),
               n2_over_ha_median=round(float(np.nanmedian(q["n2"] / q["ha"])), 3), a_ha=round(ccm(0.6563), 3), a_paa=round(ccm(1.8751), 3))
    yy, xx = np.mgrid[0:C.NPIX, 0:C.NPIX]
    out["tips"] = {n: round(float(np.nanmedian(q["av"][np.hypot(xx - x, yy - y) < 3 / C.SCALE])), 2) for n, (x, y) in TIPS.items()}
    log(f"H-alpha/Pa-alpha median {out['ratio_median']} (no dust: {INTRINSIC}); A_V 5/25/50/75/95 %: {out['av_percentiles']}; near the tips: {out['tips']}; [N II]6583/Ha {out['n2_over_ha_median']}")
    (C.WORK / "dust.json").write_text(json.dumps(out, indent=1))
    return out


def load(name: str) -> np.ndarray:
    with fits.open(C.WORK / "dust.fits") as h:
        return h[name.upper()].data


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    run(lambda s: print(s, flush=True))
