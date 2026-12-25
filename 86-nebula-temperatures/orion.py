"""The bright part of the Orion Nebula with MUSE: 650,000 spectra over 5.9' x 4.9'.

Weilbacher et al. (2015, A&A 582, A114) covered the field with 60 exposures of 5 s in one hour of
MUSE's commissioning. The cube sees stars 0.8" wide, three times sharper than the fibre survey of
``ppak.py``, and reaches the sulphur thermometer in the far red. It begins at 4595 A, so
[O III] 4363 is missing and T[O III] still comes from the fibres.

``lines()`` measures the lines in every pixel, ``gas()`` turns them into maps, ``published()``
reads the maps of the MUSE team, to compare.
"""

from __future__ import annotations

import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import atoms as A  # noqa: E402
import config as C  # noqa: E402
import gas as G  # noqa: E402
import linemaps as M  # noqa: E402
import numpy as np  # noqa: E402

THETA1C = (83.818599, -5.389689)              #: J2000 degrees; the origin of all Orion maps here
SYSTEMIC = 18.0                               #: km/s, heliocentric
T_GAS, DENS, R_V = 8700.0, 4000.0, 5.5        #: for hydrogen, and Orion's large dust grains
PIXEL = 0.4                                   #: arcsec, after averaging 2 x 2
#: Windows: (low, high, polynomial terms, whose velocity and width, lines).
WINDOWS = {
    "hb": (4847.0, 4880.0, 2, "high", {"Hb": 4861.33}),
    "4959": (4946.0, 4972.0, 2, "high", {"[O III] 4959": 4958.91}),
    "5007": (4992.0, 5021.0, 2, "high", {"[O III] 5007": 5006.84, "He I 5016": 5015.68}),
    "cliii": (5507.0, 5549.0, 2, "high", {"[Cl III] 5518": 5517.72, "[Cl III] 5538": 5537.88}),
    "5755": (5735.0, 5775.0, 2, "low", {"[N II] 5755": 5754.64, "Si III 5740": 5739.73}),
    "5876": (5863.0, 5888.0, 2, "high", {"He I 5876": 5875.62}),
    "6312": (6291.0, 6329.0, 2, "high", {"[O I] 6300": 6300.30, "[S III] 6312": 6312.08}),
    "ha": (6535.0, 6605.0, 2, "low", {"[N II] 6548": 6548.05, "Ha": 6562.80, "C II 6578": 6578.05,
                                      "[N II] 6584": 6583.45}),
    "6678": (6665.0, 6692.0, 2, "high", {"He I 6678": 6678.15}),
    "sii": (6702.0, 6745.0, 2, "low", {"[S II] 6716": 6716.44, "[S II] 6731": 6730.82}),
    "p10": (9005.0, 9027.0, 2, "high", {"P10": 9014.91}),
    "9069": (9055.0, 9083.0, 2, "high", {"[S III] 9069": 9068.92}),
    "p9": (9215.0, 9243.0, 2, "high", {"P9": 9229.01}),
}
#: Stretches without lines (Angstrom), where the light between the lines is averaged directly. Next to
#: a bright line a fit is no good for that: the line's own wings upset it from pixel to pixel.
LIGHT = {4874.0: (4870.0, 4879.0), 4981.0: (4973.0, 4989.0), 5528.0: (5524.0, 5532.0),
         5767.0: (5762.0, 5772.0), 6322.0: (6318.0, 6327.0), 6697.0: (6690.0, 6704.0)}


class Mosaic:
    """The wavelength windows on disk, with the interface that ``linemaps`` expects."""

    def __init__(self):
        self.files = {w: C.RAW_DIR / "orion_muse" / f"{w[0]}-{w[1]}.npy"
                      for w in C.MUSE_ORION_WINDOWS}
        _, ny, nx = C.MUSE_ORION_SHAPE
        self.shape = (ny // 2, nx // 2)

    def offsets(self) -> tuple:
        """Arcseconds east and north of theta1 Ori C for every averaged pixel."""
        w = C.MUSE_ORION_WCS
        x = 2 * np.arange(self.shape[1]) + 1.5 - w["x"]
        y = 2 * np.arange(self.shape[0]) + 1.5 - w["y"]
        east = (w["ra"] - THETA1C[0]) * np.cos(np.radians(THETA1C[1])) * 3600 - x * w["step"] * 3600
        north = (w["dec"] - THETA1C[1]) * 3600 + y * w["step"] * 3600
        return np.meshgrid(east, north)

    def window(self, lo: float, hi: float) -> tuple:
        """Wavelengths and data [spectrum, channel] between two wavelengths (errors: None)."""
        first, step = C.MUSE_ORION_WAVE
        for (a, b), path in self.files.items():
            if a <= lo and hi <= b and path.exists():
                k = np.arange(np.ceil((a - first) / step - 1e-6), np.floor((b - first) / step + 1e-6) + 1)
                wave = first + step * k
                use = np.flatnonzero((wave >= lo - 1e-6) & (wave <= hi + 1e-6))
                data = np.load(path, mmap_mode="r")[use[0]:use[-1] + 1]
                return wave[use], np.asarray(data, "f4").reshape(len(use), -1).T, None
        raise KeyError(f"{lo}-{hi} A is not on disk")

    def map(self, values) -> np.ndarray:
        return np.asarray(values).reshape(self.shape)


def _boxes(shape: tuple, size: int = 90) -> np.ndarray:
    """Labels of large square boxes, whose summed spectra show how far each window's lines sit from
    the reference line."""
    y, x = np.mgrid[0:shape[0], 0:shape[1]] // size
    return (y * (x.max() + 1) + x).ravel()


LINES_FILE = C.CACHE_DIR / "orion_muse_lines.npz"


@lru_cache(maxsize=1)
def _stored() -> dict:
    """The measured lines, read from disk once and locked against changes."""
    with np.load(LINES_FILE) as z:
        out = {k: z[k] for k in z.files}
    for q in out.values():
        q.flags.writeable = False
    return out


def lines(force: bool = False, only: tuple | None = None, verbose: bool = True) -> dict:
    """Line fluxes [y, x] in 1e-20 erg/s/cm2 per 0.2" pixel with their errors, and the light between
    the lines (per A) at the wavelengths of ``LIGHT``."""
    if LINES_FILE.exists() and not force and only is None:
        return dict(_stored())
    cube = Mosaic()
    ref = M.reference(cube, SYSTEMIC, (4850, 4872), sigma_max=1.7)
    labels, (east, north) = _boxes(cube.shape), cube.offsets()
    out = {"east": east, "north": north, "velocity": cube.map(ref["high"][0]),
           "velocity_nii": cube.map(ref["low"][0]), "sigma": cube.map(ref["high"][1])}
    for key, window in WINDOWS.items():
        if only is not None and key not in only:
            continue
        fit, dv, ds, _ = M.fit_window(cube, window, ref, labels)
        if verbose:
            print(f"  {key:6s} shift {dv:+5.1f} km/s, width x {ds:.3f}", flush=True)
        for line in window[4]:
            out[line], out[line + "_err"] = (cube.map(fit[k][line]) for k in ("flux", "err"))
    for wave, span in LIGHT.items():
        try:
            out[f"light {wave:.0f}"] = cube.map(np.nanmean(cube.window(*span)[1], axis=1))
        except KeyError:                                              # window not on disk
            continue
    if only is not None:
        return out
    np.savez_compressed(LINES_FILE, **{k: np.asarray(v, "f4") for k, v in out.items()})
    for kept in (_stored, _complete, starlight, stars):
        kept.cache_clear()
    return dict(_stored())


@lru_cache(maxsize=None)
def published(name: str) -> np.ndarray:
    """A map of Weilbacher et al. (2015) averaged onto our pixels (median of the four)."""
    from astropy.io import fits
    with fits.open(C.RAW_DIR / "orion_muse" / C.MUSE_ORION_MAPS[name]) as h:
        q = np.squeeze(next(x.data for x in h if x.data is not None)).astype(float)
    q = np.where(np.isfinite(q) & (q > (-5 if name == "c" else 0)), q, np.nan)
    ny, nx = q.shape[0] // 2, q.shape[1] // 2
    with np.errstate(all="ignore"):
        return np.nanmedian(q[:2 * ny, :2 * nx].reshape(ny, 2, nx, 2).transpose(0, 2, 1, 3)
                            .reshape(ny, nx, 4), axis=2)




def _theory(a: str, b: str) -> float:
    return float(A.hydrogen(a, T_GAS, DENS) / A.hydrogen(b, T_GAS, DENS))


def gas(m: dict | None = None, smooth: dict | None = None) -> dict:
    """Maps of the gas. ``smooth``: signal-to-noise asked of the faint lines, by name; each ratio
    is averaged over just as many pixels as its faintest line needs."""
    m = lines() if m is None else m
    sn = {"5755": 25.0, "6312": 25.0, "cliii": 20.0} | (smooth or {})
    mask = np.isfinite(m["Ha"]) & (m["Hb"] > 0)
    t_he = float(A.helium("He I 5876", T_GAS, DENS) / A.helium("He I 6678", T_GAS, DENS))
    out = {k: m[k] for k in ("east", "north", "Ha", "Hb")}
    out["c"] = A.c_hbeta(m["Ha"] / m["Hb"], _theory("Ha", "Hb"), R_V)
    dust = lambda wave, ref: 10.0 ** (out["c"] * (A.reddening(wave, R_V)          # noqa: E731
                                                  - A.reddening(ref, R_V)))
    out["Hb clean"] = m["Hb"] * 10 ** out["c"]
    out["[O III]/Hb"] = m["[O III] 5007"] / m["Hb"] * dust(5006.8, 4861.3)
    out["[N II]/Ha"] = m["[N II] 6584"] / m["Ha"]
    out["[S II]/Ha"] = (m["[S II] 6716"] + m["[S II] 6731"]) / m["Ha"]
    # Density: [S II] from single pixels, [Cl III] smoothed
    diag = A.diagnostic("n[S II]")
    out["n[S II]"] = diag.density(m["[S II] 6731"] / m["[S II] 6716"], 9000.0)
    dens = np.where(np.isfinite(out["n[S II]"]), out["n[S II]"], np.nanmedian(out["n[S II]"]))
    q, e, _ = G.smooth(m, ("[Cl III] 5538", "[Cl III] 5518"), {"[Cl III] 5518": sn["cliii"]}, mask)
    out["n[Cl III]"] = A.diagnostic("n[Cl III]").density(q["[Cl III] 5538"] / q["[Cl III] 5518"],
                                                         9000.0)
    # Error of the flux scale between 5800 and 6600 A, from two helium lines of known ratio
    ok = mask & (m["He I 6678"] > 20 * m["He I 6678_err"])
    level = float(np.nanmedian((m["He I 5876"] / m["He I 6678"] * dust(5875.6, 6678.2))[ok]) / t_he)
    out["red-yellow scale"] = np.array(level)
    # T[N II]: 5755 and 6584 averaged together
    q, e, w = G.smooth(m, ("[N II] 5755", "[N II] 6584"), {"[N II] 5755": sn["5755"]}, mask)
    diag = A.diagnostic("T[N II]")
    ratio = (q["[N II] 5755"] / (q["[N II] 6584"] * (1 + G.NII_PAIR)) * dust(5754.6, 6583.5) / level)
    out["T[N II]"], out["T[N II] blur"] = diag.temperature(ratio, dens), w * PIXEL
    out["[N II] ratio"] = ratio
    out["T[N II]_err"] = e["[N II] 5755"] / q["[N II] 5755"] / diag.slope(9000.0, 4000.0)
    # T[S III]: 6312 against H alpha, 9069 against P9 (not P10, see ``water_in_the_air``)
    q, e, w = G.smooth(m, ("[S III] 6312", "[S III] 9069", "Ha", "P9"),
                       {"[S III] 6312": sn["6312"]}, mask)
    red = q["P9"] / _theory("P9", "Ha")
    ratio = (q["[S III] 6312"] / q["Ha"] * dust(6312.1, 6562.8)
             / (q["[S III] 9069"] / red * dust(9068.9, 9229.0)))
    diag = A.diagnostic("T[S III]")
    out["T[S III]"] = diag.temperature(ratio, dens)
    out["T[S III]_err"] = e["[S III] 6312"] / q["[S III] 6312"] / diag.slope(9000.0, 4000.0)
    out["far-red scale"] = red / q["Ha"] * dust(9229.0, 6562.8)
    return out


def water_in_the_air(steps: int = 10) -> dict:
    """Can the far-red hydrogen lines be trusted? Water vapour above the telescope has narrow lines
    there, which stand still, while the nebula's lines shift with the gas. A line that loses light to
    the water loses more or less of it as the gas moves faster. Medians of P9 and P10 over what
    H alpha predicts, in steps of velocity (km/s) with equal numbers of pixels."""
    m, g = lines(), gas()
    v, ok = m["velocity"], ~stars() & (g["c"] < 1.2) & (m["Hb"] > 0.5 * np.nanmedian(m["Hb"]))
    edges = np.nanpercentile(v[ok], np.linspace(1, 99, steps + 1))
    out = {"velocity": 0.5 * (edges[1:] + edges[:-1])}
    for line, wave in (("P9", 9229.0), ("P10", 9014.9)):
        q = m[line] / m["Ha"] / _theory(line, "Ha") * 10 ** (
            g["c"] * (A.reddening(wave, R_V) - A.reddening(6562.8, R_V)))
        out[line] = np.array([np.nanmedian(q[ok & (v >= a) & (v < b)])
                              for a, b in zip(edges[:-1], edges[1:])])
    return out


# --- Stars -----------------------------------------------------------------------------------------

#: Bright stars whose halo spoils faint lines far out: (arcsec east, north, radius).
HALOS = ((96.9, -94.7, 18.0), (149.4, -97.7, 9.0), (0.0, 0.0, 7.0), (-9.4, 8.6, 5.0),
         (12.1, 6.4, 5.5), (-4.4, 16.5, 5.5))


@lru_cache(maxsize=1)
def starlight() -> tuple:
    """How far the light between the lines, per H beta, stands above that of the 8 arcsec around: as a
    ratio, and in units of the scatter there. Averaged over 3 x 3 pixels first."""
    from scipy.ndimage import median_filter, uniform_filter
    m = lines()
    hb = np.where(m["Hb"] > 0, m["Hb"], 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        q = uniform_filter(np.nan_to_num(m["light 5767"]), 3) / uniform_filter(hb, 3)
        q = np.where(np.isfinite(q), q, np.nanmedian(q[np.isfinite(q)]))
        level = median_filter(q, 21)
        scatter = 1.4826 * median_filter(np.abs(q - level), 21)
        return q / level, (q - level) / scatter


@lru_cache(maxsize=1)
def stars() -> np.ndarray:
    """True where a star spoils faint lines (its own spectrum is not smooth): 1.35 times the light of
    the surroundings, and more than six times their scatter above it."""
    from scipy.ndimage import binary_dilation
    m, (over, sure) = lines(), starlight()
    bad = binary_dilation((over > 1.35) & (sure > 6), iterations=2)
    for e, n, radius in HALOS:
        bad |= np.hypot(m["east"] - e, m["north"] - n) < radius
    return bad


# --- The colour an eye would see -------------------------------------------------------------------

#: For ``plotstyle.srgb``: the luminance shown as full brightness, and how strongly the range between
#: faint and bright is compressed.
EXPOSURE = (2.6e7, 4.0)


def colour() -> np.ndarray:
    """CIE tristimulus values [3, y, x] from the light of the lines and the light between them.

    The windows hold all bright lines but H gamma and H delta: those follow from H beta, dimmed by
    the dust we measured. Between the windows the continuum is interpolated, and continued to
    the blue as a power law."""
    from plotstyle import cie_xyz
    m, g = lines(), gas()
    c = np.clip(np.nan_to_num(g["c"], nan=np.nanmedian(g["c"])), 0, 2)
    out = np.zeros((3,) + c.shape)
    for window in WINDOWS.values():
        for line, wave in window[4].items():
            if wave < 7000 and line in m:
                out += np.nan_to_num(m[line])[None] * cie_xyz(wave)[:, None, None]
    for line, wave in (("Hg", 4340.5), ("Hd", 4101.7)):
        flux = m["Hb"] * _theory(line, "Hb") * 10 ** (-c * A.reddening(wave, R_V))
        out += np.nan_to_num(flux)[None] * cie_xyz(wave)[:, None, None]
    at = [w for w in LIGHT if f"light {w:.0f}" in m]
    level = [np.log(np.clip(np.nan_to_num(m[f"light {w:.0f}"], nan=1e-3), 1e-3, None)) for w in at]
    waves = np.arange(3900.0, 7100.0, 20.0)
    x = np.log(at)
    for w in waves:
        k = int(np.clip(np.searchsorted(x, np.log(w)) - 1, 0, len(x) - 2))
        a, b = (0, 2) if w < at[0] else (k, k + 1)          # blue end: the slope 4874-5528
        q = level[a] + (level[b] - level[a]) * (np.log(w) - x[a]) / (x[b] - x[a])
        out += np.exp(q)[None] * cie_xyz(w)[:, None, None] * 20.0
    from scipy.ndimage import binary_dilation, binary_fill_holes, maximum_filter
    seen = binary_fill_holes(np.isfinite(m["Hb"]))
    core = seen & ~np.isfinite(m["Hb"])        # overexposed middle of a star: as bright as its rim
    out[:, core] = maximum_filter(out, (1, 5, 5))[:, core]
    out[:, binary_dilation(~seen, iterations=3)] = np.nan
    return out


# --- Sums and cuts ---------------------------------------------------------------------------------

@lru_cache(maxsize=1)
def _complete() -> np.ndarray:
    """Pixels in which every line has a value."""
    return np.logical_and.reduce([np.isfinite(q) for q in _stored().values()])


def _summed(where: np.ndarray) -> dict:
    """The gas in the light of all pixels ``where`` is True, added up."""
    m, where = lines(), where & _complete()
    total = {}
    for k, v in m.items():
        q = np.nan_to_num(v[where].astype(float))
        total[k] = np.array([[np.sqrt((q ** 2).sum()) if k.endswith("_err") else q.sum()]])
    q = gas(total, {"5755": 0.0, "6312": 0.0, "cliii": 0.0})
    return {k: float(np.ravel(v)[0]) for k, v in q.items() if np.size(v) == 1} | {
        "pixels": int(where.sum()), "lines": {k: float(v[0, 0]) for k, v in total.items()}}


def slit(offset: tuple, size: tuple) -> dict:
    """The gas in a slit (arcsec east/north of the star; width east-west, north-south)."""
    m = lines()
    return _summed((np.abs(m["east"] - offset[0]) < size[0] / 2)
                   & (np.abs(m["north"] - offset[1]) < size[1] / 2) & ~stars())


def moved_slit(offset: tuple, size: tuple, by: float = 3.0) -> dict:
    """How much hangs on the exact place of a slit: lowest and highest strength of [N II] 6584 (H beta =
    100) and T[N II] in nine slits, ``by`` arcsec apart."""
    found = [slit((offset[0] + a * by, offset[1] + b * by), size) for a in (-1, 0, 1) for b in (-1, 0, 1)]
    line = [100 * q["lines"]["[N II] 6584"] / q["lines"]["Hb"] for q in found]
    heat = [q["T[N II]"] for q in found]
    return {"[N II] 6584": [min(line), max(line)], "T[N II]": [min(heat), max(heat)]}


def esteban_light() -> dict:
    """The raw line strengths that Esteban et al. (2004) publish for their slit, sent through our own
    sums. Where the result differs from ours, the light differs; where it differs from theirs, the
    sums do (dust law, atomic data)."""
    import literature as Lit
    m = {k: np.array([[v[0]]]) for k, v in Lit.ESTEBAN.items()} | {"Hb": np.array([[100.0]])}
    m |= {k + "_err": v / 100 for k, v in m.items()} | {"east": m["Hb"], "north": m["Hb"]}
    q = gas(m, {"5755": 0.0, "6312": 0.0, "cliii": 0.0})
    dust = lambda wave, ref: 10.0 ** (q["c"] * (A.reddening(wave, R_V)              # noqa: E731
                                                - A.reddening(ref, R_V)))
    q["T[O III]"] = G.hot_oxygen(m, dust, _theory("Hg", "Hb"), q["n[S II]"])
    q["P9 over theory, their dust law"] = (Lit.ESTEBAN["P9"][1] / Lit.ESTEBAN["Ha"][1]
                                           / _theory("P9", "Ha"))
    steady = lambda a, b: a / b * dust(9015.0, 9229.0) / _theory("P10", "P9")  # noqa: E731
    here = slit(Lit.ESTEBAN_OFFSET, Lit.ESTEBAN_SIZE)["lines"]
    q["P10 over P9 against theory, theirs"] = steady(Lit.ESTEBAN["P10"][0], Lit.ESTEBAN["P9"][0])
    q["P10 over P9 against theory, ours"] = steady(here["P10"], here["P9"])
    q["T[S III], their dust law, our atoms"] = A.diagnostic("T[S III]").temperature(
        Lit.ESTEBAN["[S III] 6312"][1] / Lit.ESTEBAN["[S III] 9069"][1], q["n[S II]"])
    return {k: float(np.ravel(v)[0]) for k, v in q.items() if np.size(v) == 1}


def whole() -> dict:
    """The whole field added up, but for the brightest stars."""
    return _summed(~stars())


def bar(step: float = 1.0, reach: tuple = (-66.0, 42.0)) -> dict:
    """The gas along a cut across the Bar, the same strip as in ``ppak.bar``, and the brightness per
    pixel of O++, N+ and S+ over its peak."""
    import ppak as K
    m = lines()
    across, along = K.bar_coordinates(m["east"], m["north"])
    inside = (np.abs(along) < K.BAR["half"]) & ~stars()
    edges = np.arange(reach[0], reach[1] + step / 2, step)
    cuts = [_summed(inside & (across >= a) & (across < a + step)) for a in edges[:-1]]
    out = {k: np.array([q[k] for q in cuts]) for k in cuts[0] if k != "lines"} | {
        "across": edges[:-1] + step / 2}
    for ion, ratio, line in (("O++", "[O III]/Hb", "Hb"), ("N+", "[N II]/Ha", "Ha"),
                             ("S+", "[S II]/Ha", "Ha")):
        q = out[ratio] * out[line] / out["pixels"]
        out["light of " + ion] = q / np.nanmax(q)
    return out


# --- Against the fibre survey ----------------------------------------------------------------------

def _in_fibres(image: np.ndarray, east, north, radius: float = 1.35) -> np.ndarray:
    """An image summed inside round fibres at the given places (NaN where it does not reach)."""
    m, reach = lines(), int(np.ceil(radius / PIXEL)) + 1
    x, y = (m["east"][0, 0] - east) / PIXEL, (north - m["north"][0, 0]) / PIXEL
    dy, dx = np.mgrid[-reach:reach + 1, -reach:reach + 1]
    out = np.full(len(x), np.nan)
    for k, (a, b) in enumerate(zip(x, y)):
        i, j = int(round(a)), int(round(b))
        if reach < i < image.shape[1] - reach - 1 and reach < j < image.shape[0] - reach - 1:
            q = image[j - reach:j + reach + 1, i - reach:i + reach + 1]
            q = q[np.hypot(dx + i - a, dy + j - b) < radius / PIXEL]
            if np.isfinite(q).mean() > 0.9:
                out[k] = 4 * np.nansum(q)
    return out


def against_fibres() -> dict:
    """What MUSE sees through each fibre of the older survey, over what that survey reports: medians
    and the middle 68% for single lines (1e-16 erg/s/cm2) and for ratios to H beta."""
    import ppak as K
    m, fibres = lines(), K._measured()
    names = [k for k in ("Hb", "[O III] 4959", "[O III] 5007", "[Cl III] 5518", "[Cl III] 5538",
                         "[N II] 5755", "He I 5876", "[S III] 6312", "[N II] 6548", "Ha",
                         "[N II] 6584", "He I 6678", "[S II] 6716", "[S II] 6731") if k in m]
    q = {k: _in_fibres(m[k], fibres["east"], fibres["north"]) / 1e4 / fibres[k] for k in names}
    ok = ~fibres["star"] & np.isfinite(q["Hb"])
    spread = lambda v: [float(x) for x in np.nanpercentile(v[ok], (50, 16, 84))]   # noqa: E731
    return {"fibres": int(ok.sum()), "lines": {k: spread(v) for k, v in q.items()},
            "over H beta": {k: spread(v / q["Hb"]) for k, v in q.items() if k != "Hb"}}


def published_line(name: str) -> np.ndarray:
    """A line map of Weilbacher et al. (2015), averaged over 2 x 2 pixels, with the dust in it."""
    file = C.MUSE_ORION_LINES[name]
    q = np.load((C.RAW_DIR / "orion_muse" / file).with_suffix(".npy")).astype(float)
    if file.endswith("_fluxcorr.fits"):
        wave = next(w[4][name] for w in WINDOWS.values() if name in w[4])
        q = q * 10 ** (-published("c") * (1 + A.reddening(wave, R_V)))
    return q


def against_published() -> dict:
    """Our maps over those of Weilbacher et al. (2015), made from the same cube: medians and the
    middle 68% of the ratios; for the dust, differences of c(H beta). The same for the lines, in the
    bright and in the faint half of the field.

    Their map of 5755 was not published. But their temperature and density say how strong it must
    have been: "5755 against theirs" gives our value over that one, for pixels sorted by brightness
    (6584), with the signal-to-noise of our 5755."""
    m, g, bad = lines(), gas(), stars()
    bright = m["Hb"] > np.nanmedian(m["Hb"][~bad])
    spread = lambda v, k=True: [float(x) for x in np.nanpercentile(v[~bad & k], (50, 16, 84))]  # noqa: E731
    out = {k: spread(g[k] / published(k)) for k in ("T[N II]", "T[S III]", "n[S II]", "n[Cl III]")}
    out["c, difference"] = spread(g["c"] - published("c"))
    ratios = {k: m[k] / published_line(k) for k in C.MUSE_ORION_LINES}
    out["lines, bright half"] = {k: spread(v, bright) for k, v in ratios.items()}
    out["lines, faint half"] = {k: spread(v, ~bright) for k, v in ratios.items()}
    theirs = (1 + G.NII_PAIR) * A.diagnostic("T[N II]").ratio(published("T[N II]"), published("n[S II]"))
    dust = 10 ** (published("c") * (A.reddening(5754.6, R_V) - A.reddening(6583.5, R_V)))
    ratio = m["[N II] 5755"] / m["[N II] 6584"] * dust / theirs
    order = np.where(bad, np.nan, m["[N II] 6584"])
    edges = np.nanpercentile(order, (0, 10, 30, 50, 70, 90, 100))
    steps = [(order >= a) & (order < b) for a, b in zip(edges[:-1], edges[1:])]
    out["5755 against theirs"] = {
        "signal-to-noise": [float(np.nanmedian((m["[N II] 5755"] / m["[N II] 5755_err"])[k]))
                            for k in steps], "ratio": [float(np.nanmedian(ratio[k])) for k in steps]}
    return out


def plain_sum(line: str = "[N II] 5755", size: int = 120) -> dict:
    """A line's light without any fit: the spectra of large boxes (``size`` pixels) added up, less a
    straight line through the light on both sides. Over the sum of our fitted fluxes, for each box,
    with the box's brightness."""
    import linefit as L
    (lo, hi, _, which, names), beside = {
        "[N II] 5755": (WINDOWS["5755"], ((5744.5, 5748.5), (5761.0, 5772.0)))}[line]
    m, cube = lines(), Mosaic()
    wave, data, _ = cube.window(lo, hi)
    fitted, v = m[line].ravel(), m["velocity_nii" if which == "low" else "velocity"].ravel()
    ok, labels = np.isfinite(data).all(1) & ~stars().ravel() & np.isfinite(fitted), _boxes(cube.shape, size)
    out = []
    for k in range(labels.max() + 1):
        box = ok & (labels == k)
        if box.sum() > 3000:
            total = L.line_sum(wave, data[box].sum(0, dtype=float)[None], names[line], 5.0, beside,
                               velocity=float(np.median(v[box])))
            out.append((fitted[box].mean(), float(total[0]) / fitted[box].sum()))
    light, ratio = np.array(sorted(out)).T
    return {"boxes": len(ratio), "sum over fit": [float(x) for x in np.percentile(ratio, (50, 16, 84))],
            "faintest third": float(np.median(ratio[:len(ratio) // 3])),
            "brightest third": float(np.median(ratio[-(len(ratio) // 3):]))}


def same_place(offset: tuple, size: tuple) -> dict:
    """Medians of the published maps in a slit, to set beside ``slit``."""
    m = lines()
    inside = (np.abs(m["east"] - offset[0]) < size[0] / 2) & (np.abs(m["north"] - offset[1]) < size[1] / 2)
    return {k: float(np.nanmedian(published(k)[inside])) for k in C.MUSE_ORION_MAPS}


# --- Statistics ------------------------------------------------------------------------------------

def rings(edges=(0, 15, 30, 45, 60, 80, 100, 130, 170)) -> dict:
    """Medians in rings around theta1 Ori C. "T[N II], n[Cl III]" is the N+ temperature with the
    density of the Cl++ gas, which is less easily fooled by dense clumps than that of S+."""
    g, bad = gas(), stars()
    r = np.hypot(g["east"], g["north"])
    other = g | {"T[N II], n[Cl III]": A.diagnostic("T[N II]").temperature(g["[N II] ratio"],
                                                                        g["n[Cl III]"])}
    keys = ("T[N II]", "T[N II], n[Cl III]", "T[S III]", "n[S II]", "n[Cl III]", "c", "[O III]/Hb")
    return {"edges": np.array(edges, float)} | {
        k: np.array([np.nanmedian(other[k][~bad & (r >= a) & (r < b)])
                     for a, b in zip(edges[:-1], edges[1:])]) for k in keys}


def structure(faintest: float = 0.5) -> dict:
    """How much the N+ temperature really varies over the sky: the average product of the
    deviations that two telescopes find in the same fibre. Their noise is not shared."""
    import ppak as K
    m, f = lines(), K._measured()
    names = ("[N II] 5755", "[N II] 6584", "[S II] 6716", "[S II] 6731", "Ha", "Hb")
    q = {k: _in_fibres(m[k], f["east"], f["north"]) for k in names}
    c = A.c_hbeta(q["Ha"] / q["Hb"], _theory("Ha", "Hb"), R_V)
    dens = A.diagnostic("n[S II]").density(q["[S II] 6731"] / q["[S II] 6716"], 9000.0)
    ratio = (q["[N II] 5755"] / (q["[N II] 6584"] * (1 + G.NII_PAIR)) / float(gas()["red-yellow scale"])
             * 10 ** (c * (A.reddening(5754.6, R_V) - A.reddening(6583.5, R_V))))
    ours, theirs = A.diagnostic("T[N II]").temperature(ratio, dens), K.physics(0.0)["T[N II]"]
    ok = (~f["star"] & np.isfinite(ours + theirs) & (f["Hb"] > faintest * np.median(f["Hb"]))
          & (theirs > 5000) & (theirs < 16000) & (ours > 5000) & (ours < 16000))
    w = f["Hb"][ok]
    a, b = (t[ok] / np.average(t[ok], weights=w) - 1 for t in (ours, theirs))
    return {"fibres": int(ok.sum()), "T of MUSE over T of the fibres": float(
        np.average(ours[ok], weights=w) / np.average(theirs[ok], weights=w)),
            "t2": float(np.average(a * b, weights=w)),
            "t2 of MUSE alone": float(np.average(a * a, weights=w)),
            "t2 of the fibres alone": float(np.average(b * b, weights=w))}
