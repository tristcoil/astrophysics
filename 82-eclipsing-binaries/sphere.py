"""Is AI Phe's third star really there? A search in archive images of the Very Large Telescope.

The three-star model (fit_triple.py) says where the third star should stand on any date: in mid-2018,
60 milliarcseconds south of the pair, at about half a percent of its infrared light. In 2018 the
SPHERE camera photographed AI Phe on three nights. The deep exposures hide the star behind a mask
that covers the third star too, but the short exposures taken to calibrate them (a filter dims the
star 100 times) show everything. 60 mas is only 1.4 times the diffraction limit, so the third star is
buried in the first diffraction ring of a star 200 times brighter. The recipe:

1. cut the star out of each exposure, repair the bad pixels, centre it, divide by its light;
2. learn from the same exposures of 13 single stars what glare can look like (principal components);
3. fit the glare (mean + components + the star's own image, free to shift) and ask at every place of
   the sky how much light a second star there would add, trusting each pixel as far as the glare of
   the *other* stars could be predicted there;
4. do exactly the same with every other star as the target: how often does a false star turn up?

Two rules keep this honest. The place was written down before any image was opened, and the recipe
was chosen by how quiet it leaves the other stars (``RECIPES``), not by what it does to AI Phe.
"""

from __future__ import annotations

import copy
import csv
import io
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as cfg  # before numpy: it sets one BLAS thread per process
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter, median_filter, minimum_filter
from scipy.ndimage import shift as nd_shift
from scipy.optimize import least_squares
from scipy.signal import fftconvolve

PIXEL = 12.255                    # mas (Maire et al. 2016)
NORTH = 135.99 - 1.75             # sky angle = detector angle + parallactic angle + NORTH (ibid.)
TARGET = "A010934"                # AI Phe in ESO's files, after its right ascension 01 09 34
DATES = ["2018-06-28", "2018-07-02", "2018-10-08"]
DOUBLE = ("A070242",)             # visibly two stars: no use as a model of a single one
STAR_AT = ((446, 560), (1472, 550))   # where the star falls on the two halves of the detector
HOT = (540, 1450)                 # a cluster of hot pixels next to it
HALF, KEEP = 50, 20               # half-widths of the cut-outs and of the images used, pixels
STAMPS = cfg.CACHE_DIR / "sphere_stamps.npz"
FRAMES = cfg.CACHE_DIR / "sphere_frames.npz"

#: Glare recipes: (components, inner and outer radius in pixels, how pixels are weighted). "spread" =
#: by how much a pixel varies between stars, "failure" = by how badly the glare model misses it there.
ADOPTED = (80, (0.0, 13.0), "failure")
RECIPES = {"adopted (80 components)": ADOPTED,
           "40 components": (40, (0.0, 13.0), "failure"),
           "140 components": (140, (0.0, 13.0), "failure"),
           "core left out": (80, (3.0, 13.0), "failure"),
           "simple weights": (80, (0.0, 13.0), "spread")}

_yy, _xx = np.mgrid[-HALF:HALF + 1, -HALF:HALF + 1].astype(float)
_rr = np.hypot(_xx, _yy)
_cut = slice(HALF - KEEP, HALF + KEEP + 1)
R = _rr[_cut, _cut]
ANGLES = np.arange(0, 360, 5.0)


def shifted(im, dx, dy):
    return nd_shift(im, (dy, dx), order=3, mode="nearest")


def on_sky(sep, angle):
    """Separation and position angle (from north through east) -> offsets east, north."""
    return sep * np.sin(np.radians(angle)), sep * np.cos(np.radians(angle))


def to_polar(east, north) -> tuple[float, float]:
    return float(np.hypot(east, north)), float(np.degrees(np.arctan2(east, north)) % 360)


# --- from ESO's files to clean, centred, normalised stars ------------------------------------------

def read_fits_z(path):
    """ESO stores images in the old Unix .Z format, which gzip can read and Python cannot."""
    from astropy.io import fits

    if not shutil.which("gzip"):
        raise RuntimeError("the program gzip is needed to unpack ESO's .Z files")
    raw = subprocess.run(["gzip", "-dc", str(path)], stdout=subprocess.PIPE, check=True).stdout
    with fits.open(io.BytesIO(raw)) as h:
        return h[0].header, np.atleast_3d(h[0].data).astype("f4")


def stamps() -> dict:
    """The star on both detector halves in every exposure of the 31 files (cached)."""
    if STAMPS.exists():
        with np.load(STAMPS) as z:
            return {k: z[k] for k in z.files}
    im, info, pos, cube = [], [], [], []
    for c, f in enumerate(sorted((cfg.RAW_DIR / "sphere").glob("*.fits.Z"))):
        h, a = read_fits_z(f)
        med = np.median(a, axis=0)
        med[HOT[0] - 2:HOT[0] + 3, HOT[1] - 2:HOT[1] + 3] = np.median(med)
        n = a.shape[0]
        for half, (x0, y0) in enumerate(STAR_AT):
            box = gaussian_filter(median_filter(med[y0 - 22:y0 + 23, x0 - 22:x0 + 23], 3), 1.0)
            j, i = np.unravel_index(np.argmax(box), box.shape)
            y, x = y0 - 22 + j, x0 - 22 + i
            im.append(a[:, y - HALF:y + HALF + 1, x - HALF:x + HALF + 1])
            q0, q1 = h["ESO TEL PARANG START"], h["ESO TEL PARANG END"]
            for k in range(n):
                info.append((half, q0 + (q1 - q0) * (k + 0.5) / n, h["MJD-OBS"]))
                pos.append((y, x))
                cube.append((c, h["OBJECT"], h["DATE-OBS"][:10]))
        print(f"   {h['OBJECT']} {h['DATE-OBS'][:10]}: {n} exposures", flush=True)
    out = dict(im=np.concatenate(im), half=np.array([q[0] for q in info]), parang=np.array([q[1] for q in info]),
               mjd=np.array([q[2] for q in info]), pos=np.array(pos), cube=np.array([q[0] for q in cube]),
               name=np.array([q[1] for q in cube]), date=np.array([q[2] for q in cube]))
    np.savez(STAMPS, **out)
    return out


def centre(im):
    """Centre (y, x) of the star's core: a round Gaussian fitted to the innermost pixels."""
    j = np.argmax(np.where(_rr < 9, im, -np.inf))
    y0, x0 = _yy.ravel()[j], _xx.ravel()[j]
    m = np.hypot(_xx - x0, _yy - y0) < 3.3
    X, Y, Z = _xx[m], _yy[m], im[m] / im[m].max()
    f = lambda p: p[0] * np.exp(-((X - p[1]) ** 2 + (Y - p[2]) ** 2) / (2 * p[3] ** 2)) + p[4] - Z
    p = least_squares(f, [1, x0, y0, 1.6, 0]).x
    return p[2], p[1]


def bad_pixels(s: dict) -> list[set]:
    """Detector pixels that stick out from all eight neighbours in at least 8 of the 31 files."""
    ring = np.ones((3, 3), bool)
    ring[1, 1] = False
    out = []
    for half in (0, 1):
        count: dict = {}
        for c in np.unique(s["cube"]):
            k = (s["cube"] == c) & (s["half"] == half)
            m = np.median(s["im"][k], axis=0)
            m = m - np.median(m[_rr > 42])
            noise = 1.4826 * np.median(np.abs((m - median_filter(m, footprint=ring))[_rr > 25]))
            hi, lo = maximum_filter(m, footprint=ring), minimum_filter(m, footprint=ring)
            cy, cx = centre(m)
            f = ((m - hi > 6 * noise + 0.03 * np.abs(hi)) | (lo - m > 6 * noise + 0.03 * np.abs(lo)))
            f &= np.hypot(_xx - cx, _yy - cy) > 4
            y0, x0 = s["pos"][k][0]
            for j, i in zip(*np.nonzero(f)):
                q = (int(y0 + j - HALF), int(x0 + i - HALF))
                count[q] = count.get(q, 0) + 1
        out.append({q for q, n in count.items() if n >= 8})
    return out


def frames() -> dict:
    """Every exposure: bad pixels repaired, sky subtracted, star centred, total light 1 (cached)."""
    if FRAMES.exists():
        with np.load(FRAMES) as z:
            return {k: z[k] for k in z.files}
    s = stamps()
    bad = bad_pixels(s)
    g = np.exp(-0.5 * (np.hypot(*np.mgrid[-2:3, -2:3]) / 0.9) ** 2)
    im = np.empty((len(s["im"]), 2 * KEEP + 1, 2 * KEEP + 1), "f4")
    for n, f in enumerate(s["im"]):
        mask = np.zeros(f.shape, bool)
        y0, x0 = s["pos"][n]
        for y, x in bad[s["half"][n]]:
            j, i = y - y0 + HALF, x - x0 + HALF
            if 0 <= j <= 2 * HALF and 0 <= i <= 2 * HALF:
                mask[j, i] = True
        f = f - np.median(f[(_rr > 38) & (_rr < 50)])
        w = (~mask).astype(float)
        f = np.where(mask, fftconvolve(f * w, g, "same") / np.maximum(fftconvolve(w, g, "same"), 1e-3), f)
        cy, cx = centre(f)
        f = shifted(f, -cx, -cy)
        im[n] = (f / f[_rr < 20].sum())[_cut, _cut]
    out = {k: v for k, v in s.items() if k not in ("im", "pos")}
    out.update(im=im, peak=im.max(axis=(1, 2)), n_bad=np.array([len(b) for b in bad]))
    np.savez(FRAMES, **out)
    return out


# --- the glare and what is left ----------------------------------------------------------------------

class Glare:
    """What the image of a single star can look like, learned from the other stars."""

    def __init__(self, fr: dict, recipe=ADOPTED):
        self.modes, zone, self.weighting = recipe
        self.fr, self.zone = fr, (R > zone[0]) & (R < zone[1]) | (R == 0) & (zone[0] == 0)
        self.usable = ((fr["name"] != TARGET) & ~np.isin(fr["name"], DOUBLE)
                       & (fr["peak"] > 0.028) & (fr["peak"] < 0.05))          # sharp, no hot pixel in the core
        self.miss = [self._failure(h) for h in (0, 1)] if self.weighting == "failure" else None

    def _components(self, half: int, leave_out: str, miss=None):
        ref = self.fr["im"][self.usable & (self.fr["half"] == half) & (self.fr["name"] != leave_out)]
        ref = ref[:, self.zone].astype(float)
        mean, sd = ref.mean(0), ref.std(0)
        w = (1 / np.sqrt(sd ** 2 + (0.01 * mean) ** 2 + 4e-12) if miss is None
             else 1 / np.sqrt(miss ** 2 + (0.002 * mean) ** 2 + 4e-13))
        return mean, w, np.linalg.svd((ref - mean) * w, full_matrices=False)[2][:self.modes], len(ref)

    def _failure(self, half: int) -> np.ndarray:
        """Rms over the nights of the other stars, each predicted without its own images."""
        fr, total, n = self.fr, 0.0, 0
        for name in np.unique(fr["name"][self.usable]):
            mean, w, v, _ = self._components(half, name)
            k = self.usable & (fr["half"] == half) & (fr["name"] == name)
            d = (fr["im"][k][:, self.zone] - mean) * w
            d = (d - (d @ v.T) @ v) / w
            for c in np.unique(fr["cube"][k]):
                total, n = total + d[fr["cube"][k] == c].mean(0) ** 2, n + 1
        return np.sqrt(total / n)

    def night(self, cube: int) -> "Night":
        return Night(self, cube)


class Night:
    """One star on one night: what remains of its light when everything glare can do is fitted away,
    on each half of the detector."""

    def __init__(self, glare: Glare, cube: int):
        fr, k0 = glare.fr, glare.fr["cube"] == cube
        self.name, self.date = str(fr["name"][k0][0]), str(fr["date"][k0][0])
        self.parang, self.peak = float(fr["parang"][k0].mean()), float(np.median(fr["peak"][k0]))
        self.zone, self.sides = glare.zone, []
        for half in (0, 1):
            k = k0 & (fr["half"] == half)
            k &= np.abs(fr["peak"] / np.median(fr["peak"][k]) - 1) < 0.15
            mean, w, v, n_ref = glare._components(half, self.name, glare.miss and glare.miss[half])
            im = fr["im"][k].astype(float)
            psf = np.median(im, axis=0)
            own = np.array([psf, shifted(psf, -.5, 0) - shifted(psf, .5, 0), shifted(psf, 0, -.5) - shifted(psf, 0, .5)])
            basis = np.linalg.qr(np.vstack([v, own[:, self.zone] * w]).T)[0]
            d = (im[:, self.zone].mean(0) - mean) * w
            self.sides.append(dict(w=w, basis=basis, psf=psf, left=d - basis @ (basis.T @ d), n=int(k.sum()), n_ref=n_ref))

    def pixel(self, east, north):
        """Sky offset (mas) -> detector offset (pixels)."""
        r, t = np.hypot(east, north) / PIXEL, np.arctan2(east, north) - np.radians(self.parang + NORTH)
        return -r * np.sin(t), r * np.cos(t)

    def template(self, side: dict, east, north) -> np.ndarray:
        """What a star at this place, as bright as the main one, would leave over."""
        m = shifted(side["psf"], *self.pixel(east, north))[self.zone] * side["w"]
        return m - side["basis"] @ (side["basis"].T @ m)

    def score(self, east, north) -> np.ndarray:
        """(template . leftover, template . template), both detector halves together."""
        q = np.zeros(2)
        for s in self.sides:
            m = self.template(s, east, north)
            q += (s["left"] @ m, m @ m)
        return q

    def contrast(self, east, north) -> float:
        q = self.score(east, north)
        return float(q[0] / q[1])

    def ring(self, sep: float) -> np.ndarray:
        return np.array([self.contrast(*on_sky(sep, a)) for a in ANGLES])

    def with_star(self, contrast: float, east, north) -> "Night":
        """The same night with an artificial star added (or, with a minus sign, one removed)."""
        n = copy.copy(self)
        n.sides = [{**s, "left": s["left"] + contrast * self.template(s, east, north)} for s in self.sides]
        return n


def gain(nights, east, north) -> tuple[float, float]:
    """How much better the images fit with a star at this place, and its contrast."""
    q = np.sum([n.score(east, north) for n in nights], axis=0)
    return float(np.sign(q[0]) * q[0] ** 2 / q[1]), float(q[0] / q[1])


def best_place(nights, guess, steps=(8.0, 3.0, 1.0)) -> tuple[float, float, float]:
    e0, n0 = guess
    for s in steps:
        o = s * np.arange(-4, 5)
        _, e0, n0 = max((gain(nights, e, n)[0], e, n) for e in e0 + o for n in n0 + o if np.hypot(e, n) > 28)
    return float(e0), float(n0), gain(nights, e0, n0)[1]


# --- checks and conversions ------------------------------------------------------------------------------

def north_check() -> dict:
    """The faint star 5 arcsec from one of the comparison stars: Gaia's place against the image's."""
    v = lambda r, k: float(r[k] or 0)
    with open(cfg.RAW_DIR / "gaia" / "field_sphere_check.csv") as f:
        a, b = sorted(csv.DictReader(f), key=lambda r: float(r["phot_g_mean_mag"]))[:2]
    h, cube = read_fits_z(cfg.RAW_DIR / "sphere" / "SPHER.2018-08-16T055221.575.fits.Z")
    _, dark = read_fits_z(cfg.RAW_DIR / "sphere" / "SPHER.2018-09-02T092814.411.fits.Z")
    dt = 2000 + (h["MJD-OBS"] - 51544.5) / 365.25 - 2016.0
    e = (v(b, "ra") - v(a, "ra")) * np.cos(np.radians(v(a, "dec"))) * 3.6e6 + (v(b, "pmra") - v(a, "pmra")) * dt
    n = (v(b, "dec") - v(a, "dec")) * 3.6e6 + (v(b, "pmdec") - v(a, "pmdec")) * dt
    parang = (h["ESO TEL PARANG START"] + h["ESO TEL PARANG END"]) / 2
    d = np.median(cube, axis=0) - np.median(dark, axis=0)
    r, t = np.hypot(e, n) / PIXEL, np.arctan2(e, n) - np.radians(parang + NORTH)

    def spot(q):
        q = np.where(np.abs(q - median_filter(q, 3)) > 25 + 0.5 * np.abs(q), median_filter(q, 3), q)
        q = q - np.median(q)
        j, i = np.unravel_index(np.argmax(gaussian_filter(q, 1.6)), q.shape)
        y, x = np.mgrid[:q.shape[0], :q.shape[1]]
        m = np.hypot(x - i, y - j) < 4
        p = least_squares(lambda p: (p[0] * np.exp(-((x - p[1]) ** 2 + (y - p[2]) ** 2) / (2 * 1.8 ** 2)) + p[3] - q)[m],
                          [q[j, i], i, j, 0]).x
        return p[1], p[2]
    found = []
    for x0, y0 in STAR_AT:
        sx, sy = spot(d[y0 - 30:y0 + 31, x0 - 30:x0 + 31])
        sx, sy = x0 - 30 + sx, y0 - 30 + sy
        ix, iy = int(round(sx - r * np.sin(t))), int(round(sy + r * np.cos(t)))
        px, py = spot(d[iy - 12:iy + 13, ix - 12:ix + 13])
        dx, dy = ix - 12 + px - sx, iy - 12 + py - sy
        found.append((float(np.hypot(dx, dy) * PIXEL), float((np.degrees(np.arctan2(-dx, dy)) + parang + NORTH) % 360)))
    return dict(gaia=to_polar(e, n), image=found)


def red_dwarf_h(mass=None, magnitude=None) -> float:
    """Absolute H magnitude of a red dwarf of this mass, or the mass for a magnitude (Mamajek's table)."""
    rows, names = [], None
    for ln in open(cfg.RAW_DIR / "reference" / "EEM_dwarf_UBVIJHK_colors_Teff.txt"):
        c = ln.split()
        if ln.startswith("#SpT") and names is None:
            names = c
        elif names and c and c[0][0] == "M" and c[0].endswith("V"):
            q = dict(zip(names, c))
            try:
                rows.append((float(q["Msun"]), float(q["M_Ks"]) + float(q["H-Ks"])))
            except (KeyError, ValueError):
                pass
    t = np.array(sorted(rows))
    t = t[(t[:, 0] > 0.15) & (t[:, 0] < 0.62)]
    if mass is not None:
        return float(np.interp(mass, t[:, 0], t[:, 1]))
    return float(np.interp(-magnitude, -t[:, 1], t[:, 0]))


def pair_h() -> tuple[float, float]:
    from velocities import _tsv

    r = _tsv(cfg.RAW_DIR / "vizier" / "twomass_aiphe.tsv")[0]
    return float(r["Hmag"]), float(r["e_Hmag"])


def sky_image(fr: dict, nights: list, axis: np.ndarray) -> np.ndarray:
    """Mean of the nights' images turned to north up, east left (axis: mas)."""
    e, n = np.meshgrid(axis, axis)
    out = []
    for q in nights:
        dx, dy = q.pixel(e, n)
        psf = np.mean([s["psf"] for s in q.sides], axis=0)
        out.append(map_coordinates(psf / psf.max(), [KEEP + dy, KEEP + dx], order=3, mode="constant", cval=np.nan))
    return np.mean(out, axis=0)


# --- the search --------------------------------------------------------------------------------------------

def search(place: dict, mass: float, parallax: float, seed: int = 5) -> dict:
    """``place``: the orbit's prediction {date: (east, north, error east, error north)}."""
    fr = frames()
    ids = {int(c): str(fr["name"][fr["cube"] == c][0]) for c in np.unique(fr["cube"])}
    others = [c for c, n in ids.items() if n not in DOUBLE + (TARGET,) and np.median(fr["peak"][fr["cube"] == c]) > 0.034]
    glare = Glare(fr)
    mine = [glare.night(c) for c, n in ids.items() if n == TARGET]
    e0, n0 = np.mean([place[q.date][:2] for q in mine], axis=0)
    sep, angle = to_polar(e0, n0)
    rng = np.random.default_rng(seed)
    out = dict(separation=sep, angle=angle, angles=ANGLES, nights=[], exposures=int(sum(s["n"] for q in mine for s in q.sides) // 2),
               references=int(np.mean([s["n_ref"] for q in mine for s in q.sides])), bad_pixels=fr["n_bad"],
               stars=len({ids[c] for c in others}), files=len(others))
    for q in mine:
        c = q.ring(sep)
        out["nights"].append(dict(date=q.date, contrast=q.contrast(*place[q.date][:2]), ring=c, brightest=float(ANGLES[np.argmax(c)]),
                                  predicted=to_polar(*place[q.date][:2]), detector_angle=float((to_polar(*place[q.date][:2])[1]
                                                                                             - q.parang - NORTH) % 360)))
    c0 = float(np.mean([q["contrast"] for q in out["nights"]]))
    ring = np.mean([q["ring"] for q in out["nights"]], axis=0)

    # every other star as the target: how often is there a false star as bright?
    rest = [glare.night(c) for c in others]
    v = np.array([q.ring(sep) for q in rest])
    pick = lambda: rng.choice(len(v), 3, replace=False)
    three = np.array([np.mean([v[i][rng.integers(ANGLES.size)] for i in pick()]) for _ in range(300000)])
    low = min(q["contrast"] for q in out["nights"])
    out["others"] = dict(rings=v, one=float(np.sqrt(np.mean(v ** 2))), three=float(np.sqrt(np.mean(three ** 2))),
                         band95=np.percentile(three, [2.5, 97.5]), trials=three.size, as_bright=int(np.sum(three >= c0)),
                         lowest_night=low, share_one=float(np.mean(v >= low)),
                         same_detector_angle=[(float(np.mean(a)), float(np.std(a))) for a in np.array(
                             [[np.interp((d["detector_angle"] + q.parang + NORTH) % 360, ANGLES, r, period=360)
                               for d in out["nights"]] for q, r in zip(rest, v)]).T])
    out["contrast"], out["ring"] = (c0, out["others"]["three"]), ring

    # artificial stars of this brightness in random threes of other stars: errors of place and light
    trial, response = [], []
    for _ in range(300):
        a = rng.uniform(0, 360)
        q = [rest[i] for i in pick()]
        x, y = on_sky(sep, a)
        fake = [n.with_star(c0, x, y) for n in q]
        b = best_place(fake, (x, y))
        u = np.array(on_sky(1.0, a))
        trial.append((np.dot(b[:2], u), np.dot(b[:2], (u[1], -u[0])), np.mean([n.contrast(x, y) for n in fake]),
                      gain(fake, *b[:2])[0] - gain(fake, x, y)[0]))
        response.append([np.mean([n.with_star(1.0, x, y).contrast(*on_sky(sep, a + t)) - n.contrast(*on_sky(sep, a + t))
                                  for n in q]) for t in (0, 90, 180, 270)])
    trial = np.array(trial)
    out["planted"] = dict(n=len(trial), light=c0, separation=np.percentile(trial[:, 0], [2.5, 16, 50, 84, 97.5]),
                          sideways=float(np.std(trial[:, 1], ddof=1)), response=np.mean(response, axis=0),
                          at_place=(float(trial[:, 2].mean()), float(trial[:, 2].std(ddof=1))))
    be, bn, bc = best_place(mine, (e0, n0))
    s, a = to_polar(be, bn)
    better = gain(mine, be, bn)[0] - gain(mine, e0, n0)[0]
    out["best"] = dict(east=be, north=bn, contrast=bc, separation=s, angle=a,
                       angle_error=float(np.degrees(out["planted"]["sideways"] / s)),
                       # planted stars found as near to the main star, or preferring a wrong place as strongly
                       share_as_near=float(np.mean(trial[:, 0] <= s)), share_as_wrong=float(np.mean(trial[:, 3] >= better)))

    # take a star of this brightness away at the predicted place: is the rest ordinary?
    bare = np.mean([q.with_star(-c0, *place[q.date][:2]).ring(sep) for q in mine], axis=0)
    triples = [np.std(np.mean([np.roll(v[i], rng.integers(ANGLES.size)) for i in pick()], axis=0)) for _ in range(4000)]
    out["after"] = dict(ring=bare, rms=float(bare.std()), rms_before=float(ring.std()), others=np.percentile(triples, [16, 50, 84]))

    # the map, in units of the scatter that averages of three nights of other stars show at that distance
    ax = np.arange(-120, 121, 5.0)
    m = np.array([[np.mean([q.contrast(e, n) for q in mine]) if np.hypot(e, n) > 27 else np.nan for e in ax] for n in ax])
    radii = np.arange(25.0, 176.0, 10.0)
    noise = np.array([[[q.contrast(*on_sky(r, a)) for a in ANGLES[::3]] for r in radii] for q in rest])
    noise = np.sqrt(np.mean(noise ** 2, axis=(0, 2))) * out["others"]["three"] / out["others"]["one"]
    e, n = np.meshgrid(ax, ax)
    m = m / np.exp(np.interp(np.hypot(e, n), radii, np.log(noise)))
    axi = np.arange(-160, 161, 4.0)
    k = np.nanargmax(m)
    out["map"] = dict(axis=ax, signal=np.where(np.isnan(m), None, m), radii=radii, noise=noise,
                      strongest=(float(e.ravel()[k]), float(n.ravel()[k]), float(m.ravel()[k])))
    out["image"] = dict(axis=axi, light=sky_image(fr, mine, axi))
    out["recipes"] = {}
    for lab, rec in RECIPES.items():
        g = glare if rec == ADOPTED else Glare(fr, rec)
        q = [g.night(c) for c, n in ids.items() if n == TARGET]
        noise = np.array([g.night(c).ring(sep) for c in others]) if rec != ADOPTED else v
        r = np.mean([x.ring(sep) for x in q], axis=0)
        out["recipes"][lab] = dict(contrast=float(np.mean([x.contrast(*place[x.date][:2]) for x in q])),
                                   brightest=float(ANGLES[np.argmax(r)]), scatter_others=float(np.sqrt(np.mean(noise ** 2))))
    out["north_check"] = north_check()

    # what should a red dwarf of this mass look like, and what mass does the light mean?
    h, eh = pair_h()
    dm = 10 - 5 * np.log10(parallax)
    to_mag = lambda c: h - 2.5 * np.log10(c) - dm
    out["light"] = dict(pair_h=(h, eh), expected=float(10 ** (-0.4 * (red_dwarf_h(mass=mass) + dm - h))),
                        absolute_h=(to_mag(c0), float(2.5 / np.log(10) * out["contrast"][1] / c0)),
                        mass=[red_dwarf_h(magnitude=to_mag(c)) for c in (c0 - out["contrast"][1], c0, c0 + out["contrast"][1])])
    return out


def run() -> dict:
    import fit_triple as ft

    _, _, _, ps = ft.posterior()
    return search(ft.third_star_at(DATES), float(np.median([p["m3"] for p in ps])), ft.PARALLAX)


if __name__ == "__main__":
    import json

    r = run()
    for q in r["nights"]:
        q.pop("ring")
    r["others"].pop("rings")
    for k in ("map", "image", "angles", "ring"):
        r.pop(k)
    r["after"].pop("ring")
    print(json.dumps(r, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))
