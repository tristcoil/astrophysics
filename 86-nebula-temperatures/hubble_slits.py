"""Hubble's own look at Orion's temperature: the four slits of Rubin et al. (2003, MNRAS 340, 362).

Their figures 2 and 3 show the temperatures of N+ and O++ every half arcsecond along four slits of
the STIS spectrograph, 52" long and 0.5" wide, and below them the brightness of [N II] 6584 or
[O III] 5007. The figures are vector graphics, so every plotted point can be read back. The paper
gives the unevenness t2 of these temperatures and judges that most of it is real. We test that:

* ``unevenness``: what do neighbouring pieces of a slit share? They do not share noise.
* ``against_muse``: what does another telescope see at the same places? It would show some of the
  jumps between neighbours even if they were real structure finer than one piece.
* ``jumps``: do the jumps grow where the light is faint? Noise does, structure has no reason to.
* ``visits``: does a piece change from visit to visit by as much as noise would make it?
"""

from __future__ import annotations

import functools
import re
import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import atoms as A  # noqa: E402
import config as C  # noqa: E402
import gas as G  # noqa: E402
import literature as Lit  # noqa: E402
import numpy as np  # noqa: E402
import orion as O  # noqa: E402
from scipy import ndimage  # noqa: E402

TILE = 0.5                              #: arcsec, length of one piece of a slit
STRONG = {"N+": "[N II] 6584", "O++": "[O III] 5007"}


# --- Reading the figures ------------------------------------------------------------------------------

def _panel(text: str, first_label: float) -> dict:
    """One panel of a figure: a circle for each temperature, and the curve of brightness below."""
    def marks(command: str, n: int) -> np.ndarray:
        rows = re.findall(rf"^{' '.join([r'(-?[.0-9]+)'] * n)} @{command}$", text, re.M)
        return np.array(rows, float).reshape(-1, n)

    level, upright = marks("c", 3), marks("w", 3)               # length, x, y of a straight line
    top, bottom = np.sort(level[level[:, 0] > 3000][:, 2])[[0, -1]]
    ticks = np.sort(upright[(np.abs(upright[:, 0] - 49) < 3)
                            & (np.abs(upright[:, 2] + upright[:, 0] - bottom) < 6)][:, 1])
    slope, start = np.polyfit(ticks, first_label + 10 * np.arange(len(ticks)), 1)
    circles = np.concatenate([marks("e", 3)[:, :2], marks("f", 4)[:, 2:]])
    circles = np.unique(circles, axis=0)                        # those beside a gap are drawn twice
    # both curves are drawn with a square pen 9 units wide; the strokes of the lower one are short
    a, b = marks("a", 9), marks("b", 8)
    from_x, from_y = np.r_[a[:, 7], b[:, 6]], np.r_[a[:, 8], b[:, 7]]
    to_x, to_y = np.r_[a[:, 4], b[:, 2]] - 9, np.r_[a[:, 5], b[:, 3] - 9]
    k = to_x - from_x < 15
    curve = np.stack([(from_x + to_x)[k] / 2 + 4.5, (from_y + to_y)[k] / 2 + 4.5], 1)
    curve = curve[np.argsort(curve[:, 0], kind="stable")]

    def height(y):
        return (bottom - y) / (bottom - top)
    return {"offset": slope * circles[:, 0] + start, "T": 2000 + 12000 * height(circles[:, 1]),
            "curve": np.stack([slope * curve[:, 0] + start, height(curve[:, 1])], 1)}


@functools.lru_cache(maxsize=1)
def points() -> dict:
    """By (slit, ion): offsets (arcsec), temperatures (K) and brightness of every piece."""
    out = {}
    with tarfile.open(C.HUBBLE_SLITS_PATH) as t:
        for file, panels in C.HUBBLE_SLITS_FIGURES.items():
            text = t.extractfile(file).read().decode("latin-1").replace("\r", "\n")
            drawn = [p for p in text.split("\ngR\n") if p.count(" @a\n") > 100]
            if len(drawn) != len(panels):
                raise RuntimeError(f"{file}: {len(drawn)} panels found, {len(panels)} expected")
            for (slit, ion), part in zip(panels, drawn):
                p = _panel(part, -20.0 if slit == 4 else -10.0)
                x, y = p["curve"].T
                p["light"] = np.array([y[np.abs(x - v) <= TILE / 2].mean() for v in p["offset"]])
                out[slit, ion] = p
    return out


def used(slit: int, ion: str) -> dict:
    """The pieces the authors used, each weighted by the number of ions behind its light. In slit 1
    they left out the disc 159-350, which is too dense for these thermometers."""
    p = points()[slit, ion]
    ok = p["T"] < 12900 if slit == 1 else np.ones(len(p["T"]), bool)
    w = p["light"][ok] / A.forbidden(STRONG[ion], p["T"][ok], Lit.RUBIN_DENSITY[slit])
    return {"x": p["offset"][ok], "T": p["T"][ok], "w": w / w.sum()}


# --- How much of the unevenness is real? --------------------------------------------------------------

def _spread(t: np.ndarray, w: np.ndarray) -> tuple:
    mean = float(np.average(t, weights=w))
    return mean, t / mean - 1


def _shared(x: np.ndarray, a: np.ndarray, b: np.ndarray, w: np.ndarray, step: int) -> tuple:
    """Mean product of ``a`` in one piece and ``b`` in the piece ``step`` further on, and its error
    from redrawing the slit in stretches of eight pieces (4 arcsec)."""
    place = {v: i for i, v in enumerate(np.round((x - x[0]) / TILE).astype(int))}
    i, j = np.array([(place[v], place[v + step]) for v in place if v + step in place]).T
    product, weight = a[i] * b[j], np.sqrt(w[i] * w[j])
    rng, n, long = np.random.default_rng(9), len(i), 8
    pick = (rng.integers(0, n, (4000, n // long + 1))[..., None] + np.arange(long)) % n
    pick = pick.reshape(4000, -1)[:, :n]
    redrawn = (product * weight)[pick].sum(1) / weight[pick].sum(1)
    return float(np.sum(product * weight) / weight.sum()), float(redrawn.std())


@functools.lru_cache(maxsize=1)
def unevenness() -> dict:
    """By (slit, ion): mean temperature and t2 of the plotted points, the same from the paper's
    table, and the part of t2 that neighbouring pieces share."""
    out = {}
    for slit, ion in points():
        u = used(slit, ion)
        mean, d = _spread(u["T"], u["w"])
        out[slit, ion] = {"pieces": len(d), "mean": mean, "t2": float(np.sum(u["w"] * d * d)),
                          "published": Lit.RUBIN_TABLE[slit, ion],
                          "shared by neighbours": _shared(u["x"], d, d, u["w"], 1)}
    return out


@functools.lru_cache(maxsize=1)
def jumps() -> dict:
    """How the jumps between neighbouring pieces hang on the brightness of the nebula, by ion: their
    mean square goes as brightness to some power, with its own size in each slit. The noise of the
    light itself gives -1, that of a camera's read-out -2, structure in the gas nothing special."""
    out, powers = {}, np.arange(-4, 2.001, 0.01)
    for ion in STRONG:
        fit, halves, typical = np.zeros(len(powers)), [], {}
        for slit in Lit.RUBIN_SLITS:
            p = points()[slit, ion]
            keep = (np.abs(p["offset"]) > 1.3) | (slit != 1)               # not the disc 159-350
            x, t, light = (p[k][keep] for k in ("offset", "T", "light"))
            k = np.flatnonzero(np.diff(x) < 1.4 * TILE)
            jump = 2 * ((t[k + 1] - t[k]) / (t[k + 1] + t[k])) ** 2        # as a share of t2
            light = 0.5 * (light[k] + light[k + 1])
            light = light / np.exp(np.mean(np.log(light)))
            size = np.array([np.mean(jump * light ** -q) for q in powers])
            fit += -0.5 * len(k) * np.log(size)                            # log likelihood
            bright = light > np.median(light)
            halves.append((float(np.mean(jump[bright])), float(np.mean(jump[~bright]))))
            typical[slit] = float(np.median(np.abs(t[k + 1] - t[k])) / 0.6745 / np.sqrt(2))
        inside = powers[fit > fit.max() - 0.5]
        out[ion] = {"power": (float(powers[np.argmax(fit)]), float(np.ptp(inside) / 2)),
                    "mean square in the bright and faint half of each slit": halves,
                    "typical jump, over the square root of 2 (K)": {
                        f"slit {s}": v for s, v in typical.items()}}
    return out


def between_visits(noise: float, structure: float) -> float:
    """The typical (median) standard deviation of three visits to a piece. Structure in the gas adds
    to it because the visits did not see quite the same sky. Half of all trios scatter by less than
    the square root of ln 2 times their noise."""
    return float(np.sqrt(np.log(2) * (noise ** 2 + (1 - Lit.RUBIN_OVERLAP) * structure ** 2)))


@functools.lru_cache(maxsize=1)
def visits() -> dict:
    """The scatter between the three visits to slits 1 and 2 (K): as it should be if the jumps are
    structure finer than a piece on top of the noise estimated from the spectra, as it should be if
    they are all noise, and as the paper found it."""
    out = {}
    for ion, q in jumps().items():
        for slit in (1, 2):
            jump = q["typical jump, over the square root of 2 (K)"][f"slit {slit}"]
            *spectra, found = Lit.RUBIN_NOISE[slit, ion]
            noise = float(np.mean(spectra))
            out[f"slit {slit}, {ion}"] = {
                "noise estimated from the spectra": noise,
                "if the jumps are real": between_visits(noise, np.sqrt(max(jump ** 2 - noise ** 2, 0))),
                "if they are noise": between_visits(jump, 0.0), "found": found}
    return out


# --- The same places with our telescopes --------------------------------------------------------------

def path(slit: int, along, across) -> tuple:
    """Arcsec east and north of theta1 Ori C; ``along`` the slit runs to the north-west."""
    ra, dec, angle = Lit.RUBIN_SLITS[slit]
    e0 = (ra - O.THETA1C[0]) * 3600 * np.cos(np.radians(O.THETA1C[1]))
    n0 = (dec - O.THETA1C[1]) * 3600
    s, c = np.sin(np.radians(angle)), np.cos(np.radians(angle))
    return e0 - along * s + across * c, n0 - along * c - across * s


class _Map:
    """The light of the MUSE mosaic at any place, between its pixels too."""

    def __init__(self):
        m, g = O.lines(), O.gas()
        self.corner = float(m["east"][0, 0]), float(m["north"][0, 0])
        self.step = (float(m["east"][0, 1] - m["east"][0, 0]),
                     float(m["north"][1, 0] - m["north"][0, 0]))
        factor = 10 ** (g["c"] * (A.reddening(5754.6, O.R_V) - A.reddening(6583.5, O.R_V))
                        ) / float(g["red-yellow scale"])
        faint, strong = m["[N II] 5755"] * factor, m["[N II] 6584"]
        self.picture = np.where(np.isfinite(strong), strong, 0.0)
        good = np.isfinite(faint * strong * g["n[S II]"]) & ~O.stars()
        self.maps = {k: np.where(good, q, 0.0) for k, q in {
            "good": np.ones(good.shape), "faint": faint, "strong": strong,
            "density": np.minimum(g["n[S II]"], 3e4),
            "noise": (m["[N II] 5755_err"] * factor) ** 2}.items()}

    def at(self, image: np.ndarray, east, north) -> np.ndarray:
        rows, cols = (north - self.corner[1]) / self.step[1], (east - self.corner[0]) / self.step[0]
        return ndimage.map_coordinates(image, [rows, cols], order=1, cval=np.nan)


def _align(sky: _Map, slit: int) -> tuple:
    """How closely the brightness of [N II] 6584 along Hubble's slit, blurred as the air blurs MUSE,
    follows our map (correlation), and how far the slit has to move for that (arcsec along and
    across)."""
    x, y = points()[slit, "N+"]["curve"].T
    grid = np.arange(x[0] + 1, x[-1] - 1, 0.1)
    theirs = np.log(ndimage.gaussian_filter1d(np.interp(grid, x, y), 0.8 / 2.355 / 0.1))
    # two bars across the slit hide the sky; the curve is only a straight line there
    x = points()[slit, "N+"]["offset"]
    seen = np.interp(grid, x, np.r_[np.diff(x) < 1.2, True].astype(float)) > 0.99
    best = (-1.0, 0.0, 0.0)
    for along in np.arange(-20, 21) / 10:
        for across in np.arange(-20, 21) / 10:
            ours = sum(sky.at(sky.picture, *path(slit, grid + along, across + q))
                       for q in (-0.2, 0.0, 0.2))
            k = seen & (ours > 0)
            r = float(np.corrcoef(np.log(ours[k]), theirs[k])[0, 1])
            best = max(best, (r, float(along), float(across)))
    return best


def _let_through() -> float:
    """The share of a jump between neighbouring pieces that MUSE would still show, for structure
    much finer than a piece. The air blurs MUSE by 0.8 arcsec (its stars say 0.78 at this colour), its
    pixels by 0.4, and so does reading between them."""
    step = 0.01                                                            # arcsec
    x = np.arange(-300, 301) * step

    def box(width):
        inside = np.clip((width / 2 - np.abs(x)) / step + 0.5, 0, 1)
        return inside / inside.sum()
    hubble, air = box(TILE), np.exp(-0.5 * (x * 2.355 / 0.8) ** 2)
    muse = np.convolve(hubble, air / air.sum(), "same")
    for _ in range(3):                      # the pixel itself, and a straight line between two of them
        muse = np.convolve(muse, box(O.PIXEL), "same")
    here = np.sum(hubble * muse)
    next_door = np.sum(hubble * np.roll(muse, round(TILE / step)))
    return float(here * (here - next_door) / np.sum(hubble ** 2) ** 2)


def _real_part(x: np.ndarray, a: np.ndarray, b: np.ndarray) -> tuple:
    """Which part of Hubble's jumps ``a`` between neighbouring pieces is real, from MUSE's ``b``."""
    k = np.flatnonzero(np.diff(x) < 1.4 * TILE)
    da, db = np.diff(a)[k], np.diff(b)[k]
    pick = np.random.default_rng(9).integers(0, len(k), (4000, len(k)))
    redrawn = (da * db)[pick].mean(1) / (da * da)[pick].mean(1)
    seen = _let_through()
    return float(np.mean(da * db) / np.mean(da * da) / seen), float(redrawn.std() / seen)


@functools.lru_cache(maxsize=1)
def against_muse() -> dict:
    """The N+ temperature of the same pieces of sky with both telescopes, by slit. Ours is worked
    out with the density that the paper assumes; "own density" uses the one we measure."""
    sky, out, thermometer = _Map(), {}, A.diagnostic("T[N II]")
    fine = (np.arange(5) - 2) * TILE / 5
    for slit in Lit.RUBIN_SLITS:
        r, along, across = _align(sky, slit)
        u, dens = used(slit, "N+"), Lit.RUBIN_DENSITY[slit]
        q = {k: np.array([np.mean(sky.at(image, *path(slit, *np.meshgrid(
            x + along + fine, across + fine)))) for x in u["x"]]) for k, image in sky.maps.items()}
        ok = q["good"] > 0.8                                    # no star or disc in the way
        q = {k: v[ok] / q["good"][ok] for k, v in q.items()}
        ratio = q["faint"] / (q["strong"] * (1 + G.NII_PAIR))
        t = thermometer.temperature(ratio, dens)
        own = thermometer.temperature(ratio, q["density"])
        w = q["strong"] / A.forbidden("[N II] 6584", t, dens)
        w = w / w.sum()
        (hubble, a), (muse, b), (_, c) = (_spread(v, w) for v in (u["T"][ok], t, own))
        noise = q["noise"] / q["faint"] ** 2 * (t / 24933.0) ** 2 / (TILE / O.PIXEL) ** 2
        out[slit] = {
            "brightness: correlation, moved along and across (arcsec)": (r, along, across),
            "pieces": int(ok.sum()), "mean, Hubble": hubble, "mean, MUSE": muse,
            "t2, Hubble": float(np.sum(w * a * a)),
            "t2, MUSE": float(np.sum(w * b * b)), "of it noise": float(np.sum(w * noise)),
            "t2, MUSE, own density": float(np.sum(w * c * c)),
            "shared by both": _shared(u["x"][ok], a, b, w, 0),
            "real part of the jumps": _real_part(u["x"][ok], a, b),
            "x": u["x"][ok], "T, Hubble": u["T"][ok], "T, MUSE": t}
    return out


@functools.lru_cache(maxsize=1)
def against_fibres() -> dict:
    """The mean O++ temperature along each slit: Hubble's, and that of our fibres that touch it."""
    import ppak as K
    m, out = K._measured(), {}
    for slit in Lit.RUBIN_SLITS:
        u, (e0, n0) = used(slit, "O++"), path(slit, 0.0, 0.0)
        s, c = (f(np.radians(Lit.RUBIN_SLITS[slit][2])) for f in (np.sin, np.cos))
        along = -(m["east"] - e0) * s - (m["north"] - n0) * c
        across = (m["east"] - e0) * c - (m["north"] - n0) * s
        fibres = K.added((np.abs(across) < 1.35 + TILE / 2) & (along > u["x"].min())
                         & (along < u["x"].max()))
        out[slit] = {"Hubble": _spread(u["T"], u["w"])[0], "fibres": fibres["T[O III]"],
                     "number of fibres": fibres["fibres"]}
    return out


def _mean(values: list) -> tuple:
    """Mean of (value, error) pairs, weighted by the errors."""
    v, e = np.array(values).T
    return float(np.average(v, weights=e ** -2.0)), float(np.sum(e ** -2.0) ** -0.5)


def summary() -> dict:
    """Everything of the above that is a number, for results.json."""
    plotted, same, fibres = unevenness(), against_muse(), against_fibres()
    return {
        "plotted points": {f"slit {s}, {ion}": v for (s, ion), v in plotted.items()},
        "O++ shared by neighbours, all slits": _mean(
            [plotted[s, "O++"]["shared by neighbours"] for s in same]),
        "jumps against brightness": jumps(),
        "share of the sky that two visits had in common": Lit.RUBIN_OVERLAP,
        "scatter between visits (K)": visits(),
        "N+ with MUSE at the same places": {f"slit {s}": {
            k: v for k, v in q.items() if np.ndim(v) == 0 or len(v) < 4} for s, q in same.items()},
        "share of a real jump that MUSE would show": _let_through(),
        "real part of the jumps, all slits": _mean([q["real part of the jumps"] for q in same.values()]),
        "N+, Hubble over MUSE": [q["mean, Hubble"] / q["mean, MUSE"] for q in same.values()],
        "O++, Hubble over our fibres": [q["Hubble"] / q["fibres"] for q in fibres.values()]}


if __name__ == "__main__":
    for key, group in summary().items():
        print(key)
        for name, v in (group.items() if isinstance(group, dict) else [("", group)]):
            print("   ", name, v)
