"""How good is the bar finder? Two tests with known answers.

    python bar_tests.py models 8     # artificial discs with and without a bar, z = 0.75 ... 3.5
    python bar_tests.py moved 8      # real galaxies at z = 0.6-1.5 moved to z = 1.75 ... 3.5

The models measure completeness (how many bars are found, as a function of their length in
units of the image blur) and false alarms in perfectly smooth discs. The moved galaxies do the
same for real, untidy galaxies on which Galaxy Zoo's volunteers have given a verdict: how many
of their bars, and how many of their unbarred galaxies, still ring the bell when the same
galaxy is seen from farther away?
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import bar_profiles as Q  # noqa: E402
import bars as B  # noqa: E402
import catalogs as K  # noqa: E402
import faraway as W  # noqa: E402
import measure as Me  # noqa: E402
import mosaics as M  # noqa: E402
import pooled  # noqa: E402
import sersic as S  # noqa: E402
import sizemass as Z  # noqa: E402

THICK = 0.2                     # disc thickness for the projection
_G: dict = {}


def project_ellipse(a: float, b: float, phi: float, cos_i: float):
    """A flat ellipse (semi-axes a, b, long axis at angle ``phi`` from the line of nodes) in a
    disc tilted by i: semi-major axis, axis ratio and angle on the sky."""
    c, s = math.cos(phi), math.sin(phi)
    # quadratic form of the ellipse in the disc plane, then y -> y / cos i
    m = np.array([[c * c / a ** 2 + s * s / b ** 2, c * s * (1 / a ** 2 - 1 / b ** 2)],
                  [c * s * (1 / a ** 2 - 1 / b ** 2), s * s / a ** 2 + c * c / b ** 2]])
    t = np.diag([1.0, 1.0 / cos_i])
    w, v = np.linalg.eigh(t @ m @ t)
    big, small = 1 / math.sqrt(w[0]), 1 / math.sqrt(w[1])
    return big, small / big, math.atan2(v[1, 0], v[0, 0])


def draw(rng, z: float) -> dict:
    """One disc galaxy. Bars are 0.5-2 disc scale lengths long and 0.2-0.45 as wide as long;
    bulges hold 0-30% of the light. A bar is made of stars that used to circle in the inner
    disc: a share ``dent`` of the disc's central light is taken out of a round patch as large
    as the bar and put into the bar, which leaves the dark gaps seen beside real bars."""
    h = 10 ** rng.uniform(math.log10(1.0), math.log10(4.0))        # scale length, kpc
    return {"h": h, "cos_i": rng.uniform(0.42, 1.0), "a_bar": h * rng.uniform(0.5, 2.0),
            "ba_bar": rng.uniform(0.2, 0.45), "phi": rng.uniform(0, math.pi), "dent": rng.uniform(0.3, 0.8),
            "f_bulge": rng.uniform(0.0, 0.3), "r_bulge": h * rng.uniform(0.1, 0.3), "pa": rng.uniform(0, math.pi)}


def paint(g: dict, z: float, mag: float, psf: S.PSF, barred: bool, half: int = W.BIG) -> np.ndarray:
    kpp = float(Z.kpc_per_arcsec(z)) * M.PIXEL
    f = 10 ** (-0.4 * (mag - M.ZEROPOINT))
    c = float(half)
    q_disc = math.sqrt(g["cos_i"] ** 2 + THICK ** 2 * (1 - g["cos_i"] ** 2))
    disc = 1 - g["f_bulge"]
    src = [[c, c, math.log(f * disc), math.log(1.678 * g["h"] / kpp), 0.0, q_disc, g["pa"]]]
    if g["f_bulge"] > 0.01:
        src.append([c, c, math.log(f * g["f_bulge"]), math.log(g["r_bulge"] / kpp), math.log(2.0), 0.9, g["pa"]])
    n = 2 * half + 1
    draw_it = lambda v: S.render(np.array(v), (n, n), psf, m=S.fft_even(700))                       # noqa: E731
    if not barred:
        return np.maximum(draw_it(src), 0)
    # the patch: a Gaussian (n = 0.5) with R_e = 0.6 of the bar's length and ``dent`` times the
    # disc's central brightness; its light, dent (sigma / h)^2 of the disc, goes into the bar
    r_patch = 0.6 * g["a_bar"]
    g["f_bar"] = disc * g["dent"] * (r_patch / 1.1774 / g["h"]) ** 2
    a, q, th = project_ellipse(g["a_bar"], g["a_bar"] * g["ba_bar"], g["phi"], g["cos_i"])
    # n = 0.4: flat along the bar, then a steep end; half the light inside 0.6 of its length
    src.append([c, c, math.log(f * g["f_bar"]), math.log(0.6 * a / kpp), math.log(0.4), q, g["pa"] + th])
    g["a_sky"], g["q_sky"] = a, q
    patch = [[c, c, math.log(f * g["f_bar"]), math.log(r_patch / kpp), math.log(0.5), q_disc, g["pa"]]]
    return np.maximum(draw_it(src) - draw_it(patch), 0)


def hide(img: np.ndarray, band: str, rng):
    """Into an empty spot of the mosaic, then through measure.prepare()."""
    from simulate import _place
    mo, gain = M.mosaic(band), Me.electrons_per_unit(band)
    x, y = _place(rng, mo, *_G["cat"])
    x, y = float(round(x)), float(round(y))
    sky, _ = mo.cut(x, y, W.BIG)
    out = sky + img + rng.normal(0, 1, img.shape) * np.sqrt(np.maximum(img, 0) / gain)
    return Me.prepare(mo, x, y, np.append(_G["cat"][0], x), np.append(_G["cat"][1], y), image=out)


def _init():
    d = K.ceers()
    _G["cat"] = (d.x.to_numpy(), d.y.to_numpy(), d.r_seg.to_numpy() * 1.2)


def _model(job):
    band, z, mag, i = job
    rng = np.random.default_rng([C.RANDOM_SEED, 77, i, int(z * 100), int(band[1:-1])])
    g = draw(rng, z)
    rows = []
    for barred in (True, False):
        p = hide(paint(g, z, mag, W._psf(band), barred), band, rng)
        e = {"id": i, "band": band, "z": z, "mag": mag, "barred": barred, "status": p["status"], **g}
        rows.append(B.analyse(p, Q.fwhm_px(band), e) if p["status"] == "ok" else e)
    return rows


def typical_mag(s, z: float, band: str) -> tuple[float, float]:
    """Median and spread of the magnitudes of star-forming galaxies above 10^10 Msun."""
    k = s[(np.abs(s.z - z) < 0.12 * (1 + z)) & ~s.quiescent]
    m = k[f"mag_{band.lower()}"]
    return float(m.median()), float(0.5 * (m.quantile(0.84) - m.quantile(0.16)))


def _stored(path: Path):
    return [json.loads(v) for v in path.read_text().splitlines()]


def _pool(func, jobs, path: Path, workers: int):
    rows = pooled.run(func, jobs, path.stem, workers, _init, every=100)
    path.write_text("\n".join(json.dumps(r) for r in rows) + "\n")
    pooled.finish(path.stem)
    return rows


def models(workers: int = 8, n: int = 150):
    path = C.DERIVED_DIR / "bar_models.jsonl"
    if path.exists():
        return _stored(path)
    s = K.sample(10.0)
    rng = np.random.default_rng([C.RANDOM_SEED, 78])
    jobs = []
    for band in ("F200W", "F444W"):
        for z in (0.75, 1.25, 1.75, 2.25, 2.75, 3.5):
            m, w = typical_mag(s, z, band)
            jobs += [(band, z, float(rng.normal(m, w)), i) for i in range(n)]
    S.table()
    return _pool(_model, jobs, path, workers)


def judged_models() -> pd.DataFrame:
    """The finder's verdict on every artificial disc; ``length`` = true face-on length of the bar
    in PSF widths, ``ratio`` = measured over true length."""
    rows = []
    for r in _stored(C.DERIVED_DIR / "bar_models.jsonl"):
        fw = Q.fwhm_px(r["band"])
        c = B.classify(r, fw) if r["status"] == "ok" else {"fit_ok": False, "bar": False}
        px = r["a_bar"] / float(Z.kpc_per_arcsec(r["z"])) / M.PIXEL
        rows.append({k: r[k] for k in ("id", "band", "z", "barred", "h", "a_bar", "cos_i", "dent", "f_bulge")}
                    | {"f_bar": r.get("f_bar", 0.0), "length": px / fw, "ok": bool(c["fit_ok"]), "called": bool(c["bar"]),
                       "e_face": c.get("e_face", np.nan), "ratio": c.get("a_face", np.nan) / px})
    return pd.DataFrame(rows)


LENGTHS = (0.0, 2.0, 3.0, 4.0, 6.0, 9.0, 40.0)


def completeness() -> pd.DataFrame:
    """Share of artificial bars found, by length in PSF widths, for all of them and for the strong
    ones (at least 15% of the light); and the false alarms in the same discs without a bar."""
    d = judged_models()
    d = d[d.ok]
    rows = []
    for band, g in d.groupby("band"):
        b, n = g[g.barred], g[~g.barred]
        for lo, hi in zip(LENGTHS[:-1], LENGTHS[1:]):
            k = b[(b.length >= lo) & (b.length < hi)]
            s = k[k.f_bar >= 0.15]
            rows.append({"band": band, "length_lo": lo, "length_hi": hi, "n": len(k), "found": float(k.called.mean()) if len(k) else np.nan,
                         "n_strong": len(s), "found_strong": float(s.called.mean()) if len(s) else np.nan,
                         "false_alarms": float(n.called.mean()), "n_unbarred": len(n),
                         "measured_over_true": float(k.ratio[k.called].median()) if k.called.any() else np.nan})
    return pd.DataFrame(rows)


BAND = "F200W"                  # the sharpest filter that still sees old stars at all redshifts
MOVED_TO = (1.75, 2.5, 3.5)
SOURCE_Z, SOURCE_LOGM = (0.6, 1.5), 9.5
CONTROL_Z = (0.75, 1.5)         # the discs of this redshift range are the control sample
GROWTH = -1.0                   # sizes at fixed mass go as (1 + z)^GROWTH (growth.py)


def source_band(z1: float, z2: float) -> str:
    """The filter that shows at z1 the light that F200W shows at z2."""
    lam = W.F.LAM[W.F.BANDS.index(BAND)] * (1 + z1) / (1 + z2)
    return W.F.BANDS[int(np.abs(np.log(W.F.LAM / lam)).argmin())]


def _moved(job):
    i, x, y, z1, targets, seed = job
    rng = np.random.default_rng(seed)
    rows, fits = [], {}
    for z2, bright in targets:
        b1 = source_band(z1, z2)
        if b1 not in fits:
            f = Me.measure(b1, x, y, _G["cat"][0], _G["cat"][1], W._psf(b1), Me.electrons_per_unit(b1), keep_images=True)
            fits[b1] = {**f, "band": b1}
        e = {"id": i, "z1": z1, "z2": z2, "band": BAND, "from": b1}
        if fits[b1]["status"] != "ok" or int(fits[b1]["flag"]) & 7:
            rows.append({**e, "status": "no source"})
            continue
        for copy in range(3):                             # as they are (0); shrunk, on two pieces of sky (1, 2)
            small = ((1 + z2) / (1 + z1)) ** GROWTH if copy else 1.0
            _, xx, yy, img, _ = W.send(fits[b1], z1, z2, rng, _G["cat"], brighten=bright, band2=BAND, shrink=small)
            q = Me.prepare(M.mosaic(BAND), xx, yy, np.append(_G["cat"][0], xx), np.append(_G["cat"][1], yy), image=img)
            e = {**e, "copy": copy, "shrink": small, "status": q["status"]}
            rows.append(B.analyse(q, Q.fwhm_px(BAND), e) if q["status"] == "ok" else e)
    return rows


def sources():
    """Two overlapping groups: this project's own massive discs at z = 0.75-1.5 (the control
    sample) and the galaxies there with a verdict from the volunteers."""
    import bar_fraction as D
    s = K.sample(8.5).set_index("id")
    own = D.sample(BAND)
    own = set(own.index[(own.z >= CONTROL_Z[0]) & (own.z < CONTROL_Z[1])])
    judged = set(s.index[(s.gz_row >= 0) & (s.logm >= SOURCE_LOGM) & (s.z >= SOURCE_Z[0]) & (s.z < SOURCE_Z[1])])
    return s.loc[sorted(own | judged)].reset_index(), own


def moved(workers: int = 8):
    """The same galaxies seen again from farther away: once as they are, twice shrunk to the size
    that galaxies of their mass had at that time."""
    from shapes import brightening
    path = C.DERIVED_DIR / "bar_moved.jsonl"
    if path.exists():
        return _stored(path)
    src, _ = sources()
    s = K.sample(8.5)
    t = [(z, brightening(s, 1.05, z)) for z in MOVED_TO]
    print(f"    {len(src)} galaxies, brightening at fixed mass:", {z: round(b, 2) for z, b in t}, flush=True)
    jobs = [(int(r.id), r.x, r.y, r.z, t, [C.RANDOM_SEED, 79, int(r.id)]) for r in src.itertuples()]
    return _pool(_moved, jobs, path, workers)


if __name__ == "__main__":
    w = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    r = {"models": models, "moved": moved}[sys.argv[1]](w)
    print(sys.argv[1], len(r), "stamps,", sum("sma" in v for v in r), "with a profile")
