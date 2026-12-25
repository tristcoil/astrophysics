"""Injection and recovery: hide artificial galaxies in the real mosaics and measure them.

The error bars of a least-squares fit assume white noise, a perfect PSF and no neighbours.
None of that is true, so the real errors and biases come from galaxies whose size we know:
model galaxies are blurred with the PSF, given photon noise, added to the mosaic at random
places and sent through exactly the same code as the real ones.

    python simulate.py F200W 1500        # band, number of galaxies
"""

from __future__ import annotations

import math
import sys
import time
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import catalogs as K  # noqa: E402
import measure as Me  # noqa: E402
import mosaics as M  # noqa: E402
import psf as P  # noqa: E402
import sersic as S  # noqa: E402

BIG = 176                       # half-size of the stamp the model is painted on


def draw(rng, n: int) -> pd.DataFrame:
    """Parameters spread evenly over what the survey contains (not a mock universe)."""
    return pd.DataFrame({
        "mag": rng.uniform(21.0, 27.5, n), "re": 10 ** rng.uniform(math.log10(0.03), math.log10(1.4), n),
        "n": np.where(rng.random(n) < 0.6, rng.uniform(0.5, 2.0, n), rng.uniform(2.0, 6.5, n)),
        "q": rng.uniform(0.2, 1.0, n), "theta": rng.uniform(-math.pi / 2, math.pi / 2, n)})


def _place(rng, mo, cx, cy, cr):
    """A random spot with data that does not sit on top of a catalogued source."""
    ny, nx = mo.data.shape
    while True:
        x, y = rng.uniform(BIG, nx - BIG), rng.uniform(BIG, ny - BIG)
        ix, iy = int(round(x)), int(round(y))
        if (np.asarray(mo.data[iy - 60:iy + 61:12, ix - 60:ix + 61:12]) == 0).any():
            continue
        d = np.hypot(cx - x, cy - y)
        if (d < np.maximum(cr, 8.0)).any():
            continue
        return x, y


def _one(args):
    band, seed, row, psf_name = args
    rng = np.random.default_rng(seed)
    cat = _G["cat"]
    mo = M.mosaic(band)
    cx, cy, cr = _G["x"], _G["y"], _G["r"]
    x, y = _place(rng, mo, cx, cy, cr)
    img, (tx, ty) = mo.cut(x, y, BIG)
    gain = Me.electrons_per_unit(band)
    src = np.array([tx, ty, math.log(10 ** (-0.4 * (row["mag"] - M.ZEROPOINT))),
                    math.log(row["re"] / M.PIXEL), math.log(row["n"]), row["q"], row["theta"]])
    model = np.maximum(S.render(src, img.shape, _psf(psf_name or band), m=S.fft_even(700)), 0)
    # photon noise of the galaxy itself, smoothed a little like drizzled noise
    img = img + model + rng.normal(0, 1, img.shape) * np.sqrt(model / gain)
    # the catalogue would know the position to about a third of a pixel
    sx, sy = x + rng.normal(0, 0.3), y + rng.normal(0, 0.3)
    dx, dy = int(round(sx)) - int(round(x)), int(round(sy)) - int(round(y))
    big = np.roll(img, (-dy, -dx), axis=(0, 1))
    try:
        r = Me.measure(band, sx, sy, np.append(cx, sx), np.append(cy, sy), _psf(band), gain, image=big)
    except (np.linalg.LinAlgError, ValueError, FloatingPointError) as err:
        r = {"status": f"error {type(err).__name__}"}
    out = {f"in_{k}": row[k] for k in ("mag", "re", "n", "q", "theta")}
    out.update({"x": x, "y": y, "x_err": np.nan})
    out.update({k: v for k, v in r.items() if np.isscalar(v)})
    if r["status"] == "ok":
        out["x_err"] = math.hypot(r["dx"] + sx - x, r["dy"] + sy - y)
    del cat
    return out


_G: dict = {}
_PSF: dict = {}


def _psf(name):
    if name not in _PSF:
        _PSF[name] = P.load(name)
    return _PSF[name]


def _init(band):
    cat = K.ceers()
    mo = M.mosaic(band)
    _G.update(cat=cat, x=cat.x.to_numpy(), y=cat.y.to_numpy(), r=cat.r_seg.to_numpy() * 1.2)
    del mo


def run(band: str, n: int, *, seed: int = 11, workers: int = 8, psf_name: str | None = None,
        tag: str = "") -> pd.DataFrame:
    path = C.DERIVED_DIR / f"injections_{band}{tag}.csv"
    if path.exists():
        return pd.read_csv(path)
    rng = np.random.default_rng([C.RANDOM_SEED, seed, int(band[1:-1])])
    pars = draw(rng, n)
    jobs = [(band, [C.RANDOM_SEED, seed, int(band[1:-1]), i], pars.iloc[i].to_dict(), psf_name)
            for i in range(n)]
    t0 = time.time()
    S.table()
    with Pool(workers, initializer=_init, initargs=(band,)) as pool:
        rows = []
        for i, r in enumerate(pool.imap(_one, jobs, chunksize=4)):
            rows.append(r)
            if (i + 1) % 250 == 0:
                print(f"    {band}{tag} injections {i + 1}/{n}  {time.time() - t0:.0f} s", flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(path, index=False)
    return d


def summary(d: pd.DataFrame, bins=((21, 23), (23, 24), (24, 25), (25, 26), (26, 26.75), (26.75, 27.5))):
    """Bias and scatter of the recovered parameters against input magnitude."""
    ok = d[(d.status == "ok") & ((d.flag.fillna(0).astype(int) & 7) == 0)]
    rows = []
    for lo, hi in bins:
        a = d[(d.in_mag >= lo) & (d.in_mag < hi)]
        s = ok[(ok.in_mag >= lo) & (ok.in_mag < hi)]
        if len(s) < 10:
            continue
        dre, dn = np.log10(s.re / s.in_re), np.log10(s.n / s.in_n)
        sc = lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))      # noqa: E731
        rows.append({"mag": (lo + hi) / 2, "N": len(a), "good": len(s) / len(a), "snr": np.median(s.snr),
                     "dmag": np.median(s.mag - s.in_mag), "s_mag": sc(s.mag - s.in_mag),
                     "dlogre": np.median(dre), "s_logre": sc(dre), "dlogn": np.median(dn), "s_logn": sc(dn),
                     "dq": np.median(s.q - s.in_q), "s_q": sc(s.q - s.in_q)})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    b, m = sys.argv[1], int(sys.argv[2])
    print(summary(run(b, m)).round(3).to_string())
