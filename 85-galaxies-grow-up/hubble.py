"""The same galaxies as Hubble saw them: stamps cut from the CANDELS F160W mosaic of the field.

The mosaic (60 mas, 2 GB) stays at MAST; only the image rows that hold a wanted galaxy are
read, with multi-range requests. Stamps end up in data/raw/hst/f160w_stamps.npz.
"""

from __future__ import annotations

import json
import re
import sys
import time
from collections import namedtuple
from concurrent.futures import ThreadPoolExecutor
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from astropy.io import fits  # noqa: E402
from astropy.wcs import WCS  # noqa: E402

import catalogs as K  # noqa: E402
import measure as Me  # noqa: E402
import mosaics as M  # noqa: E402
import psf as P  # noqa: E402
import remote as R  # noqa: E402
import sersic as S  # noqa: E402
import sizemass as Z  # noqa: E402

BASE = "https://archive.stsci.edu/hlsps/candels/egs/egs-tot/v1.0/60mas-all/"
URLS = {b: f"{BASE}hlsp_candels_hst_{cam}_egs-tot-60mas_{b.lower()}_v1.0_drz.fits"
        for b, cam in (("F160W", "wfc3"), ("F814W", "acs"), ("F606W", "acs"))}
ZP = {"F160W": 25.946, "F814W": 25.943, "F606W": 26.491}        # AB zero points for e-/s
PIXEL = 0.06
HALF, HALF_STAR = 50, 60        # 6.1" and 7.3" stamps
OUT = C.RAW_DIR / "hst"


def layout(band: str = "F160W") -> dict:
    path = OUT / f"{band.lower()}_layout.json"
    if path.exists():
        return json.loads(path.read_text())
    OUT.mkdir(parents=True, exist_ok=True)
    h = [x for x in R.map_fits(URLS[band], max_hdus=2) if x["naxis"]][0]
    lay = {"etag": R.head(URLS[band])["etag"], "data_start": h["data_start"], "naxis": h["naxis"],
           "bitpix": h["bitpix"], "cards": h["header_cards"]}
    path.write_text(json.dumps(lay))
    return lay


def wcs_of(lay) -> WCS:
    """The headers carry distortion terms (SIP polynomials, lookup tables) left over from the
    input images, although the mosaics are distortion-free; using them would shift positions
    by many pixels. Only the plain projection is kept."""
    h = fits.Header.fromstring("".join(lay["cards"]) + "END".ljust(80))
    keep = re.compile(r"(CTYPE|CRPIX|CRVAL|CUNIT|CD\d_|NAXIS|RADESYS|EQUINOX|LONPOLE|LATPOLE)")
    return WCS(fits.Header([c for c in h.cards if keep.match(c.keyword)]))


def wanted() -> pd.DataFrame:
    """Massive galaxies at 0.5 < z < 3.2 bright enough for Hubble, and stars for the PSF."""
    s = K.sample(10.0, 0.5, 3.2)
    s = s[s.hst_jh_mag < 25.0]
    # Stars from anywhere in the field: van der Wel et al.'s fits shrank them below 0.05"
    v = Z.read_vdw("aegis", "f160w")
    v = v[v.mag.between(17.0, 20.5) & (v.re > 0) & (v.re < 0.05)].sort_values("mag").iloc[:140]
    off = K.astrometric_offset(K.ceers(), K.hst3d()) / 3600.0
    st = pd.DataFrame({"id": 1_000_000 + v.id, "ra": v.ra - off[0] / np.cos(np.radians(v.dec)),
                       "dec": v.dec - off[1]})
    return pd.concat([s.assign(kind="galaxy"), st.assign(kind="star")])[["id", "ra", "dec", "kind"]]


def positions(t: pd.DataFrame, lay: dict):
    """Rough pixel positions on the Hubble mosaic, used for cutting stamps (they carry the
    0.2" offset of the 3D-HST catalogue; local_shift() takes it out again)."""
    d = K.ceers()
    off = K.astrometric_offset(d, K.hst3d()) / 3600.0
    return wcs_of(lay).all_world2pix(t.ra + off[0] / np.cos(np.radians(t.dec)), t.dec + off[1], 0)


def local_shift(px, py, k: int = 25) -> np.ndarray:
    """(dx, dy) in Hubble pixels to add to positions(): the median distance between where the
    ``k`` nearest galaxies were expected and where their F160W light is centred."""
    path = C.DERIVED_DIR / "hst_shift.csv"
    if path.exists():
        g = pd.read_csv(path)
    else:
        t = table_of_stamps()
        t = t[t.kind == "galaxy"]
        z, rows = np.load(OUT / "f160w_stamps.npz"), []
        for r in t.itertuples():
            im = z[f"s{r.id}"].astype(float)
            x0, y0 = r.px - round(r.px) + HALF, r.py - round(r.py) + HALF
            x, y = P.centroid(im - np.median(im), (x0 + 1.5, y0 - 1.5), 2.5)
            rows.append((r.px, r.py, x - x0, y - y0))
        g = pd.DataFrame(rows, columns=["px", "py", "dx", "dy"])
        g = g[np.hypot(g.dx - g.dx.median(), g.dy - g.dy.median()) < 2.5]
        g.to_csv(path, index=False)
    out = []
    for x, y in zip(np.atleast_1d(px), np.atleast_1d(py)):
        i = np.argsort(np.hypot(g.px - x, g.py - y).to_numpy())[:k]
        out.append((g.dx.iloc[i].median(), g.dy.iloc[i].median()))
    return np.array(out)


def cut_stamps(t: pd.DataFrame, band: str, name: str, streams: int = 4) -> Path:
    """Stamps of all rows of ``t`` (id, ra, dec, kind) -> data/raw/hst/<name>.npz."""
    path = OUT / f"{name}.npz"
    if path.exists():
        return path
    lay = layout(band)
    if lay["bitpix"] != -32:
        raise RuntimeError("unexpected pixel type")
    nx, ny = lay["naxis"]
    x, y = positions(t, lay)
    part = C.DATA_DIR / "scratch" / f"hst_parts_{name}"
    part.mkdir(parents=True, exist_ok=True)
    t = t.assign(px=x, py=y)
    t = t[(x > 70) & (x < nx - 70) & (y > 70) & (y < ny - 70)]

    def one(r):
        f = part / f"{r.id}.npy"
        if f.exists():
            return
        h = HALF_STAR if r.kind == "star" else HALF
        ix, iy = int(round(r.px)), int(round(r.py))
        rng = []
        for row in range(iy - h, iy + h + 1):
            a = lay["data_start"] + 4 * (row * nx + ix - h)
            rng.append((a, a + 4 * (2 * h + 1)))
        got = R.get_multirange(URLS[band], rng, etag=lay["etag"], max_per_request=130)
        np.save(f, np.frombuffer(b"".join(got), ">f4").astype("<f4").reshape(2 * h + 1, 2 * h + 1))

    t0, n = time.time(), 0
    with ThreadPoolExecutor(streams) as pool:
        for _ in pool.map(one, t.itertuples()):
            n += 1
            if n % 100 == 0:
                print(f"    {band} stamps {n}/{len(t)}  {time.time() - t0:.0f} s", flush=True)
    np.savez_compressed(path, **{f"s{r.id}": np.load(part / f"{r.id}.npy") for r in t.itertuples()})
    t.to_csv(OUT / f"{name}.csv", index=False)
    R.record(path, URLS[band], note=f"{len(t)} stamps cut by byte range", etag=lay["etag"])
    return path


def fetch(streams: int = 4) -> Path:
    return cut_stamps(wanted(), "F160W", "f160w_stamps", streams)


def fetch_acs_stars(streams: int = 4) -> None:
    """The same stars in visible light, for the ACS PSFs used in the colour pictures."""
    t = wanted()
    for b in ("F814W", "F606W"):
        cut_stamps(t[t.kind == "star"], b, f"{b.lower()}_stars", streams)


# --- Measuring --------------------------------------------------------------------------------------

EXPOSURE = 3200.0               # seconds per position in CANDELS/EGS F160W (image in e-/s)


def table_of_stamps(name: str = "f160w_stamps") -> pd.DataFrame:
    return pd.read_csv(OUT / f"{name}.csv", float_precision="round_trip")


def build_psf(band: str = "F160W", verbose: bool = False) -> S.PSF:
    path = C.DERIVED_DIR / f"psf_{band}.npz"
    if path.exists():
        return P.load(band)
    name = "f160w_stamps" if band == "F160W" else f"{band.lower()}_stars"
    t = table_of_stamps(name)
    t = t[t.kind == "star"]
    z = np.load(OUT / f"{name}.npz")
    st, sig, start = [], [], []
    for r in t.itertuples():
        im = z[f"s{r.id}"].astype(float)
        im[im == 0] = np.nan
        c = HALF_STAR
        core = np.nan_to_num(im[c - 4:c + 5, c - 4:c + 5])
        py, px = np.unravel_index(np.argmax(core), core.shape)
        st.append(im)
        sig.append(M.robust_sigma(np.concatenate([im[:18].ravel(), im[-18:].ravel()])))
        start.append((px + c - 4, py + c - 4))
    good = np.isfinite(sig) & (np.array([np.isnan(i).mean() for i in st]) < 0.02)
    psf, info, _ = P.build(band, np.array(st)[good], np.array(sig)[good],
                           np.array(start, float)[good], pixel=PIXEL, verbose=verbose)
    meta = {"band": band, "n_stars": int(info["used"].sum()), "n_candidates": int(good.sum()),
            "fwhm_arcsec": P.fwhm(psf, PIXEL)}
    P.save(psf, band, meta)
    return psf


_G: dict = {}
Stamp = namedtuple("Stamp", "id px py")


def _init():
    d = K.ceers()
    x, y = positions(d, layout())
    t = table_of_stamps()
    near = local_shift(t.px, t.py)
    # shift every catalogue entry like the stamp it is closest to
    i = np.concatenate([np.hypot(t.px.to_numpy()[None] - a[:, None], t.py.to_numpy()[None] - b[:, None]).argmin(1)
                        for a, b in zip(np.array_split(x, 200), np.array_split(y, 200))])
    x, y = x + near[i, 0], y + near[i, 1]
    _G["shift"] = dict(zip(t.id, near))
    _G.update(x=x, y=y, psf=build_psf(), z=np.load(OUT / "f160w_stamps.npz"))


def _one(r):
    im = _G["z"][f"s{r.id}"].astype(float)
    im[im == 0] = np.nan
    dx, dy = _G["shift"][r.id]
    x, y, h = r.px + dx, r.py + dy, HALF - 4
    sx, sy = int(round(x)) - int(round(r.px)), int(round(y)) - int(round(r.py))
    im = im[HALF + sy - h:HALF + sy + h + 1, HALF + sx - h:HALF + sx + h + 1]
    p = Me.prepare(None, x, y, _G["x"], _G["y"], image=im, half=h)
    if p["status"] != "ok":
        return {"id": r.id, "status": p["status"]}
    out = Me.fit_galaxy(p, _G["psf"], EXPOSURE)
    out.pop("model"), out.pop("params")
    out["mag"] += ZP["F160W"] - M.ZEROPOINT
    out["seg_mag"] += ZP["F160W"] - M.ZEROPOINT
    for k in ("re", "re_err", "r50_seg"):
        out[k] *= PIXEL / M.PIXEL
    out.update(id=r.id, status="ok")
    return out


def measure_all(workers: int = 4) -> pd.DataFrame:
    path = C.DERIVED_DIR / "fits_F160W.csv"
    if path.exists():
        return pd.read_csv(path, float_precision="round_trip")
    build_psf()
    t = table_of_stamps()
    with Pool(workers, initializer=_init) as pool:
        rows = pool.map(_one, [Stamp(int(r.id), r.px, r.py) for r in
                               t[t.kind == "galaxy"].itertuples()], chunksize=16)
    d = pd.DataFrame(rows).sort_values("id")
    d.to_csv(path, index=False)
    return d


if __name__ == "__main__":
    print(fetch(int(sys.argv[1]) if len(sys.argv) > 1 else 4))
    f = measure_all()
    print(f"F160W: {(f.status == 'ok').sum()} of {len(f)} fitted")
