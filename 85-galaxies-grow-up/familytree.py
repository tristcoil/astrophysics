"""The family tree: what the Milky Way's ancestors looked like, in the same rest-frame light.

At each redshift a handful of galaxies is drawn *at random* from all star-forming ones with
the mass a Milky Way progenitor should have then (progenitors.py). Three filters per redshift give the
same rest-frame colours (about 0.42, 0.55 and 0.72 micron) in every column, from Hubble at low
and JWST at high redshift. All three images are brought to the sharpness of the blurriest one,
and every frame covers the same number of kiloparsecs.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import ndimage as ndi  # noqa: E402

import catalogs as K  # noqa: E402
import faraway as W  # noqa: E402
import hubble as H  # noqa: E402
import mosaics as M  # noqa: E402
import progenitors as G  # noqa: E402
import psf as P  # noqa: E402
import sizemass as Z  # noqa: E402

#         z range        filters: red, green, blue
STAGES = {0.5: ((0.40, 0.70), ("F115W", "F814W", "F606W")),
          1.0: ((0.90, 1.10), ("F150W", "F115W", "F814W")),
          2.0: ((1.85, 2.15), ("F200W", "F150W", "F115W")),
          3.0: ((2.80, 3.20), ("F277W", "F200W", "F150W")),
          5.0: ((4.70, 5.30), ("F444W", "F356W", "F277W"))}
MASS_WINDOW = 0.15              # dex either side of the progenitor mass
PER_STAGE = 7
KPC, NPIX = 30.0, 300           # frame width and pixels


def progenitor_mass(z: float) -> float:
    """Constant cumulative number density, as in van Dokkum et al. (2013)."""
    return float(G.mass_at(z))


def candidates(stage: float) -> pd.DataFrame:
    (lo, hi), bands = STAGES[stage]
    s = K.sample(8.0, lo, hi)
    # The Milky Way still makes stars, so its ancestors cannot have been quenched
    s = s[(np.abs(s.logm - G.mass_at(s.z)) < MASS_WINDOW) & ~s.quiescent]
    ok = np.ones(len(s), bool)
    for b in bands:
        if b in H.URLS:
            continue
        mo = M.mosaic(b)
        for i, r in enumerate(s.itertuples()):
            half = int(np.ceil(0.5 * KPC / float(Z.kpc_per_arcsec(r.z)) / M.PIXEL))
            st, _ = mo.cut(r.x, r.y, half)                       # the whole frame must have data
            ok[i] &= np.isfinite(st).mean() > 0.995
    return s[ok]


def select(per_stage: int = PER_STAGE) -> pd.DataFrame:
    """Random draws, fixed by the project's seed."""
    path = C.DERIVED_DIR / "family_tree.csv"
    if path.exists():
        return pd.read_csv(path, float_precision="round_trip")
    rng = np.random.default_rng([C.RANDOM_SEED, 18])
    parts = []
    for z in STAGES:
        c = candidates(z)
        pick = c.iloc[np.sort(rng.choice(len(c), min(per_stage, len(c)), replace=False))]
        parts.append(pick.assign(stage=z, n_candidates=len(c), logm_target=progenitor_mass(z)))
    d = pd.concat(parts)[["stage", "id", "ra", "dec", "x", "y", "z", "z_type", "logm", "logm_target", "n_candidates",
                          "quiescent", "logsfr_phot"]]
    d.to_csv(path, index=False)
    return d


def fetch_hubble(d: pd.DataFrame) -> None:
    for b in ("F814W", "F606W"):
        t = d[[b in STAGES[z][1] for z in d.stage]].assign(kind="galaxy")
        H.cut_stamps(t[["id", "ra", "dec", "kind"]], b, f"{b.lower()}_tree")


def ancestor_sizes(width: float = 0.12) -> pd.DataFrame:
    """Half-light radii (0.5 micron) of all star-forming galaxies with an ancestor's mass, in
    slices of +- ``width`` (1 + z). At z = 5 they are fainter than the size limit."""
    import restframe as F
    s = K.sample(8.0)
    r = F.rest_sizes(s)
    lr = r.lre.to_numpy() + np.log10(Z.kpc_per_arcsec(s.z.to_numpy()))
    rows = []
    for z in STAGES:
        w = min(width * (1 + z), 0.25) if z <= 1 else width * (1 + z)
        k = ((s.z - z).abs() < w).to_numpy() & ((s.logm - G.mass_at(s.z)).abs() < MASS_WINDOW).to_numpy() & ~s.quiescent.to_numpy(bool)
        v = lr[k & (r.how > 0).to_numpy() & np.isfinite(lr)]
        rows.append({"z": z, "logm": progenitor_mass(z), "n": int(k.sum()), "n_size": v.size, "re_kpc": 10 ** np.median(v),
                     "re_lo": 10 ** np.percentile(v, 16), "re_hi": 10 ** np.percentile(v, 84), "err_dex": 1.253 * v.std() / np.sqrt(v.size)})
    return pd.DataFrame(rows)


_POS: dict = {}


def image(row, band: str, width: float, kpc: float = KPC, npix: int = NPIX) -> np.ndarray:
    """One band on a grid of ``npix`` pixels across ``kpc``. The band's own blur is exchanged
    for a round Gaussian of ``width`` arcsec (FWHM). Units: 10 nJy per arcsec^2."""
    if band in H.URLS:
        pix = H.PIXEL
        name = f"{band.lower()}_tree"
        if name not in _POS:
            _POS[name] = (H.table_of_stamps(name).set_index("id"), np.load(H.OUT / f"{name}.npz"))
        t, z = _POS[name]
        r = t.loc[int(row.id)]
        im = z[f"s{int(row.id)}"].astype(float) * 10 ** (-0.4 * (H.ZP[band] - M.ZEROPOINT))
        dx, dy = H.local_shift(r.px, r.py)[0]
        x, y = r.px - round(r.px) + H.HALF + dx, r.py - round(r.py) + H.HALF + dy
    else:
        pix = M.PIXEL
        half = int(np.ceil(0.75 * kpc / float(Z.kpc_per_arcsec(row.z)) / pix)) + 12
        im, (x, y) = M.mosaic(band).cut(row.x, row.y, half)
    im = np.nan_to_num(im)
    im = W.recentre(im, x, y)
    step = kpc / npix / float(Z.kpc_per_arcsec(row.z)) / pix                 # output pixel in input pixels
    n = im.shape[0]
    k = (np.arange(-(n // 2), n // 2 + 1)) / n                                # cycles per input pixel
    f = W._transform(im, k)
    pa = W._transform(W._psf(band).image, k, 1 / W._psf(band).over)
    kr = np.hypot(*np.meshgrid(k, k))
    pt = np.exp(-(np.pi * kr * width / pix) ** 2 / (4 * np.log(2)))
    ratio = pt * pa.conj() / (np.abs(pa) ** 2 + 1e-4) * np.clip((0.5 - kr) / 0.06, 0, 1)
    x_out = (np.arange(npix) - (npix - 1) / 2) * step
    e = np.exp(2j * np.pi * np.outer(k, x_out))
    return (e.T @ (f * ratio) @ e).real / n ** 2 / pix ** 2


def frame(row, bands, kpc: float = KPC, npix: int = NPIX) -> np.ndarray:
    """(npix, npix, 3): red, green, blue surface brightness, 10 nJy per arcsec^2, all three
    equally sharp (1.25 times the blur of the blurriest filter, so nothing is sharpened)."""
    width = 1.25 * max(P.fwhm(W._psf(b), H.PIXEL if b in H.URLS else M.PIXEL) for b in bands)
    return np.dstack([image(row, b, width, kpc, npix) for b in bands])


# One recipe for all columns: equal energy per octave looks white, then a slight push to blue
# because every galaxy is seen in the same rest-frame light
WEIGHTS = np.array([1.0, 1.25, 1.9])


def colour(frames: list[np.ndarray], *, white: float | None = None, weights=WEIGHTS) -> list[np.ndarray]:
    """asinh stretch with one scale for all ``frames`` of a row; hue is kept, and fades to
    grey where there is hardly any light, so that noise does not look like colour."""
    out, tops, sig = [], [], []
    for f in frames:
        n = f.shape[0] // 8
        c = np.concatenate([f[:n, :n].reshape(-1, 3), f[-n:, -n:].reshape(-1, 3), f[:n, -n:].reshape(-1, 3),
                            f[-n:, :n].reshape(-1, 3)])
        bg = np.median(c, axis=0)
        g = (f - bg) * weights
        i = g.mean(2)
        dark = i < np.percentile(i, 60)
        sig.append(1.4826 * np.median(np.abs(i[dark] - np.median(i[dark]))) * 1.6)
        mid = slice(f.shape[0] // 4, 3 * f.shape[0] // 4)
        tops.append(np.percentile(i[mid, mid], 99.6))
        out.append(g)
    noise = float(np.median(sig))
    top = white or max(float(np.median(tops)), 15 * noise)
    soft = max(top / 50, 2 * noise)
    res = []
    for g in out:
        i = g.mean(2)
        chroma = np.dstack([ndi.gaussian_filter(g[..., k], 2.0) for k in range(3)])
        ic = np.maximum(chroma.mean(2), 1e-12)
        w = (np.maximum(ic, 0) ** 2 / (ic ** 2 + (2.5 * noise) ** 2))[..., None]
        hue = w * np.maximum(chroma, 0) / ic[..., None] + (1 - w)
        m = np.arcsinh(np.maximum(i - 0.7 * noise, 0) / soft) / np.arcsinh(top / soft)
        rgb = hue * m[..., None]
        over = np.maximum(rgb.max(2), 1.0)[..., None]
        res.append(np.clip(rgb / over, 0, 1))
    return res


if __name__ == "__main__":
    d = select()
    print(d.groupby("stage").agg(n=("id", "size"), pool=("n_candidates", "first"), target=("logm_target", "first"),
                                 logm=("logm", "mean"), z=("z", "mean"), spec=("z_type", lambda v: (v != "phot").sum())).round(2))
    fetch_hubble(d)
