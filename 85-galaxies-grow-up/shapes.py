"""Shapes that need no model: concentration, asymmetry, smoothness, Gini and M20.

    C     how much of the light sits in the centre (5 log r80/r20; a disc 2.7, an elliptical 5)
    A     how different the galaxy is from itself turned by 180 degrees (0 = the same)
    S     how clumpy it is
    Gini  how unequally the light is spread over the pixels (0 = evenly, 1 = one pixel has it all)
    M20   how far from the centre the brightest fifth of the light lies (more negative = central)

Measured with the public code statmorph (Rodriguez-Gomez et al. 2019) in the filter closest
to 0.5 micron in the galaxy's own frame.

    python shapes.py real 8          # the galaxies as they are
    python shapes.py moved 8         # the control: z = 1-1.5 galaxies moved to z = 2, 3, 4.5, 6
"""

from __future__ import annotations

import logging
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import catalogs as K  # noqa: E402
import faraway as W  # noqa: E402
import measure as Me  # noqa: E402
import pooled  # noqa: E402

LOGM_MIN = 10.0
Z_TARGETS = (2.0, 3.0, 4.5, 6.0)            # F150W, F200W, F277W, F356W at 0.5 micron
GROWTH = -1.0                               # sizes at fixed mass go as (1 + z)^GROWTH (growth.py)
KEEP = ("concentration", "asymmetry", "smoothness", "gini", "m20", "sn_per_pixel", "deviation",
        "multimode", "intensity", "rms_asymmetry2", "shape_asymmetry", "rpetro_ellip", "rhalf_ellip", "flag")


def statmorph_of(p: dict, model: np.ndarray, gain: float) -> dict:
    """statmorph on a stamp from measure.prepare(); the weights use the smooth model."""
    import statmorph
    logging.disable(logging.WARNING)
    img = np.where(p["bad"], 0.0, p["img"])
    seg = (p["labels"] == 1).astype(np.int32)
    mask = p["bad"] | (p["mask"] & (seg == 0)) | (p["labels"] > 1)
    err = np.sqrt(p["sigma"] ** 2 + np.maximum(model, 0) / gain)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = statmorph.SourceMorphology(img, seg, 1, mask=mask, weightmap=err, sersic_maxiter=2)
    return {k: float(getattr(m, k)) for k in KEEP}


def everything(band: str, x: float, y: float, cat, image=None, *, keep: bool = False) -> dict:
    """Sersic fit and statmorph of one galaxy in one band."""
    psf, gain = W._psf(band), Me.electrons_per_unit(band)
    r = Me.measure(band, x, y, cat[0], cat[1], psf, gain, image=image, keep_images=True)
    out = {"status": r["status"], "band": band}
    if r["status"] != "ok":
        return out
    p = r["stamp"]
    out.update({k: r[k] for k in ("mag", "re", "n", "q", "rff", "snr", "flag", "half", "r50_seg", "seg_mag", "re_err")})
    out["fit_flag"] = out.pop("flag")
    try:
        out.update(statmorph_of(p, r["model"], gain))
    except Exception as err:                                                # statmorph raises many kinds
        out["status"] = f"statmorph {type(err).__name__}"
    if keep:
        out["_fit"] = {**r, "band": band}
    return out


_G: dict = {}


def _init():
    d = K.ceers()
    _G["cat"] = (d.x.to_numpy(), d.y.to_numpy(), d.r_seg.to_numpy() * 1.2)


def _real(job):
    i, x, y, z = job
    r = everything(W.band_for(z), x, y, _G["cat"])
    r.update(id=i, z=z)
    return [r]


def _moved(job):
    i, x, y, z1, targets, seed = job
    rng = np.random.default_rng(seed)
    b1 = W.band_for(z1)
    r = everything(b1, x, y, _G["cat"], keep=True)
    rows = []
    fit = r.pop("_fit", None)
    r.update(id=i, z1=z1, z2=z1, brighten=1.0, shrink=1.0)
    rows.append(r)
    if fit is None or (int(fit["flag"]) & 7):
        return rows
    for z2, bright in targets:
        for shrink in (1.0, ((1 + z2) / (1 + z1)) ** GROWTH):        # as it is, and as small as galaxies were then
            band2, xx, yy, img, _ = W.send(fit, z1, z2, rng, _G["cat"], brighten=bright, shrink=shrink)
            cat = (np.append(_G["cat"][0], xx), np.append(_G["cat"][1], yy), None)
            q = everything(band2, xx, yy, cat, image=img)
            q.update(id=i, z1=z1, z2=z2, brighten=bright, shrink=shrink)
            rows.append(q)
    return rows


def _run(func, jobs, path: Path, workers: int, order) -> pd.DataFrame:
    d = pd.DataFrame(pooled.run(func, jobs, path.stem, workers, _init)).sort_values(order)
    d.to_csv(path, index=False)
    pooled.finish(path.stem)
    return pd.read_csv(path, float_precision="round_trip")


def real(workers: int = 8) -> pd.DataFrame:
    """All sample galaxies above 10^10 Msun, in their rest-frame 0.5-micron band."""
    path = C.DERIVED_DIR / "shapes_real.csv"
    if path.exists():
        return pd.read_csv(path, float_precision="round_trip")
    s = K.sample(LOGM_MIN)
    jobs = [(int(r.id), r.x, r.y, r.z) for r in s.itertuples()]
    return _run(_real, jobs, path, workers, ["id"])


def brightening(s: pd.DataFrame, z1: float, z2: float) -> float:
    """How much more light a typical galaxy of the same mass gives off at z2 than at z1, at
    0.5 micron in its own frame (medians of the sample, 10^10 - 10^11 Msun)."""
    def level(z, w):
        k = s[(np.abs(s.z - z) < w) & (s.logm < 11) & (s.logm > LOGM_MIN) & ~s.quiescent]
        m = k[f"mag_{W.band_for(z).lower()}"]
        d = np.interp(k.z, K._ZG, K._DL)
        lum = -0.4 * m + 2 * np.log10(d) - np.log10(1 + k.z) - k.logm
        return np.nanmedian(lum)
    return float(10 ** (level(z2, 0.12 * (1 + z2)) - level(z1, 0.25)))


def moved(workers: int = 8, n_max: int = 260) -> pd.DataFrame:
    """Galaxies at z = 1-1.5 sent to higher redshift, at the brightness that galaxies of
    their mass really have there."""
    path = C.DERIVED_DIR / "shapes_moved.csv"
    if path.exists():
        return pd.read_csv(path, float_precision="round_trip")
    s = K.sample(LOGM_MIN)
    src = s[(s.z >= 1.0) & (s.z < 1.5)]
    src = src.sample(min(n_max, len(src)), random_state=C.RANDOM_SEED % (1 << 31)).sort_values("id")
    bright = {z: brightening(s, 1.25, z) for z in Z_TARGETS}
    print("    brightening at fixed mass, relative to z = 1.25:",
          {k: round(v, 2) for k, v in bright.items()}, flush=True)
    jobs = [(int(r.id), r.x, r.y, r.z, [(z, bright[z]) for z in Z_TARGETS],
             [C.RANDOM_SEED, 5, int(r.id)]) for r in src.itertuples()]
    return _run(_moved, jobs, path, workers, ["id", "z2", "shrink"])


if __name__ == "__main__":
    what, w = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 8
    t = {"real": real, "moved": moved}[what](w)
    print(what, len(t), t.status.value_counts().to_dict())
    print(t.groupby("z2" if what == "moved" else pd.cut(t.z, [0.5, 1, 1.5, 2, 3, 4, 6, 9]))[
        ["asymmetry", "smoothness", "gini", "m20", "concentration", "n", "rff", "sn_per_pixel"]].median().round(3))
