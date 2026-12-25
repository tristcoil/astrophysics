"""MaStar as compact arrays: 10,252 real star spectra and what is known about each star.

The combined-spectra file is a 1.3 GB table inside a gzip. We stream it once, row by row,
into memory-mapped arrays (data/cache/mastar_*.npy), so that later steps start in a second.

MaStar spectra (Yan et al. 2019) were taken with the same telescope and on the same wavelength
grid as SDSS's galaxies and quasars, with the BOSS spectrographs (the Legacy plates used their
predecessors). They are in vacuum wavelengths, flux-calibrated, moved to the star's rest frame,
and NOT corrected for interstellar dust.
"""

from __future__ import annotations

import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import config as C  # noqa: E402

SPECTRA = C.RAW_DIR / "mastar" / C.MASTAR_SPECTRA
PARAMS = C.RAW_DIR / "mastar" / Path(C.MASTAR_PARAMS).name
FLUX_NPY = C.CACHE_DIR / "mastar_flux.npy"
IVAR_NPY = C.CACHE_DIR / "mastar_ivar.npy"
TABLE = C.CACHE_DIR / "mastar_stars.pkl"
LOGLAM = np.log10(3621.5959848601933) + 1e-4 * np.arange(C.MASTAR_N_PIX)


def _table_header(f):
    """Read FITS header blocks until END; return the header."""
    from astropy.io import fits
    blocks = b""
    while True:
        b = f.read(2880)
        if len(b) < 2880:
            raise EOFError("truncated FITS header")
        blocks += b
        if any(b[i:i + 8] == b"END     " for i in range(0, 2880, 80)):
            return fits.Header.fromstring(blocks.decode("ascii"))


def _row_dtype(hdr) -> np.dtype:
    kinds = {"A": "S", "E": ">f4", "D": ">f8", "J": ">i4", "I": ">i2", "K": ">i8", "L": "S1", "B": "u1"}
    fields = []
    for k in range(1, hdr["TFIELDS"] + 1):
        form = hdr[f"TFORM{k}"].strip()
        n, code = int(form[:-1] or 1), form[-1]
        name = hdr[f"TTYPE{k}"].strip()
        if code == "A":
            fields.append((name, f"S{n}"))
        else:
            fields.append((name, kinds[code]) if n == 1 else (name, kinds[code], (n,)))
    return np.dtype(fields)


def build(force: bool = False) -> None:
    """Extract flux, inverse variance and the per-star columns. Takes about a minute."""
    if TABLE.exists() and FLUX_NPY.exists() and IVAR_NPY.exists() and not force:
        return
    C.CACHE_DIR.mkdir(parents=True, exist_ok=True)
    n, m = C.MASTAR_N_STARS, C.MASTAR_N_PIX
    flux = np.lib.format.open_memmap(FLUX_NPY.with_suffix(".tmp"), "w+", np.float32, (n, m))
    ivar = np.lib.format.open_memmap(IVAR_NPY.with_suffix(".tmp"), "w+", np.float32, (n, m))
    meta = []
    with gzip.open(SPECTRA, "rb") as f:
        _table_header(f)                                       # empty primary HDU
        hdr = _table_header(f)
        dt = _row_dtype(hdr)
        if dt.itemsize != hdr["NAXIS1"] or hdr["NAXIS2"] != n:
            raise ValueError(f"unexpected table: {dt.itemsize} {hdr['NAXIS1']} {hdr['NAXIS2']}")
        for k0 in range(0, n, 64):
            k1 = min(k0 + 64, n)
            r = np.frombuffer(f.read(dt.itemsize * (k1 - k0)), dt)
            if np.abs(np.log10(r["WAVE"]) - LOGLAM).max() > 2e-7:
                raise ValueError("wavelength grid differs between stars")
            fx = r["FLUX"].astype(np.float32)
            iv = r["IVAR"].astype(np.float32)
            bad = (r["MASK"] != 0) | ~np.isfinite(fx) | ~np.isfinite(iv) | (iv <= 0)
            flux[k0:k1] = np.where(bad, np.nan, fx)
            ivar[k0:k1] = np.where(bad, 0.0, iv)
            meta.append(pd.DataFrame({
                "mangaid": np.char.strip(r["MANGAID"].astype(str)),
                "ra": r["RA"].astype(float), "dec": r["DEC"].astype(float),
                "heliov": r["HELIOV"].astype(float), "s2n": r["S2N"].astype(float),
                "qual": r["MASTAR_QUAL"].astype(np.int64) if "MASTAR_QUAL" in dt.names else 0,
                "disp": np.nanmedian(r["DISP"].astype(float), axis=1),
                **{f"psfmag_{b}": r["PSFMAG"][:, i].astype(float) for i, b in enumerate("ugriz")},
                "good_frac": 1.0 - bad.mean(axis=1)}))
    flux.flush(), ivar.flush()
    del flux, ivar
    d = pd.concat(meta, ignore_index=True)
    from astropy.io import fits
    with fits.open(PARAMS) as h:
        p = h[1].data
        par = pd.DataFrame({"mangaid": np.char.strip(p["MANGAID"].astype(str))})
        for new, old in {"teff": "TEFF_MED", "logg": "LOGG_MED", "feh": "FEH_CAL_MED",
                         "teff_err": "TEFF_MED_ERR", "logg_err": "LOGG_MED_ERR",
                         "feh_err": "FEH_CAL_MED_ERR", "n_methods": "NGROUPS",
                         "teff_ji": "TEFF_JI", "teff_dl": "TEFF_DL", "teff_lh": "TEFF_LH",
                         "teff_yc": "TEFF_YC", "av": "AV_DL", "av_valid": "AV_VALID_DL"}.items():
            v = p[old].astype(float)
            par[new] = np.where(v <= -990, np.nan, v)
    par["av"] = np.where(par.av_valid == 1, par.av, np.nan)
    d = d.merge(par.drop(columns="av_valid"), on="mangaid", how="left", validate="one_to_one")
    d.to_pickle(TABLE.with_suffix(".tmp"))
    for p_ in (FLUX_NPY, IVAR_NPY, TABLE):
        p_.with_suffix(".tmp").replace(p_)


def load(mmap: bool = True):
    """(table, flux, ivar): one row per star; NaN flux and zero ivar where masked."""
    build()
    mode = "r" if mmap else None
    return pd.read_pickle(TABLE), np.load(FLUX_NPY, mmap_mode=mode), np.load(IVAR_NPY, mmap_mode=mode)


def dust_curve(wave, r_v: float = 3.1):
    """A(lambda)/A(V) in the optical: Cardelli, Clayton & Mathis (1989), 3030-9100 A,
    continued to the infrared law beyond 9100 A."""
    x = 1e4 / np.asarray(wave, float)
    y = np.clip(x, 1.1, 3.3) - 1.82
    a = (1 + 0.17699 * y - 0.50447 * y**2 - 0.02427 * y**3 + 0.72085 * y**4 + 0.01979 * y**5
         - 0.77530 * y**6 + 0.32999 * y**7)
    b = (1.41338 * y + 2.28305 * y**2 + 1.07233 * y**3 - 5.38434 * y**4 - 0.62251 * y**5
         + 5.30260 * y**6 - 2.09002 * y**7)
    ir = x < 1.1
    a = np.where(ir, 0.574 * x**1.61, a)
    b = np.where(ir, -0.527 * x**1.61, b)
    return a + b / r_v


if __name__ == "__main__":
    build(force="--force" in sys.argv)
    d, f, iv = load()
    print(d.describe().T.to_string())
    print(f.shape, np.isfinite(f[::50]).mean())
