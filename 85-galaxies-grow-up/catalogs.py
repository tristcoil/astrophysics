"""The master galaxy table: who is where, at what redshift, how massive, which type.

Positions, photometric redshifts, masses and rest-frame colours come from the DAWN JWST
Archive's CEERS v7.4 catalogue (EAZY), made from the same mosaics that are measured here.
Photometric redshifts are replaced by spectroscopic ones where NIRSpec (DJA compilation) or
the ground (3D-HST) has them. The published catalogues to compare with are matched by position.
"""

from __future__ import annotations

import sys
import tarfile
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from astropy.table import Table  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

import mosaics as M  # noqa: E402
import sizemass as Z  # noqa: E402

DJA = C.RAW_DIR / "dja" / "ceers-full-grizli-v7.4-fix.photoz.tar.gz"
NIRSPEC = C.RAW_DIR / "dja" / "dja_msaexp_emission_lines_v4.5.csv.gz"
CACHE = C.DERIVED_DIR / "ceers_master.csv"
BANDS = ("f090w", "f115w", "f150w", "f200w", "f277w", "f356w", "f444w")


def match(ra1, dec1, ra2, dec2, radius: float, shift=(0.0, 0.0)):
    """For each entry of list 1 the nearest entry of list 2 within ``radius`` arcsec
    (index or -1) and its distance. ``shift`` (arcsec) is added to list 2 first."""
    c = np.cos(np.radians(np.median(dec1)))
    xy = lambda r, d: np.c_[np.asarray(r, float) * c, np.asarray(d, float)] * 3600.0      # noqa: E731
    d, i = cKDTree(xy(ra2, dec2) + np.asarray(shift)).query(xy(ra1, dec1))
    return np.where(d < radius, i, -1), d


def _extract(name: str) -> Path:
    """Members of the DJA archive are unpacked to data/scratch once."""
    out = C.DATA_DIR / "scratch" / "dja" / name
    if not out.exists():
        out.parent.mkdir(parents=True, exist_ok=True)
        with tarfile.open(DJA) as t:
            src = t.extractfile(name)
            tmp = out.with_suffix(".part")
            with open(tmp, "wb") as f:
                while chunk := src.read(1 << 22):
                    f.write(chunk)
            tmp.replace(out)
    return out


def nirspec(ra, dec, radius=0.35):
    """Spectroscopic redshift (grade 3 = robust) for each position, NaN if none. Galaxies whose
    robust spectra disagree by more than 1% in 1 + z are left out."""
    use = ["ra", "dec", "z_best", "grade", "grating", "root"]
    d = pd.read_csv(NIRSPEC, usecols=use, low_memory=False)
    d = d[(d.grade == 3) & (d.z_best > 0) & d.ra.between(214.2, 215.6) & d.dec.between(52.4, 53.4)]
    i, _ = match(d.ra, d.dec, ra, dec, radius)
    g = d.assign(k=i)[i >= 0].groupby("k").z_best.agg(["median", "min", "max"])
    g = g[(g["max"] - g["min"]) <= 0.01 * (1 + g["median"])]
    z = np.full(len(ra), np.nan)
    z[g.index.to_numpy()] = g["median"].to_numpy()
    return z


def hst3d() -> pd.DataFrame:
    """The AEGIS part of 3D-HST with van der Wel's F125W/F160W sizes (all usable sources)."""
    t = Table.read(C.RAW_DIR / "3dhst" / "3dhst.v4.1.5.master.fits.gz")
    fld = np.array([(v.decode() if isinstance(v, bytes) else str(v)).strip() for v in t["field"]])
    t = t[fld == "aegis"][["phot_id", "ra", "dec", "use_phot", "z_spec", "z_best", "z_best_s", "z_peak_phot",
                           "jh_mag", "lmass", "L153", "L155", "L161"]].to_pandas()
    t["phot_id"] = [int(v) for v in t["phot_id"]]
    for band, s in (("f125w", "_j"), ("f160w", "_h")):
        v = Z.read_vdw("aegis", band)[["id", "f", "mag", "re", "dre", "n", "dn", "q", "dq", "pa", "sn"]]
        t = t.merge(v.add_suffix(s), left_on="phot_id", right_on=f"id{s}", how="left").drop(columns=f"id{s}")
    return t[t.use_phot == 1].reset_index(drop=True)


@lru_cache(maxsize=1)
def ceers() -> pd.DataFrame:
    """All sources of the DJA CEERS catalogue with everything matched to them."""
    if CACHE.exists():
        return pd.read_csv(CACHE, float_precision="round_trip")
    z = Table.read(_extract("ceers-full-grizli-v7.4-fix.eazypy.zout.fits"))
    p = Table.read(_extract("ceers-full-grizli-v7.4-fix_phot_apcorr.fits"), memmap=True)
    if not np.array_equal(np.asarray(z["id"]), np.asarray(p["id"])):
        raise RuntimeError("EAZY and photometry rows do not line up")
    num = lambda t, c: np.asarray(np.ma.filled(t[c], np.nan) if hasattr(t[c], "filled") else t[c], float)  # noqa: E731
    d = pd.DataFrame({"id": np.asarray(z["id"], int), "ra": num(z, "ra"), "dec": num(z, "dec")})
    d["x"], d["y"] = M.mosaic("F200W").xy(d.ra, d.dec)
    d["r_seg"] = np.sqrt(num(p, "npix") / np.pi)
    d["mag_auto"], d["flux_radius"] = num(p, "mag_auto"), num(p, "flux_radius") * M.PIXEL
    d["peak"] = num(p, "cpeak")
    for b in BANDS:                      # corrected to total, microjansky -> AB
        c = [n for n in p.colnames if n.startswith(b) and n.endswith("_tot_1")]
        if c:
            f = num(p, c[0])
            with np.errstate(all="ignore"):
                d[f"mag_{b}"] = 23.9 - 2.5 * np.log10(np.where(f > 0, f, np.nan))
    d["nfilt"] = num(z, "nusefilt")
    d["z_phot"], d["z16"], d["z84"] = num(z, "z_phot"), num(z, "z160"), num(z, "z840")
    d["z_chi2"] = num(z, "z_phot_chi2")
    with np.errstate(all="ignore"):
        d["logm_phot"] = np.log10(num(z, "mass"))
        d["logsfr_phot"] = np.log10(num(z, "sfr"))
        d["uv"] = -2.5 * np.log10(num(z, "restU") / num(z, "restV"))
        d["vj"] = -2.5 * np.log10(num(z, "restV") / num(z, "restJ"))
    d["av"] = num(z, "Av")

    # Redshifts: NIRSpec, then ground-based spectra from 3D-HST, then EAZY
    h = hst3d()
    off = astrometric_offset(d, h)
    i, _ = match(d.ra, d.dec, h.ra, h.dec, 0.4, shift=-off)
    for c in ("phot_id", "z_best", "z_best_s", "z_peak_phot", "jh_mag", "lmass", "f_j", "mag_j", "re_j", "dre_j",
              "n_j", "q_j", "f_h", "mag_h", "re_h", "dre_h", "n_h", "dn_h", "q_h", "pa_h", "sn_h"):
        d[f"hst_{c}"] = np.where(i >= 0, h[c].to_numpy(float)[i], np.nan)
    uv = -2.5 * np.log10(h.L153 / h.L155)
    vj = -2.5 * np.log10(h.L155 / h.L161)
    d["hst_uv"], d["hst_vj"] = np.where(i >= 0, uv.to_numpy()[i], np.nan), np.where(i >= 0, vj.to_numpy()[i], np.nan)
    d["z_nirspec"] = nirspec(d.ra, d.dec)
    ground = np.where(d.hst_z_best_s == 1, d.hst_z_best, np.nan)
    d["z"] = np.where(d.z_nirspec > 0, d.z_nirspec, np.where(ground > 0, ground, d.z_phot))
    d["z_type"] = np.where(d.z_nirspec > 0, "nirspec", np.where(ground > 0, "ground", "phot"))
    # EAZY's mass is for its own redshift: move it to the adopted one at fixed mass-to-light
    # ratio (luminosity goes as D_L^2 / (1 + z)).
    ok = (d.z > 0.01) & (d.z_phot > 0.01)
    dl = lambda v: np.interp(v, _ZG, _DL)                                              # noqa: E731
    d["dlogm_z"] = np.where(ok, 2 * np.log10(dl(d.z) / dl(d.z_phot)) - np.log10((1 + d.z) / (1 + d.z_phot)), 0.0)
    d["logm"] = d.logm_phot + d.dlogm_z

    # McGrath et al. (2026) GALFIT and Galaxy Zoo rows
    g = Table.read(C.RAW_DIR / "ceers_galfit" / "ceers_v3.0_galfit.fits")
    d["galfit_row"], _ = match(d.ra, d.dec, g["RA"], g["DEC"], 0.25)
    gz = pd.read_csv(C.RAW_DIR / "gz_ceers" / "geron25_sample.csv")
    d["gz_row"], _ = match(d.ra, d.dec, gz.ra, gz.dec, 0.6)
    # one published row belongs to one source only: the brightest candidate keeps it
    for c in ("galfit_row", "gz_row"):
        o = d[d[c] >= 0].sort_values("mag_f277w").drop_duplicates(c).index
        d.loc[~d.index.isin(o), c] = -1
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    d.to_csv(CACHE, index=False)
    return pd.read_csv(CACHE, float_precision="round_trip")


_ZG = np.linspace(0.005, 20, 4000)
_DL = Z.COSMO.luminosity_distance(_ZG).value


def astrometric_offset(d, h) -> np.ndarray:
    """Median offset 3D-HST minus JWST (arcsec, RA on the sky and Dec): Hubble's old astrometry
    is about 0.2" off Gaia here."""
    b = d[d.mag_f150w < 24]
    j = h[h.jh_mag < 24]
    c = np.cos(np.radians(d.dec.median()))
    off = np.zeros(2)
    for _ in range(3):
        i, _ = match(b.ra, b.dec, j.ra, j.dec, 0.5, shift=-off)
        k = i >= 0
        off = np.array([np.median((j.ra.to_numpy()[i[k]] - b.ra.to_numpy()[k]) * c) * 3600,
                        np.median(j.dec.to_numpy()[i[k]] - b.dec.to_numpy()[k]) * 3600])
    return off


# EAZY masses minus 3D-HST (FAST) masses for the same galaxies, medians in redshift bins
# (measured by mass_scale() below). vdW14 used the 3D-HST scale, and the raw EAZY masses give
# too many massive galaxies compared with published mass functions, so they are shifted to it.
MASS_SHIFT_Z = (0.75, 1.25, 1.75, 2.25, 2.85)
MASS_SHIFT = (0.190, 0.144, 0.097, 0.058, 0.107)


def mass_shift(z):
    """Smooth version of the table above: constant outside 0.75 < z < 2.5."""
    return np.interp(z, (0.75, 1.25, 1.75, 2.5), (0.190, 0.144, 0.097, 0.083))


def mass_scale(d: pd.DataFrame | None = None) -> pd.DataFrame:
    """Median and scatter of log M(EAZY) - log M(3D-HST) where the redshifts agree to 10%."""
    d = ceers() if d is None else d
    m = (d.hst_lmass > 9) & (np.abs(d.hst_z_best - d.z) / (1 + d.z) < 0.1) & (d.logm > 8.5)
    rows = []
    for lo, hi in ((0.5, 1), (1, 1.5), (1.5, 2), (2, 2.5), (2.5, 3.2)):
        x = d[m & (d.z >= lo) & (d.z < hi)]
        e = x.logm - x.hst_lmass
        rows.append({"z": (lo + hi) / 2, "n": len(x), "median": e.median(),
                     "scatter": 1.4826 * np.median(np.abs(e - e.median()))})
    return pd.DataFrame(rows)


def is_star(d: pd.DataFrame) -> pd.Series:
    """Point sources: McGrath et al. find R_e < 0.03" in two or more bands (mag < 25)."""
    g = Table.read(C.RAW_DIR / "ceers_galfit" / "ceers_v3.0_galfit.fits")
    small = np.zeros(len(g), int)
    for b in C.CEERS_BANDS:
        small += (np.asarray(g[f"{b}_RE"], float) < 0.03) & (np.asarray(g[f"{b}_RE"], float) > 0) \
            & (np.asarray(g[f"{b}_MAG"], float) < 25)
    row = d.galfit_row.to_numpy(int)
    return pd.Series(np.where(row >= 0, small[row] >= 2, False), index=d.index)


def sample(mmin: float = 9.0, zmin: float = 0.5, zmax: float = 9.0, *, calibrate: bool = True) -> pd.DataFrame:
    """Galaxies to be measured: mass- and redshift-limited, stars and junk removed.
    ``logm`` is on the 3D-HST scale unless ``calibrate`` is False."""
    d = ceers().copy()
    if calibrate:
        d["logm"] = d.logm - mass_shift(d.z)
    d = d[(d.logm >= mmin) & (d.logm < 12.3) & (d.z >= zmin) & (d.z < zmax) & (d.nfilt >= 5)
          & (d.mag_f277w < 28)]
    d = d[~is_star(d)]
    q = Z.quiescent_uvj(d.uv, d.vj)
    return d.assign(quiescent=q).reset_index(drop=True)


def literature_sizes(d: pd.DataFrame, band: str) -> pd.DataFrame:
    """McGrath et al. (2026) parameters for the rows of ``d`` (NaN where there are none)."""
    g = Table.read(C.RAW_DIR / "ceers_galfit" / "ceers_v3.0_galfit.fits")
    i = d.galfit_row.to_numpy(int)
    out = pd.DataFrame(index=d.index)
    for c in ("MAG", "RE", "RE_ERR", "N", "N_ERR", "Q", "PA", "FLAG"):
        v = np.asarray(g[f"{band}_{c}"], float)
        out[c.lower()] = np.where(i >= 0, v[i], np.nan)
    return out


OTHER_CODES = {"LePhare": ("LP_MASS_MED", 5.0), "Dense Basis": ("DB_MASS", 5.0), "CIGALE": ("CI_MASS", 5.0)}


def other_masses(d: pd.DataFrame, agree: float = 0.05) -> pd.DataFrame:
    """log M for the rows of ``d`` from the three other codes of the CEERS DR1 catalogue (Cox et
    al. 2025), moved from its redshift to the adopted one like EAZY's. NaN where the two
    redshifts differ by more than ``agree`` (1 + z). Column z_dr1 is DR1's own redshift."""
    from astropy.io import fits
    t = fits.open(C.RAW_DIR / "ceers" / "ceers_cat_v1.0.fits.gz")[1].data
    i, _ = match(d.ra, d.dec, t["RA"], t["DEC"], 0.3)
    get = lambda c: np.where(i >= 0, np.asarray(t[c], float)[i], np.nan)                # noqa: E731
    z = get("LP_Z_BEST")
    ok = (z > 0.01) & (np.abs(z - d.z) / (1 + d.z) < agree)
    dl = lambda v: np.interp(v, _ZG, _DL)                                              # noqa: E731
    move = 2 * np.log10(dl(d.z) / dl(np.where(z > 0.01, z, 1.0))) - np.log10((1 + d.z) / (1 + np.where(z > 0.01, z, 1.0)))
    out = pd.DataFrame({"z_dr1": z}, index=d.index)
    for name, (col, low) in OTHER_CODES.items():
        m = get(col)
        out[name] = np.where(ok & (m > low), m + move, np.nan)
    return out


if __name__ == "__main__":
    d = ceers()
    s = sample()
    print(len(d), "sources;", len(s), "in the sample;", (s.z_type != "phot").sum(), "with spectra;",
          int(s.quiescent.sum()), "quiescent")
