"""APOGEE DR17 red giants with distances: the tracers of the rotation curve.

Two public catalogues are joined:

* the APOGEE DR17 star table (SDSS SkyServer: apogeeStar joined to
  aspcapStar): stellar parameters from ASPCAP (log g, [alpha/M]), the
  APOGEE radial velocity and the Gaia EDR3 astrometry (identical to DR3's)
  of every giant with log g < 2.5;
* the astroNN DR17 value-added catalogue: spectro-photometric distances
  from a neural network trained on Gaia parallaxes (Leung & Bovy 2019),
  one row per allStar row.

The join key is APOGEE_ID plus the star's combined-spectrum radial velocity:
a star observed in two fields has two allStar rows (one flagged as a
duplicate), and the radial velocity tells which astroNN row belongs to the
kept one.

A third catalogue, Hogg, Eilers & Rix (2019)'s spectrophotometric
parallaxes of 44,784 DR14 giants, is joined the same way (by APOGEE_ID) to
reproduce Eilers et al. (2019).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from config import DERIVED_DIR, RAW_DIR

APOGEE_DIR = RAW_DIR / "apogee"
ASTRONN_PATH = APOGEE_DIR / "apogee_astroNN-DR17.fits"
HOGG_PATH = RAW_DIR / "published" / "data_HoggEilersRix2018.fits"
STARHORSE_PATH = APOGEE_DIR / "APOGEE_DR17_EDR3_STARHORSE_v2.fits"

NUMERIC = ("ra", "dec", "glon", "glat", "snr", "vhelio_avg", "vscatter", "verr", "gaiaedr3_parallax",
           "gaiaedr3_parallax_error", "gaiaedr3_pmra", "gaiaedr3_pmra_error", "gaiaedr3_pmdec",
           "gaiaedr3_pmdec_error", "gaiaedr3_phot_g_mean_mag", "gaiaedr3_phot_bp_mean_mag",
           "gaiaedr3_phot_rp_mean_mag", "teff", "logg", "m_h", "alpha_m")
INTEGER = ("extratarg", "nvisits", "starflag", "aspcapflag", "gaiaedr3_source_id")
ASTRONN_COLUMNS = ("APOGEE_ID", "TELESCOPE", "LOGG", "FE_H", "MG_H", "dist", "dist_error",
                   "weighted_dist", "weighted_dist_error", "nn_parallax", "nn_parallax_error",
                   "pmra", "pmra_error", "pmdec", "pmdec_error", "VHELIO_AVG", "source_id")


def _strip_files():
    files = sorted((APOGEE_DIR / "allstar").glob("ra*.csv"))
    if len(files) != 24:
        raise FileNotFoundError("APOGEE strips missing: run  python fetch_data.py rotation")
    return files


def read_allstar(refresh: bool = False) -> dict:
    """All 24 strips as numpy columns (cached as an .npz). SDSS writes
    missing values as -9999 or -9999.99; they become NaN (or -1 for
    integers)."""
    import pandas as pd

    cache = DERIVED_DIR / "apogee_giants_dr17.npz"
    if cache.exists() and not refresh:
        with np.load(cache, allow_pickle=False) as z:
            return {k: z[k] for k in z.files}
    df = pd.concat([pd.read_csv(f, skiprows=1, dtype={"apogee_id": str, "telescope": str, "field": str})
                    for f in _strip_files()], ignore_index=True)
    out = {c: df[c].str.strip().to_numpy(str) for c in ("apogee_id", "telescope", "field")}
    for c in NUMERIC:
        v = pd.to_numeric(df[c], errors="coerce").to_numpy(float)
        out[c] = np.where(v <= -9999.0, np.nan, v)
    for c in INTEGER:
        v = pd.to_numeric(df[c], errors="coerce").fillna(-1).astype(np.int64).to_numpy()
        out[c] = np.where(v == -9999, -1, v)
    DERIVED_DIR.mkdir(parents=True, exist_ok=True)
    np.savez(cache, **out)
    return out


def read_astronn(refresh: bool = False) -> dict:
    """The columns of the astroNN catalogue that the rotation curve needs
    (cached; the full file is 647 MB)."""
    cache = DERIVED_DIR / "apogee_astronn_columns.npz"
    if cache.exists() and not refresh:
        with np.load(cache, allow_pickle=False) as z:
            return {k: z[k] for k in z.files}
    from astropy.io import fits

    if not ASTRONN_PATH.exists():
        raise FileNotFoundError("astroNN catalogue missing: run  python fetch_data.py rotation")
    with fits.open(ASTRONN_PATH, memmap=True) as h:
        d = h[1].data
        out = {}
        for c in ASTRONN_COLUMNS:
            col = d[c]
            if col.dtype.kind in "SU":
                out[c] = np.char.strip(np.asarray(col).astype(str))
            else:
                out[c] = np.asarray(col).astype(np.int64 if c == "source_id" else float)
    np.savez(cache, **out)
    return out


def read_starhorse(refresh: bool = False) -> dict:
    """StarHorse distances (kpc percentiles) keyed by APSTAR_ID (cached)."""
    cache = DERIVED_DIR / "apogee_starhorse_columns.npz"
    if cache.exists() and not refresh:
        with np.load(cache, allow_pickle=False) as z:
            return {k: z[k] for k in z.files}
    from astropy.io import fits

    if not STARHORSE_PATH.exists():
        raise FileNotFoundError("StarHorse catalogue missing: run  python fetch_data.py starhorse")
    with fits.open(STARHORSE_PATH, memmap=True) as h:
        d = h[1].data
        out = {"APSTAR_ID": np.char.strip(np.asarray(d["APSTAR_ID"]).astype(str)),
               "APOGEE_ID": np.char.strip(np.asarray(d["APOGEE_ID"]).astype(str)),
               "flags": np.char.strip(np.asarray(d["StarHorse_OUTPUTFLAGS"]).astype(str))}
        for c in ("dist16", "dist50", "dist84"):
            out[c] = np.asarray(d[c], float)
    np.savez(cache, **out)
    return out


@dataclass
class Giants:
    """Joined giants: one entry per star."""
    apogee_id: np.ndarray
    ra: np.ndarray
    dec: np.ndarray
    rv: np.ndarray
    rv_err: np.ndarray
    pmra: np.ndarray
    pmra_err: np.ndarray
    pmdec: np.ndarray
    pmdec_err: np.ndarray
    plx: np.ndarray
    plx_err: np.ndarray
    logg: np.ndarray
    alpha_m: np.ndarray
    m_h: np.ndarray
    dist: np.ndarray  # kpc
    dist_err: np.ndarray
    source: str

    def subset(self, m) -> "Giants":
        kw = {k: (v[m] if isinstance(v, np.ndarray) else v) for k, v in self.__dict__.items()}
        return Giants(**kw)

    def __len__(self) -> int:
        return len(self.ra)


def _primary(a: dict) -> np.ndarray:
    """Rows to keep: not a duplicate (EXTRATARG bit 4), with an APOGEE
    radial velocity and Gaia proper motions."""
    return (((a["extratarg"] & 16) == 0) & np.isfinite(a["vhelio_avg"]) & np.isfinite(a["gaiaedr3_pmra"])
            & np.isfinite(a["gaiaedr3_pmdec"]) & np.isfinite(a["logg"]))


def join_astronn(a: dict, n: dict, keep: np.ndarray) -> np.ndarray:
    """For each kept APOGEE row, the index of its astroNN row (or -1).

    Same APOGEE_ID and telescope; among several, the one whose VHELIO_AVG
    equals the APOGEE table's radial velocity (both are the same
    combined-spectrum value, printed to 1e-4 km/s)."""
    from collections import defaultdict

    lookup = defaultdict(list)
    for j, (aid, tel) in enumerate(zip(n["APOGEE_ID"], n["TELESCOPE"])):
        lookup[(aid, tel)].append(j)
    idx = np.full(len(a["apogee_id"]), -1, dtype=np.int64)
    for i in np.flatnonzero(keep):
        cands = lookup.get((a["apogee_id"][i], a["telescope"][i]), [])
        if not cands:
            continue
        dv = np.abs(n["VHELIO_AVG"][cands] - a["vhelio_avg"][i])
        if np.nanmin(dv) < 0.01:
            idx[i] = cands[int(np.nanargmin(dv))]
    return idx


def load_giants(distance: str = "astronn", refresh: bool = False) -> Giants:
    """APOGEE DR17 giants (log g < 2.5) with distances.

    distance: 'astronn' (astroNN weighted_dist, the network's distance
    combined with the Gaia parallax; the network's own distance where that
    is missing), 'astronn_nn' (network only), 'gaia' (1 / (EDR3 parallax +
    0.017 mas), Ou et al.'s global zero point; only for checks, since giants
    beyond a few kpc have poor parallaxes) or 'hogg' (Hogg et al. 2019
    spectrophotometric parallaxes; DR14 stars only) or 'starhorse'
    (Queiroz et al. 2023 posterior median; stars without output flags)."""
    a = read_allstar(refresh)
    keep = _primary(a)
    if distance in ("astronn", "astronn_nn"):
        n = read_astronn(refresh)
        idx = join_astronn(a, n, keep)
        ok = idx >= 0
        j = idx[ok]
        if distance == "astronn":
            d = n["weighted_dist"][j]
            e = n["weighted_dist_error"][j]
            bad = ~(np.isfinite(d) & (d > 0))
            d = np.where(bad, n["dist"][j], d)
            e = np.where(bad, n["dist_error"][j], e)
        else:
            d, e = n["dist"][j], n["dist_error"][j]
        dist = np.full(len(keep), np.nan)
        err = np.full(len(keep), np.nan)
        dist[np.flatnonzero(ok)] = d / 1e3
        err[np.flatnonzero(ok)] = e / 1e3
    elif distance == "starhorse":
        sh = read_starhorse(refresh)
        pos = {k: i for i, k in enumerate(sh["APSTAR_ID"])}
        dist = np.full(len(keep), np.nan)
        err = np.full(len(keep), np.nan)
        for i in np.flatnonzero(keep):
            key = f"apogee.{a['telescope'][i]}.stars.{a['field'][i]}.{a['apogee_id'][i]}"
            j = pos.get(key)
            if j is not None and sh["flags"][j] == "" and sh["dist50"][j] > 0:
                dist[i] = sh["dist50"][j]
                err[i] = 0.5 * (sh["dist84"][j] - sh["dist16"][j])
    elif distance == "gaia":
        plx = a["gaiaedr3_parallax"] + 0.017
        dist = np.where(plx > 0, 1.0 / plx, np.nan)
        err = a["gaiaedr3_parallax_error"] / plx**2
    elif distance == "hogg":
        from astropy.io import fits

        with fits.open(HOGG_PATH) as h:
            t = h[1].data
            ids = np.char.strip(np.asarray(t["2MASS_ID"]).astype(str))
            sp = np.asarray(t["spec_parallax"], float)
            esp = np.asarray(t["spec_parallax_err"], float)
        pos = {k: i for i, k in enumerate(ids)}
        dist = np.full(len(keep), np.nan)
        err = np.full(len(keep), np.nan)
        for i in np.flatnonzero(keep):
            k = pos.get(a["apogee_id"][i])
            if k is not None and sp[k] > 0:
                dist[i] = 1.0 / sp[k]
                err[i] = esp[k] / sp[k] ** 2
    else:
        raise ValueError(distance)
    m = keep & np.isfinite(dist) & (dist > 0)
    g = Giants(a["apogee_id"], a["ra"], a["dec"], a["vhelio_avg"], a["verr"], a["gaiaedr3_pmra"],
               a["gaiaedr3_pmra_error"], a["gaiaedr3_pmdec"], a["gaiaedr3_pmdec_error"],
               a["gaiaedr3_parallax"], a["gaiaedr3_parallax_error"], a["logg"], a["alpha_m"], a["m_h"],
               dist, err, distance)
    return g.subset(m)
