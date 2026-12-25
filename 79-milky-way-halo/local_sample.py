"""The local Gaia sample: stars in a cylinder around the Sun's vertical axis.

Loads data/raw/gaia/local.fits (fetch_gaia.py), corrects parallaxes for
Gaia's zero point (Lindegren et al. 2021), dereddens the photometry with
the SFD dust map and a thin dust layer, and computes Galactocentric positions and velocities with Monte
Carlo errors. Also computes the *effective volume* of each height bin by
Monte Carlo over the cylinder, so that star counts become densities.

The density profile uses every star of a tracer population (Gaia's catalogue
is complete at these magnitudes); the velocities use the subsample with a
Gaia radial velocity -- chosen by brightness and colour, never by motion.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from astropy.table import Table

import coords as C
from config import DERIVED_DIR, GAIA_DIR, R0_KPC, Z_SUN_KPC


def zero_point(t: Table) -> np.ndarray:
    """Lindegren et al. (2021) parallax zero point (mas; negative), from the
    official `gaiadr3-zeropoint` code. Outside its validity range (it is
    calibrated for 6 < G < 21 and 1.1 < nu_eff < 1.9) it is evaluated at the
    nearest valid value, as Lindegren et al. recommend for a smooth fallback."""
    from zero_point import zpt

    zpt.load_tables()
    g = np.clip(np.asarray(t["phot_g_mean_mag"], float), 6.0, 20.99)
    nu = np.asarray(t["nu_eff_used_in_astrometry"], float)
    pc = np.asarray(t["pseudocolour"], float)
    sol = np.asarray(t["astrometric_params_solved"], int)
    nu = np.where(sol == 31, np.clip(np.nan_to_num(nu, nan=1.5), 1.1, 1.9), nu)
    pc = np.where(sol == 95, np.clip(np.nan_to_num(pc, nan=1.5), 1.24, 1.72), pc)
    return zpt.get_zpt(g, nu, pc, np.asarray(t["ecl_lat"], float), sol, _warnings=False)


#: Dust: SFD (1998) E(B-V) x 0.86 (Schlafly & Finkbeiner 2011), times the
#: fraction of an exponential dust layer of scale height H_DUST that lies
#: between the Sun and the star; Gaia-band coefficients of Casagrande &
#: VandenBerg (2018): A_G = 2.740 E(B-V), E(BP-RP) = (3.374 - 2.035) E(B-V).
H_DUST_KPC = 0.125
SFD_SCALE = 0.86
R_G, R_BPRP = 2.740, 3.374 - 2.035


def sfd_ebv(l_deg, b_deg) -> np.ndarray:
    """SFD E(B-V) at Galactic (l, b) from the LAMBDA HEALPix map (Nside
    512, nested, Galactic)."""
    import healpy as hp
    from astropy.io import fits

    from config import RAW_DIR

    with fits.open(RAW_DIR / "dust" / "lambda_sfd_ebv.fits") as h:
        m = np.asarray(h[1].data["TEMPERATURE"], float)
    pix = hp.ang2pix(512, np.radians(90.0 - np.asarray(b_deg, float)), np.radians(np.asarray(l_deg, float)),
                     nest=True)
    return m[pix]


def dust_fraction(z_kpc, z_sun: float = Z_SUN_KPC, h: float = H_DUST_KPC) -> np.ndarray:
    """Fraction of the dust column (Sun -> infinity along the line of sight)
    in front of a star at Galactocentric height z, for a layer ~ exp(-|z|/h)
    (the ratio of column integrals is the same along any slanted path)."""
    z = np.asarray(z_kpc, float)
    a = 1.0 - math.exp(-z_sun / h)  # the Sun's own height above the midplane
    north = 1.0 - np.exp(-np.clip(z - z_sun, 0, None) / h)
    south = (a + (1.0 - np.exp(-np.abs(np.minimum(z, 0.0)) / h)) - np.where(z > 0, 1.0 - np.exp(-np.clip(z, 0, None) / h), 0.0)) / (a + 1.0)
    return np.where(z >= z_sun, north, np.clip(south, 0.0, 1.0))


def deredden(t: Table, plx, z, method: str = "sfd_layer"):
    """Absolute magnitude M_G0 and colour (BP-RP)0. 'sfd_layer' (main) or
    'gspphot' (Gaia's own per-star extinctions, which smear the red clump
    along the reddening vector: the Teff-extinction degeneracy)."""
    g = np.asarray(t["phot_g_mean_mag"], float)
    c = np.asarray(t["bp_rp"], float)
    mg_obs = g + 5 * np.log10(plx) - 10.0
    if method == "gspphot":
        ag = np.nan_to_num(np.asarray(t["ag_gspphot"], float), nan=0.0)
        ebr = np.nan_to_num(np.asarray(t["ebpminrp_gspphot"], float), nan=0.0)
    elif method == "sfd_layer":
        ebv = SFD_SCALE * sfd_ebv(t["l"], t["b"]) * dust_fraction(z)
        ag, ebr = R_G * ebv, R_BPRP * ebv
    elif method == "none":
        ag = ebr = 0.0
    else:
        raise ValueError(method)
    return mg_obs - ag, c - ebr


@dataclass
class LocalSample:
    t: Table
    gc: dict  # Galactocentric coordinates (central values)
    err: dict  # per-star Monte Carlo errors of vR, vphi, vz
    has_rv: np.ndarray
    mg0: np.ndarray  # dereddened absolute G
    bprp0: np.ndarray  # dereddened colour


def load(path=None, *, n_mc: int = 32, seed: int = 7, cache: bool = True,
         dust: str = "sfd_layer") -> LocalSample:
    path = path or GAIA_DIR / "local.fits"
    cache_path = DERIVED_DIR / "local_sample.npz"
    t = Table.read(path)
    if cache and cache_path.exists():
        d = np.load(cache_path)
        if d["n"] == len(t) and "plx" in d.files:
            gc = {k[3:]: d[k] for k in d.files if k.startswith("gc_")}
            err = {k[4:]: d[k] for k in d.files if k.startswith("err_")}
            mg0, bprp0 = deredden(t, d["plx"], gc["z"], dust)
            return LocalSample(t, gc, err, d["has_rv"], mg0, bprp0)

    zp = zero_point(t)
    plx = np.asarray(t["parallax"], float) - zp
    dist = 1.0 / plx
    rv = np.asarray(t["radial_velocity"], float)
    has_rv = np.isfinite(rv)
    rv0 = np.where(has_rv, rv, 0.0)
    gc = C.to_galactocentric(np.asarray(t["ra"], float), np.asarray(t["dec"], float), dist,
                             np.asarray(t["pmra"], float), np.asarray(t["pmdec"], float), rv0)
    # Monte Carlo velocity errors for the stars with radial velocities
    rng = np.random.default_rng(seed)
    err = {k: np.full(len(t), np.nan) for k in ("vR", "vphi", "vz")}
    idx = np.flatnonzero(has_rv)
    tt = t[idx]
    tt["parallax"] = plx[idx]
    tt["radial_velocity"] = rv[idx]
    for lo in range(0, idx.size, 200_000):
        sub = tt[lo:lo + 200_000]
        p, pa, pd, r = C.sample_astrometry(sub, n_mc, rng)
        p = np.clip(p, 1e-3, None)
        g = C.to_galactocentric(np.asarray(sub["ra"], float)[None], np.asarray(sub["dec"], float)[None],
                                1.0 / p, pa, pd, r)
        for k in err:
            err[k][idx[lo:lo + 200_000]] = np.std(g[k], axis=0)
    mg0, bprp0 = deredden(t, plx, gc["z"], dust)
    if cache:
        np.savez(cache_path, n=len(t), has_rv=has_rv, plx=plx, zp=zp,
                 **{f"gc_{k}": v for k, v in gc.items()}, **{f"err_{k}": v for k, v in err.items()})
    return LocalSample(t, gc, err, has_rv, mg0, bprp0)


def effective_volume(z_edges, *, r_cyl: float, b_min_deg: float = 0.0, d_max: float = 1 / 0.35,
                     n: int = 4_000_000, seed: int = 11) -> np.ndarray:
    """Volume (kpc^3) of each height bin inside the cylinder of radius r_cyl
    around the Sun's vertical axis, keeping only points with |b| > b_min and
    distance < d_max (the parallax cut). Heights are Galactocentric z (the
    Sun at z_sun). Monte Carlo with n points per unit... exact for b_min = 0."""
    rng = np.random.default_rng(seed)
    z_edges = np.asarray(z_edges, float)
    zlo, zhi = z_edges[0], z_edges[-1]
    # uniform points in the cylinder (heliocentric horizontal disc x Galactocentric z)
    rr = r_cyl * np.sqrt(rng.uniform(size=n))
    zz = rng.uniform(zlo, zhi, size=n)
    dz_sun = zz - Z_SUN_KPC
    dist = np.hypot(rr, dz_sun)
    b = np.degrees(np.arctan2(np.abs(dz_sun), rr))
    keep = (b > b_min_deg) & (dist < d_max)
    total = math.pi * r_cyl**2 * (zhi - zlo)
    counts_all, _ = np.histogram(zz, z_edges)
    counts_keep, _ = np.histogram(zz[keep], z_edges)
    geom = math.pi * r_cyl**2 * np.diff(z_edges)
    return geom * counts_keep / np.maximum(counts_all, 1)
