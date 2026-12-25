"""Distant tracers: globular clusters and satellite galaxies.

* Globular clusters: Baumgardt's catalogue pages (orbits_table.txt): the
  mean proper motions of Vasiliev & Baumgardt (2021, Gaia EDR3), distances
  of Baumgardt & Vasiliev (2021) and line-of-sight velocities of Baumgardt
  et al. (2019). Vasiliev & Baumgardt give 0.025 mas/yr as the lower limit
  on a cluster's proper-motion error (spatially correlated systematics in
  Gaia EDR3); the table lists statistical errors only, so 0.025 mas/yr is
  added in quadrature.
* Satellites: the Local Volume Database (Pace 2024; release v1.1.3),
  Milky Way dwarf galaxies with a distance, a systemic velocity and a proper
  motion. The same 0.025 mas/yr floor is added.

Every tracer's Galactocentric velocity is computed with Monte Carlo draws of
its distance, proper motions and radial velocity; the spread of the draws
gives the measurement covariance of its (v_r, v_theta, v_phi).
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field

import numpy as np

import coords as C
from config import R0_KPC, RAW_DIR, V_SUN_KMS, Z_SUN_KPC
from jeans_sph import spherical_components

PM_FLOOR = 0.025  # mas/yr (Vasiliev & Baumgardt 2021)
GC_PATH = RAW_DIR / "baumgardt" / "orbits_table.txt"
LVDB_PATH = RAW_DIR / "lvdb" / "comb_all.csv"

#: The LMC and SMC, and dwarfs that probably arrived with the LMC (Correa
#: Magnus & Vasiliev 2022, Sect. 4.1; Erkal & Belokurov 2020): removed.
LMC_GROUP = ("lmc", "smc", "carina_2", "carina_3", "horologium_1", "horologium_2", "hydrus_1",
             "phoenix_2", "reticulum_2")
#: Unreliable or possibly unbound (Correa Magnus & Vasiliev 2022): removed.
DOUBTFUL = ("columba_1", "pegasus_3", "pisces_2", "reticulum_3")
#: Sagittarius' own clusters (Bellazzini et al. 2020; Correa Magnus & Vasiliev 2022).
SGR_GCS = ("NGC_6715", "Arp_2", "Ter_7", "Ter_8", "Pal_12", "Whiting_1", "NGC_2419")


@dataclass
class Tracers:
    name: np.ndarray
    kind: np.ndarray  # 'gc' or 'sat'
    r: np.ndarray  # Galactocentric radius (kpc), central value
    v: np.ndarray  # (N, 3): v_r, v_theta, v_phi (km/s), central values
    cov: np.ndarray  # (N, 3, 3) measurement covariance
    basis: np.ndarray  # (N, 3, 3): rows e_r, e_theta, e_phi in Galactocentric x, y, z
    gc: dict = field(default_factory=dict)

    def subset(self, m):
        m = np.asarray(m)
        return Tracers(self.name[m], self.kind[m], self.r[m], self.v[m], self.cov[m], self.basis[m],
                       {k: v[m] for k, v in self.gc.items()})

    @staticmethod
    def concat(a: "Tracers", b: "Tracers") -> "Tracers":
        return Tracers(np.concatenate([a.name, b.name]), np.concatenate([a.kind, b.kind]),
                       np.concatenate([a.r, b.r]), np.concatenate([a.v, b.v]),
                       np.concatenate([a.cov, b.cov]), np.concatenate([a.basis, b.basis]),
                       {k: np.concatenate([a.gc[k], b.gc[k]]) for k in a.gc})


def _basis(x, y, z):
    R = np.hypot(x, y)
    r = np.sqrt(R * R + z * z)
    e_r = np.stack([x / r, y / r, z / r], -1)
    e_th = np.stack([z * x / (r * R), z * y / (r * R), -R / r], -1)
    e_ph = np.stack([-y / R, x / R, np.zeros_like(x)], -1)
    return np.stack([e_r, e_th, e_ph], -2)


def _build(name, kind, ra, dec, dist, e_dist, pmra, e_pmra, pmdec, e_pmdec, corr, rv, e_rv, *,
           n_mc=4000, seed=21, r0=R0_KPC, z_sun=Z_SUN_KPC, v_sun=V_SUN_KMS) -> Tracers:
    rng = np.random.default_rng(seed)
    e_pmra = np.hypot(e_pmra, PM_FLOOR)
    e_pmdec = np.hypot(e_pmdec, PM_FLOOR)
    g0 = C.to_galactocentric(ra, dec, dist, pmra, pmdec, rv, r0=r0, z_sun=z_sun, v_sun=v_sun)
    vr0, vth0, vph0 = spherical_components(g0)
    n = len(ra)
    # correlated proper-motion draws
    z1, z2 = rng.standard_normal((2, n_mc, n))
    pa = pmra + e_pmra * z1
    pd = pmdec + e_pmdec * (corr * z1 + np.sqrt(1 - corr**2) * z2)
    dd = np.clip(dist + e_dist * rng.standard_normal((n_mc, n)), 0.05 * dist, None)
    rr = rv + e_rv * rng.standard_normal((n_mc, n))
    g = C.to_galactocentric(ra[None], dec[None], dd, pa, pd, rr, r0=r0, z_sun=z_sun, v_sun=v_sun)
    vr, vth, vph = spherical_components(g)
    V = np.stack([vr, vth, vph], -1)  # (n_mc, n, 3)
    dV = V - V.mean(0)
    cov = np.einsum("kni,knj->nij", dV, dV) / (n_mc - 1)
    v = np.stack([vr0, vth0, vph0], -1)
    return Tracers(np.asarray(name), np.asarray(kind), g0["r"], v, cov, _basis(g0["x"], g0["y"], g0["z"]),
                   {k: g0[k] for k in ("x", "y", "z", "vx", "vy", "vz", "r")})


def load_gcs(path=GC_PATH, **kw) -> Tracers:
    rows = [ln.split() for ln in path.read_text().splitlines() if ln.strip() and not ln.startswith("#")]
    a = np.array([r[1:] for r in rows], float)
    name = np.array([r[0] for r in rows])
    ra, dec, d, ed, rv, erv = a[:, 0], a[:, 1], a[:, 4], a[:, 5], a[:, 7], a[:, 8]
    pmra, epmra, pmdec, epmdec, corr = a[:, 9], a[:, 10], a[:, 11], a[:, 12], a[:, 13]
    ok = np.isfinite(rv) & (erv > 0) & np.isfinite(pmra)
    t = _build(name[ok], np.full(ok.sum(), "gc"), ra[ok], dec[ok], d[ok], ed[ok], pmra[ok], epmra[ok],
               pmdec[ok], epmdec[ok], np.clip(corr[ok], -0.99, 0.99), rv[ok], np.maximum(erv[ok], 0.5), **kw)
    return t


def _f(x, default=np.nan):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def load_satellites(path=LVDB_PATH, **kw) -> Tracers:
    """Confirmed Milky Way dwarf galaxies with full 6D data."""
    rows = [r for r in csv.DictReader(open(path, newline=""))
            if r["host"] == "mw" and r["table"] == "dwarf_mw" and r["confirmed_galaxy"] in ("1", "1.0", "True")]
    keep = []
    for r in rows:
        vals = [_f(r[k]) for k in ("distance_modulus", "vlos_systemic", "pmra", "pmdec")]
        if all(np.isfinite(vals)):
            keep.append(r)

    def err(r, k):
        lo, hi = _f(r[k + "_em"]), _f(r[k + "_ep"])
        e = np.nanmean([lo, hi])
        return e if np.isfinite(e) else np.nan

    name = np.array([r["key"] for r in keep])
    ra = np.array([_f(r["ra"]) for r in keep])
    dec = np.array([_f(r["dec"]) for r in keep])
    dm = np.array([_f(r["distance_modulus"]) for r in keep])
    edm = np.array([err(r, "distance_modulus") for r in keep])
    edm = np.where(np.isfinite(edm), edm, 0.1)
    d = 10 ** (dm / 5 + 1) / 1e3
    ed = d * np.log(10) / 5 * edm
    rv = np.array([_f(r["vlos_systemic"]) for r in keep])
    erv = np.array([err(r, "vlos_systemic") for r in keep])
    erv = np.where(np.isfinite(erv), erv, 2.0)
    pmra = np.array([_f(r["pmra"]) for r in keep])
    pmdec = np.array([_f(r["pmdec"]) for r in keep])
    epmra = np.array([err(r, "pmra") for r in keep])
    epmdec = np.array([err(r, "pmdec") for r in keep])
    epmra = np.where(np.isfinite(epmra), epmra, 0.1)
    epmdec = np.where(np.isfinite(epmdec), epmdec, 0.1)
    return _build(name, np.full(len(name), "sat"), ra, dec, d, ed, pmra, epmra, pmdec, epmdec,
                  np.zeros(len(name)), rv, erv, **kw)


def default_sample(*, r_min_gc: float = 15.0, r_min_sat: float = 30.0, r_max: float = 300.0,
                   drop_lmc_group: bool = True, drop_sgr: bool = True, drop_leo1: bool = False,
                   **kw) -> Tracers:
    """The tracer sample used for the halo fits: clusters beyond r_min_gc
    (outside the disc and bulge; Eadie & Juric 2019 used 15 kpc) and
    satellites between r_min_sat and r_max."""
    g = load_gcs(**kw)
    s = load_satellites(**kw)
    mg = (g.r > r_min_gc) & (g.r < r_max)
    if drop_sgr:
        mg &= ~np.isin(g.name, SGR_GCS)
    ms = (s.r > r_min_sat) & (s.r < r_max) & ~np.isin(s.name, DOUBTFUL)
    if drop_lmc_group:
        ms &= ~np.isin(s.name, LMC_GROUP)
    if drop_sgr:
        ms &= ~np.isin(s.name, ("sagittarius_1",))
    if drop_leo1:
        ms &= s.name != "leo_1"
    return Tracers.concat(g.subset(mg), s.subset(ms))
