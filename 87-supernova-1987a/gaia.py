"""Gaia stars, wound back (or forward) along their proper motions to the date of an exposure.

Everything here belongs to the Large Magellanic Cloud, which itself drifts across the sky by 1.8 mas a year. We want
images in which the Cloud stands still, so positions are given relative to it: a star that moves exactly with the Cloud
keeps its place. Faint stars have poorly measured motions of their own; for them the Cloud's motion, with the spread of
its stars, is the better guess, and the two are averaged with their errors as weights.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass

import numpy as np

import config as C
import grid

PM_SPREAD = 0.12                  # mas/yr: motions of stars within the Cloud (28 km/s)


@dataclass
class GaiaStars:
    id: np.ndarray
    ra: np.ndarray            # deg, at `epoch`
    dec: np.ndarray
    epoch: float
    pmra: np.ndarray          # mas/yr, including cos(dec)
    pmdec: np.ndarray
    e_ra: np.ndarray          # mas
    e_dec: np.ndarray
    e_pmra: np.ndarray        # mas/yr
    e_pmdec: np.ndarray
    parallax: np.ndarray
    e_parallax: np.ndarray
    ruwe: np.ndarray
    g: np.ndarray
    bp: np.ndarray
    rp: np.ndarray
    ra_pm_corr: np.ndarray
    dec_pm_corr: np.ndarray

    def __len__(self) -> int:
        return len(self.id)

    def __getitem__(self, m) -> "GaiaStars":
        return GaiaStars(*[v if k == "epoch" else v[m] for k, v in self.__dict__.items()])

    def at(self, year: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """ra, dec (deg) and their 1-sigma errors (mas) at a given decimal year."""
        dt = year - self.epoch
        dec = self.dec + self.pmdec * dt / 3.6e6
        ra = self.ra + self.pmra * dt / 3.6e6 / np.cos(np.radians(self.dec))
        e_ra = np.sqrt(self.e_ra**2 + (dt * self.e_pmra) ** 2 + 2 * dt * self.ra_pm_corr * self.e_ra * self.e_pmra)
        e_dec = np.sqrt(self.e_dec**2 + (dt * self.e_pmdec) ** 2 + 2 * dt * self.dec_pm_corr * self.e_dec * self.e_pmdec)
        return ra, dec, e_ra, e_dec


def load(release: str = "dr4", full_only: bool = True) -> GaiaStars:
    """Gaia DR4 (reference epoch 2017.5) or DR3 (2016.0). `full_only`: stars with a proper motion."""
    f = lambda v: float(v) if v not in ("", "null") else np.nan  # noqa: E731
    with open(C.GAIA / f"{release}.csv", newline="") as fh:
        rows = list(csv.DictReader(fh))
    if full_only:
        rows = [r for r in rows if r["pmra"] not in ("", "null")]
    g = lambda k: np.array([f(r[k]) for r in rows])  # noqa: E731
    epoch = float(rows[0]["ref_epoch"])
    return GaiaStars(np.array([int(r["source_id"]) for r in rows]), g("ra"), g("dec"), epoch, g("pmra"), g("pmdec"),
                     g("ra_error"), g("dec_error"), g("pmra_error"), g("pmdec_error"), g("parallax"), g("parallax_error"),
                     g("ruwe"), g("phot_g_mean_mag"), g("phot_bp_mean_mag"), g("phot_rp_mean_mag"),
                     np.nan_to_num(g("ra_pmra_corr")), np.nan_to_num(g("dec_pmdec_corr")))


def cloud_motion(g: GaiaStars, radius: float = 60.0) -> tuple[float, float, float, int]:
    """Mean proper motion (east, north, error; mas/yr) of the Cloud's stars within `radius` arcsec."""
    e, n = grid.tangent(g.ra, g.dec)
    m = (np.hypot(e, n) < radius) & (g.e_pmra < 0.15) & (g.ruwe < 1.4) & (np.abs(g.parallax) < 4 * g.e_parallax)
    m &= np.hypot(g.pmra - 1.7, g.pmdec - 0.5) < 0.6
    w, v = 1 / (g.e_pmra[m] ** 2 + PM_SPREAD**2), 1 / (g.e_pmdec[m] ** 2 + PM_SPREAD**2)
    return float((w * g.pmra[m]).sum() / w.sum()), float((v * g.pmdec[m]).sum() / v.sum()), float(w.sum() ** -0.5), int(m.sum())


def comoving(g: GaiaStars, year: float, motion: tuple[float, float]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """East and north offsets (arcsec) from the grid's centre at a date, in the frame that travels with the Cloud,
    and the 1-sigma error per axis (mas)."""
    out, var = [], []
    for pm, e_pm, e_pos, mean in ((g.pmra, g.e_pmra, g.e_ra, motion[0]), (g.pmdec, g.e_pmdec, g.e_dec, motion[1])):
        s = np.where(np.isfinite(e_pm), e_pm * np.maximum(np.nan_to_num(g.ruwe, nan=1.4), 1.0), 9.0)
        d = np.nan_to_num(pm - mean)
        w = PM_SPREAD**2 / (PM_SPREAD**2 + s**2)
        far = np.abs(d) > 4 * np.hypot(s, PM_SPREAD)              # a star of our own Galaxy: believe its own motion
        w = np.where(far, 1.0, w)
        out.append(w * d * (year - g.epoch))
        var.append((np.sqrt(np.where(far, s**2, w * s**2)) * (year - g.epoch)) ** 2 + e_pos**2)
    e, n = grid.tangent(g.ra, g.dec)
    drift = g.epoch - C.EPOCH0                                    # catalogue positions are for 2017.5, the grid for 2016.0
    return (e + (out[0] - motion[0] * drift) / 1e3, n + (out[1] - motion[1] * drift) / 1e3, np.sqrt(0.5 * (var[0] + var[1])))
