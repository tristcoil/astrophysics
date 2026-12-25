"""Gaia stars, wound back (or forward) along their proper motions to the date of an exposure."""

from __future__ import annotations

import csv
from dataclasses import dataclass

import numpy as np

import config as C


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
