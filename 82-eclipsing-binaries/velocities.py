"""Radial velocities of both stars of AI Phe and CM Dra, from five published sources.
(``spectra.py`` measures AI Phe's velocities again, from the HARPS spectra themselves.)

AI Phe   HARPS     33 epochs 2011-2017, Gallenne et al. (2019), table in their LaTeX source.
                   The printed velocities are already corrected for the pull of a third body
                   (the same correction for both stars, so V1 - V2 does not depend on it).
         AAT/UCLES  8 epochs 2008-2009, Helminiak et al. (2009), uncorrected.
         CHIRON    27 epochs Aug-Dec 2015, Sybilski et al. (2018), uncorrected.
         Gaia DR4  47 epochs 2014-2020, uncorrected.
CM Dra   CfA      233 epochs 1982-1987 (Morales et al. 2009; spectra of Metcalfe et al. 1996).
         Gaia DR4  24 epochs.

Times are returned as BJD_TDB. HARPS and UCLES print heliocentric or barycentric dates in
UTC-like scales; the few seconds (up to ~70 s) between those scales and TDB move AI Phe's
velocities by at most 0.01 km/s, and we apply the UTC -> TDB step. HJED is already in TT.
"""

from __future__ import annotations

import csv
import re
import sys
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as cfg  # before numpy: it sets one BLAS thread per process
import numpy as np



@dataclass
class RV:
    name: str
    source: str
    t: np.ndarray        # BJD_TDB
    v1: np.ndarray       # star 1 (hidden at primary eclipse), km/s
    s1: np.ndarray
    v2: np.ndarray
    s2: np.ndarray
    rho: np.ndarray      # correlation of the two errors

    @property
    def n(self) -> int:
        return self.t.size

    def select(self, m) -> "RV":
        return RV(self.name, self.source, self.t[m], self.v1[m], self.s1[m], self.v2[m],
                  self.s2[m], self.rho[m])


def utc_to_tdb_days(jd: np.ndarray) -> np.ndarray:
    """TDB - UTC in days: 32.184 s plus the leap seconds (table valid 1980-2026)."""
    steps = [(2444239.5, 19), (2444786.5, 20), (2445151.5, 21), (2445516.5, 22), (2446247.5, 23),
             (2447161.5, 24), (2447892.5, 25), (2448257.5, 26), (2448804.5, 27), (2449169.5, 28),
             (2449534.5, 29), (2450083.5, 30), (2450630.5, 31), (2451179.5, 32), (2453736.5, 33),
             (2454832.5, 34), (2456109.5, 35), (2457204.5, 36), (2457754.5, 37)]
    jd = np.atleast_1d(np.asarray(jd, float))
    leap = np.full(jd.shape, 19.0)
    # before 1980: leap seconds of the 1970s
    for d0, n in [(2441317.5, 10), (2441499.5, 11), (2441683.5, 12), (2442048.5, 13),
                  (2442413.5, 14), (2442778.5, 15), (2443144.5, 16), (2443509.5, 17),
                  (2443874.5, 18)] + steps:
        leap = np.where(jd >= d0, n, leap)
    return (leap + 32.184) / 86400.0


def tcb_to_tdb(jd_tcb: np.ndarray) -> np.ndarray:
    """IAU 2006 Resolution B3 (Gaia gives barycentric times in TCB)."""
    LB, T0, TDB0 = 1.550519768e-8, 2443144.5003725, -6.55e-5
    return jd_tcb - LB * (jd_tcb - T0) + TDB0 / 86400.0


def _tsv(path: Path) -> list[dict]:
    lines = [ln for ln in path.read_text().splitlines() if ln and not ln.startswith("#")]
    head = lines[0].split("\t")
    return [dict(zip(head, (c.strip() for c in ln.split("\t")))) for ln in lines[3:]]


def gallenne_aiphe() -> RV:
    tex = (cfg.EXTRACT_DIR / "arxiv" / "1910.03393v1" / "2019-Eclipsing-v2r2.tex").read_text()
    end = tex.index(r"\label{table_rv_aiphe}")
    body = tex[tex.rindex(r"\hline", 0, tex.rindex(r"\hline", 0, end)):end]
    num = re.compile(r"-?\d+\.\d+")
    rows = []
    for line in body.split(r"\\"):
        v = [float(x) for x in num.findall(line)]
        for k in range(0, len(v) - 4, 5):
            if 5.0e4 < v[k] < 6.0e4:
                rows.append(v[k:k + 5])
    a = np.array(sorted(rows))
    t = a[:, 0] + 2400000.5
    return RV("AI Phe", "HARPS (Gallenne+ 2019)", t + utc_to_tdb_days(t), a[:, 1], a[:, 2], a[:, 3],
              a[:, 4], np.zeros(len(a)))


def helminiak_aiphe() -> RV:
    rows = [r for r in _tsv(cfg.RAW_DIR / "vizier" / "helminiak2009_tablea1.tsv")
            if r["ASAS"] == "010934-4615.9"]
    g = lambda c: np.array([float(r[c]) for r in rows])
    t = g("BJD") + 2450000.0
    return RV("AI Phe", "UCLES (Helminiak+ 2009)", t + utc_to_tdb_days(t), g("V1"), g("e_V1"),
              g("V2"), g("e_V2"), np.zeros(len(rows)))


def sybilski_aiphe() -> RV:
    """Sybilski et al. (2018), table A7. Their "primary" is the F star, our star 1."""
    tex = (cfg.EXTRACT_DIR / "arxiv" / "1805.00520v1" / "trms_v9.02_arxiv.tex").read_text(
        errors="replace")
    body = tex[tex.index(r"\label{appendix1-AIPhe}"):]
    body = body[:body.index(r"\end{table")]
    rows = [[float(x) for x in re.findall(r"-?\d+\.?\d*", ln)] for ln in body.splitlines()
            if re.match(r"\s*\d{4}\.\d+", ln)]
    a = np.array(sorted(rows))
    t = a[:, 0] + 2450000.0
    return RV("AI Phe", "CHIRON (Sybilski+ 2018)", t + utc_to_tdb_days(t), a[:, 1], a[:, 2], a[:, 3],
              a[:, 4], np.zeros(len(a)))


def morales_cmdra() -> RV:
    rows = _tsv(cfg.RAW_DIR / "vizier" / "morales2009_table4_rv.tsv")
    g = lambda c: np.array([float(r[c]) for r in rows])
    # HJED: heliocentric, TT. The heliocentre-barycentre difference (< 4.5 s) is ignored:
    # it is worth < 0.02 km/s here.
    return RV("CM Dra", "CfA (Morales+ 2009)", g("HJED"), g("HRV1"), g("e_HRV1"), g("HRV2"),
              g("e_HRV2"), np.zeros(len(rows)))


def gaia_dr4(name: str) -> RV:
    """Gaia DR4 epochs at which both stars' lines were measured.

    Gaia calls the brighter star "primary". For AI Phe that is the K0 subgiant, our star 2.
    For CM Dra the two stars are nearly equal and Gaia's labels swap from epoch to epoch;
    ``fit_cmdra.py`` re-assigns them with the eclipse ephemeris."""
    sid = str(cfg.SYSTEMS[name]["gaia"])
    with open(cfg.RAW_DIR / "gaia" / "epoch_parameters_rvs_double.csv") as f:
        rows = [r for r in csv.DictReader(f) if r["source_id"] == sid
                and r["rv_validity_flag_primary"].lower() == "true"
                and r["rv_validity_flag_secondary"].lower() == "true"]
    g = lambda c: np.array([float(r[c]) for r in rows])
    t = tcb_to_tdb(g("obs_time_rv") + 2455197.5)
    va, sa, vb, sb = (g("radial_velocity_primary"), g("radial_velocity_primary_error"),
                      g("radial_velocity_secondary"), g("radial_velocity_secondary_error"))
    rho = g("covariance_v1_v2") / (sa * sb)
    if name == "AI Phe":
        return RV(name, "Gaia DR4", t, vb, sb, va, sa, rho)
    return RV(name, "Gaia DR4", t, va, sa, vb, sb, rho)


if __name__ == "__main__":
    for r in (gallenne_aiphe(), helminiak_aiphe(), sybilski_aiphe(), morales_cmdra(), gaia_dr4("AI Phe"),
              gaia_dr4("CM Dra")):
        print(f"{r.name:7s} {r.source:26s} n={r.n:3d}  BJD {r.t.min():.2f}-{r.t.max():.2f}  "
              f"median errors {np.median(r.s1):.3f} {np.median(r.s2):.3f} km/s, "
              f"max |rho| {np.abs(r.rho).max():.2f}")
