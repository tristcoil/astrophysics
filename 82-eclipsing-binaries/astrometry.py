"""Where AI Phe is on the sky: Gaia's single measurements, Hipparcos, and the VLTI.

* Gaia DR4 (December 2026) publishes every individual position measurement. Each pass over a
  star gives one precise number: its position *along the scan direction* psi,

      w(t) = E(t) sin psi + N(t) cos psi + parallax x f(t),

  E and N being the offsets toward east and north from a fixed point, f the known parallax factor.
* The Hipparcos-Gaia Catalog of Accelerations (Brandt 2021) ties the Hipparcos position of 1991
  to Gaia's: the mean motion over 25 years.
* The VLTI resolved the eclipsing pair itself 12 times in 2016-2017 (Gallenne et al. 2019):
  the position of star 1 relative to star 2. That fixes how the orbit lies on the sky.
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

from velocities import _tsv, tcb_to_tdb

T_ASTRO = 2017.5                    # reference epoch of Gaia DR4, Julian years


def year(jd):
    return 2000.0 + (np.asarray(jd, float) - 2451545.0) / 365.25


def jd_of(yr):
    return 2451545.0 + (np.asarray(yr, float) - 2000.0) * 365.25


@dataclass
class GaiaEpochs:
    t: np.ndarray            # BJD_TDB
    sin: np.ndarray          # of the scan's position angle
    cos: np.ndarray
    plx: np.ndarray          # parallax factor along the scan
    w: np.ndarray            # mas, along the scan
    err: np.ndarray          # mas, from the errors of the single CCDs
    n_ccd: np.ndarray
    n_all: int = 0           # transits in the file


def _numbers(s: str, typ=float) -> np.ndarray:
    s = s.strip().strip("()")
    if not s:
        return np.zeros(0)
    return np.array([typ(x) if x.strip() not in ("", "NaN", "null") else np.nan for x in s.split(",")])


def gaia_epochs(name: str = "AI Phe") -> GaiaEpochs:
    """One mean position per transit (up to nine CCDs, those Gaia's own solution used)."""
    csv.field_size_limit(10 ** 8)
    sid = str(cfg.SYSTEMS[name]["gaia"])
    rows, n_all = [], 0
    with open(cfg.RAW_DIR / "gaia" / "epoch_astrometry.csv") as f:
        for r in csv.DictReader(f):
            if r["source_id"] != sid:
                continue
            n_all += 1
            t = _numbers(r["obs_time_tcb"], int) * 1e-9 / 86400.0        # ns -> days since J2010
            use = np.array([x.strip().lower() == "true"
                            for x in r["used_by_agis_al"].strip("()").split(",")])
            y, e, psi = (_numbers(r[c]) for c in ("centroid_pos_al", "centroid_pos_error_al",
                                                  "scan_pos_angle"))
            if not (y.size == e.size == use.size == t.size == psi.size):
                continue
            ok = use & np.isfinite(y) & np.isfinite(e)
            if ok.sum() < 3:
                continue
            q = 1 / e[ok] ** 2
            avg = lambda v: float(np.average(v[ok], weights=q))
            a = np.radians(avg(psi))
            tb = 2455197.5 + avg(t) + float(r["obs_time_bary_corr"]) * 1e-9 / 86400.0
            rows.append((tcb_to_tdb(tb), np.sin(a), np.cos(a), float(r["parallax_factor_al"]), avg(y),
                         q.sum() ** -0.5, ok.sum()))
    a = np.array(sorted(rows))
    return GaiaEpochs(*a.T, n_all=n_all)


def hgca() -> dict:
    """Proper motions (mas/yr; east, north) of 1991, of ~2016, and the mean between them."""
    r = _tsv(cfg.RAW_DIR / "vizier" / "hgca_aiphe.tsv")[0]
    g = lambda k: float(r[k])
    return dict(hg=(g("pmRAhg"), g("pmDEhg")), hg_err=(g("e_pmRAhg"), g("e_pmDEhg")),
                hip=(g("pmRAhip"), g("pmDEhip")), hip_err=(g("e_pmRAhip"), g("e_pmDEhip")),
                gaia=(g("pmRA"), g("pmDE")), gaia_err=(g("e_pmRA"), g("e_pmDE")),
                t_gaia=(g("EpochRAgaia"), g("EpochDEgaia")), t_hip=(g("EpochRAhip"), g("EpochDEhip")))


def vlti() -> np.ndarray:
    """Star 1 relative to star 2 (mas): t (BJD), east, north, PA of the error ellipse (deg), its
    axes. Their "secondary" is the star with 50% of the other's infrared light: the F star."""
    tex = (cfg.EXTRACT_DIR / "arxiv" / "1910.03393v1" / "2019-Eclipsing-v2r2.tex").read_text()
    i = tex.index(r"{AI~Phe} \\", tex.index("Relative astrometric position"))
    body = tex[i:tex.index(r"\hline", i)]
    rows = []
    for ln in body.split(r"\\"):
        v = [float(x) for x in re.findall(r"-?\d+\.\d+", ln.split("\\pm")[0])]
        if len(v) >= 6 and v[0] > 2.4e6:
            rows.append(v[:6])
    return np.array(rows)


def polynomial_path(g: GaiaEpochs, order: int, jitter: float = 0.03) -> dict:
    """Straight (order 1), bent (2) or changingly bent (3) path: a look at the data without any
    orbit. Coefficients are derivatives at 2017.5 in mas/yr^k."""
    from math import factorial

    t = year(g.t) - T_ASTRO
    cols = [g.plx] + [f * t ** k / factorial(k) for k in range(order + 1) for f in (g.sin, g.cos)]
    A, e = np.column_stack(cols), np.hypot(g.err, jitter)
    cov = np.linalg.inv((A / e[:, None]).T @ (A / e[:, None]))
    x = cov @ (A.T @ (g.w / e ** 2))
    r = g.w - A @ x
    chi2 = float(np.sum((r / e) ** 2))
    return dict(x=x, err=np.sqrt(np.diag(cov)), res=r, chi2=chi2, rms=float(r.std()), n=r.size)


if __name__ == "__main__":
    g = gaia_epochs()
    print(f"Gaia: {g.n_all} transits in the file, {g.t.size} used, {year(g.t[0]):.2f}-{year(g.t[-1]):.2f}, "
          f"median error {np.median(g.err):.3f} mas")
    for k in (1, 2, 3, 4):
        q = polynomial_path(g, k)
        print(f"  order {k}: rms {q['rms']:.4f} mas, chi2 {q['chi2']:.0f}; parallax {q['x'][0]:.3f}; " +
              ", ".join(f"d{i} ({q['x'][1 + 2 * i]:+.3f}, {q['x'][2 + 2 * i]:+.3f})" for i in range(1, k + 1)))
    print("HGCA:", hgca())
    print("VLTI:", vlti().shape)
