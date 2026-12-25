"""Which distant galaxies could become a galaxy like ours?

The Milky Way has about 5 x 10^10 solar masses of stars today. Its ancestors had fewer, and
nobody can follow one galaxy through time. The standard trick is *abundance matching*: rank
all galaxies in a volume by mass. If the ranking hardly changes, a galaxy that is the N-th
most massive per million cubic megaparsecs today was about the N-th most massive then.
Mergers change the ranking slowly; simulations say the progenitors of a typical galaxy sit
at a number density that grows by 0.16 dex per unit redshift (Behroozi et al. 2013).
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: F401,E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import sizemass as Z  # noqa: E402

LOGM_TODAY = 10.7               # 5 x 10^10 Msun (Bland-Hawthorn & Gerhard 2016: 5 +- 1)
DRIFT = 0.16                    # dex per unit z (Behroozi, Marchesini et al. 2013)


def van_dokkum(z):
    """Milky-Way progenitors of van Dokkum et al. (2013), derived for z < 2.5."""
    z = np.asarray(z, float)
    return LOGM_TODAY - 0.045 * z - 0.13 * z ** 2


def cumulative(z_mid: float, source: str = "Weaver23"):
    """log10 N(> M) (Mpc^-3) on a mass grid, for the published bin containing z_mid."""
    m = np.arange(7.0, 12.5, 0.01)
    phi = Z.smf(m, z_mid, "all", source)
    n = np.cumsum(phi[::-1])[::-1] * 0.01
    with np.errstate(divide="ignore"):
        return m, np.log10(n)


def bins(source: str = "Weaver23") -> np.ndarray:
    t = pd.read_csv(C.LIT_DIR / "mass_functions.csv", comment="#")
    t = t[(t.source == source) & (t["sample"] == "all")]
    return ((t.z_lo + t.z_hi) / 2).to_numpy()


def track(source: str = "Weaver23", drift: float = DRIFT, logm_today: float = LOGM_TODAY) -> pd.DataFrame:
    """Mass of the progenitors at the centre of each published redshift bin."""
    zz = bins(source)
    m, n = cumulative(zz[0], source)
    # number density of Milky-Way-mass galaxies; masses grew by only ~0.02 dex since z = 0.35
    n0 = float(np.interp(van_dokkum(zz[0]) - LOGM_TODAY + logm_today, m, n))
    rows = []
    for z in zz:
        m, n = cumulative(z, source)
        target = n0 + drift * (z - zz[0])
        rows.append({"z": z, "logn": target, "logm": float(np.interp(-target, -n, m))})
    return pd.DataFrame(rows)


def mass_at(z, drift: float = 0.0, sources=("Weaver23", "Shuntov25")):
    """Progenitor mass at any z: one smooth curve (cubic) through the matched bins of both
    mass functions, tied to today's mass. ``drift`` = 0 is constant number density, the
    choice of van Dokkum et al. (2013)."""
    t = pd.concat([track(s, drift) for s in sources])
    t = t[(t.logm > 7.5) & (t.z < 7)]
    zz = np.concatenate([[0.0], t.z])
    mm = np.concatenate([[LOGM_TODAY], t.logm])
    p = np.polynomial.Polynomial.fit(zz, mm, 3, w=np.concatenate([[5.0], np.ones(len(t))]))
    return p(np.asarray(z, float))


if __name__ == "__main__":
    for src in ("Weaver23", "Shuntov25"):
        for d in (0.0, DRIFT):
            t = track(src, d)
            print(src, "drift", d, "log n0 = %.2f" % t.logn[0], dict(zip(t.z.round(2).tolist(), t.logm.round(2).tolist())))
    zz = np.array([0.5, 1, 1.5, 2, 2.5, 3, 4, 5])
    for name, v in (("van Dokkum+13", van_dokkum(zz)), ("constant density", mass_at(zz)),
                    ("with mergers", mass_at(zz, DRIFT))):
        print(f"{name:18s}", dict(zip(zz.tolist(), v.round(2).tolist())))
