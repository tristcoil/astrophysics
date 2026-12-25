"""What would each thermometer read if the gas were not all at one temperature?

Two rival pictures of a nebula whose thermometers disagree:

* **fluctuations** (Peimbert 1967): gas of one composition whose temperature varies from place
  to place, described by a mean T0 and a relative mean square t2;
* **two gases** (Liu et al. 2000): ordinary hot gas, plus a little cold gas that is rich in
  heavy elements and hardly shines in the lines excited by collisions.

In both the light of all parts is added up line by line. Then the thermometers are read the way
an observer reads them, assuming a uniform nebula.
"""

from __future__ import annotations

import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import atoms as A  # noqa: E402
import config as C  # noqa: E402,F401
import numpy as np  # noqa: E402
from scipy.optimize import brentq, least_squares  # noqa: E402

T_GRID = np.logspace(np.log10(500.0), np.log10(26000.0), 160)

#: Continuum windows on both sides of the Paschen jump (Walsh et al. 2018).
JUMP_BLUE = ((8050.0, 8150.0),)
JUMP_RED = ((8550.0, 8562.0), (8604.0, 8640.0), (8670.0, 8695.0))


HELIUM = 0.10                          #: He+/H+ of ordinary gas


@lru_cache(maxsize=8)
def table(dens: float) -> dict:
    """log emissivity on ``T_GRID`` of everything the thermometers use, at one density. The step
    in the continuum has a hydrogen part and a helium part (per He+/H+; this one not as log)."""
    t = T_GRID
    v1 = sum(A.oxygen_ii(w, t, dens) for w in A.O_II_V1)
    p11 = A.hydrogen("P11", t, dens)
    jump = {he: np.exp(A.PaschenJump(JUMP_BLUE, JUMP_RED, "P11", dens, he)._spline(np.log(t)))
            * p11 for he in (0.0, HELIUM)}
    out = {"Hb": A.hydrogen("Hb", t, dens), "P11": p11, "O II V1": v1,
           "7281": A.helium("He I 7281", t, dens), "6678": A.helium("He I 6678", t, dens),
           "jump": jump[0.0], "jump all": jump[HELIUM]}
    for line in ("[O III] 4363", "[O III] 4959", "[O III] 5007", "[S III] 6312", "[S III] 9069",
                 "[N II] 5755", "[N II] 6548", "[N II] 6584"):
        out[line] = A.forbidden(line, t, dens)
    out = {k: np.log(v) for k, v in out.items()}
    out["jump helium"] = (jump[HELIUM] - jump[0.0]) / HELIUM
    return out


def light(line: str, t, dens: float) -> np.ndarray:
    """Emissivity interpolated from the table."""
    return np.exp(np.interp(np.log(t), np.log(T_GRID), table(dens)[line]))


@lru_cache(maxsize=8)
def _helium_scale(dens: float) -> tuple:
    q = table(dens)["7281"] - table(dens)["6678"]
    rising = np.concatenate([[True], np.diff(np.maximum.accumulate(q)) > 0])
    return q[rising], np.log(T_GRID[rising])


def read(t, weight, dens: float, metals=1.0, helium=1.0) -> dict:
    """The thermometers' readings for gas parts with temperatures ``t``.

    ``weight`` is how much hydrogen glows in each part (emission measure); ``metals`` and
    ``helium`` its content of those relative to ordinary gas.
    """
    t, w = np.atleast_1d(np.asarray(t, float)), np.atleast_1d(np.asarray(weight, float))
    m = np.broadcast_to(np.asarray(metals, float), t.shape)
    y = np.broadcast_to(np.asarray(helium, float), t.shape)
    s = lambda line, x=1.0: float(np.sum(w * x * light(line, t, dens)))      # noqa: E731
    tab = table(dens)
    step = s("jump") + HELIUM * float(np.sum(
        w * y * np.interp(np.log(t), np.log(T_GRID), tab["jump helium"])))
    o3 = s("[O III] 4363", m) / (s("[O III] 4959", m) + s("[O III] 5007", m))
    out = {"T[O III]": float(A.diagnostic("T[O III]").temperature(o3, dens)),
           "T[S III]": float(A.diagnostic("T[S III]").temperature(
               s("[S III] 6312", m) / s("[S III] 9069", m), dens)),
           "T[N II]": float(A.diagnostic("T[N II]").temperature(
               s("[N II] 5755", m) / (s("[N II] 6548", m) + s("[N II] 6584", m)), dens)),
           "T(He I)": float(np.exp(np.interp(np.log(s("7281", y) / s("6678", y)),
                                             *_helium_scale(dens)))),
           "T(Paschen jump)": float(np.exp(np.interp(
               -np.log(step / s("P11")), -(tab["jump all"] - tab["P11"]), np.log(T_GRID))))}
    te = out["T[O III]"]
    strong = s("[O III] 4959", m) / float(light("[O III] 4959", te, dens))
    faint = s("O II V1", m) / float(light("O II V1", te, dens))
    out["ADF"] = faint / strong
    return out


def fluctuating(t0: float, t2: float) -> tuple:
    """Temperatures and weights of a bell-shaped spread with mean t0 and relative variance t2."""
    x = np.linspace(-3.5, 3.5, 71)
    t = t0 * (1 + np.sqrt(max(t2, 0.0)) * x)
    w = np.exp(-0.5 * x ** 2) * (t > T_GRID[0])
    t = np.clip(t, T_GRID[0], T_GRID[-1])
    return t, w / w.sum()


def missed_oxygen(t_read: float, t2: float, dens: float) -> float:
    """How much oxygen there really is per oxygen counted, if the temperature is uneven by ``t2``
    and the [O III] thermometer reads ``t_read``. Hot spots dominate the faint 4363 A line, so the
    thermometer reads too high, each O++ seems to shine too brightly, and too few are counted."""
    gap = lambda t0: read(*fluctuating(t0, t2), dens)["T[O III]"] - t_read      # noqa: E731
    return read(*fluctuating(brentq(gap, 0.4 * t_read, 1.05 * t_read), t2), dens)["ADF"]


def two_gases(t_hot: float, t_cold: float, share: float, metals: float, helium: float,
              dens: float) -> dict:
    """Readings when ``share`` of the H beta light comes from cold gas with ``metals`` and
    ``helium`` times the content of the hot gas."""
    jh, jc = float(light("Hb", t_hot, dens)), float(light("Hb", t_cold, dens))
    return read(np.array([t_hot, t_cold]), np.array([(1 - share) / jh, share / jc]), dens,
                np.array([1.0, metals]), np.array([1.0, helium]))


#: How well each reading of NGC 7009 is known (share of its value). Noise plays no part: for sulphur
#: it is the choice of atomic data, for the others the calibration.
READING_ERROR = {"T[S III]": 0.05, "T(He I)": 0.08, "T(Paschen jump)": 0.06, "ADF": 0.12}


def _misfit(readings: dict, target: dict) -> np.ndarray:
    return np.array([np.log(readings[k] / target[k]) / READING_ERROR[k] for k in target])


def best_fluctuations(target: dict, dens: float) -> dict:
    """The bell-shaped spread (T0, t2) that comes closest to all readings at once."""
    fits = [least_squares(lambda p: _misfit(read(*fluctuating(p[0] * 1e4, p[1]), dens), target),
                          [0.8, t2], bounds=([0.2, 0.0], [2.0, 0.25])) for t2 in (0.03, 0.08, 0.15)]
    s = min(fits, key=lambda q: q.cost)
    return {"T0": s.x[0] * 1e4, "t2": s.x[1], "chi2": 2 * s.cost,
            **read(*fluctuating(s.x[0] * 1e4, s.x[1]), dens)}


def best_two_gases(target: dict, dens: float, t_cold: float, helium: float) -> dict:
    """For cold gas of a given temperature and helium content: the hot gas's temperature, the
    cold gas's share of H beta and its heavy elements that come closest to all readings."""

    def unpack(p):
        return p[0] * 1e4, t_cold, 1 / (1 + np.exp(-p[1])), np.exp(p[2]), helium

    fits = [least_squares(lambda p: _misfit(two_gases(*unpack(p), dens), target),
                          [0.95, np.log(share / (1 - share)), 4.0],
                          bounds=([0.4, -9.0, 0.0], [2.2, 3.0, 11.0])) for share in (0.01, 0.05, 0.2)]
    s = min(fits, key=lambda q: q.cost)
    hot, cold, share, metals, _ = unpack(s.x)
    return {"T_hot": hot, "T_cold": cold, "share": share, "metals": metals, "helium": helium,
            "chi2": 2 * s.cost, "mass share": share_of_mass(hot, cold, share, dens, dens),
            "mass share, equal pressure": share_of_mass(hot, cold, share, dens, dens * hot / cold),
            **two_gases(hot, cold, share, metals, helium, dens)}


def share_of_mass(t_hot: float, t_cold: float, share: float, dens_hot: float,
                  dens_cold: float) -> float:
    """The cold gas's share of the ionized hydrogen, for given densities of the two."""
    hot = (1 - share) / float(light("Hb", t_hot, dens_hot)) / dens_hot
    cold = share / float(light("Hb", t_cold, dens_hot)) / dens_cold
    return cold / (hot + cold)
