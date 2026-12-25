"""From maps of line strengths to maps of the gas: dust, density, temperature, composition.

The same steps for NGC 7009 and for Orion. ``maps`` is a dict of images {line: flux,
line + "_err": error}. Every ratio is smoothed only as far as its faintest line needs, and both
lines of a ratio by the same amount.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import atoms as A  # noqa: E402
import linemaps as M  # noqa: E402
import numpy as np  # noqa: E402

#: [N II] 6548 and [O III] 4959 over their brighter twins 6584 and 5007: each pair starts from the
#: same level, so its ratio is fixed.
NII_PAIR, OIII_PAIR = 1.0 / 2.94, 1.0 / 2.98
WAVE = {"Ha": 6562.8, "Hb": 4861.3, "P9": 9229.0, "P10": 9014.9, "P11": 8862.8, "P12": 8750.5,
        "[N II] 5755": 5754.6, "[N II] 6584": 6583.5, "N II 5680": 5679.6,
        "[S III] 6312": 6312.1, "[S III] 9069": 9068.9, "He I 7281": 7281.4, "He I 6678": 6678.2,
        "O II V1": 4650.0, "[O III] 4959": 4958.9, "[O III] 5007": 5006.8, "[N I] 5199": 5199.0,
        "[O I] 6300": 6300.3, "[S II] 6716": 6716.4, "[S II] 6731": 6730.8,
        "[O II] 7319": 7319.7, "[O II] 7330": 7330.2, "[Ar III] 7136": 7135.8}


def smooth(maps: dict, names: tuple, target: dict, mask) -> tuple:
    """The named maps smoothed together until the target signal-to-noise is met."""
    return M.adaptive({k: maps[k] for k in names},
                      {k: maps[k + "_err"] for k in names if k + "_err" in maps}, target, mask=mask)


class Dust:
    """Extinction from H alpha / H beta, and the correction of any line for it."""

    def __init__(self, maps: dict, mask, t: float, dens: float, r_v: float, sn: float = 60.0):
        self.r_v, self.t, self.dens = r_v, t, dens
        m, _, _ = smooth(maps, ("Ha", "Hb"), {"Ha": sn, "Hb": sn}, mask)
        theory = float(A.hydrogen("Ha", t, dens) / A.hydrogen("Hb", t, dens))
        self.c = A.c_hbeta(m["Ha"] / m["Hb"], theory, r_v)
        self.level = np.where(np.isfinite(self.c), self.c, np.nanmedian(self.c))

    def clean(self, flux, wave) -> np.ndarray:
        """Flux without dust; ``wave`` may be a line's name."""
        wave = WAVE.get(wave, wave)
        return flux * 10.0 ** (self.level * (1 + A.reddening(wave, self.r_v)))


def paschen_scale(maps: dict, dust: Dust, mask) -> dict:
    """Observed over expected strength of the hydrogen lines at 8750-9229 A.

    Dust and temperature are known, so theory says how strong they should be next to H beta. Any
    difference is an error of the flux scale in the far red, and [S III] 9069 needs the same
    correction.
    """
    ok = mask & np.isfinite(maps["Ha"] + maps["P11"] + dust.c)
    hb = np.nansum(dust.clean(maps["Hb"], "Hb")[ok])
    out = {}
    for line in ("P12", "P11", "P10", "P9"):
        if line in maps:
            theory = float(A.hydrogen(line, dust.t, dust.dens) / A.hydrogen("Hb", dust.t, dust.dens))
            out[line] = float(np.nansum(dust.clean(maps[line], line)[ok]) / hb / theory)
    return out


def density(maps: dict, name: str, mask, sn: float, t: float = 9500.0) -> tuple:
    """Electron density and its relative error from a pair such as ``n[S II]``."""
    top, bottom = {"n[Cl III]": ("[Cl III] 5538", "[Cl III] 5518"),
                   "n[Ar IV]": ("[Ar IV] 4740", "[Ar IV] 4711"),
                   "n[S II]": ("[S II] 6731", "[S II] 6716")}[name]
    m, e, _ = smooth(maps, (top, bottom), {bottom: sn}, mask)
    diag = A.diagnostic(name)
    out = diag.density(m[top] / m[bottom], t)
    err = np.hypot(e[top] / m[top], e[bottom] / m[bottom]) / np.abs(diag.slope(t, out, axis=1))
    return out, err


def fed_by_recombination(n2_5680, dens, t: float) -> np.ndarray:
    """The part of [N II] 5755 that comes from recombining N++, scaled from the recombination
    line N II 5680 (atomic data: see Garcia-Rojas et al. 2022)."""
    return (A.recombination_5755(t) / A.nitrogen_ii("5679.56", t, dens)) * n2_5680


def nitrogen(maps: dict, dust: Dust, dens, mask, t_recomb: float, sn: float = 20.0) -> dict:
    """T[N II] as measured, and without the light of recombining N++."""
    m, e, _ = smooth(maps, ("[N II] 5755", "[N II] 6584", "N II 5680"), {"[N II] 5755": sn}, mask)
    top = dust.clean(m["[N II] 5755"], "[N II] 5755")
    below = dust.clean(m["[N II] 6584"], "[N II] 6584") * (1 + NII_PAIR)
    fed = fed_by_recombination(dust.clean(m["N II 5680"], "N II 5680"), dens, t_recomb)
    diag = A.diagnostic("T[N II]")
    fixed = diag.temperature(np.clip(top - fed, 1e-9, None) / below, dens)
    k = A.recombination_5755(t_recomb) / A.nitrogen_ii("5679.56", t_recomb, 4000.0)
    noise = np.hypot(e["[N II] 5755"], k * e["N II 5680"]) / m["[N II] 5755"]
    return {"T[N II] raw": diag.temperature(top / below, dens), "T[N II]": fixed,
            "T[N II] raw_err": e["[N II] 5755"] / m["[N II] 5755"] / diag.slope(9500.0, dens),
            "T[N II]_err": noise / (1 - fed / top) / diag.slope(9500.0, dens),
            "fed share": fed / top}


def sulphur(maps: dict, dust: Dust, dens, mask, scale: float = 1.0, sn: float = 30.0) -> dict:
    """T[S III] from 6312/9069; ``scale`` is the far-red flux scale (see ``paschen_scale``)."""
    m, e, _ = smooth(maps, ("[S III] 6312", "[S III] 9069"), {"[S III] 6312": sn}, mask)
    diag = A.diagnostic("T[S III]")
    ratio = (dust.clean(m["[S III] 6312"], "[S III] 6312")
             / dust.clean(m["[S III] 9069"], "[S III] 9069") * scale)
    return {"T[S III]": diag.temperature(ratio, dens),
            "T[S III]_err": e["[S III] 6312"] / m["[S III] 6312"] / diag.slope(9500.0, dens)}


def hot_oxygen(m: dict, dust, gamma: float, dens):
    """T[O III] from 4363, weighed against H gamma beside it, and 4959 + 5007, weighed against H beta.
    ``gamma`` is H gamma over H beta in theory; ``dust(wave, ref)`` undoes the dimming of one
    wavelength against that of another."""
    faint = m["[O III] 4363"] / m["Hg"] * dust(4363.2, 4340.5)
    bright = (m["[O III] 4959"] + m["[O III] 5007"]) / m["Hb"] * dust(4994.8, 4861.3)
    return A.diagnostic("T[O III]").temperature(faint / bright * gamma, dens)


def helium(maps: dict, dust: Dust, dens, mask, sn: float = 25.0) -> dict:
    """T(He I) from two recombination lines; the coolest gas counts most."""
    m, e, _ = smooth(maps, ("He I 7281", "He I 6678"), {"He I 7281": sn}, mask)
    ratio = (dust.clean(m["He I 7281"], "He I 7281") / dust.clean(m["He I 6678"], "He I 6678"))
    return {"T(He I)": helium_temperature(ratio, dens), "He I ratio": ratio,
            "T(He I) P13": helium_temperature(ratio, dens, "P13"),
            "T(He I)_err": e["He I 7281"] / m["He I 7281"] / 0.62}


def helium_temperature(ratio, dens, source="DZS22", line="He I 7281", over="He I 6678"):
    """Temperature from a ratio of two He I lines at a given density."""
    grid = np.logspace(3.0, 4.38, 140) if source == "DZS22" else np.logspace(3.7, 4.38, 140)
    logn = np.linspace(2.0, 5.0, 31)
    q = np.log(A.helium(line, grid[:, None], 10 ** logn[None, :], source)
               / A.helium(over, grid[:, None], 10 ** logn[None, :], source))
    x = np.clip((np.log10(np.asarray(dens, float)) - 2.0) / 0.1, 0, 29.999)
    j, f = np.floor(np.where(np.isfinite(x), x, 0)).astype(int), np.mod(x, 1.0)
    j, f = np.broadcast_to(j, np.shape(ratio)), np.broadcast_to(f, np.shape(ratio))
    out = np.full(np.shape(ratio), np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        want = np.log(np.asarray(ratio, float))
    for k in np.unique(j):
        pick = j == k
        lo = np.interp(want[pick], q[:, k], np.log(grid), left=np.nan, right=np.nan)
        hi = np.interp(want[pick], q[:, k + 1], np.log(grid), left=np.nan, right=np.nan)
        out[pick] = np.exp((1 - f[pick]) * lo + f[pick] * hi)
    return out


def oxygen(maps: dict, dust: Dust, t, dens, mask, sn: float = 20.0) -> dict:
    """O++ per H+ counted twice: from its recombination lines and from its collisional line.

    ``t`` is the temperature assumed for both; the collisional count hangs on it, the other one
    hardly.
    """
    m, e, _ = smooth(maps, ("O II V1", "Hb", "[O III] 4959"), {"O II V1": sn}, mask)
    hb = dust.clean(m["Hb"], "Hb")
    j_hb = A.hydrogen("Hb", t, dens)
    v1 = sum(A.oxygen_ii(w, t, dens) for w in A.O_II_V1)
    faint = dust.clean(m["O II V1"], "O II V1") / hb * j_hb / v1
    bright = (dust.clean(m["[O III] 4959"], "[O III] 4959") / hb * j_hb
              / A.forbidden("[O III] 4959", t, dens))
    return {"O++ recombination": faint, "O++ collisions": bright, "ADF": faint / bright,
            "ADF_err": e["O II V1"] / m["O II V1"]}


def boxes(q: np.ndarray, n: int) -> np.ndarray:
    """Mean over n x n pixels; a box with a missing pixel is missing."""
    ny, nx = q.shape[0] // n * n, q.shape[1] // n * n
    return q[:ny, :nx].reshape(ny // n, n, nx // n, n).mean((1, 3))
