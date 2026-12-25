"""Atomic physics: from line ratios to temperature and density, and back.

Three kinds of light are computed, always as an *emissivity* per ion and per electron
(erg cm3 s-1; multiply by both densities to get the power radiated by a cubic centimetre):

* **Collisionally excited ("forbidden") lines.** An electron hits an ion and lifts it to a
  low-lying level; the ion comes down by a collision or by emitting a photon. In a steady
  state every level is filled as fast as it empties, which gives one linear equation per
  level (``Ion.populations``).
* **Recombination lines** of H, He, O II and N II. An ion catches a free electron, which
  cascades down. These come from published tables, interpolated here.
* **The nebular continuum** (``continuum``): electrons caught (bound-free), electrons only
  deflected (free-free) and hydrogen's two-photon decay.

Wavelengths are in Angstrom; line names carry the wavelength in air.
"""

from __future__ import annotations

import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402
import h5py  # noqa: E402
import numpy as np  # noqa: E402
from scipy.interpolate import CubicSpline, PchipInterpolator, RectBivariateSpline  # noqa: E402
from scipy.ndimage import map_coordinates  # noqa: E402

H_PLANCK = 6.62607015e-27     # erg s
C_LIGHT = 2.99792458e10       # cm/s
K_BOLTZ = 1.380649e-16        # erg/K
HC_K = H_PLANCK * C_LIGHT / K_BOLTZ             # 1.4388 cm K
RYD_ERG = 2.1798723611e-11
#: h^2 / ((2 pi m_e)^1.5 k^0.5): turns a collision strength into a rate coefficient.
COLLISION = 8.629133e-6


def vacuum_to_air(wave):
    """Air wavelength of a vacuum wavelength (Angstrom; Ciddor 1996, dry air at 15 C)."""
    s2 = (1e4 / np.asarray(wave, float)) ** 2
    n = 1 + 0.05792105 / (238.0185 - s2) + 0.00167917 / (57.362 - s2)
    return wave / n


# --- Collisionally excited lines -------------------------------------------------------------

def _read_levels(name: str) -> tuple[np.ndarray, np.ndarray]:
    """Energies (1/cm) and statistical weights of the levels, lowest first."""
    energy, weight = [], []
    for line in (C.ATOMIC_DIR / f"{name}.dat").read_text().splitlines():
        cells = [c.strip() for c in line.split("|")]
        if len(cells) >= 4 and cells[2] and cells[3]:
            j = cells[2].split("/")
            try:
                e = float(cells[3].strip("[]?+x "))
                g = 2 * (float(j[0]) / (float(j[1]) if len(j) > 1 else 1)) + 1
            except ValueError:
                continue
            energy.append(e)
            weight.append(g)
    order = np.argsort(energy, kind="stable")
    return np.array(energy)[order], np.array(weight)[order]


def _read_radiative(name: str) -> np.ndarray:
    """A[upper, lower] in 1/s."""
    rows = []
    for line in (C.ATOMIC_DIR / f"{name}.dat").read_text().splitlines():
        try:
            row = [float(x) for x in line.split()]
        except ValueError:
            continue
        if row and not line.startswith("*"):
            rows.append(row)
    n = min(len(rows), len(rows[0]))
    return np.array([r[:n] for r in rows[:n]])


def _read_collisions(name: str) -> tuple[np.ndarray, dict]:
    """log10 temperatures and, for each pair (lower, upper), the collision strengths."""
    unit, log_t, table = None, None, {}
    for line in (C.ATOMIC_DIR / f"{name}.dat").read_text().splitlines():
        if line.startswith("*"):
            if "T_UNIT" in line:
                unit = line.split("T_UNIT")[1].strip().strip("'")
            continue
        cells = line.split()
        if len(cells) < 3:
            continue
        if cells[0] == "0" and cells[1] == "0":
            log_t = np.array(cells[2:], float)
        else:
            table[int(cells[0]) - 1, int(cells[1]) - 1] = np.array(cells[2:], float)
    log_t = {"log(K)": lambda t: t, "K/10000": lambda t: np.log10(t * 1e4),
             "K": np.log10}[unit](log_t)
    # The Fe III file's last temperature is misprinted (1.8e5 K after 9e5 K): use the rising part.
    rising = np.concatenate([[True], np.diff(np.maximum.accumulate(log_t)) > 0])
    return log_t[rising], {pair: v[:len(rising)][rising] for pair, v in table.items()}


class Ion:
    """One ion: its lowest levels, how fast they decay and how easily electrons excite them."""

    def __init__(self, name: str, files: tuple | None = None, max_levels: int = 40):
        levels, radiative, collisions = files or C.ATOMIC_DATA[name]
        self.name = name
        energy, weight = _read_levels(levels)
        a = _read_radiative(radiative)
        log_t, table = _read_collisions(collisions)
        n = min(len(energy), len(a), 1 + max(j for _, j in table), max_levels)
        self.n, self.energy, self.weight, self.a = n, energy[:n], weight[:n], a[:n, :n]
        self.log_t = log_t
        self._pairs = [(i, j) for i, j in table if i < n and j < n]
        self._omega = PchipInterpolator(
            log_t, np.stack([table[p] for p in self._pairs]), axis=1)

    def wavelength(self, upper: int, lower: int, air: bool = True) -> float:
        """Wavelength (Angstrom) of the line between two levels, numbered from 1."""
        vac = 1e8 / (self.energy[upper - 1] - self.energy[lower - 1])
        return float(vacuum_to_air(vac)) if air else float(vac)

    def collision_rates(self, t: np.ndarray) -> np.ndarray:
        """q[..., i, j]: rate coefficient (cm3/s) for going from level i to level j."""
        t = np.asarray(t, float)
        omega = self._omega(np.clip(np.log10(t), self.log_t[0], self.log_t[-1]))
        q = np.zeros(t.shape + (self.n, self.n))
        for k, (i, j) in enumerate(self._pairs):   # i lower, j upper
            down = COLLISION / np.sqrt(t) * omega[k] / self.weight[j]
            q[..., j, i] = down
            q[..., i, j] = down * self.weight[j] / self.weight[i] * np.exp(
                -HC_K * (self.energy[j] - self.energy[i]) / t)
        return q

    def populations(self, t, dens) -> np.ndarray:
        """Fraction of the ions in each level (last axis) at temperature t and density dens."""
        t, dens = np.broadcast_arrays(np.asarray(t, float), np.asarray(dens, float))
        rate = self.collision_rates(t) * dens[..., None, None] + self.a   # i -> j
        # d n_j / dt = sum_i n_i R_ij - n_j sum_i R_ji = 0; one row replaced by sum n = 1
        m = np.swapaxes(rate, -1, -2).copy()
        diag = np.arange(self.n)
        m[..., diag, diag] = -rate.sum(axis=-1)
        m[..., 0, :] = 1.0
        rhs = np.zeros(m.shape[:-1] + (1,))
        rhs[..., 0, 0] = 1.0
        return np.linalg.solve(m, rhs)[..., 0]

    def emissivity(self, t, dens, upper: int, lower: int) -> np.ndarray:
        """Emissivity (erg cm3/s) of one line; levels numbered from 1."""
        u, w = upper - 1, lower - 1
        hnu = H_PLANCK * C_LIGHT * (self.energy[u] - self.energy[w])
        return self.populations(t, dens)[..., u] * self.a[u, w] * hnu / np.asarray(dens, float)

    def critical_density(self, t: float, level: int) -> float:
        """Density at which collisions empty a level as fast as radiation does."""
        i = level - 1
        return self.a[i].sum() / self.collision_rates(np.asarray(t, float))[i].sum()


#: line: (ion, upper level, lower level). Levels numbered from 1, lowest first.
LINES = {
    "[N II] 5755": ("N2", 5, 4), "[N II] 6548": ("N2", 4, 2), "[N II] 6584": ("N2", 4, 3),
    "[S III] 6312": ("S3", 5, 4), "[S III] 9069": ("S3", 4, 2), "[S III] 9531": ("S3", 4, 3),
    "[S III] 18.7um": ("S3", 3, 2), "[S III] 33.5um": ("S3", 2, 1),
    "[O III] 4363": ("O3", 5, 4), "[O III] 4959": ("O3", 4, 2), "[O III] 5007": ("O3", 4, 3),
    "[S II] 6716": ("S2", 3, 1), "[S II] 6731": ("S2", 2, 1),
    "[S II] 4069": ("S2", 5, 1), "[S II] 4076": ("S2", 4, 1),
    "[Cl III] 5518": ("Cl3", 3, 1), "[Cl III] 5538": ("Cl3", 2, 1),
    "[Ar IV] 4711": ("Ar4", 3, 1), "[Ar IV] 4740": ("Ar4", 2, 1),
    "[Ar III] 7136": ("Ar3", 4, 1), "[Ar III] 7751": ("Ar3", 4, 2),
    "[Ar III] 5192": ("Ar3", 5, 4), "[Ar III] 9.0um": ("Ar3", 2, 1),
    "[O II] 7319": ("O2", 5, 2), "[O II] 7320": ("O2", 4, 2),
    "[O II] 7330": ("O2", 5, 3), "[O II] 7331": ("O2", 4, 3),
    "[O II] 3726": ("O2", 3, 1), "[O II] 3729": ("O2", 2, 1),
    "[O I] 6300": ("O1", 4, 1), "[O I] 5577": ("O1", 5, 4),
    "[N I] 5198": ("N1", 3, 1), "[N I] 5200": ("N1", 2, 1),
    "[Ne III] 15.6um": ("Ne3", 2, 1), "[Ne II] 12.8um": ("Ne2", 2, 1),
    "[S IV] 10.5um": ("S4", 2, 1),
}


@lru_cache(maxsize=None)
def ion(name: str, choice: int = -1) -> Ion:
    """The ion with PyNeb's default data (choice -1) or with one of the alternatives."""
    return Ion(name, C.ATOMIC_ALTERNATIVES[name][choice] if choice >= 0 else None)


def forbidden(line: str, t, dens, choice: int = -1) -> np.ndarray:
    """Emissivity (erg cm3/s) of a line named in ``LINES``."""
    name, up, lo = LINES[line]
    return ion(name, choice).emissivity(t, dens, up, lo)


# --- Turning ratios into temperatures and densities -------------------------------------------

LOG_T = np.linspace(np.log10(3000.0), np.log10(40000.0), 226)    # 0.005 dex: 1.2%
LOG_N = np.linspace(0.0, 7.0, 141)                               # 0.05 dex


class Diagnostic:
    """A ratio of (sums of) lines of one ion, tabulated over temperature and density."""

    def __init__(self, top: tuple, bottom: tuple, choice: int = -1):
        self.top, self.bottom = top, bottom
        name = LINES[top[0]][0]
        pops = ion(name, choice).populations(10.0 ** LOG_T[:, None], 10.0 ** LOG_N[None, :])
        atom = ion(name, choice)

        def total(lines):
            out = 0.0
            for line in lines:
                _, up, lo = LINES[line]
                out = out + (pops[..., up - 1] * atom.a[up - 1, lo - 1]
                             * (atom.energy[up - 1] - atom.energy[lo - 1]))
            return out

        self.log_ratio = np.log10(total(top) / total(bottom))      # [T, n]

    def ratio(self, t, dens) -> np.ndarray:
        return 10.0 ** _bilinear(self.log_ratio, np.log10(t), np.log10(dens), LOG_T, LOG_N)

    @lru_cache(maxsize=2)
    def _inverse(self, axis: int) -> tuple[np.ndarray, np.ndarray]:
        """axis 0: log T as a function of (log ratio, log n); axis 1: log n of (ratio, log T)."""
        r = self.log_ratio if axis == 0 else self.log_ratio.T
        grid = np.linspace(r.min(), r.max(), 1500)
        x = LOG_T if axis == 0 else LOG_N
        out = np.empty((len(grid), r.shape[1]))
        for k in range(r.shape[1]):
            y = r[:, k]
            rising = y[-1] > y[0]
            yy, xx = (y, x) if rising else (y[::-1], x[::-1])
            keep = np.concatenate([[True], np.diff(np.maximum.accumulate(yy)) > 0])
            out[:, k] = np.interp(grid, yy[keep], xx[keep], left=np.nan, right=np.nan)
        return grid, out

    def temperature(self, ratio, dens) -> np.ndarray:
        """Temperature that gives the observed ratio at this density (NaN if none does)."""
        grid, table = self._inverse(0)
        return 10.0 ** _bilinear(table, _log(ratio), _log(dens), grid, LOG_N)

    def density(self, ratio, t) -> np.ndarray:
        grid, table = self._inverse(1)
        return 10.0 ** _bilinear(table, _log(ratio), _log(t), grid, LOG_T)

    def slope(self, t, dens, axis: int = 0) -> np.ndarray:
        """d log(ratio) / d log T (axis 0) or / d log n (axis 1)."""
        step = (LOG_T[1] - LOG_T[0]) if axis == 0 else (LOG_N[1] - LOG_N[0])
        return _bilinear(np.gradient(self.log_ratio, step, axis=axis),
                         _log(t), _log(dens), LOG_T, LOG_N)


def _log(x) -> np.ndarray:
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.log10(np.asarray(x, float))


def _bilinear(table, x, y, x_grid, y_grid) -> np.ndarray:
    """Bilinear interpolation on a regular grid; outside the grid in x: NaN, in y: the edge."""
    x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
    i = (x - x_grid[0]) / (x_grid[1] - x_grid[0])
    j = np.clip((y - y_grid[0]) / (y_grid[1] - y_grid[0]), 0, len(y_grid) - 1)
    good = np.isfinite(i) & np.isfinite(j) & (i >= 0) & (i <= len(x_grid) - 1)
    out = np.full(x.shape, np.nan)
    if good.any():
        out[good] = map_coordinates(table, [i[good], j[good]], order=1, mode="nearest")
    return out


@lru_cache(maxsize=None)
def diagnostic(name: str, choice: int = -1) -> Diagnostic:
    top, bottom = DIAGNOSTICS[name]
    return Diagnostic(top, bottom, choice)


DIAGNOSTICS = {
    "T[N II]": (("[N II] 5755",), ("[N II] 6548", "[N II] 6584")),
    "T[S III]": (("[S III] 6312",), ("[S III] 9069",)),
    "T[O III]": (("[O III] 4363",), ("[O III] 4959", "[O III] 5007")),
    "T[Ar III]": (("[Ar III] 5192",), ("[Ar III] 7136",)),
    "n[S II]": (("[S II] 6731",), ("[S II] 6716",)),
    "n[Cl III]": (("[Cl III] 5538",), ("[Cl III] 5518",)),
    "n[Ar IV]": (("[Ar IV] 4740",), ("[Ar IV] 4711",)),
    "T[S III] ir": (("[S III] 9069", "[S III] 9531"), ("[S III] 18.7um",)),
    "T[Ar III] ir": (("[Ar III] 7136",), ("[Ar III] 9.0um",)),
}


def solve(t_name: str, t_ratio, n_name: str, n_ratio, *, t_start: float = 9000.0,
          choice_t: int = -1, choice_n: int = -1, rounds: int = 12) -> tuple:
    """Temperature and density that reproduce two observed ratios at once.

    Each ratio depends weakly on the other quantity, so going back and forth converges in a
    few rounds. Where the density ratio lies outside the range the atom allows, the density
    is NaN and the temperature is computed at the nearest end of the range.
    """
    t_diag, n_diag = diagnostic(t_name, choice_t), diagnostic(n_name, choice_n)
    t_ratio, n_ratio = np.asarray(t_ratio, float), np.asarray(n_ratio, float)
    t = np.full(np.broadcast_shapes(t_ratio.shape, n_ratio.shape), t_start)
    for _ in range(rounds):
        dens = n_diag.density(n_ratio, np.where(np.isfinite(t), t, t_start))
        edge = np.where(n_ratio > n_diag.ratio(t_start, 1e3), 10.0 ** LOG_N[-1], 1.0)
        t = t_diag.temperature(t_ratio, np.where(np.isfinite(dens), dens, edge))
    return t, dens


# --- Recombination lines ---------------------------------------------------------------------

class _Table:
    """log emissivity on a grid of log T and log n, interpolated with bicubic splines."""

    def __init__(self, log_t, log_n, values: dict):
        self.log_t, self.log_n, self._values, self._splines = log_t, log_n, values, {}

    def __call__(self, key: str, t, dens) -> np.ndarray:
        if key not in self._splines:
            grid = np.log10(self._values[key])                    # [n, T]
            self._splines[key] = RectBivariateSpline(self.log_n, self.log_t, grid,
                                                     kx=min(3, len(self.log_n) - 1), ky=3)
        t, dens = np.broadcast_arrays(np.asarray(t, float), np.asarray(dens, float))
        x = np.clip(np.log10(dens), self.log_n[0], self.log_n[-1])
        y = np.clip(np.log10(t), self.log_t[0], self.log_t[-1])
        return 10.0 ** self._splines[key](x.ravel(), y.ravel(), grid=False).reshape(x.shape)


@lru_cache(maxsize=None)
def _hdf5_table(name: str, keys: tuple) -> _Table:
    with h5py.File(C.ATOMIC_DIR / name, "r") as f:
        d = f["updated_data"]
        temp, dens = d["TEMP"], d["DENS"]
        if temp.ndim == 1:       # Porter et al.: one row per (n, T)
            t, n = np.unique(temp), np.unique(dens)
            values = {k: d[k].reshape(len(n), len(t)) for k in keys}
        else:
            t, n = temp[0], dens[:, 0]
            values = {k: d[k] for k in keys}
    return _Table(np.log10(t), n, values)


#: Hydrogen lines by upper and lower level: Balmer (n_2), Paschen (n_3) and further infrared.
HYDROGEN = {"Ha": "3_2", "Hb": "4_2", "Hg": "5_2", "Hd": "6_2",
            **{f"P{n}": f"{n}_3" for n in range(4, 26)}, "Bra": "5_4", "Brg": "7_4",
            "Pfa": "6_5", "Hua": "7_6"}
_HE_DZS = {"He I 4471": "4472.76", "He I 4713": "4714.49", "He I 4922": "4923.31",
           "He I 5016": "5017.08", "He I 5876": "5877.29", "He I 6678": "6680.00",
           "He I 7065": "7067.20", "He I 7281": "7283.36"}
_HE_PORTER = {"He I 4388": "4388.0", "He I 4471": "4471.0", "He I 4713": "4713.0",
              "He I 4922": "4922.0", "He I 5876": "5876.0", "He I 6678": "6678.0",
              "He I 7065": "7065.0", "He I 7281": "7281.0"}


def hydrogen(line: str, t, dens) -> np.ndarray:
    """Case B emissivity of an H I line (Storey & Hummer 1995), e.g. "Hb" or "P11"."""
    return _hdf5_table("h_i_rec_SH95.hdf5", tuple(sorted(set(HYDROGEN.values()))))(
        HYDROGEN[line], t, dens)


def helium(line: str, t, dens, source: str = "DZS22") -> np.ndarray:
    """Case B emissivity of a He I line: Del Zanna & Storey (2022; 400-31,600 K) or Porter
    et al. (2012, 2013; 5,000-25,000 K, "P13")."""
    if source == "P13":
        return _hdf5_table("he_i_rec_Pal12-Pal13.hdf5", tuple(sorted(_HE_PORTER.values())))(
            _HE_PORTER[line], t, dens)
    return _hdf5_table("he_i_rec_DZS22.hdf5", tuple(sorted(_HE_DZS.values())))(
        _HE_DZS[line], t, dens)


_HE_II = {"He II 4686": "4_3", "He II 5411": "7_4", "He II 4859": "8_4", "He II 6560": "6_4",
          "He II 6311": "16_5", "He II 6683": "13_5", "He II 9225": "18_6", "He II 9011": "20_6",
          "He II 8859": "22_6", "He II 8747": "24_6", "He II 8237": "9_5", "He II 7593": "10_5"}


def helium_ii(line: str, t, dens) -> np.ndarray:
    """Case B emissivity of a He II line (Storey & Hummer 1995)."""
    return _hdf5_table("he_ii_rec_SH95.hdf5", tuple(sorted(_HE_II.values())))(
        _HE_II[line], t, dens)


#: The eight lines of O II multiplet V1, with the wavelengths used in the table.
O_II_V1 = ("4638.86", "4641.81", "4649.13", "4650.84", "4661.63", "4673.73", "4676.23", "4696.35")


def oxygen_ii(wave: str, t, dens) -> np.ndarray:
    """Case B emissivity of an O II line by recombination of O++ (Storey, Sochi & Bastin 2017)."""
    return _hdf5_table("o_ii_rec_SSB17-B-opt.hdf5", O_II_V1)(wave, t, dens)


@lru_cache(maxsize=None)
def _nitrogen_table() -> dict:
    table = {}
    for line in (C.ATOMIC_DIR / "n_ii_rec_FSL11.func").read_text().splitlines()[2:]:
        cells = line.split()
        if len(cells) > 13 and cells[0] == "B":
            table.setdefault(cells[2], {})[int(cells[13])] = np.array(cells[3:11], float)
    return table


def nitrogen_ii(wave: str, t, dens) -> np.ndarray:
    """Case B emissivity of an N II line by recombination of N++ (Fang, Storey & Liu 2011)."""
    fits = _nitrogen_table()[wave]
    t, dens = np.broadcast_arrays(np.asarray(t, float), np.asarray(dens, float))
    t4 = t / 1e4
    lt = np.log10(t4)
    alpha = np.stack([10.0 ** (a + b * t4 + c * t4 ** 2 + (d + e * t4 + f * t4 ** 2) * lt
                               + g * lt ** 2 + h / t4 - 15.0)
                      for a, b, c, d, e, f, g, h in (fits[k] for k in (2, 3, 4, 5))])
    x = np.clip(np.log10(dens), 2.0, 5.0) - 2.0          # the fits are given at n = 10^2..10^5
    i = np.minimum(x.astype(int), 2)
    low = np.take_along_axis(alpha, i[None], 0)[0]
    high = np.take_along_axis(alpha, i[None] + 1, 0)[0]
    return ((1 - (x - i)) * low + (x - i) * high) * H_PLANCK * C_LIGHT / (float(wave) * 1e-8)


def _pequignot(a, b, c, d, branching, wave, t, z=2):
    """Fit formula of Pequignot, Petitjean & Boisson (1991) for charge z."""
    x = 1e-4 * np.asarray(t, float) / z ** 2
    return (1e-13 * z * a * x ** b / (1 + c * x ** d) * branching
            * H_PLANCK * C_LIGHT / (wave * 1e-8))


def recombination_5755(t) -> np.ndarray:
    """Emissivity of [N II] 5755 when it is fed by recombination of N++, not by collisions."""
    return _pequignot(2.096, -0.445, 7.938, 0.211, 0.972, 5755.0, t)


# --- The nebular continuum --------------------------------------------------------------------

_BF_LOGT = {"H": np.arange(2.0, 5.01, 0.1), "He1": np.arange(2.0, 5.001, 0.04),
            "He2": np.arange(2.0, 5.01, 0.1)}


@lru_cache(maxsize=None)
def _bound_free_table(species: str) -> tuple:
    d = np.loadtxt(C.ATOMIC_DIR / f"coeff_ercolano_{species}.txt")
    return d[:, 0] == 1, d[:, 1], d[:, 2:]     # threshold?, energy (Ryd), coefficients [E, T]


def bound_free(species: str, wave, t: float) -> np.ndarray:
    """Continuum from electrons caught by H+, He+ or He++ (Ercolano & Storey 2006), as an
    emissivity per ion and electron and per Angstrom."""
    is_edge, energy, coeff = _bound_free_table(species)
    wave = np.atleast_1d(np.asarray(wave, float))
    e = H_PLANCK * C_LIGHT / (wave * 1e-8) / RYD_ERG
    edges = np.sort(energy[is_edge])
    above = e - edges[np.searchsorted(edges, e, side="right") - 1]   # above the nearest edge
    log_t = _BF_LOGT[species]
    k = int(np.clip(np.searchsorted(log_t, np.log10(t)) - 1, 0, len(log_t) - 2))
    f = (np.log10(t) - log_t[k]) / (log_t[k + 1] - log_t[k])
    order = np.argsort(energy, kind="stable")
    g = ((1 - f) * np.interp(e, energy[order], coeff[order, k])
         + f * np.interp(e, energy[order], coeff[order, k + 1]))
    per_hz = 1e-34 * g * t ** -1.5 * np.exp(-above * RYD_ERG / (K_BOLTZ * t))
    return per_hz * C_LIGHT * 1e8 / wave ** 2


#: Chebyshev coefficients of the free-free Gaunt factor (Hummer 1988, ApJ 327, 477), [11, 8].
_GAUNT = np.array([
    8.986940175e+00, -4.009515855e+00, 8.808871266e-01, 2.640245111e-02, -4.580645915e-02,
    -3.568055702e-03, 2.827798067e-03, 3.365860195e-04, -8.006936989e-01, 9.466021705e-01,
    9.043402532e-02, -9.608451450e-02, -1.885629865e-02, 1.050313890e-02, 2.800889961e-03,
    -1.078209202e-03, -3.781305103e-01, 1.102726332e-01, -1.543619180e-02, 8.310561114e-03,
    2.179620525e-02, 4.259726289e-03, -4.181588794e-03, -1.770208330e-03, 1.877213132e-02,
    -1.004885705e-01, -5.483366378e-02, -4.520154409e-03, 8.366530426e-03, 3.700273930e-03,
    6.889320423e-04, 9.460313195e-05, 7.300158392e-02, 3.576785497e-03, -4.545307025e-03,
    -1.017965604e-02, -9.530211924e-03, -3.450186162e-03, 1.040482914e-03, 1.407073544e-03,
    -1.744671550e-03, 2.864013856e-02, 1.903394837e-02, 7.091074494e-03, -9.668371391e-04,
    -2.999107465e-03, -1.820642230e-03, -3.874082085e-04, -1.707268366e-02, -4.694254776e-03,
    1.311691517e-03, 5.316703136e-03, 5.178193095e-03, 2.451228935e-03, -2.277321615e-05,
    -8.182359057e-04, 2.567331664e-04, -9.155339970e-03, -6.997479192e-03, -3.571518641e-03,
    -2.096101038e-04, 1.553822487e-03, 1.509584686e-03, 6.212627837e-04, 4.098322531e-03,
    1.635218463e-03, -5.918883504e-04, -2.333091048e-03, -2.484138313e-03, -1.359996060e-03,
    -5.371426147e-05, 5.553549563e-04, 3.837562402e-05, 2.938325230e-03, 2.393747064e-03,
    1.328839809e-03, 9.135013312e-05, -7.137252303e-04, -7.656848158e-04, -3.504683798e-04,
    -8.491991820e-04, -3.615327726e-04, 3.148015257e-04, 8.909207650e-04, 9.869737522e-04,
    6.134671184e-04, 1.068883394e-04, -2.046080100e-04]).reshape(11, 8)


def gaunt_free_free(z: float, wave, t: float) -> np.ndarray:
    """Thermally averaged free-free Gaunt factor of a bare charge z (Hummer 1988)."""
    log_gamma2 = np.log10(z ** 2 * RYD_ERG / (K_BOLTZ * t))
    log_u = np.log10(H_PLANCK * C_LIGHT / (np.asarray(wave, float) * 1e-8 * K_BOLTZ * t))
    d = _GAUNT.copy()
    d[0] *= 0.5
    d[:, 0] *= 0.5
    return np.polynomial.chebyshev.chebval2d(
        np.full(np.shape(log_u), log_gamma2 / 3.0), (2 * log_u + 2.5) / 5.5, d)


def free_free(z: float, wave, t: float) -> np.ndarray:
    """Bremsstrahlung per ion and electron and per Angstrom."""
    wave = np.asarray(wave, float)
    nu = C_LIGHT / (wave * 1e-8)
    per_hz = 6.8391e-38 * z ** 2 / np.sqrt(t) * np.exp(-H_PLANCK * nu / (K_BOLTZ * t))
    return per_hz * gaunt_free_free(z, wave, t) * C_LIGHT * 1e8 / wave ** 2


def two_photon(wave, t: float, dens: float) -> np.ndarray:
    """Hydrogen's 2s -> 1s decay into two photons (Nussbaumer & Schmutz 1984), weakened by
    collisions that move atoms from 2s to 2p."""
    wave = np.asarray(wave, float)
    y = np.clip(1215.67 / wave, 0.0, 1.0)
    p = y * (1 - y)
    a_y = 202.0 * (p * (1 - (4 * p) ** 0.8) + 0.88 * p ** 1.53 * (4 * p) ** 0.8)
    alpha_2s = 0.838e-13 * (t / 1e4) ** -0.728
    q_2s2p = 5.31e-4 * (t / 1e4) ** -0.17
    a_2s = 8.2249
    per_photon = H_PLANCK * C_LIGHT * 1e8 * 1215.67 / wave ** 3 * a_y / a_2s
    return per_photon * alpha_2s / (1 + dens * q_2s2p / a_2s)


def continuum(wave, t: float, dens: float, he1: float = 0.0, he2: float = 0.0) -> np.ndarray:
    """The whole nebular continuum per H+ and electron and per Angstrom, for He+/H+ and He++/H+."""
    total = bound_free("H", wave, t) + free_free(1, wave, t) + two_photon(wave, t, dens)
    if he1:
        total = total + he1 * (bound_free("He1", wave, t) + free_free(1, wave, t))
    if he2:
        total = total + he2 * (bound_free("He2", wave, t) + free_free(2, wave, t))
    return total


class PaschenJump:
    """The step in the continuum at 8204 A, measured in given windows and divided by a line.

    Free electrons caught directly into hydrogen's third level give light only bluewards of
    8204 A. The cooler the gas, the slower the electrons, the more easily they are caught and
    the higher the step relative to a hydrogen line.
    """

    def __init__(self, blue: tuple, red: tuple, line: str = "P11", dens: float = 5e3,
                 he1: float = 0.0, he2: float = 0.0):
        self.t = np.logspace(np.log10(500.0), np.log10(30000.0), 120)
        jump = np.array([self._mean(blue, t, dens, he1, he2) - self._mean(red, t, dens, he1, he2)
                         for t in self.t])
        self.jump = jump / hydrogen(line, self.t, dens)            # per Angstrom
        self._spline = CubicSpline(np.log(self.t), np.log(self.jump))

    @staticmethod
    def _mean(windows, t, dens, he1, he2):
        wave = np.concatenate([np.arange(lo, hi, 1.25) for lo, hi in windows])
        return continuum(wave, t, dens, he1, he2).mean()

    def temperature(self, observed) -> np.ndarray:
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.exp(np.interp(np.log(observed), np.log(self.jump[::-1]),
                                    np.log(self.t[::-1]), left=np.nan, right=np.nan))


# --- Dust --------------------------------------------------------------------------------------

def ccm89(wave, r_v: float) -> np.ndarray:
    """A(wave)/A(V) of Cardelli, Clayton & Mathis (1989) for 3,000 A to 3.3 micron."""
    x = 1e4 / np.asarray(wave, float)
    y = x - 1.82
    a = np.where(x >= 1.1, 1 + np.polynomial.polynomial.polyval(
        y, [0, 0.17699, -0.50447, -0.02427, 0.72085, 0.01979, -0.77530, 0.32999]),
        0.574 * x ** 1.61)
    b = np.where(x >= 1.1, np.polynomial.polynomial.polyval(
        y, [0, 1.41338, 2.28305, 1.07233, -5.38434, -0.62251, 5.30260, -2.09002]),
        -0.527 * x ** 1.61)
    return a + b / r_v


def reddening(wave, r_v: float) -> np.ndarray:
    """f(wave) with log10(true/observed) = c(Hb) (1 + f), so f(Hb) = 0 and f(infinity) = -1."""
    return ccm89(wave, r_v) / ccm89(4861.33, r_v) - 1.0


def c_hbeta(ratio_ha_hb, intrinsic, r_v: float) -> np.ndarray:
    """Extinction at Hb in dex from an observed Ha/Hb ratio and the ratio without dust."""
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.log10(np.asarray(ratio_ha_hb, float) / intrinsic) / -reddening(6562.80, r_v)
