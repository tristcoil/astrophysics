"""Computed stars: what theory says a star of given mass, age and composition should look like.

* MIST v2.5 (Choi et al. 2016, Dotter 2016, and the 2.5 update): evolutionary tracks for 0.1-300
  solar masses. Every track is resampled to "equivalent evolutionary phases" (EEPs), so that
  point 202 is always the start of hydrogen burning (zero-age main sequence) and point 454 its
  end. Between two masses we interpolate at the same phase, not at the same age. That "end" is
  not the same thing everywhere: tracks of 0.6 solar masses and below simply stop when 1%
  hydrogen is left in the centre; heavier stars are followed until none is left.
* BHAC15 (Baraffe et al. 2015): the standard models for red dwarfs, 0.01-1.4 solar masses.
"""

from __future__ import annotations

import io
import sys
import tarfile
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as cfg  # before numpy: it sets one BLAS thread per process
import numpy as np


ZAMS, IAMS, TAMS, RGB_TIP = 201, 352, 453, 604          # EEP numbers 202, 353, 454, 605 from zero
KEEP = ("star_age", "star_mass", "log_L", "log_Teff", "log_R", "log_g", "center_h1")
#: Our names for the three model grids.
GRIDS = {"solar": "feh_p000_afe_p0_vvcrit0.0", "rotating": "feh_p000_afe_p0_vvcrit0.4",
         "metal-poor": "feh_m025_afe_p0_vvcrit0.0"}
GRID_FEH = {"solar": 0.0, "rotating": 0.0, "metal-poor": -0.25}
LS_BHAC, RS_BHAC = 3.839e26 / cfg.L_SUN, 6.96e8 / cfg.R_SUN


class Mist:
    """One composition. ``cube[mass, phase, column]`` up to the tip of the red-giant branch."""

    def __init__(self, grid: str):
        tag = GRIDS[grid]
        cache = cfg.CACHE_DIR / f"mist_{tag}.npz"
        if not cache.exists() or np.load(cache)["cube"].shape[2] != len(KEEP):
            self._read(tag, cache)
        z = np.load(cache)
        self.mass, self.cube = z["mass"], z["cube"]
        self.col = {k: i for i, k in enumerate(KEEP)}
        self.grid = grid

    @staticmethod
    def _read(tag: str, cache: Path) -> None:
        rows = []
        with tarfile.open(cfg.RAW_DIR / "models" / "mist" / f"MIST_v2.5_{tag}_EEPS.txz", "r:xz") as tar:
            for m in tar:
                if not m.isfile() or not m.name.endswith(".track.eep"):
                    continue
                text = tar.extractfile(m).read().decode()
                lines = text.splitlines()
                names = next(ln for ln in lines if "star_age" in ln).lstrip("#").split()
                info = next(lines[i + 1] for i, ln in enumerate(lines) if "initial_mass" in ln)
                mass = float(info.lstrip("#").split()[0])
                if mass > 60:
                    continue
                a = np.loadtxt(io.StringIO(text), comments="#", usecols=[names.index(k) for k in KEEP],
                               max_rows=RGB_TIP + 1)
                full = np.full((RGB_TIP + 1, len(KEEP)), np.nan)
                full[:len(a)] = a
                rows.append((mass, full))
        rows.sort(key=lambda r: r[0])
        np.savez_compressed(cache, mass=np.array([r[0] for r in rows]),
                            cube=np.array([r[1] for r in rows]))

    def at_phase(self, eep: int, column: str) -> np.ndarray:
        """One column at one phase for every track mass."""
        return self.cube[:, eep, self.col[column]]

    def lifetime(self) -> np.ndarray:
        """Years from the zero-age main sequence to the end of core hydrogen burning."""
        return self.at_phase(TAMS, "star_age") - self.at_phase(ZAMS, "star_age")

    def track(self, mass: float, first: int = ZAMS, last: int = RGB_TIP) -> dict[str, np.ndarray]:
        """A track for any mass, interpolated in log(mass) between the two neighbours."""
        i = int(np.clip(np.searchsorted(self.mass, mass) - 1, 0, self.mass.size - 2))
        w = np.log(mass / self.mass[i]) / np.log(self.mass[i + 1] / self.mass[i])
        a, b = self.cube[i, first:last + 1], self.cube[i + 1, first:last + 1]
        out = {k: (1 - w) * a[:, c] + w * b[:, c] for k, c in self.col.items()}
        out["star_age"] = np.exp((1 - w) * np.log(a[:, 0]) + w * np.log(b[:, 0]))
        return out

    def isochrone(self, age: float, first: int = ZAMS, last: int = RGB_TIP) -> dict[str, np.ndarray]:
        """All stars of one age (years). At each phase, find the mass that reaches it at this age."""
        lt = np.log(self.cube[:, :, 0])
        x = np.log(self.mass)
        out = {k: [] for k in ("mass", *KEEP[1:])}
        for e in range(first, last + 1):
            t = lt[:, e]
            ok = np.isfinite(t)
            # heavier stars are faster: along the mass axis the age at fixed phase falls
            for i in np.flatnonzero(ok[:-1] & ok[1:] & ((t[:-1] - np.log(age)) * (t[1:] - np.log(age)) <= 0)):
                if t[i] == t[i + 1]:
                    continue
                w = (np.log(age) - t[i]) / (t[i + 1] - t[i])
                out["mass"].append(np.exp((1 - w) * x[i] + w * x[i + 1]))
                for k in KEEP[1:]:
                    c = self.col[k]
                    out[k].append((1 - w) * self.cube[i, e, c] + w * self.cube[i + 1, e, c])
                break
        a = {k: np.array(v) for k, v in out.items()}
        # stars too light to have reached the main sequence's start are missing above; stars that
        # hardly age sit at the low-mass end: continue there with the age itself
        o = np.argsort(a["mass"], kind="stable")
        return {k: v[o] for k, v in a.items()}

    def main_sequence_at(self, age: float, masses: np.ndarray, column: str) -> np.ndarray:
        """Value of ``column`` for main-sequence stars of the given masses and age (nan if the star
        has left the main sequence or not yet reached it)."""
        out = np.full(np.size(masses), np.nan)
        for j, m in enumerate(np.atleast_1d(masses)):
            if not self.mass[0] <= m <= self.mass[-1]:
                continue
            tr = self.track(float(m), 0, TAMS)
            if tr["star_age"][ZAMS] <= age <= tr["star_age"][-1]:
                out[j] = np.interp(np.log(age), np.log(tr["star_age"]), tr[column])
        return out

    def ms_band(self, column: str = "log_R") -> tuple[np.ndarray, np.ndarray]:
        """Lowest and highest value of ``column`` between ZAMS and TAMS for every track mass."""
        c = self.cube[:, ZAMS:TAMS + 1, self.col[column]]
        return np.nanmin(c, axis=1), np.nanmax(c, axis=1)


@lru_cache(maxsize=None)
def mist(grid: str = "solar") -> Mist:
    return Mist(grid)


@lru_cache(maxsize=None)
def bhac15() -> np.ndarray:
    """Columns: mass, log10 age (yr), log Teff, log L, log g, log R (IAU nominal Sun)."""
    rows = []
    for ln in (cfg.RAW_DIR / "models" / "bhac15" / "BHAC15_tracks+structure").read_text().splitlines():
        p = ln.split()
        if ln.startswith("!") or len(p) < 13:
            continue
        try:
            v = [float(x) for x in p]
        except ValueError:
            continue
        rows.append((v[0], v[1], np.log10(v[2]), v[3] + np.log10(LS_BHAC), v[4],
                     np.log10(v[5] * RS_BHAC)))
    return np.array(rows)


def bhac_isochrone(age: float) -> np.ndarray:
    """Mass, log Teff, log L, log g, log R at one age (years)."""
    a = bhac15()
    out = []
    for m in np.unique(a[:, 0]):
        t = a[a[:, 0] == m]
        t = t[np.argsort(t[:, 1])]
        if t[0, 1] <= np.log10(age) <= t[-1, 1] + 1e-6:
            out.append([m] + [np.interp(np.log10(age), t[:, 1], t[:, c]) for c in (2, 3, 4, 5)])
    return np.array(out)


if __name__ == "__main__":
    for g in GRIDS:
        m = mist(g)
        tr = m.track(1.0)
        i = np.argmin(abs(tr["star_age"] - 4.57e9))
        print(f"{g:11s} {m.mass.size} tracks {m.mass[0]}-{m.mass[-1]} Msun; 1 Msun: main sequence "
              f"{(tr['star_age'][TAMS - ZAMS] - tr['star_age'][0]) / 1e9:.2f} Gyr; at 4.57 Gyr "
              f"L = {10 ** tr['log_L'][i]:.3f}, R = {10 ** tr['log_R'][i]:.3f}, Teff = {10 ** tr['log_Teff'][i]:.0f}")
        lt = m.lifetime()
        for q in (0.2, 0.5, 0.8, 1, 2, 5, 10, 20):
            print(f"   {q:5.1f} Msun: {np.exp(np.interp(np.log(q), np.log(m.mass), np.log(lt))) / 1e9:10.4f} Gyr", end="")
        print()
    b = bhac_isochrone(5e9)
    print("BHAC15 5 Gyr:", np.round(b[::4], 3).tolist())
