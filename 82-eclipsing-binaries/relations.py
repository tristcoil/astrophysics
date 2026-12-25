"""What hundreds of weighed stars say: mass-luminosity, mass-radius, lifetimes, swollen dwarfs.

Everything here uses DEBCat (Southworth 2015): detached, double-lined eclipsing binaries
whose masses and radii are known to about 2%, measured without any stellar model.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as cfg  # before numpy: it sets one BLAS thread per process
import numpy as np

import literature as lit
import models


@dataclass
class Stars:
    """One row per star (two per system). Logs are base 10, solar units."""
    system: np.ndarray
    comp: np.ndarray          # 1 or 2
    sp: np.ndarray            # spectral type as catalogued
    period: np.ndarray
    logM: np.ndarray
    logMe: np.ndarray
    logR: np.ndarray
    logRe: np.ndarray
    logT: np.ndarray
    logTe: np.ndarray
    logL: np.ndarray
    logLe: np.ndarray
    logg: np.ndarray
    feh: np.ndarray           # nan where unknown
    fehe: np.ndarray

    @property
    def n(self) -> int:
        return self.logM.size

    def __getitem__(self, m) -> "Stars":
        return Stars(*[getattr(self, f)[m] for f in self.__dataclass_fields__])


def debcat() -> Stars:
    rows = []
    for ln in (cfg.RAW_DIR / "debcat" / "debs.dat").read_text().splitlines():
        if ln.startswith("#") or not ln.strip():
            continue
        p = ln.split()
        v = [float(x) if x.lstrip("+-").replace(".", "", 1).isdigit() else np.nan for x in p[3:]]
        v = [np.nan if x <= -9.9 else x for x in v]
        # Pday Vmag BmV logM1 e logM2 e logR1 e logR2 e logg1 e logg2 e logT1 e logT2 e logL1 e logL2 e MoH e
        for c in (0, 1):
            g = lambda i: v[i + 2 * c]
            rows.append((p[0].replace("_", " "), c + 1, p[1 + c].replace("_", " "), v[0], g(3), g(4), g(7),
                         g(8), g(15), g(16), g(19), g(20), g(11), v[23], v[24]))
    cols = list(zip(*rows))
    return Stars(np.array(cols[0]), np.array(cols[1]), np.array(cols[2]),
                 *[np.array(c, float) for c in cols[3:]])


def luminosity(s: Stars) -> tuple[np.ndarray, np.ndarray]:
    """log L from radius and temperature (Stefan-Boltzmann), with its error."""
    return (2 * s.logR + 4 * (s.logT - np.log10(cfg.TEFF_SUN)), np.hypot(2 * s.logRe, 4 * s.logTe))


OLDEST = 1.35e10                  # years: no star can be older than the Universe
METAL_POOR = -0.5                 # below this [M/H]: old halo, thick-disc and globular-cluster stars


def main_sequence(s: Stars, low: float = 0.10, high: float = 0.03) -> np.ndarray:
    """True for stars that still burn hydrogen in their cores, judged by radius alone: between
    the model radius at the start of the main sequence and the largest one a star of that mass
    reaches there within 13.5 billion years (MIST, [Fe/H] = 0 and -0.25, whichever is wider),
    with a margin of ``low``/``high`` in log R.

    Red dwarfs (below 0.8 solar masses) hardly change in that time; real ones are a few percent
    larger than the models, so their limit is 25% above the 5-Gyr model. Anything larger is
    still contracting from its birth cloud."""
    lo, hi = np.full(s.n, np.inf), np.full(s.n, -np.inf)
    for g in ("solar", "metal-poor"):
        m = models.mist(g)
        r = m.cube[:, models.ZAMS:models.TAMS + 1, m.col["log_R"]]
        young = m.cube[:, models.ZAMS:models.TAMS + 1, 0] <= OLDEST
        top = np.nanmax(np.where(young, r, -np.inf), axis=1)
        x = np.log10(m.mass)
        lo = np.minimum(lo, np.interp(s.logM, x, np.nanmin(r, axis=1)))
        hi = np.maximum(hi, np.interp(s.logM, x, top))
    out = (s.logR > lo - low) & (s.logR < hi + high)
    red = s.logM < np.log10(0.8)
    out[red] = s.logR[red] < model_radius(10 ** s.logM[red]) + np.log10(1.25)
    return out


def model_radius(mass: np.ndarray, age: float = 5e9, which: str = "mist") -> np.ndarray:
    """log R of a 5-Gyr-old main-sequence star; below 0.8 solar masses age hardly matters."""
    mass = np.atleast_1d(mass)
    if which == "mist":
        return models.mist("solar").main_sequence_at(age, mass, "log_R")
    b = models.bhac_isochrone(age)
    return np.interp(np.log(mass), np.log(b[:, 0]), b[:, 4], left=np.nan, right=np.nan)


# --- Mass-luminosity ----------------------------------------------------------------------------

BREAKS = [0.179, 0.45, 0.72, 1.05, 2.40, 7.0, 31.0]          # Eker et al. 2018


def line_fit(x, y, clip: float = 3.0, n_boot: int = 2000, seed: int = 9) -> dict:
    """Least-squares line y = a x + b, outliers beyond ``clip`` sigma removed, errors from
    resampling the stars. Their measurement errors are much smaller than their real spread
    (different ages and compositions), so all stars count alike."""
    use = np.ones(x.size, bool)
    for _ in range(20):
        a, b = np.polyfit(x[use], y[use], 1)
        r = y - a * x - b
        new = np.abs(r) < clip * np.std(r[use], ddof=2)
        if np.array_equal(new, use):
            break
        use = new
    n, x, y = int(x.size), x[use], y[use]
    rng = np.random.default_rng(seed)
    i = rng.integers(0, x.size, (n_boot, x.size))
    X, Y = x[i], y[i]
    mx, my = X.mean(1), Y.mean(1)
    A = ((X - mx[:, None]) * (Y - my[:, None])).sum(1) / ((X - mx[:, None]) ** 2).sum(1)
    return dict(a=float(a), a_err=float(A.std()), b=float(b), b_err=float((my - A * mx).std()),
                scatter=float(np.std(y - a * x - b, ddof=2)), n=int(x.size), clipped=n - int(x.size))


def mass_luminosity(s: Stars) -> list[dict]:
    """Power law per mass range: log L = a log M + b. Near-solar composition only."""
    L = luminosity(s)[0]
    ok = main_sequence(s) & np.isfinite(L) & ~(s.feh < METAL_POOR)
    out = []
    for lo, hi in zip(BREAKS[:-1], BREAKS[1:]):
        m = ok & (s.logM > np.log10(lo)) & (s.logM <= np.log10(hi))
        out.append(dict(lo=lo, hi=hi, **line_fit(s.logM[m], L[m])))
    return out


def piecewise(table, logM: np.ndarray) -> np.ndarray:
    """log L from a table of (lo, hi, slope, err, zero, ...) rows."""
    M = 10 ** np.asarray(logM, float)
    out = np.full(M.shape, np.nan)
    for r in table:
        lo, hi, a, b = (r["lo"], r["hi"], r["a"], r["b"]) if isinstance(r, dict) else (r[0], r[1], r[2], r[4])
        k = (M > lo) & (M <= hi)
        out[k] = a * np.log10(M[k]) + b
    return out


def metal_poor_offset(s: Stars, table: list[dict]) -> dict:
    """How much brighter metal-poor main-sequence stars are than the others at the same mass."""
    L = luminosity(s)[0]
    m = main_sequence(s) & (s.feh < METAL_POOR) & np.isfinite(L) & (s.logM < np.log10(1.05))
    d = L[m] - piecewise(table, s.logM[m])
    return dict(n=int(m.sum()), median_dex=float(np.median(d)), factor=float(10 ** np.median(d)),
                systems=sorted(set(s.system[m].tolist())))


# --- Lifetimes ------------------------------------------------------------------------------------

#: Energy released per gram of hydrogen turned into helium: 0.71% of its rest mass, less ~2%
#: carried away by neutrinos (pp chain).
Q_H = 0.0071 * 0.98 * cfg.C_LIGHT ** 2 * 1.98841e30          # J per solar mass of hydrogen
YEAR = cfg.YEAR


def lifetimes(grid: str = "solar") -> dict:
    """Main-sequence lifetime of every MIST track; the share of the star's hydrogen it burns in that
    time; and its mean brightness there against the starting one.

    ``exhausted`` is False for the red dwarfs whose tracks stop with 1% hydrogen left in the centre
    (0.6 solar masses and below). At 0.7 solar masses the last percent takes another 11% of the
    life, so a slope measured across that limit would mix two definitions of "end"."""
    m = models.mist(grid)
    keep = (m.mass >= 0.1) & (m.mass <= 40)
    X = m.cube[keep, 0, m.col["center_h1"]]             # hydrogen share of the newborn star
    t = m.cube[keep, models.ZAMS:models.TAMS + 1, 0]
    L = 10 ** m.cube[keep, models.ZAMS:models.TAMS + 1, m.col["log_L"]]
    E = np.trapezoid(L, t, axis=1) * cfg.L_SUN * YEAR
    M = m.mass[keep]
    life = t[:, -1] - t[:, 0]
    return dict(mass=M, life=life, burnt=E / (Q_H * X * M), L_zams=L[:, 0], L_mean=np.trapezoid(L, t, axis=1) / life,
                L_tams=L[:, -1], exhausted=m.cube[keep, models.TAMS, m.col["center_h1"]] < 1e-6)


def local_slope(x, y, lo, hi) -> float:
    m = (x >= lo) & (x <= hi)
    return float(np.polyfit(np.log10(x[m]), np.log10(y[m]), 1)[0])


def fuel_clock(s: Stars, table: list[dict]) -> dict:
    """t = 10 Gyr x (M / L): what each weighed star says about its own lifetime if every star
    burned the same share of its mass at its present brightness."""
    L = luminosity(s)[0]
    ok = main_sequence(s) & np.isfinite(L)
    return dict(logM=s.logM[ok], log_t=10.0 + s.logM[ok] - L[ok], poor=s.feh[ok] < METAL_POOR)


def turnoff_mass(age: float, grid: str = "solar") -> float:
    """Mass of the stars that are just finishing the main sequence at ``age`` (years)."""
    q = models.mist(grid)
    t = q.at_phase(models.TAMS, "star_age")
    o = np.argsort(t)
    return float(np.exp(np.interp(np.log(age), np.log(t[o]), np.log(q.mass[o]))))


# --- Red dwarfs that are too large ---------------------------------------------------------------------

def inflation(s: Stars, m_max: float = 0.8) -> dict:
    """R(observed)/R(model) - 1 for main-sequence stars below ``m_max``, both model sets."""
    ms = main_sequence(s) & (s.logM < np.log10(m_max))
    q = s[ms]
    M = 10 ** q.logM
    out = dict(system=q.system, comp=q.comp, mass=M, period=q.period, feh=q.feh,
               err=np.hypot(q.logRe, 0.9 * q.logMe) * np.log(10))
    for w in ("mist", "bhac"):
        out[w] = 10 ** (q.logR - model_radius(M, which=w)) - 1
    return out


def spearman(x, y, system, n: int = 20000, seed: int = 5) -> tuple[float, float]:
    """Rank correlation of y with x, and the chance of one at least as strong if they were unrelated.
    Both stars of a system share x (the period), so whole systems are shuffled, not single stars."""
    from scipy.stats import rankdata

    ok = np.isfinite(x) & np.isfinite(y)
    x, b = x[ok], rankdata(y[ok])
    _, first, idx = np.unique(system[ok], return_index=True, return_inverse=True)
    r = np.corrcoef(rankdata(x), b)[0, 1]
    rng = np.random.default_rng(seed)
    q = np.array([np.corrcoef(rankdata(x[first][rng.permutation(first.size)][idx]), b)[0, 1] for _ in range(n)])
    return float(r), float((np.sum(np.abs(q) >= abs(r)) + 1) / (n + 1))


def star_ages(M: tuple, R: tuple, feh: float) -> dict:
    """Age of each star of AI Phe from its mass and radius: when a MIST track of that mass reaches
    that radius. Interpolated in [Fe/H] between -0.25 and 0."""
    out = {}
    for i, (m, r) in enumerate(zip(M, R), 1):
        ages = {}
        for g in ("metal-poor", "solar"):
            tr = models.mist(g).track(m, models.ZAMS, models.RGB_TIP)
            lr = tr["log_R"]
            # first crossing of the radius that lasts: past it the star keeps growing overall
            k = np.flatnonzero((lr[:-1] < np.log10(r)) & (lr[1:] >= np.log10(r)))
            ages[g] = [float(tr["star_age"][j] + (np.log10(r) - lr[j]) / (lr[j + 1] - lr[j])
                             * (tr["star_age"][j + 1] - tr["star_age"][j])) for j in k]
        w = (feh + 0.25) / 0.25
        a, b = ages["metal-poor"][-1], ages["solar"][-1]
        out[f"star{i}"] = float(np.exp((1 - w) * np.log(a) + w * np.log(b)))
        out[f"star{i}_grid"] = {"metal-poor": a, "solar": b, "crossings": [len(ages["metal-poor"]), len(ages["solar"])]}
    return out


if __name__ == "__main__":
    s = debcat()
    L, Le = luminosity(s)
    d = s.logL - L
    print(f"{s.n} stars in {s.n // 2} systems; masses {10 ** np.nanmin(s.logM):.3f}-{10 ** np.nanmax(s.logM):.1f}; "
          f"[M/H] known for {np.isfinite(s.feh).sum()} stars; log L missing {np.isnan(s.logL).sum()}, "
          f"catalogue minus ours: median {np.nanmedian(d):+.4f}, largest {np.nanmax(np.abs(d)):.3f}")
    print("median errors: M %.2f%%, R %.2f%%" % (np.nanmedian(s.logMe) * 230.3, np.nanmedian(s.logRe) * 230.3))
    ms = main_sequence(s)
    print(f"main sequence: {ms.sum()} of {s.n}; metal-poor among them {np.sum(ms & (s.feh < METAL_POOR))}")
    tab = mass_luminosity(s)
    for r, e in zip(tab, lit.EKER18_MLR):
        print(f"  {r['lo']:5.2f}-{r['hi']:5.2f}: slope {r['a']:.3f} +- {r['a_err']:.3f} (Eker 2018 {e[2]:.3f} +- {e[3]:.3f}), "
              f"zero {r['b']:+.3f} ({e[4]:+.3f}), scatter {r['scatter']:.3f} ({e[6]:.3f}), n {r['n']} ({e[7]}), clipped {r['clipped']}")
    print("metal-poor:", metal_poor_offset(s, tab))
    f = lifetimes()
    for lo, hi in ((0.1, 0.6), (0.65, 1), (1, 2), (2, 5), (5, 10), (10, 30), (1, 10), (1, 30), (0.8, 8)):
        print(f"  lifetime ~ M^{local_slope(f['mass'], f['life'], lo, hi):.2f} for {lo}-{hi} Msun")
    for q in (0.1, 0.2, 0.3, 0.5, 0.6, 0.65, 0.8, 1, 1.2, 1.5, 2, 3, 5, 10, 20, 30):
        i = np.argmin(abs(f["mass"] - q))
        print(f"   {f['mass'][i]:5.2f} Msun: life {f['life'][i] / 1e9:9.4f} Gyr, burnt {100 * f['burnt'][i]:.1f}%, 10 Gyr M/L(ZAMS) "
              f"{10 * f['mass'][i] / f['L_zams'][i]:.4f}, L TAMS/ZAMS {f['L_tams'][i] / f['L_zams'][i]:.2f}")
    print("  turnoff masses:", {a: round(turnoff_mass(a), 2) for a in (1.1e8, 6.5e8, 4e9, 1.2e10)})
    q = inflation(s)
    for w in ("mist", "bhac"):
        g = np.isfinite(q[w])
        for lo, hi in ((0.1, 0.8), (0.1, 0.35), (0.35, 0.6), (0.6, 0.8)):
            k = g & (q["mass"] >= lo) & (q["mass"] < hi)
            print(f"  {w} {lo}-{hi}: n {k.sum()} median {100 * np.median(q[w][k]):+.1f}% mean {100 * q[w][k].mean():+.1f}% "
                  f"+- {100 * q[w][k].std(ddof=1) / np.sqrt(k.sum()):.1f} sd {100 * q[w][k].std(ddof=1):.1f}%; larger than model: {np.mean(q[w][k] > 0):.2f}")
        for nm, x, who in (("period", q["period"], q["system"]), ("[M/H]", q["feh"], q["system"]),
                           ("mass", q["mass"], np.arange(q["mass"].size))):
            print(f"     against {nm}: rank correlation %+.2f, chance %.5f" % spearman(x, q[w], who))
        k = q["period"] < 3
        print(f"     P < 3 d: median {100 * np.nanmedian(q[w][k]):+.1f}% (n {k.sum()}), longer {100 * np.nanmedian(q[w][~k]):+.1f}% (n {(~k).sum()})")
    print("AI Phe ages:", star_ages((1.1942, 1.2446), (1.8015, 2.9329), -0.12))
