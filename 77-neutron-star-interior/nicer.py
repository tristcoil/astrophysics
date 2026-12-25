"""NICER mass-radius posteriors: loading, checking, and turning them into likelihoods.

NICER times the X-ray pulses from hot spots on millisecond pulsars. Light
bending and Doppler boosting shape the pulse, and both depend on the star's
compactness M/R and its radius, so fitting the pulse profile gives a joint
posterior for M and R. Two teams fit the same data with independent codes and
hot-spot models: X-PSI (Riley, Watts, Salmi, Vinciguerra, Choudhury, ...)
and Illinois-Maryland (Miller, Lamb, Dittmann, ...). Both publish their
posterior samples, which is what we read here.

For the equation-of-state inference each posterior is smoothed into a density
p(M, R) with a Gaussian kernel density estimate (KDE) on a grid. Because the
teams' priors are (close to) flat in M and R over the region that matters,
that density is proportional to the likelihood of the X-ray data, and the
likelihood of an equation of state is the density integrated along its
mass-radius curve.
"""

from __future__ import annotations

import io
import tarfile
import zipfile
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from numba import njit
from scipy.signal import fftconvolve

import config as cfg

CACHE_DIR = cfg.EXTRACT_DIR / "nicer"
#: Samples whose weight is below this fraction of the largest are dropped
#: (MultiNest's early dead points carry weights ~1e-99).
MIN_REL_WEIGHT = 1e-10
#: KDE grid size per source, and how many bandwidths the grid extends past the samples.
GRID_N = 400
GRID_PAD = 5.0


# --- reading ------------------------------------------------------------------------

def _read_text(raw: bytes | str) -> np.ndarray:
    return pd.read_csv(io.BytesIO(raw) if isinstance(raw, bytes) else raw, sep=r"\s+",
                       comment="#", header=None, engine="c").to_numpy(dtype=float)


def _load_raw(src: dict) -> np.ndarray:
    path, member = src["file"]
    full = cfg.RAW_DIR / path
    if member is None:
        return _read_text(str(full))
    if full.suffix == ".zip":
        with zipfile.ZipFile(full) as z:
            return _read_text(z.read(member))
    with tarfile.open(full) as tf:
        return _read_text(tf.extractfile(member).read())


def load_samples(src: dict) -> dict:
    """Mass (Msun), radius (km) and normalised weights, cached as .npz."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cache = CACHE_DIR / f"{src['key']}.npz"
    if cache.exists():
        d = np.load(cache)
        return dict(m=d["m"], r=d["r"], w=d["w"])
    arr = _load_raw(src)
    col = {name: i for i, name in enumerate(src["cols"])}
    m = arr[:, col["m"]]
    r = arr[:, col["r"]]
    w = arr[:, col["w"]] if "w" in col else np.ones(len(m))
    keep = (w > MIN_REL_WEIGHT * w.max()) & np.isfinite(m) & np.isfinite(r)
    m, r, w = m[keep], r[keep], w[keep] / w[keep].sum()
    np.savez_compressed(cache, m=m, r=r, w=w)
    return dict(m=m, r=r, w=w)


def weighted_quantile(x, w, q):
    order = np.argsort(x)
    cw = np.cumsum(w[order])
    cw /= cw[-1]
    return np.interp(q, cw - 0.5 * w[order] / w.sum(), x[order])


def summary(m, r, w) -> dict:
    out = {}
    for name, x in (("m", m), ("r", r)):
        lo, med, hi = weighted_quantile(x, w, [0.15865, 0.5, 0.84135])
        out[name] = (float(med), float(hi - med), float(med - lo))
    out["n_eff"] = float(1.0 / np.sum(w**2))
    out["n"] = int(len(w))
    return out


# --- kernel density estimate on a grid ----------------------------------------------------

@njit(cache=True)
def _bilinear(m, r, m0, dm, r0, dr, grid):
    nm, nr = grid.shape
    out = np.zeros(m.size)
    for k in range(m.size):
        x = (m[k] - m0) / dm
        y = (r[k] - r0) / dr
        if x < 0.0 or y < 0.0 or x > nm - 1 or y > nr - 1:
            continue
        i = min(int(x), nm - 2)
        j = min(int(y), nr - 2)
        fx = x - i
        fy = y - j
        out[k] = ((1 - fx) * (1 - fy) * grid[i, j] + fx * (1 - fy) * grid[i + 1, j]
                  + (1 - fx) * fy * grid[i, j + 1] + fx * fy * grid[i + 1, j + 1])
    return out


@dataclass
class KDE:
    """Gaussian KDE of a weighted 2-D sample, tabulated on a regular grid.

    Bandwidth: Scott's rule with the full (weighted) covariance, using the
    effective sample size (sum w)^2 / sum w^2. The density is computed by
    binning the samples (linear binning) and convolving with the kernel
    with an FFT, which is exact up to the grid spacing.
    """

    m_axis: np.ndarray
    r_axis: np.ndarray
    pdf_grid: np.ndarray  # normalised: sum * dm * dr = 1
    bandwidth: np.ndarray  # kernel covariance
    meta: dict = field(default_factory=dict)

    @classmethod
    def fit(cls, m, r, w, n: int = GRID_N, pad: float = GRID_PAD, factor: float = 1.0):
        x = np.vstack([m, r])
        cov = np.cov(x, aweights=w)
        n_eff = 1.0 / np.sum(w**2)
        scott = n_eff ** (-1.0 / 6.0) * factor
        bw = cov * scott**2
        sm, sr = np.sqrt(np.diag(bw))
        lo_m, hi_m = weighted_quantile(m, w, [1e-4, 1 - 1e-4])
        lo_r, hi_r = weighted_quantile(r, w, [1e-4, 1 - 1e-4])
        m_axis = np.linspace(lo_m - pad * sm, hi_m + pad * sm, n)
        r_axis = np.linspace(lo_r - pad * sr, hi_r + pad * sr, n)
        dm, dr = m_axis[1] - m_axis[0], r_axis[1] - r_axis[0]
        # linear binning
        fx = (m - m_axis[0]) / dm
        fy = (r - r_axis[0]) / dr
        ok = (fx >= 0) & (fx < n - 1) & (fy >= 0) & (fy < n - 1)
        fx, fy, ww = fx[ok], fy[ok], w[ok]
        i, j = fx.astype(int), fy.astype(int)
        ax, ay = fx - i, fy - j
        hist = np.zeros((n, n))
        np.add.at(hist, (i, j), ww * (1 - ax) * (1 - ay))
        np.add.at(hist, (i + 1, j), ww * ax * (1 - ay))
        np.add.at(hist, (i, j + 1), ww * (1 - ax) * ay)
        np.add.at(hist, (i + 1, j + 1), ww * ax * ay)
        # kernel on the grid (to 5 sigma along each axis)
        km = int(np.ceil(5 * sm / dm))
        kr = int(np.ceil(5 * sr / dr))
        gx = np.arange(-km, km + 1) * dm
        gy = np.arange(-kr, kr + 1) * dr
        X, Y = np.meshgrid(gx, gy, indexing="ij")
        inv = np.linalg.inv(bw)
        ker = np.exp(-0.5 * (inv[0, 0] * X**2 + 2 * inv[0, 1] * X * Y + inv[1, 1] * Y**2))
        ker /= ker.sum()
        dens = fftconvolve(hist, ker, mode="same")
        dens = np.clip(dens, 0.0, None)
        dens /= dens.sum() * dm * dr
        return cls(m_axis=m_axis, r_axis=r_axis, pdf_grid=dens, bandwidth=bw,
                   meta=dict(n_eff=n_eff, scott=scott))

    def pdf(self, m, r):
        m = np.atleast_1d(np.asarray(m, dtype=float))
        r = np.atleast_1d(np.asarray(r, dtype=float))
        m, r = np.broadcast_arrays(m, r)
        dm = self.m_axis[1] - self.m_axis[0]
        dr = self.r_axis[1] - self.r_axis[0]
        out = _bilinear(m.ravel().copy(), r.ravel().copy(), self.m_axis[0], dm,
                        self.r_axis[0], dr, self.pdf_grid)
        return out.reshape(m.shape)

    def hpd_levels(self, probs=(0.683, 0.954)):
        """Density thresholds enclosing the given probabilities (for contours)."""
        dm = self.m_axis[1] - self.m_axis[0]
        dr = self.r_axis[1] - self.r_axis[0]
        flat = np.sort(self.pdf_grid.ravel())[::-1]
        cum = np.cumsum(flat) * dm * dr
        return [float(flat[min(np.searchsorted(cum, p), flat.size - 1)]) for p in probs]

    def mass_inside(self, poly_r, poly_m) -> float:
        """Probability inside a closed (R, M) polygon, e.g. a published contour."""
        from matplotlib.path import Path as MPath
        M, R = np.meshgrid(self.m_axis, self.r_axis, indexing="ij")
        inside = MPath(np.column_stack([poly_r, poly_m])).contains_points(
            np.column_stack([R.ravel(), M.ravel()])).reshape(M.shape)
        dm = self.m_axis[1] - self.m_axis[0]
        dr = self.r_axis[1] - self.r_axis[0]
        return float(self.pdf_grid[inside].sum() * dm * dr)


# --- the catalogue of posteriors ------------------------------------------------------------

@dataclass
class Posterior:
    src: dict
    m: np.ndarray
    r: np.ndarray
    w: np.ndarray
    kde: KDE

    @property
    def key(self):
        return self.src["key"]

    def summary(self):
        return summary(self.m, self.r, self.w)


_CACHE: dict[str, Posterior] = {}


def source(key: str) -> dict:
    for s in cfg.NICER_SOURCES:
        if s["key"] == key:
            return s
    raise KeyError(key)


def posterior(key: str) -> Posterior:
    if key not in _CACHE:
        src = source(key)
        d = load_samples(src)
        _CACHE[key] = Posterior(src=src, kde=KDE.fit(d["m"], d["r"], d["w"]), **d)
    return _CACHE[key]


def published_check() -> pd.DataFrame:
    """Our medians and 68% intervals from the samples vs the papers'."""
    rows = []
    for src in cfg.NICER_SOURCES:
        post = posterior(src["key"])
        s = post.summary()
        pub = src["published"]
        row = dict(key=src["key"], psr=src["psr"], team=src["team"], paper=src["paper"],
                   model=src["model"], n=s["n"], n_eff=round(s["n_eff"]))
        for q in ("r", "m"):
            row[f"{q}_med"], row[f"{q}_plus"], row[f"{q}_minus"] = s[q]
            row[f"{q}_pub_med"], row[f"{q}_pub_plus"], row[f"{q}_pub_minus"] = pub[q]
            row[f"{q}_dmed"] = s[q][0] - pub[q][0]
        rows.append(row)
    return pd.DataFrame(rows)


#: Published 68% contours (R, M columns) used to check our KDEs.
PUBLISHED_CONTOURS = {
    "J0030_kini26": ("nicer/J0030_kini2026/contours_PDTU_MR_68.txt", None, ("r", "m")),
    "J0740_salmi24": ("nicer/J0740_salmi2024/mr_samples_and_contours.tar.gz",
                      "mr_samples_and_contours/J0740_gamma_NxX_lp40k_se001_contour_radius_mass_683.txt",
                      ("r", "m")),
    "J0437_stammler26": ("nicer/J0437_stammler2026/J0437_MR_headline_samples_and_contours.tar.gz",
                         "J0437_MR_headline_samples_and_contours/J0437_CI68.txt", ("r", "m")),
    "J0614_mauviard25": ("nicer/J0614_mauviard2025/Headline_Contours_and_Samples.tar.gz",
                         "Headline_Contours_and_Samples/contours/J0614_STPDT_68.txt", ("r", "m")),
    "J1614_mauviard26": ("nicer/J1614_mauviard2026/MR_samples_and_contours_J1614.tar.gz",
                         "J1614_STU_68.txt", ("r", "m")),
    "J0030_riley19": ("nicer/J0030_riley2019/A_NICER_VIEW_OF_PSR_J0030p0451.tar.gz",
                      "A_NICER_VIEW_OF_PSR_J0030p0451/ST_PST/M_R_contour_68.txt", ("r", "m")),
}


def load_contour(key: str) -> np.ndarray:
    path, member, cols = PUBLISHED_CONTOURS[key]
    arr = _load_raw(dict(file=(path, member)))
    return arr[:, [cols.index("r"), cols.index("m")]]


if __name__ == "__main__":
    pd.set_option("display.width", 220)
    df = published_check()
    show = ["key", "n_eff", "r_med", "r_pub_med", "r_plus", "r_pub_plus", "r_minus",
            "r_pub_minus", "m_med", "m_pub_med", "m_plus", "m_pub_plus", "m_minus", "m_pub_minus"]
    print(df[show].round(3).to_string(index=False))
    df.to_csv(cfg.DERIVED_DIR / "nicer_published_check.csv", index=False, float_format="%.5g")
