"""Measure a redshift from the Lyman break in a NIRSpec prism spectrum.

Model, observed frame:

    f_nu(lambda) = A (lambda / lambda_1500)^(beta + 2)          (UV continuum)
                   x T_IGM(lambda; z)                             (Inoue et al. 2014)
                   x [T_wing(lambda; z, x_HI = 1, z_end)]         (neutral IGM, optional)
                   x [T_DLA(lambda; z, N_HI)]                     (local absorber, optional)

smoothed by the prism's line-spread function: a Gaussian of FWHM lambda / (k R),
with R(lambda) from the JDox dispersion table (uniformly lit shutter) and k a
nuisance factor for compact sources (1.0, 1.3 or 1.6; arXiv:2610.13492 finds
1.03-1.63), then averaged over each detector pixel.

Three fits per spectrum, because the answer depends on what absorbs the light:

* ``break``: the bare IGM, no damping. This is what a break redshift means.
* ``wing``: plus a fully neutral IGM from the galaxy down to z_end = 6 (a
  galaxy at z > 10 sits deep inside the epoch of reionization).
* ``dla``: the bare IGM plus a damped absorber at the galaxy's redshift with
  free N_HI (an ionized bubble around the galaxy, dense gas inside it).
* ``wing+dla``: both.

All fits of one spectrum use the same pixels: the window runs from 0.85 x the
Lyman-alpha wavelength to rest-frame 2600 A at the reference redshift, so the
chi-square values of different models can be compared directly.

A is solved linearly; z, beta, N_HI and k are gridded, so the chi-square
surfaces are exact and profile likelihoods give the errors. Emission lines that
would bias the continuum (Lyman-alpha, N IV], C IV, He II, O III], C III]) are
masked over +-2 resolution elements.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402
import igm  # noqa: E402
from cosmology import COSMO  # noqa: E402

UV_LINES_A = {"Lya": 1215.67, "NIV]": 1487.0, "CIV": 1549.5, "HeII": 1640.4,
              "OIII]": 1663.5, "NIII]": 1750.0, "CIII]": 1907.7}
REST_FIT_RANGE_A = (1050.0, 2600.0)
K_GRID = (1.0, 1.3, 1.6)
BETA_GRID = np.round(np.arange(-3.4, -0.79, 0.1), 2)


@lru_cache(maxsize=4)
def prism_resolution():
    from astropy.io import fits
    path = C.RAW_DIR / "nirspec" / "jwst_nirspec_prism_disp.fits"
    with fits.open(path) as f:
        d = f[1].data
        return np.asarray(d["WAVELENGTH"], float), np.asarray(d["R"], float)


def lsf_matrix(wave_pix: np.ndarray, fine: np.ndarray, k: float) -> np.ndarray:
    """Rows: pixels; columns: fine grid. Gaussian LSF convolved with the pixel box."""
    wr, rr = prism_resolution()
    fwhm = wave_pix / (k * np.interp(wave_pix, wr, rr))
    sig = fwhm / 2.3548
    edges = np.concatenate([[wave_pix[0] - 0.5 * (wave_pix[1] - wave_pix[0])],
                            0.5 * (wave_pix[1:] + wave_pix[:-1]),
                            [wave_pix[-1] + 0.5 * (wave_pix[-1] - wave_pix[-2])]])
    lo, hi = edges[:-1], edges[1:]
    from scipy.special import erf
    # Fraction of a fine-grid delta at x landing in pixel [lo, hi] after Gaussian blur.
    x = fine[None, :]
    s = np.sqrt(2.0) * sig[:, None]
    m = 0.5 * (erf((hi[:, None] - x) / s) - erf((lo[:, None] - x) / s))
    dx = np.gradient(fine)[None, :]
    w = m * dx
    w /= (hi - lo)[:, None]                 # pixel average of the blurred spectrum
    return w


@dataclass
class BreakFit:
    model: str
    z_grid: np.ndarray
    chi2_z: np.ndarray              # profile over beta, k (and N_HI)
    z_best: float
    z_lo: float
    z_hi: float
    beta: float
    k: float
    log_nhi: float
    chi2_min: float
    n_pix: int
    best_model: np.ndarray = field(repr=False, default=None)
    wave: np.ndarray = field(repr=False, default=None)


def _mask_lines(wave_um, z):
    """Mask the metal emission lines (+-2 resolution elements). Lyman-alpha itself is
    *not* masked: at the prism's R ~ 30-40 near 1.5 um that window is +-0.7 in z and
    would hide the break being measured. A strong Lyman-alpha emitter therefore biases
    its own fit (GS-z13-1-LA)."""
    keep = np.ones_like(wave_um, bool)
    wr, rr = prism_resolution()
    for name, lam0 in UV_LINES_A.items():
        if name == "Lya":
            continue
        lam = lam0 * (1 + z) / 1e4
        half = 2.0 * lam / np.interp(lam, wr, rr)
        keep &= np.abs(wave_um - lam) > half
    return keep


MODELS = ("break", "wing", "dla", "wing+dla")


def _transmission(fine_A, z, model, log_nhi, z_end):
    t = igm.inoue14(fine_A, z)
    if "wing" in model:
        t = t * igm.damping_wing(fine_A, z, COSMO, z_end=z_end)
    if "dla" in model and log_nhi is not None and np.isfinite(log_nhi):
        t = t * igm.dla(fine_A, z, log_nhi)
    return t


def fit_window(z_ref: float) -> tuple[float, float]:
    """Observed-frame fit window (micron) for a spectrum whose redshift is near z_ref."""
    return 0.85 * 1215.67 * (1 + z_ref) / 1e4, REST_FIT_RANGE_A[1] * (1 + z_ref) / 1e4


def fit(spec, z_center: float, *, model: str = "break", dz: float = 0.6, step: float = 0.002,
        nhi_grid=None, z_fixed: float | None = None, z_end: float = 6.0,
        k_grid=K_GRID, beta_grid=BETA_GRID) -> BreakFit:
    """Grid fit of one prism spectrum (a spectra.Spectrum in nJy)."""
    if model not in MODELS:
        raise ValueError(f"model must be one of {MODELS}")
    s = spec.cleaned()
    zs = np.array([z_fixed]) if z_fixed is not None else np.arange(z_center - dz,
                                                                   z_center + dz + step / 2, step)
    lo_um, hi_um = fit_window(z_center)
    sel = (s.wave_um > lo_um) & (s.wave_um < hi_um) & _mask_lines(s.wave_um, z_center)
    w, f, e = s.wave_um[sel], s.fnu_njy[sel], s.err_njy[sel]
    fine = np.arange(w.min() - 0.15, w.max() + 0.15, 0.0005)
    fine_A = fine * 1e4
    nhis = [None] if "dla" not in model else list(nhi_grid if nhi_grid is not None
                                                  else np.arange(20.0, 23.6, 0.1))
    mats = {k: lsf_matrix(w, fine, k) for k in k_grid}
    best = (np.inf, None)
    chi2_z = np.full(zs.size, np.inf)
    ivar = 1.0 / e ** 2
    beta_grid = np.asarray(beta_grid, float)
    # Power laws for every beta at once; the normalisation wavelength only rescales
    # the amplitude, which is solved linearly.
    P = (fine[:, None] / 2.0) ** (beta_grid[None, :] + 2.0)
    fw = f * ivar
    for iz, z in enumerate(zs):
        for nh in nhis:
            T = _transmission(fine_A, z, model, nh, z_end)
            cont = T[:, None] * P                                   # (n_fine, n_beta)
            for k, M in mats.items():
                mod = M @ cont                                      # (n_pix, n_beta)
                den = np.einsum("ij,i->j", mod * mod, ivar)
                num = mod.T @ fw
                with np.errstate(divide="ignore", invalid="ignore"):
                    amp = np.where(den > 0, num / den, 0.0)
                chi2 = np.einsum("ij,i->j", (f[:, None] - amp[None, :] * mod) ** 2, ivar)
                j = int(np.argmin(chi2))
                if chi2[j] < chi2_z[iz]:
                    chi2_z[iz] = chi2[j]
                if chi2[j] < best[0]:
                    best = (chi2[j], (z, nh, beta_grid[j], k, amp[j] * mod[:, j]))
    chi2_min, (zb, nhb, bb, kb, bestmod) = best
    if zs.size > 1:
        ok = chi2_z <= chi2_min + 1.0
        z_lo, z_hi = zs[ok].min(), zs[ok].max()
    else:
        z_lo = z_hi = zb
    return BreakFit(model, zs, chi2_z, float(zb), float(z_lo), float(z_hi), float(bb), float(kb),
                    float(nhb) if nhb is not None else float("nan"), float(chi2_min), int(w.size),
                    bestmod, w)


def nhi_profile(spec, z_fixed: float, *, wing: bool = False, z_end: float = 6.0,
                nhi_grid=None):
    """chi2 versus log N_HI with the redshift fixed (e.g. to an emission-line z)."""
    grid = np.arange(19.0, 23.8, 0.05) if nhi_grid is None else np.asarray(nhi_grid)
    model = "wing+dla" if wing else "dla"
    chi2 = []
    for nh in grid:
        r = fit(spec, z_fixed, model=model, z_fixed=z_fixed, nhi_grid=[nh], z_end=z_end)
        chi2.append(r.chi2_min)
    chi2 = np.array(chi2)
    i = int(np.argmin(chi2))
    ok = chi2 <= chi2[i] + 1.0
    return grid, chi2, float(grid[i]), float(grid[ok].min()), float(grid[ok].max())
