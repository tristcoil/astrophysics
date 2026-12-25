"""Emission-line fluxes and redshifts from NIRSpec spectra.

Each line (or blend of nearby lines: a doublet, a multiplet) is fitted alone,
in a window of +-3000 km/s:

    f_lambda = c0 + c1 (lambda - lambda_c) + A sum_k r_k G(lambda; lambda_k (1 + z), sigma)

with G a unit-area Gaussian averaged over each detector pixel and r_k fixed
relative strengths of the components (sum r_k = 1), so a blend has one flux A.
The amplitudes and the continuum are solved by weighted linear least squares;
the redshift and the width are gridded (5 km/s steps; sigma from 0.6x to 3x the
instrumental width, from the JDox resolving-power curve of each disperser). The
redshift error is the range where chi^2 is within 1 of its minimum.

Fixed ratios: C IV 2:1 and Mg II 2:1 (optically thin), O III] 1:2.5 (its
temperature-insensitive value), C III], [Ne IV] and [O II] 1:1 (all three are
density-sensitive, but at R ~ 1000 they are blended, so only the total is
measured and it hardly depends on the split), N III] 1750 as five equal
components (the multiplet spans 7 A, wider than the resolution element). N IV]
1483 and 1486 are resolved, so they keep separate amplitudes: their ratio
measures the electron density.

Two passes (``measure``): the strong lines are fitted with z free within +-600
km/s to find the systemic redshift; then every line is fitted within +-100
km/s of it (Lyman-alpha keeps +-800 km/s, because resonant scattering pushes it
redward). Rest wavelengths are in vacuum, as are NIRSpec's wavelengths.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402

C_KMS = 299792.458
C_ANGSTROM_S = 2.99792458e18

#: Line groups: name -> components (vacuum rest wavelength in A, relative strength;
#: strength None = free amplitude).
LINES: dict[str, tuple[tuple[float, float | None], ...]] = {
    "Lya": ((1215.670, 1.0),),
    "NIV]1483,1486": ((1483.321, None), (1486.496, None)),
    "CIV1548,1550": ((1548.187, 2.0), (1550.772, 1.0)),
    "HeII1640": ((1640.420, 1.0),),
    "OIII]1661,1666": ((1660.809, 1.0), (1666.150, 2.5)),
    "NIII]1750": ((1746.823, 1.0), (1748.656, 1.0), (1749.674, 1.0), (1752.160, 1.0),
                  (1753.995, 1.0)),
    "CIII]1907,1909": ((1906.683, 1.0), (1908.734, 1.0)),
    "[NeIV]2422,2424": ((2422.561, 1.0), (2425.139, 1.0)),
    "MgII2796,2803": ((2796.352, 2.0), (2803.531, 1.0)),
    "[OII]3726,3729": ((3727.092, 1.0), (3729.875, 1.0)),
    "[NeIII]3869": ((3869.860, 1.0),),
    "Hdelta": ((4102.892, 1.0),),
    "Hgamma": ((4341.692, 1.0),),
    "[OIII]4363": ((4364.436, 1.0),),
}
#: Strong, clean lines that set the systemic redshift (first pass).
SYSTEMIC_LINES = ("[NeIII]3869", "[OII]3726,3729", "Hgamma", "Hdelta", "CIII]1907,1909")
#: DR4 catalogue names of the same lines (R1000_5pix / R100_5pix extensions).
DR4_NAMES = {"CIII]1907,1909": "C3_1907", "HeII1640": "He2_1640",
             "OIII]1661,1666": "O3_1663", "[OII]3726,3729": "O2_3727",
             "[NeIII]3869": "Ne3_3869", "Hdelta": "HBaD_4102", "Hgamma": "HBaG_4340",
             "[OIII]4363": "O3_4363", "[NeIV]2422,2424": "Ne4_2424",
             "MgII2796,2803": "Mg2_2796", "CIV1548,1550": "C4_1549"}

WINDOW_KMS = 3000.0
DV_GRID = np.arange(-600.0, 600.1, 5.0)
DV_GRID_TIED = np.arange(-100.0, 100.1, 5.0)
DV_GRID_LYA = np.arange(-800.0, 800.1, 5.0)
SIGMA_SCALE = np.round(np.arange(0.6, 3.01, 0.1), 2)


@lru_cache(maxsize=8)
def resolution_curve(disperser: str):
    from astropy.io import fits
    path = C.RAW_DIR / "nirspec" / f"jwst_nirspec_{disperser.lower()[:5]}_disp.fits"
    if not path.exists() and disperser.lower().startswith("g395h"):
        path = C.RAW_DIR / "nirspec" / "jwst_nirspec_g395m_disp.fits"
    with fits.open(path) as f:
        d = f[1].data
        R = np.asarray(d["R"], float)
        if disperser.lower().startswith("g395h") and "g395m" in path.name:
            R = R * 2.7          # G395H has ~2.7x the resolving power of G395M
        return np.asarray(d["WAVELENGTH"], float), R


def fnu_njy_to_flam20(wave_um, fnu_njy):
    """nJy -> 1e-20 erg/s/cm^2/A."""
    lam = np.asarray(wave_um, float) * 1e4
    return np.asarray(fnu_njy, float) * 1e-32 * C_ANGSTROM_S / lam ** 2 / 1e-20


@dataclass
class LineFit:
    line: str
    disperser: str
    z: float
    z_lo: float
    z_hi: float
    flux: float            # 1e-20 erg/s/cm^2
    flux_err: float
    components: list[float]
    sigma_kms: float       # fitted total Gaussian sigma (instrument + intrinsic)
    sigma_instr_kms: float
    chi2: float
    n_pix: int
    snr: float = field(init=False)
    wave: np.ndarray = field(repr=False, default=None)
    data: np.ndarray = field(repr=False, default=None)
    err: np.ndarray = field(repr=False, default=None)
    model: np.ndarray = field(repr=False, default=None)

    def __post_init__(self):
        self.snr = self.flux / self.flux_err if self.flux_err > 0 else float("nan")


def _pixel_gauss(edges_A: np.ndarray, mu_A: float, sig_A: float) -> np.ndarray:
    from scipy.special import erf
    s = np.sqrt(2.0) * sig_A
    cdf = 0.5 * (1 + erf((edges_A - mu_A) / s))
    return np.diff(cdf) / np.diff(edges_A)          # mean of a unit-area Gaussian per pixel


def fit_line(spec, line: str, z_ref: float, *, dv_grid=DV_GRID, sigma_scale=SIGMA_SCALE,
             min_pix: int = 12) -> LineFit | None:
    """Fit one line group in one spectrum (a spectra.Spectrum); None if not covered."""
    comps = LINES[line]
    rest = np.array([c[0] for c in comps], float)
    free = [c[1] is None for c in comps]
    s = spec.cleaned()
    lam_c = rest.mean() * (1 + z_ref)
    half = lam_c * WINDOW_KMS / C_KMS
    w_A = s.wave_um * 1e4
    sel = np.abs(w_A - lam_c) < half
    if sel.sum() < min_pix:
        return None
    # The lines themselves must be inside the spectrum, not just the window.
    if (rest.min() * (1 + z_ref) < w_A.min() + 0.25 * half
            or rest.max() * (1 + z_ref) > w_A.max() - 0.25 * half):
        return None
    w = w_A[sel]
    f = fnu_njy_to_flam20(s.wave_um[sel], s.fnu_njy[sel])
    e = fnu_njy_to_flam20(s.wave_um[sel], s.err_njy[sel])
    ivar = 1.0 / e ** 2
    edges = np.concatenate([[w[0] - 0.5 * (w[1] - w[0])], 0.5 * (w[1:] + w[:-1]),
                            [w[-1] + 0.5 * (w[-1] - w[-2])]])
    wr, rr = resolution_curve(s.disperser)
    sig_instr_A = lam_c / np.interp(lam_c / 1e4, wr, rr) / 2.3548
    sw = np.sqrt(ivar)
    tied = [(lr, c[1]) for lr, c in zip(rest, comps) if c[1] is not None]
    norm = sum(r for _, r in tied)
    best = None
    chi2_dv = np.full(len(dv_grid), np.inf)
    for i, dv in enumerate(dv_grid):
        z = (1 + z_ref) * (1 + dv / C_KMS) - 1
        for sc in sigma_scale:
            sig = sc * sig_instr_A
            cols = [_pixel_gauss(edges, lr * (1 + z), sig * lr / rest.mean())
                    for lr, fr in zip(rest, free) if fr]
            if tied:
                cols.append(sum(r / norm * _pixel_gauss(edges, lr * (1 + z), sig * lr / rest.mean())
                                for lr, r in tied))
            A = np.column_stack(cols + [np.ones_like(w), (w - lam_c) / half])
            coef, *_ = np.linalg.lstsq(A * sw[:, None], f * sw, rcond=None)
            r = f - A @ coef
            chi2 = float(np.sum(r * r * ivar))
            if chi2 < chi2_dv[i]:
                chi2_dv[i] = chi2
            if best is None or chi2 < best[0]:
                best = (chi2, z, sc, coef, A)
    chi2, zb, scb, coef, A = best
    cov = np.linalg.pinv((A * ivar[:, None]).T @ A)
    k = A.shape[1] - 2
    ones = np.zeros(A.shape[1]); ones[:k] = 1.0
    flux = float(coef[:k].sum())
    flux_err = float(np.sqrt(ones @ cov @ ones))
    zs = (1 + z_ref) * (1 + np.asarray(dv_grid) / C_KMS) - 1
    ok = chi2_dv <= chi2 + 1.0
    return LineFit(line, s.disperser, float(zb), float(zs[ok].min()), float(zs[ok].max()),
                   flux, flux_err, [float(c) for c in coef[:k]],
                   float(scb * sig_instr_A / lam_c * C_KMS), float(sig_instr_A / lam_c * C_KMS),
                   chi2, int(w.size), wave=w / 1e4, data=f, err=e, model=A @ coef)


def fit_all(spectra: list, z_ref: float, lines=None, **kw) -> list[LineFit]:
    """Fit every requested line in every spectrum that covers it."""
    out = []
    for line in (lines or LINES):
        for sp in spectra:
            r = fit_line(sp, line, z_ref, **kw)
            if r is not None:
                out.append(r)
    return out


def systemic_redshift(fits_: list[LineFit], min_snr: float = 5.0) -> tuple[float, float, list]:
    """Inverse-variance mean of the strong lines' redshifts (errors from the
    chi^2 + 1 ranges), with the scatter folded in if it exceeds the errors."""
    use = [r for r in fits_ if r.line in SYSTEMIC_LINES and r.snr >= min_snr
           and r.z_hi > r.z_lo]
    if not use:
        raise ValueError("no strong systemic line")
    z = np.array([r.z for r in use])
    e = np.array([max(0.5 * (r.z_hi - r.z_lo), 1e-5) for r in use])
    w = 1 / e ** 2
    zm = float(np.sum(w * z) / np.sum(w))
    err = float(1 / np.sqrt(np.sum(w)))
    if len(use) > 1:
        chi2 = float(np.sum(w * (z - zm) ** 2))
        err *= max(1.0, np.sqrt(chi2 / (len(use) - 1)))
    return zm, err, use


def measure(spectra: list, z_guess: float) -> dict:
    """Systemic z from the strong lines, then every line at that z."""
    first = fit_all(spectra, z_guess, SYSTEMIC_LINES)
    z_sys, z_err, used = systemic_redshift(first)
    out = []
    for line in LINES:
        grid = DV_GRID_LYA if line == "Lya" else DV_GRID_TIED
        out += fit_all(spectra, z_sys, [line], dv_grid=grid)
    return {"z_sys": z_sys, "z_sys_err": z_err,
            "z_sys_lines": [(r.line, r.disperser, r.z) for r in used], "fits": out}


def combine(fits_: list[LineFit]) -> dict[str, dict]:
    """One flux per line: the inverse-variance mean over the gratings that cover it."""
    out = {}
    for line in LINES:
        rs = [r for r in fits_ if r.line == line and r.flux_err > 0]
        if not rs:
            continue
        w = np.array([1 / r.flux_err ** 2 for r in rs])
        fl = np.array([r.flux for r in rs])
        mean = float(np.sum(w * fl) / np.sum(w))
        err = float(1 / np.sqrt(np.sum(w)))
        chi2 = float(np.sum(w * (fl - mean) ** 2))
        out[line] = {"flux": mean, "flux_err": err, "snr": mean / err,
                     "n_gratings": len(rs), "chi2_between": chi2,
                     "per_grating": {r.disperser: (r.flux, r.flux_err) for r in rs}}
    return out
