"""Empirical point-spread functions, solved from the stars in the CEERS mosaics.

JWST's PSF is undersampled by the mosaic's 40-mas pixels at 1.15-2 microns: one star image
does not contain all the information. A hundred stars do, because each falls on the pixel
grid at a different sub-pixel position. In Fourier space the problem is linear. The
transform of star i at a pixel-grid frequency k is a sum over the "aliases" k + a (a = 0,
+-1 cycle/pixel) of the true spectrum P, each with a phase set by the star's position:

    D_i(k) = f_i  Sum_a  P(k + a) exp(-2 pi i (k + a) . r_i)

With many stars this is an over-determined set of at most four unknowns per k. The
solution is the PSF sampled at half a pixel. Star positions and fluxes are refitted with
the new PSF, bad stars are thrown out, and the loop repeats.

The result is an *effective* PSF: it includes the pixel response and the drizzling, i.e.
it is what a star really looks like in the mosaic.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402
from astropy.table import Table  # noqa: E402
from scipy import fft as sfft  # noqa: E402
from scipy import ndimage as ndi  # noqa: E402

import config as C  # noqa: E402
import sersic as S  # noqa: E402

ARCSEC = math.pi / 180 / 3600
PIVOT_UM = {"F090W": 0.903, "F115W": 1.154, "F150W": 1.501, "F200W": 1.989, "F277W": 2.762,
            "F356W": 3.568, "F444W": 4.404, "F160W": 1.537, "F814W": 0.805, "F606W": 0.592}
APERTURE_M = {"F160W": 2.4, "F814W": 2.4, "F606W": 2.4}                    # everything else: JWST, 6.5 m
HALF = 80                                      # star stamps: 161 px = 6.4 arcsec
RING = 0.8                                     # beyond this fraction of the stamp's half-width
                                               # the PSF is defined to be zero (background)


def cutoff(band: str, pixel: float) -> float:
    """Highest spatial frequency the telescope passes, in cycles per mosaic pixel. The
    long-wave edge of the filter sets less, the blue edge a little more, hence 1.12."""
    lam = PIVOT_UM[band] * 1e-6
    return min(1.12 * APERTURE_M.get(band, 6.5) / lam * ARCSEC * pixel, 0.985)


# --- Star candidates --------------------------------------------------------------------------------

def star_candidates(band: str, mag_range=(20.5, 23.4)) -> Table:
    """Sources McGrath et al. fitted as unresolved (R_e < 0.03") in two or more bands.
    Brighter stars have saturated cores in CEERS."""
    t = Table.read(C.RAW_DIR / "ceers_galfit" / "ceers_v3.0_galfit.fits")
    small = np.zeros(len(t), int)
    for b in C.CEERS_BANDS:
        re, m = np.asarray(t[f"{b}_RE"], float), np.asarray(t[f"{b}_MAG"], float)
        small += (re > 0) & (re < 0.03) & (m > 0)
    m = np.asarray(t[f"{band}_MAG"], float)
    return t[(small >= 2) & (m > mag_range[0]) & (m < mag_range[1])]


# --- Solving for the PSF ---------------------------------------------------------------------------------

def _alias_system(n: int, over: int, kmax: float):
    """For each native half-plane frequency, the list of true frequencies that land on it."""
    ky = sfft.fftfreq(n)[:, None]
    kx = sfft.rfftfreq(n)[None, :]
    out = []
    for a in (0, -1, 1):
        for b in (0, -1, 1):
            fy, fx = np.broadcast_arrays(ky + a, kx + b)
            keep = (np.hypot(fy, fx) <= kmax) & (np.abs(fy) < over / 2) & (np.abs(fx) < over / 2)
            if keep.any():
                out.append((fy, fx, keep))
    return out


def solve_epsf(stamps, weights, pos, flux, over: int, kmax: float) -> np.ndarray:
    """Least-squares effective PSF on the grid ``over`` times finer than the pixels.

    ``stamps`` must have no holes (fill masked pixels with the model first);
    ``weights`` = 1 / (relative noise of the star)^2.
    """
    n = stamps.shape[1]
    d = sfft.rfft2(stamps, axes=(1, 2))                      # (n_star, n, n/2+1)
    system = _alias_system(n, over, kmax)
    na = len(system)
    aa = np.zeros((n, n // 2 + 1, na, na), complex)
    bb = np.zeros((n, n // 2 + 1, na), complex)
    for i in range(len(stamps)):
        x, y = pos[i]
        e = np.zeros((na, n, n // 2 + 1), complex)
        for j, (fy, fx, keep) in enumerate(system):
            e[j] = np.where(keep, np.exp(-2j * np.pi * (fx * x + fy * y)), 0.0)
        w = weights[i]
        aa += w * np.einsum("jab,kab->abjk", e.conj(), e)
        bb += w / flux[i] * np.einsum("jab,ab->abj", e.conj(), d[i])
    # The folded-in terms (beyond Nyquist) are weak and only separable through the spread
    # in sub-pixel positions: damp them slightly, leave the direct term alone.
    damp = np.array([1e-6] + [1e-2] * (na - 1))
    total_w = float(np.sum(weights))
    aa[..., np.arange(na), np.arange(na)] += total_w * damp + 1e-12
    p = np.linalg.solve(aa, bb[..., None])[..., 0]
    big = over * n
    full = np.zeros((big, big), complex)
    for j, (fy, fx, keep) in enumerate(system):
        iy, ix = np.rint(fy * n).astype(int), np.rint(fx * n).astype(int)
        full[iy[keep] % big, ix[keep] % big] = p[..., j][keep]
        full[(-iy[keep]) % big, (-ix[keep]) % big] = p[..., j][keep].conj()
    im = sfft.fftshift(sfft.ifft2(full).real) * over ** 2
    return im                                                # centre at index big // 2


def _odd_centre(im: np.ndarray, half: int) -> np.ndarray:
    c = im.shape[0] // 2
    return im[c - half:c + half + 1, c - half:c + half + 1]


def _star_model(psf: S.PSF, x, y, n, grad=False):
    """Unit-flux star at (x, y) on an n x n stamp, optionally with d/dx, d/dy."""
    m = S.fft_even(2 * n)
    kx, ky, pr, pi, it, jt, ih, jh = psf.plan(m)
    f = (pr + 1j * pi) * np.exp(-2j * np.pi * (kx * x + ky * y))
    outs = []
    for g in ([f] if not grad else [f, -2j * np.pi * kx * f, -2j * np.pi * ky * f]):
        grid = np.zeros((m, m // 2 + 1), complex)
        a, b = jt >= 0, jh >= 0
        np.add.at(grid, (it[a], jt[a]), g[a])
        np.add.at(grid, (ih[b], jh[b]), g[b].conj())
        outs.append(sfft.irfft2(grid, s=(m, m))[:n, :n])
    return outs if grad else outs[0]


def centroid(stamp: np.ndarray, start, width: float, n_iter: int = 30):
    """Gaussian-windowed centroid, good to a few hundredths of a pixel. The solver needs
    real sub-pixel positions from the start: if every star sat on a pixel centre, the
    aliases could not be told apart."""
    yy, xx = np.mgrid[:stamp.shape[0], :stamp.shape[1]]
    x, y = start
    im = np.nan_to_num(stamp)
    for _ in range(n_iter):
        w = np.exp(-0.5 * ((xx - x) ** 2 + (yy - y) ** 2) / width ** 2) * im
        tot = w.sum()
        if tot <= 0:
            return tuple(start)
        dx, dy = 2 * ((w * xx).sum() / tot - x), 2 * ((w * yy).sum() / tot - y)
        x, y = x + dx, y + dy
        if math.hypot(dx, dy) < 1e-4 or math.hypot(x - start[0], y - start[1]) > 3:
            break
    return (x, y) if math.hypot(x - start[0], y - start[1]) <= 3 else tuple(start)


def fit_star(stamp, mask, sigma, psf, start, core=12, n_iter=12):
    """Position and flux of a star, from its inner ``core`` pixels (background removed).

    The background is not fitted here: a constant is degenerate with the PSF's own wings.
    """
    n = stamp.shape[0]
    x, y = start
    yy, xx = np.mgrid[:n, :n]
    f = np.nan
    for _ in range(n_iter):
        im, gx, gy = _star_model(psf, x, y, n, grad=True)
        use = ~mask & (np.hypot(xx - x, yy - y) < core)
        f0 = f if np.isfinite(f) else float((stamp[use] * im[use]).sum() / (im[use] ** 2).sum())
        var = sigma ** 2 + (0.02 * f0 * im[use]) ** 2 + np.maximum(f0 * im[use], 0) / 1300.0
        a = np.stack([im[use], f0 * gx[use], f0 * gy[use]])
        w = 1 / var
        sol = np.linalg.solve((a * w) @ a.T, (a * w) @ stamp[use])
        dx, dy = np.clip(sol[1], -0.5, 0.5), np.clip(sol[2], -0.5, 0.5)
        f, x, y = float(sol[0]), x + dx, y + dy
        if math.hypot(dx, dy) < 1e-4:
            break
    im = _star_model(psf, x, y, n)
    use = ~mask & (np.hypot(xx - x, yy - y) < 8)
    resid = float(np.abs(stamp - f * im)[use].sum() / f)
    noise = float(0.8 * sigma * use.sum() / f)
    level = stamp - f * im
    ring = ~mask & (np.hypot(xx - x, yy - y) > RING * (n // 2))
    b = float(np.median(level[ring])) if ring.sum() > 100 else 0.0
    return x, y, f, b, resid, noise


def build(band: str, stamps: np.ndarray, sigmas: np.ndarray, start: np.ndarray, *, pixel=0.04,
          over: int = 2, n_loop: int = 25, verbose: bool = True):
    """Iterate PSF <-> star parameters until the misfit stops improving. Returns the PSF
    and a table of the stars used."""
    n = stamps.shape[1]
    kmax = cutoff(band, pixel)
    yy, xx = np.mgrid[:n, :n]
    good = np.ones(len(stamps), bool)
    pos = start.astype(float).copy()
    masks = ~np.isfinite(stamps)
    flux = np.zeros(len(stamps))
    bkg = np.zeros(len(stamps))
    rstar = np.empty(stamps.shape)
    for i, st in enumerate(stamps):
        rstar[i] = np.hypot(xx - pos[i, 0], yy - pos[i, 1])
        far = (rstar[i] > RING * (n // 2)) & ~masks[i]
        bkg[i] = np.median(st[far][st[far] < np.percentile(st[far], 70)]) if far.sum() > 200 else 0
        s0 = np.where(masks[i], 0.0, st - bkg[i])
        flux[i] = s0[rstar[i] < 8].sum()
        pos[i] = centroid(s0, pos[i], width=max(1.2, 0.35 / kmax))
        good[i] = masks[i].mean() < 0.02 and flux[i] > 0
    # Neighbours: pixels that stand out from the median star. (Standing out from a round
    # halo is not enough: JWST's own diffraction spikes do.)
    norm = np.where(masks, np.nan, (stamps - bkg[:, None, None]) / flux[:, None, None])
    median_star = np.nan_to_num(np.nanmedian(norm[good], axis=0))
    for i in np.flatnonzero(good):
        excess = ndi.gaussian_filter(np.nan_to_num(norm[i]) - median_star, 1.0) * flux[i]
        odd = (excess > 4 * 0.35 * sigmas[i]) & (rstar[i] > 6) & (excess > flux[i] * median_star)
        masks[i] |= ndi.binary_dilation(odd, iterations=2)
        good[i] = masks[i].mean() < 0.35
    psf = None
    resid = np.full(len(stamps), np.nan)
    noise = np.zeros(len(stamps))
    last = np.inf
    for loop in range(n_loop):
        filled = np.empty_like(stamps)
        for i in np.flatnonzero(good):
            model = flux[i] * (median_star if psf is None else _star_model(psf, *pos[i], n))
            filled[i] = np.where(masks[i], model, stamps[i] - bkg[i])
        g = np.flatnonzero(good)
        rel = np.hypot(sigmas[g] / flux[g] * 30.0, 0.01)
        im = solve_epsf(filled[g], 1 / rel ** 2, pos[g], flux[g], over, kmax)
        half = over * n // 2 - 2
        im = _odd_centre(im, half)
        # zero level from the outer ring, smooth switch-off there, total = 1
        fy, fx = np.mgrid[-half:half + 1, -half:half + 1]
        rr = np.hypot(fx, fy) / half
        im = im - np.median(im[(rr > RING) & (rr < 1.0)])
        im = im * np.cos(0.5 * np.pi * np.clip((rr - RING) / (1 - RING), 0, 1)) ** 2
        psf = S.PSF(im / im.sum(), over, kmax)
        for i in np.flatnonzero(good):
            x, y, f, b, resid[i], noise[i] = fit_star(stamps[i] - bkg[i], masks[i], sigmas[i], psf, pos[i])
            pos[i], flux[i], bkg[i] = (x, y), f, bkg[i] + b
        excess = np.sqrt(np.maximum(resid ** 2 - noise ** 2, 0))
        med = np.median(excess[good])
        spread = 1.4826 * np.median(np.abs(excess[good] - med)) + 0.003
        new = good & (excess < med + 4 * spread) & (np.hypot(*(pos - start).T) < 3)
        if verbose:
            print(f"    {band} loop {loop}: {good.sum()} stars, core misfit median "
                  f"{100 * med:.1f}% of the flux, dropping {good.sum() - new.sum()}", flush=True)
        settled = good.sum() == new.sum() and last - med < 0.02 * med
        last = med
        if settled or loop == n_loop - 1:
            break
        good = new
    info = Table({"x": pos[:, 0], "y": pos[:, 1], "flux": flux, "background": bkg,
                  "misfit": resid, "misfit_noise": noise, "used": good})
    return psf, info, masks


# --- Measurements on a PSF --------------------------------------------------------------------------------

def fwhm(psf: S.PSF, pixel: float) -> float:
    """Full width at half maximum (arcsec) of the azimuthally averaged profile."""
    im = S.upsample_psf(S.PSF(_odd_centre(psf.image, 40), psf.over, psf.kmax), 8).image
    c = im.shape[0] // 2
    yy, xx = np.mgrid[:im.shape[0], :im.shape[1]]
    r = np.hypot(xx - c, yy - c)
    rb = r.astype(int)
    prof = ndi.mean(im, rb, np.arange(c))
    k = int(np.flatnonzero(prof < prof[0] / 2)[0])
    t = (prof[k - 1] - prof[0] / 2) / (prof[k - 1] - prof[k])
    return 2 * (k - 1 + t + 0.5 - 0.5) / (psf.over * 8) * pixel


def encircled(psf: S.PSF, pixel: float, radii) -> np.ndarray:
    im = psf.image
    c = im.shape[0] // 2
    yy, xx = np.mgrid[:im.shape[0], :im.shape[1]]
    r = np.hypot(xx - c, yy - c) / psf.over * pixel
    return np.array([im[r < q].sum() for q in np.atleast_1d(radii)])


# --- Files ---------------------------------------------------------------------------------------------------

def save(psf: S.PSF, name: str, meta: dict) -> None:
    C.DERIVED_DIR.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(C.DERIVED_DIR / f"psf_{name}.npz", image=psf.image.astype(np.float64),
                        over=psf.over, kmax=psf.kmax, meta=json.dumps(meta))


def load(name: str) -> S.PSF:
    z = np.load(C.DERIVED_DIR / f"psf_{name}.npz")
    return S.PSF(z["image"], int(z["over"]), float(z["kmax"]))


def build_ceers(band: str, verbose: bool = True):
    import mosaics as M
    mo = M.mosaic(band)
    t = star_candidates(band)
    stamps, sig, start = [], [], []
    for ra, dec in zip(t["RA"], t["DEC"]):
        x, y = mo.xy(ra, dec)
        st, _ = mo.cut(x, y, HALF)
        core = np.nan_to_num(st[HALF - 6:HALF + 7, HALF - 6:HALF + 7])
        py, px = np.unravel_index(np.argmax(core), core.shape)
        stamps.append(st)
        sig.append(M.robust_sigma(np.concatenate([st[:25].ravel(), st[-25:].ravel()])))
        start.append((px + HALF - 6, py + HALF - 6))
    psf, info, _ = build(band, np.array(stamps), np.array(sig), np.array(start, float),
                         verbose=verbose)
    info["ra"], info["dec"], info["mag"] = t["RA"], t["DEC"], t[f"{band}_MAG"]
    meta = {"band": band, "n_stars": int(info["used"].sum()), "n_candidates": len(t),
            "fwhm_arcsec": fwhm(psf, 0.04),
            "ee_0p1_0p2_0p5_1p0": encircled(psf, 0.04, [0.1, 0.2, 0.5, 1.0]).round(4).tolist(),
            "median_misfit": float(np.median(info["misfit"][info["used"]]))}
    save(psf, band, meta)
    info.write(C.DERIVED_DIR / f"psf_stars_{band}.csv", overwrite=True)
    return psf, info, meta


if __name__ == "__main__":
    for b in sys.argv[1:]:
        print(b, build_ceers(b)[2], flush=True)
