"""A PSF-convolved Sersic fitter, written for this project.

The light of a galaxy is modelled as a Sersic profile with elliptical isophotes,

    I(R) = I_e exp(-b_n [(R/R_e)^(1/n) - 1]),      R^2 = X^2 + (Y/q)^2,

where R_e is the *semi-major axis* of the ellipse holding half the light (the size van
der Wel et al. 2014 use), n the Sersic index (1 = exponential disc, 4 = classic
elliptical) and q the axis ratio.

Rendering is done in Fourier space. The transform of a round Sersic profile depends only
on kappa = 2 pi k R_e and n, so it is tabulated once; an ellipse only stretches k. The
result is multiplied by the transform of the PSF and brought back with one inverse FFT.
That treats the cusp of high-n galaxies exactly, needs no sub-pixel tricks, and gives the
derivatives for the fit almost for free.

The PSF is an "effective PSF" sampled at half the pixel size: it already contains the
blurring by the pixel. Bands in which the 40-mas pixels undersample the PSF (F115W to
F200W) are handled by computing the spectrum out to twice the Nyquist frequency and
folding it back, as the detector does.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numba as nb
import numpy as np
from scipy import fft as sfft
from scipy import special

# --- The Hankel table -------------------------------------------------------------------------

R_TAPER = (10.0, 14.0)          # profile switched off smoothly between 10 and 14 R_e, so the
                                # periodic images of the FFT cannot leak into the stamp
N_MIN, N_MAX = 0.2, 8.0         # Sersic index range (GALFIT runs of vdW+12 and McGrath+26)
V_MAX, N_V = 3.0e4 ** 0.25, 4096               # table grid: v = (1 + kappa)^(1/4), from 1 up
_LOGN = np.linspace(math.log(0.17), math.log(9.4), 161)


def b_n(n):
    """The constant that puts half the light inside R_e."""
    return special.gammaincinv(2.0 * np.asarray(n, float), 0.5)


def total_norm(n):
    """Integral of x exp(-b x^(1/n)) dx over 0..infinity (total light / 2 pi q R_e^2 I_0)."""
    n = np.asarray(n, float)
    return n * np.exp(special.gammaln(2 * n) - 2 * n * np.log(b_n(n)))


def _taper(x):
    t = np.clip((x - R_TAPER[0]) / (R_TAPER[1] - R_TAPER[0]), 0.0, 1.0)
    return np.cos(0.5 * np.pi * t) ** 2


def _hankel_row(n: float, kappa: np.ndarray) -> np.ndarray:
    """2-D Fourier transform of the unit-flux round Sersic profile at kappa = 2 pi k R_e."""
    b, norm = float(b_n(n)), float(total_norm(n))
    x = np.logspace(-9, 5, 16384)
    dln = math.log(x[1] / x[0])
    off = sfft.fhtoffset(dln, mu=0.0)
    amp = sfft.fht(x * np.exp(-b * x ** (1.0 / n)) * _taper(x), dln, mu=0.0, offset=off)
    k = math.exp(off) / math.sqrt(x[0] * x[-1]) * np.exp((np.arange(x.size) - (x.size - 1) / 2) * dln)
    row = np.interp(np.log(np.maximum(kappa, 1e-12)), np.log(k), amp / k / norm)
    # FFTLog loses accuracy at small kappa for cuspy profiles; the kernel barely
    # oscillates there, so direct quadrature is exact and cheap.
    low = kappa < 1.0
    t = np.linspace(math.log(1e-14), math.log(R_TAPER[1]), 6001)
    xx = np.exp(t)
    f = xx * xx * np.exp(-b * xx ** (1.0 / n)) * _taper(xx)
    row[low] = np.trapezoid(f * special.j0(np.outer(kappa[low], xx)), t, axis=1) / norm
    return row


_TABLE = None


def table() -> np.ndarray:
    """Rows: ln n; columns: v = (1 + kappa)^(1/4), a spacing that two square roots can
    reach. Built once, cached on disk."""
    global _TABLE
    if _TABLE is None:
        import config as C
        path = C.DERIVED_DIR / f"sersic_table_{len(_LOGN)}x{N_V}.npy"
        if path.exists():
            _TABLE = np.load(path)
        else:
            kappa = np.linspace(1.0, V_MAX, N_V) ** 4 - 1.0
            _TABLE = np.array([_hankel_row(math.exp(v), kappa) for v in _LOGN])
            path.parent.mkdir(parents=True, exist_ok=True)
            tmp = path.with_name(f"{path.stem}.{np.random.randint(1 << 30)}.npy")
            np.save(tmp, _TABLE)
            tmp.replace(path)
    return _TABLE


def _cubic_weights(t: float):
    """Lagrange weights and their derivatives for nodes at -1, 0, 1, 2."""
    w = np.array([-t * (t - 1) * (t - 2) / 6, (t + 1) * (t - 1) * (t - 2) / 2,
                  -(t + 1) * t * (t - 2) / 2, (t + 1) * t * (t - 1) / 6])
    d = np.array([-(3 * t * t - 6 * t + 2) / 6, (3 * t * t - 4 * t - 1) / 2,
                  -(3 * t * t - 2 * t - 2) / 2, (3 * t * t - 1) / 6])
    return w, d


def _row_for_n(n: float):
    """Table row at index n and its derivative with respect to ln n."""
    tab = table()
    dv = _LOGN[1] - _LOGN[0]
    pos = (math.log(n) - _LOGN[0]) / dv
    i = int(np.clip(math.floor(pos), 1, len(_LOGN) - 3))
    w, d = _cubic_weights(pos - i)
    rows = tab[i - 1:i + 3]
    return w @ rows, (d @ rows) / dv


# --- Rendering ------------------------------------------------------------------------------------

@nb.njit(cache=True, fastmath=True)
def _accumulate(m, ky, count, psf_re, psf_im, row, drow, dv, x0, y0, flux, re, q, theta,
                it, ih, grid, want_grad):
    """Add one source's spectrum to grid[0] and its derivatives to grid[1..6].

    ky[r], count[r]    integer frequency of row r and how many kx >= 0 are active in it
    it[r], ih[r]       native row where this frequency lands, and where its conjugate does
                       (kx beyond Nyquist folds back, as in the detector)
    grid               (7 or 1, m, m/2 + 1): F, then d/d(x0, y0, ln R_e, ln n, q, theta)
    """
    c, s = math.cos(theta), math.sin(theta)
    two_pi = 2.0 * math.pi
    nyq = m // 2
    ncol = psf_re.shape[1]
    last = row.size - 3
    exr, exi = np.empty(ncol), np.empty(ncol)
    for j in range(ncol):
        exr[j], exi[j] = math.cos(two_pi * j / m * x0), -math.sin(two_pi * j / m * x0)
    pos, val, d_re, d_n = np.empty(ncol), np.empty(ncol), np.empty(ncol), np.empty(ncol)
    d_q, d_th = np.empty(ncol), np.empty(ncol)
    pr, pi = np.empty(ncol), np.empty(ncol)
    for r in range(ky.size):
        n = count[r]
        kyr = ky[r] / m
        eyr = flux * math.cos(two_pi * kyr * y0)
        eyi = -flux * math.sin(two_pi * kyr * y0)
        for j in range(n):                                  # where in the table
            kx = j / m
            kX = kx * c + kyr * s
            kY = kyr * c - kx * s
            rho2 = kX * kX + q * q * kY * kY
            kappa = two_pi * re * math.sqrt(rho2)
            pos[j] = (math.sqrt(math.sqrt(1.0 + kappa)) - 1.0) / dv
        for j in range(n):                                  # cubic interpolation
            i = min(max(int(pos[j]), 1), last)
            t = pos[j] - i
            a0, a1, a2, a3 = row[i - 1], row[i], row[i + 1], row[i + 2]
            w0 = -t * (t - 1) * (t - 2) / 6
            w1 = (t + 1) * (t - 1) * (t - 2) / 2
            w2 = -(t + 1) * t * (t - 2) / 2
            w3 = (t + 1) * t * (t - 1) / 6
            val[j] = w0 * a0 + w1 * a1 + w2 * a2 + w3 * a3
            if want_grad:
                d_re[j] = (-(3 * t * t - 6 * t + 2) / 6 * a0 + (3 * t * t - 4 * t - 1) / 2 * a1
                           - (3 * t * t - 2 * t - 2) / 2 * a2 + (3 * t * t - 1) / 6 * a3) / dv
                d_n[j] = w0 * drow[i - 1] + w1 * drow[i] + w2 * drow[i + 1] + w3 * drow[i + 2]
        for j in range(n):                                  # phase x PSF x flux
            er = exr[j] * eyr - exi[j] * eyi
            ei = exr[j] * eyi + exi[j] * eyr
            pr[j] = er * psf_re[r, j] - ei * psf_im[r, j]
            pi[j] = er * psf_im[r, j] + ei * psf_re[r, j]
        if want_grad:
            for j in range(n):
                kx = j / m
                kX = kx * c + kyr * s
                kY = kyr * c - kx * s
                rho2 = kX * kX + q * q * kY * kY + 1e-300
                v = 1.0 + pos[j] * dv
                # d val / d ln R_e = d val/dv * dv/dkappa * kappa, with kappa = v^4 - 1
                g = d_re[j] * 0.25 * (v - 1.0 / (v * v * v))
                d_re[j] = g
                d_q[j] = g * q * kY * kY / rho2
                d_th[j] = g * (1.0 - q * q) * kX * kY / rho2
        near = min(n, nyq + 1)                              # lands directly
        a = it[r]
        b = ih[r]
        for j in range(near):
            grid[0, a, j] += complex(val[j] * pr[j], val[j] * pi[j])
        for j in range(nyq, n):
            grid[0, b, m - j] += complex(val[j] * pr[j], -val[j] * pi[j])
        if not want_grad:
            continue
        for j in range(near):
            f = two_pi * j / m * val[j]                     # -2 pi i kx F
            grid[1, a, j] += complex(f * pi[j], -f * pr[j])
        for j in range(near):
            f = two_pi * kyr * val[j]
            grid[2, a, j] += complex(f * pi[j], -f * pr[j])
        for k, d in ((3, d_re), (4, d_n), (5, d_q), (6, d_th)):
            for j in range(near):
                grid[k, a, j] += complex(d[j] * pr[j], d[j] * pi[j])
        for j in range(nyq, n):
            f, g, i = two_pi * j / m * val[j], two_pi * kyr * val[j], m - j
            grid[1, b, i] += complex(f * pi[j], f * pr[j])
            grid[2, b, i] += complex(g * pi[j], g * pr[j])
            grid[3, b, i] += complex(d_re[j] * pr[j], -d_re[j] * pi[j])
            grid[4, b, i] += complex(d_n[j] * pr[j], -d_n[j] * pi[j])
            grid[5, b, i] += complex(d_q[j] * pr[j], -d_q[j] * pi[j])
            grid[6, b, i] += complex(d_th[j] * pr[j], -d_th[j] * pi[j])


def _to_image(grid, m, shape, ncol):
    """Inverse FFT of half-plane spectra, skipping empty columns and unwanted rows."""
    t = sfft.ifft(grid[:, :, :ncol], axis=1, overwrite_x=True)[:, :shape[0]]
    return sfft.irfft(t, n=m, axis=2, overwrite_x=True)[:, :, :shape[1]]


CACHE_BYTES = 24e6


@dataclass
class PSF:
    """Effective PSF on a grid ``over`` times finer than the pixels, centred, sum 1.

    ``kmax`` (cycles/pixel) is where the telescope's transfer function reaches zero.
    """
    image: np.ndarray
    over: int = 2
    kmax: float = 1.0
    _cache: dict = field(default_factory=dict, repr=False)
    _last: tuple = field(default=(), repr=False)

    def plan(self, m: int):
        """Active frequencies, PSF values there and fold indices for an m x m FFT. Only the
        last size is remembered (a large one takes 50 MB)."""
        if self._last and self._last[0] == m:
            return self._last[1]
        big = self.over * m
        k_im = self.image.shape[0]
        c = k_im // 2
        half = min(c, big // 2 - 1)
        cut = self.image[c - half:c + half + 1, c - half:c + half + 1]
        pad = np.zeros((big, big))
        pad[:2 * half + 1, :2 * half + 1] = cut
        pad = np.roll(pad, (-half, -half), axis=(0, 1))
        otf = sfft.rfft2(pad)
        iy = np.arange(big)
        fy = np.where(iy < big / 2, iy, iy - big)                      # integer frequencies
        fx = np.arange(big // 2 + 1)
        gy, gx = np.meshgrid(fy, fx, indexing="ij")
        lim = min(self.kmax * m, big / 2 - 1)
        keep = (gx ** 2 + gy ** 2 <= lim ** 2) & (np.abs(gy) < big / 2) & (gx < big / 2)
        gy, gx, val = gy[keep], gx[keep], otf[keep]
        it, jt = np.mod(gy, m), np.where(gx <= m / 2, gx, -1)
        # negative-kx half: the conjugate point (-ky, -kx) = (-ky, m - kx) mod m
        fold = (gx >= m / 2) & (gx <= m)
        ih, jh = np.mod(-gy, m), np.where(fold, m - gx, -1)
        self._last = (m, (gx / m, gy / m, val.real.copy(), val.imag.copy(),
                          it.astype(np.int64), jt.astype(np.int64), ih.astype(np.int64), jh.astype(np.int64)))
        return self._last[1]

    def rows(self, m: int):
        """The same information as ``plan`` arranged by rows of constant ky, for the
        renderer: ky, active kx per row, PSF real and imaginary parts, target rows, and the
        number of native columns in use. The most recent sizes are remembered, up to
        ``CACHE_BYTES`` per PSF (one large stamp takes 16 MB)."""
        if m in self._cache:
            self._cache[m] = self._cache.pop(m)                        # now the most recent
        else:
            kx, ky, re, im, *_ = self.plan(m)
            self._last = ()
            ix, iy = np.rint(kx * m).astype(int), np.rint(ky * m).astype(int)
            ys = np.unique(iy)
            count = np.zeros(ys.size, np.int64)
            pr, pi = np.zeros((ys.size, ix.max() + 1)), np.zeros((ys.size, ix.max() + 1))
            r = np.searchsorted(ys, iy)
            np.maximum.at(count, r, ix + 1)
            pr[r, ix], pi[r, ix] = re, im
            if count.sum() != ix.size:
                raise RuntimeError("active frequencies are not contiguous")
            self._cache[m] = (ys.astype(np.int64), count, pr, pi, np.mod(ys, m).astype(np.int64),
                              np.mod(-ys, m).astype(np.int64), min(int(ix.max()) + 1, m // 2 + 1))
            while len(self._cache) > 1 and sum(v[2].nbytes + v[3].nbytes for v in self._cache.values()) > CACHE_BYTES:
                self._cache.pop(next(iter(self._cache)))               # the one unused for longest
        return self._cache[m]


def fft_size(n_stamp: int, re_max: float) -> int:
    """FFT size that keeps the periodic images of a source off the stamp."""
    need = n_stamp + int(min(R_TAPER[1] * re_max, n_stamp))
    m = sfft.next_fast_len(need, real=True)
    return m + (m % 2) if m % 2 == 0 else fft_even(need)


def fft_even(n: int) -> int:
    m = sfft.next_fast_len(n, real=True)
    while m % 2:
        m = sfft.next_fast_len(m + 1, real=True)
    return m


# One source is seven numbers: x0, y0 (pixels), ln flux, ln R_e (pixels), ln n, q, theta
# (radians, from +x towards +y).

def render(sources: np.ndarray, shape: tuple[int, int], psf: PSF, *, grad: bool = False,
           m: int | None = None):
    """Model image of one or more sources; with ``grad`` also d image / d parameters, in
    single precision (a relative error of 1e-6, far below any noise)."""
    sources = np.atleast_2d(np.asarray(sources, float))
    n_side = max(shape)
    if m is None:
        m = fft_size(n_side, math.exp(sources[:, 3].max()))
    ky, count, pr, pi, it, ih, ncol = psf.rows(m)
    dv = (V_MAX - 1.0) / (N_V - 1)
    if not grad:
        grid = np.zeros((1, m, m // 2 + 1), complex)
    else:
        jac = np.empty((7 * len(sources), *shape), np.float32)
    for j, (x0, y0, lf, lre, ln_n, q, th) in enumerate(sources):
        row, drow = _row_for_n(math.exp(ln_n))
        if grad:
            grid = np.zeros((7, m, m // 2 + 1), np.complex64)
        _accumulate(m, ky, count, pr, pi, row, drow, dv, x0, y0, math.exp(lf), math.exp(lre),
                    q, th, it, ih, grid, grad)
        if grad:
            ims = _to_image(grid, m, shape, ncol)
            jac[[7 * j + k for k in (2, 0, 1, 3, 4, 5, 6)]] = ims     # the image is d/d ln flux
    if grad:
        return jac[2::7].sum(axis=0), jac
    return _to_image(grid, m, shape, ncol)[0]


@nb.njit(cache=True, fastmath=True)
def _normal(jac, w, r, sky):
    """J^T W J and J^T W r in double precision, by blocks of pixels; with ``sky`` a column
    of ones is appended to J."""
    npar, npix = jac.shape
    size = npar + (1 if sky else 0)
    h, g = np.zeros((size, size)), np.zeros(size)
    block = 1024
    wa = np.empty(block)
    for lo in range(0, npix, block):
        ww, rr = w[lo:lo + block], r[lo:lo + block]
        for a in range(npar):
            ja = jac[a, lo:lo + block]
            acc = 0.0
            for k in range(ja.size):
                wa[k] = ww[k] * ja[k]
                acc += wa[k] * rr[k]
            g[a] += acc
            for b in range(a, npar):
                jb = jac[b, lo:lo + block]
                acc = 0.0
                for k in range(jb.size):
                    acc += wa[k] * jb[k]
                h[a, b] += acc
            if sky:
                h[a, npar] += wa[:ja.size].sum()
        if sky:
            h[npar, npar] += ww.sum()
            g[npar] += (ww * rr).sum()
    for a in range(size):
        for b in range(a):
            h[a, b] = h[b, a]
    return h, g


# --- Fitting -----------------------------------------------------------------------------------------

@dataclass
class Fit:
    params: np.ndarray          # (n_sources, 7) in the internal units above
    cov: np.ndarray             # covariance of all free parameters (white noise assumed)
    chi2: float
    dof: int
    n_iter: int
    converged: bool
    at_limit: list[str]
    model: np.ndarray
    sky: float


_NAMES = ("x", "y", "lnF", "lnRe", "lnn", "q", "theta")
PAD_MIN = 0.3                   # smallest padding of the FFT grid, in stamp widths


def _limits(p0: np.ndarray, size: int, max_shift: float):
    lo, hi = np.empty_like(p0), np.empty_like(p0)
    lo[:, 0], hi[:, 0] = p0[:, 0] - max_shift, p0[:, 0] + max_shift
    lo[:, 1], hi[:, 1] = p0[:, 1] - max_shift, p0[:, 1] + max_shift
    lo[:, 2], hi[:, 2] = p0[:, 2] - 4.0, p0[:, 2] + 3.0
    lo[:, 3], hi[:, 3] = math.log(0.05), math.log(1.5 * size)
    lo[:, 4], hi[:, 4] = math.log(N_MIN), math.log(N_MAX)
    lo[:, 5], hi[:, 5] = 0.03, 1.0
    lo[:, 6], hi[:, 6] = -np.inf, np.inf
    return lo, hi


def _canonical(p: np.ndarray) -> np.ndarray:
    """q > 1 is the same ellipse with its axes swapped; keep theta in (-pi/2, pi/2]."""
    p = p.copy()
    for s in p:
        if s[5] > 1.0:
            s[3] += math.log(s[5])
            s[5] = 1.0 / s[5]
            s[6] += 0.5 * math.pi
        s[6] = (s[6] + 0.5 * math.pi) % math.pi - 0.5 * math.pi
    return p


def fit(data: np.ndarray, sigma: np.ndarray, mask: np.ndarray, start: np.ndarray, psf: PSF,
        *, max_iter: int = 60, max_shift: float = 4.0, fit_sky: bool = False,
        tol: float = 1e-3, patience: int = 2, m: int | None = None) -> Fit:
    """Weighted least squares by Levenberg-Marquardt with box limits.

    ``mask`` is True for pixels to ignore. ``start`` holds one row per source; the first
    is the target. Convergence: chi^2 improves by less than ``tol`` in ``patience`` accepted
    steps in a row.
    """
    p = _canonical(np.atleast_2d(np.asarray(start, float)))
    n_src = len(p)
    size = max(data.shape)
    lo, hi = _limits(p, size, max_shift)
    w = np.where(mask, 0.0, 1.0 / sigma ** 2).ravel()
    n_used = int((w > 0).sum())
    dv = np.where(mask, 0.0, data).ravel()
    sky = 0.0
    if m is None:
        # room for the periodic images: five times the largest half-light radius
        m = fft_even(int(size + min(max(5.0 * math.exp(p[:, 3].max()), PAD_MIN * size), 0.75 * size)))

    def evaluate(q, s):
        im, jac = render(q, data.shape, psf, grad=True, m=m)
        r = dv - im.ravel() - s
        return r, jac.reshape(len(jac), -1), float((w * r * r).sum())

    r, jv, chi2 = evaluate(p, sky)
    lam, small, done, it = 1e-3, 0, False, 0
    for it in range(1, max_iter + 1):
        h, g = _normal(jv, w, r, fit_sky)
        flat = np.concatenate([p.ravel(), [sky]]) if fit_sky else p.ravel()
        flo = np.concatenate([lo.ravel(), [-np.inf]]) if fit_sky else lo.ravel()
        fhi = np.concatenate([hi.ravel(), [np.inf]]) if fit_sky else hi.ravel()
        # parameters pressed against a limit are left out of this step (q = 1 is no wall:
        # stepping over it swaps the axes)
        free = ~(((flat <= flo + 1e-12) & (g < 0)) | ((flat >= fhi - 1e-12) & (g > 0)
                                                     & (np.arange(flat.size) % 7 != 5)))
        accepted = False
        for _ in range(12):
            idx = np.flatnonzero(free)
            a = h[np.ix_(idx, idx)].copy()
            d = np.diag(a).copy()
            d[d <= 0] = 1e-12
            a[np.diag_indices_from(a)] += lam * d
            try:
                step = np.linalg.solve(a, g[idx])
            except np.linalg.LinAlgError:
                lam *= 10
                continue
            # keep single steps modest in the strongly non-linear parameters
            for kk, ii in enumerate(idx):
                if ii < 7 * n_src:
                    cap = (1.5, 1.5, 1.0, 0.7, 0.7, 0.35, 1.0)[ii % 7]
                    step[kk] = min(max(step[kk], -cap), cap)
            trial = flat.copy()
            trial[idx] += step
            q_ax = np.arange(trial.size) % 7 == 5
            if fit_sky:
                q_ax[-1] = False
            upper = np.where(q_ax, 3.0, fhi)
            trial = np.minimum(np.maximum(trial, flo), upper)
            tp = _canonical(trial[:7 * n_src].reshape(n_src, 7))
            tp[:, 3] = np.clip(tp[:, 3], lo[:, 3], hi[:, 3])
            tsky = float(trial[-1]) if fit_sky else 0.0
            tr, tjv, tchi2 = evaluate(tp, tsky)
            if tchi2 <= chi2:
                gain = chi2 - tchi2
                p, sky, r, jv, chi2 = tp, tsky, tr, tjv, tchi2
                lam = max(lam * 0.2, 1e-9)
                accepted = True
                small = small + 1 if gain < tol else 0
                break
            lam = max(lam, 1e-6) * 6
        if not accepted or small >= patience:
            done = True
            break
    h, _ = _normal(jv, w, r, fit_sky)
    try:
        cov = np.linalg.pinv(h, rcond=1e-14)
    except np.linalg.LinAlgError:
        cov = np.full_like(h, np.nan)
    limits = [f"{_NAMES[k]}{i}" for i in range(n_src) for k in range(6)
              if (p[i, k] <= lo[i, k] + 1e-9) or (k != 5 and p[i, k] >= hi[i, k] - 1e-9)]
    model = render(p, data.shape, psf, m=m) + sky
    return Fit(p, cov, chi2, n_used - p.size - int(fit_sky), it, done, limits, model, sky)


# --- A slow, independent renderer (for the tests) -------------------------------------------------------

def upsample_psf(psf: PSF, factor: int) -> PSF:
    """The same PSF on a grid ``factor`` times finer (exact for a band-limited image)."""
    k = psf.image.shape[0]
    n = sfft.next_fast_len(2 * k)
    n += n % 2
    pad = np.zeros((n, n))
    pad[:k, :k] = psf.image
    pad = np.roll(pad, (-(k // 2), -(k // 2)), axis=(0, 1))
    small = sfft.fftshift(sfft.fft2(pad))
    big_n = n * factor
    big = np.zeros((big_n, big_n), complex)
    o = (big_n - n) // 2
    big[o:o + n, o:o + n] = small
    im = sfft.fftshift(sfft.ifft2(sfft.ifftshift(big)).real)
    c, half = big_n // 2, (k // 2) * factor
    im = im[c - half:c + half + 1, c - half:c + half + 1]
    return PSF(im / im.sum(), psf.over * factor, psf.kmax)


def render_real_space(source: np.ndarray, shape: tuple[int, int], psf: PSF, *,
                      refine: int = 6, centre_sub: int = 400) -> np.ndarray:
    """Same image by brute force: average the profile over cells ``refine`` times finer
    than the PSF grid (very finely near the centre), convolve with the PSF, then pick the
    pixel centres. The cells add a tiny blur of their own, 1/(2 x refine) pixel wide."""
    from scipy.signal import fftconvolve
    fine_psf = upsample_psf(psf, refine)
    x0, y0, lf, lre, ln_n, q, th = source
    re, n, flux = math.exp(lre), math.exp(ln_n), math.exp(lf)
    b, i0 = float(b_n(n)), flux / (2 * math.pi * q * re ** 2 * float(total_norm(n)))
    s, pad = fine_psf.over, fine_psf.image.shape[0] // 2
    ny, nx = shape[0] * s + 2 * pad, shape[1] * s + 2 * pad
    c, sn = math.cos(th), math.sin(th)

    def profile(x, y):                              # native pixel coordinates
        dx, dy = x - x0, y - y0
        big_x, big_y = dx * c + dy * sn, -dx * sn + dy * c
        rr = np.sqrt(big_x ** 2 + (big_y / q) ** 2) / re
        return i0 * np.exp(-b * rr ** (1.0 / n)) * _taper(rr)

    gx, gy = (np.arange(nx) - pad) / s, (np.arange(ny) - pad) / s
    img = np.zeros((ny, nx))
    for oy in (-0.25, 0.25):
        for ox in (-0.25, 0.25):
            img += profile(gx[None, :] + ox / s, gy[:, None] + oy / s) / 4
    ci, cj = int(round(y0 * s)) + pad, int(round(x0 * s)) + pad
    for reach, k in ((12, 12), (2, centre_sub)):
        fine = (np.arange(k) + 0.5) / k - 0.5
        for i in range(ci - reach, ci + reach + 1):
            for j in range(cj - reach, cj + reach + 1):
                img[i, j] = profile(gx[j] + fine[None, :] / s, gy[i] + fine[:, None] / s).mean()
    # img is light per pixel area; the PSF sums to 1 and contains the pixel, so the
    # convolution gives the light a pixel centred here collects
    out = fftconvolve(img, fine_psf.image, mode="same")
    return out[pad::s, pad::s][:shape[0], :shape[1]]
