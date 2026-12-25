"""Reading redshifts blind: what is this object, and how fast is it receding?

The idea is that of Tonry & Davis (1979). On a logarithmic wavelength grid a redshift slides
the whole spectrum sideways by the same number of pixels, so we slide templates along the
data and look for the best match. Instead of the bare cross-correlation peak we use the
least-squares version of it (as SDSS's own pipeline does): at every trial redshift the
spectrum is fitted with

    flux = a non-negative mix of templates  +  a cubic polynomial in log(wavelength)

with each pixel weighted by its measured noise. The score of a redshift is Delta chi^2, how
much better the fit is than a cubic alone. Every sum over pixels that this needs is itself a
cross-correlation, so fast Fourier transforms give all trial redshifts at once.

The templates are deliberately simple. Three hypotheses are compared for each fibre:

  STAR    one MaStar stack of real stars out of 47, within 1,200 km/s of rest;
  GALAXY  a mix of 8 stacks of real stars (blurred by 170 km/s, the random motions of a
          galaxy's stars) and 5 groups of gas lines at laboratory wavelengths, 0.0017 < z < 0.85;
  QSO     the composite quasar of Vanden Berk et al. (2001), plus narrow gas lines and an
          old galaxy for the host, 0.03 < z < 5.3.

Nothing here looks at SDSS's own classes or redshifts.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402
from numba import njit  # noqa: E402
from scipy import fft as sfft  # noqa: E402

import spectra as S  # noqa: E402

N_POLY = 4                                  #: cubic
SYS_ERR = 0.015                             #: flux-calibration floor, fraction of the flux
GAL_SIGMA_PIX = 170.0 / S.PIX_KMS           #: velocity broadening of the star templates
LINE_SIGMA_PIX = 2.0                        #: gas lines: 138 km/s including the instrument
STAR_VMAX = 1200.0                          #: km/s
#: A reading counts as confident when it beats every rival redshift by this much in chi^2
#: (divided by the reduced chi^2). Chosen on the development plate (502) alone, where the
#: 33 fibres pointed at empty sky reached at most 12.7; then frozen for the other seven.
CONFIDENT = 20.0


@dataclass
class Templates:
    """Rest-frame templates on the project's log grid. T is (J, m); cover is 1 where defined."""
    name: str
    loglam0: float
    T: np.ndarray
    cover: np.ndarray
    labels: list
    z_min: float
    z_max: float
    fft: dict = field(default_factory=dict)

    def lags(self):
        return np.arange(int(np.round(np.log10(1 + self.z_min) / S.DLOG)),
                         int(np.round(np.log10(1 + self.z_max) / S.DLOG)) + 1)


def gas_line_groups(loglam, sigma_pix: float = LINE_SIGMA_PIX):
    """Gaussian emission lines at laboratory wavelengths, grouped by fixed physics.

    [O III] 5007/4959 = 2.98 and [N II] 6584/6548 = 3.05 are set by atomic physics; the
    Balmer ratios are recombination (case B) values with typical dust reddening.
    """
    e = S.EMISSION
    groups = {
        "Balmer": {e["Halpha"]: 3.6, e["Hbeta"]: 1.0, e["Hgamma"]: 0.43, e["Hdelta"]: 0.23},
        "[O III]": {e["[O III] 5007"]: 1.0, e["[O III] 4959"]: 1 / 2.98},
        "[N II]": {e["[N II] 6584"]: 1.0, e["[N II] 6548"]: 1 / 3.05},
        "[S II]": {e["[S II] 6717"]: 1.3, e["[S II] 6731"]: 1.0},
        "[O II]": {e["[O II] 3726"]: 0.75, e["[O II] 3729"]: 1.0},
    }
    out = []
    lam = 10.0**loglam
    for lines in groups.values():
        y = np.zeros(len(loglam))
        for w, a in lines.items():
            u = (loglam - np.log10(w)) / S.DLOG / sigma_pix
            y += a * np.exp(-0.5 * u * u) / lam * w          # flux per Angstrom
        out.append(y)
    return np.array(out), list(groups)


# --- Numerics -----------------------------------------------------------------------------------

@njit(cache=True)
def _nnls(G, h, x, P):
    """min 1/2 x'Gx - h'x with x >= 0 (Lawson-Hanson on the normal equations). Returns the gain."""
    n = len(h)
    x[:] = 0.0
    P[:] = False
    s = np.zeros(n)
    idx = np.zeros(n, np.int64)
    M = np.zeros((n, n))
    for _ in range(4 * n):
        best, j = 1e-9, -1
        for i in range(n):
            if P[i] or G[i, i] <= 0:
                continue
            g = h[i]
            for k in range(n):
                if P[k]:
                    g -= G[i, k] * x[k]
            if g > 0 and g * g / G[i, i] > best:
                best, j = g * g / G[i, i], i
        if j < 0:
            break
        P[j] = True
        while True:
            m = 0
            for i in range(n):
                if P[i]:
                    idx[m] = i
                    m += 1
            for a in range(m):                              # Cholesky with a whisper of ridge
                for b in range(a + 1):
                    v = G[idx[a], idx[b]]
                    if a == b:
                        v *= 1.0 + 1e-10
                    for c in range(b):
                        v -= M[a, c] * M[b, c]
                    if a == b:
                        M[a, a] = np.sqrt(v) if v > 1e-12 * G[idx[a], idx[a]] else np.inf
                    else:
                        M[a, b] = v / M[b, b]
            for a in range(m):
                v = h[idx[a]]
                for c in range(a):
                    v -= M[a, c] * s[c]
                s[a] = v / M[a, a]
            for a in range(m - 1, -1, -1):
                v = s[a]
                for c in range(a + 1, m):
                    v -= M[c, a] * s[c]
                s[a] = v / M[a, a]
            alpha, block = 1.0, -1
            for a in range(m):
                if s[a] <= 0:
                    r = x[idx[a]] / (x[idx[a]] - s[a]) if x[idx[a]] > 0 else 0.0
                    if block < 0 or r < alpha:
                        alpha, block = r, a
            if block < 0:
                for a in range(m):
                    x[idx[a]] = s[a]
                break
            for a in range(m):                              # step to the boundary ...
                x[idx[a]] += alpha * (s[a] - x[idx[a]])
            x[idx[block]] = 0.0                             # ... and always drop who blocked:
            for a in range(m):                              # rounding must not keep it alive
                if x[idx[a]] <= 1e-14:
                    x[idx[a]] = 0.0
                    P[idx[a]] = False
    gain = 0.0
    for i in range(n):
        if x[i] > 0:
            q = 0.0
            for k in range(n):
                q += G[i, k] * x[k]
            gain += x[i] * (2 * h[i] - q)
    return gain


@njit(cache=True)
def _solve_all(TT, TP, PP, fT, fP, ff, pairs, J, min_pix, npix):
    """Delta chi^2 of the non-negative fit over the cubic alone, at every lag."""
    n_lag, K = TT.shape[0], fP.shape[1]
    gain = np.full(n_lag, -1.0)
    chi_poly = np.zeros(n_lag)
    amp = np.zeros((n_lag, J))
    G, h = np.zeros((J, J)), np.zeros(J)
    x, P = np.zeros(J), np.zeros(J, np.bool_)
    A = np.zeros((K, K))
    for q in range(n_lag):
        if npix[q] < min_pix:
            continue
        for a in range(K):
            for b in range(K):
                A[a, b] = PP[q, a, b]
            A[a, a] *= 1 + 1e-10
        L = np.linalg.cholesky(A)
        y = np.linalg.solve(L, fP[q])
        chi_poly[q] = ff[q] - np.dot(y, y)
        V = np.linalg.solve(L, TP[q].T)                      # K x J
        for p in range(pairs.shape[0]):
            i, j = pairs[p]
            v = TT[q, p]
            for k in range(K):
                v -= V[k, i] * V[k, j]
            G[i, j] = G[j, i] = v
        for i in range(J):
            v = fT[q, i]
            for k in range(K):
                v -= V[k, i] * y[k]
            h[i] = v
            if G[i, i] < 1e-6 * TT[q, _diag(i, J)]:           # template indistinguishable from a cubic
                G[i, i] = 0.0
        gain[q] = _nnls(G, h, x, P)
        amp[q] = x
    return gain, chi_poly, amp


@njit(cache=True)
def _diag(i, J):
    return i * J - i * (i - 1) // 2


class Fitter:
    """Delta chi^2(z) of one template set for many spectra that share a wavelength grid."""

    def __init__(self, tpl: Templates, loglam):
        self.t, self.n = tpl, len(loglam)
        self.loglam = np.asarray(loglam, float)
        J, m = tpl.T.shape
        self.J = J
        self.lag = tpl.lags()
        self.shift = int(np.round((loglam[0] - tpl.loglam0) / S.DLOG)) - self.lag     # template index of pixel 0
        self.nfft = sfft.next_fast_len(m + self.n, real=True)
        self.pairs = np.array([(i, j) for i in range(J) for j in range(i, J)])
        t = tpl.T * tpl.cover
        self.F1 = np.conj(sfft.rfft(tpl.cover, self.nfft))
        self.FT = np.conj(sfft.rfft(t, self.nfft, axis=1))
        self.FTT = np.conj(sfft.rfft(t[self.pairs[:, 0]] * t[self.pairs[:, 1]], self.nfft, axis=1))
        x = np.linspace(-1, 1, self.n)
        self.P = np.polynomial.legendre.legvander(x, N_POLY - 1).T
        self.PPi = [(a, b) for a in range(N_POLY) for b in range(a, N_POLY)]

    def _corr(self, Fw, Ft):
        """sum_i w_i t(i + shift) for every lag, from the transforms."""
        c = sfft.irfft(np.conj(Fw * Ft), self.nfft, axis=-1)
        return c[..., self.shift % self.nfft]

    def run(self, flux, w):
        """(gain, chi2 of the cubic on the covered pixels, amplitudes, number of pixels) per lag."""
        J = self.J
        rf = lambda a: sfft.rfft(a, self.nfft, axis=-1)                               # noqa: E731
        Fw = rf(w)
        Fwf, Fwff, F1 = rf(w * flux), rf(w * flux * flux), rf((w > 0).astype(float))
        FwP, FwfP = rf(w * self.P), rf(w * flux * self.P)
        TT = self._corr(Fw[None], self.FTT).T
        TP = np.stack([self._corr(FwP[k][None], self.FT) for k in range(N_POLY)], axis=-1)  # J, lag, K
        TP = np.ascontiguousarray(np.swapaxes(TP, 0, 1))
        fT = self._corr(Fwf[None], self.FT).T
        fP = np.stack([self._corr(FwfP[k], self.F1) for k in range(N_POLY)], axis=-1)
        ff = self._corr(Fwff, self.F1)
        npix = np.round(self._corr(F1, self.F1)).astype(np.int64)
        PP = np.zeros((len(self.lag), N_POLY, N_POLY))
        for a, b in self.PPi:
            v = self._corr(rf(w * self.P[a] * self.P[b]), self.F1)
            PP[:, a, b] = PP[:, b, a] = v
        return _solve_all(np.ascontiguousarray(TT), TP, PP, np.ascontiguousarray(fT),
                          np.ascontiguousarray(fP), ff, self.pairs, J, int(0.35 * (w > 0).sum()), npix) + (npix,)

    def model(self, lag_index: int, flux, w, amp):
        """Best-fit model on the data grid at one lag (cubic refitted), NaN where not covered."""
        s = self.shift[lag_index] + np.arange(self.n)
        ok = (s >= 0) & (s < self.t.T.shape[1])
        t = np.zeros((self.J, self.n))
        t[:, ok] = self.t.T[:, s[ok]] * self.t.cover[s[ok]]
        cov = np.zeros(self.n, bool)
        cov[ok] = self.t.cover[s[ok]] > 0
        y = amp @ t
        ww = w * cov
        A = (self.P * ww) @ self.P.T
        c = np.linalg.solve(A, (self.P * ww) @ (flux - y))
        return np.where(cov, y + c @ self.P, np.nan), cov


def poly_chi2(P, flux, w):
    """chi^2 of a cubic fitted to the pixels with weight."""
    if (w > 0).sum() <= N_POLY + 1:
        return 0.0
    A = (P * w) @ P.T
    b = (P * w) @ flux
    A[np.diag_indices(len(A))] *= 1 + 1e-10
    return float(w @ flux**2 - b @ np.linalg.solve(A, b))


def star_scan(flux, w, loglam, tpl: Templates, P):
    """The single-star hypothesis: every template alone, over +-1,200 km/s. (gain, lag, index)."""
    lags = np.arange(-int(STAR_VMAX / S.PIX_KMS), int(STAR_VMAX / S.PIX_KMS) + 1)
    off = int(np.round((loglam[0] - tpl.loglam0) / S.DLOG))
    n, J = len(loglam), tpl.T.shape[0]
    A = (P * w) @ P.T
    A[np.diag_indices(len(A))] *= 1 + 1e-10
    Li = np.linalg.inv(np.linalg.cholesky(A))
    y = Li @ ((P * w) @ flux)
    r = w * flux - (P.T * w[:, None]) @ (Li.T @ y)                # weighted residual from the cubic
    gain = np.zeros((len(lags), J))
    amp = np.zeros((len(lags), J))
    for q, lg in enumerate(lags):
        t = tpl.T[:, off - lg:off - lg + n]
        h = t @ r
        V = (t * w) @ P.T @ Li.T
        g = (t * t) @ w - np.sum(V * V, axis=1)
        a = np.where((h > 0) & (g > 0), h / np.maximum(g, 1e-300), 0.0)
        gain[q], amp[q] = a * h, a
    return gain, amp, lags


# --- Putting the hypotheses together ---------------------------------------------------------------

def refine_peak(gain, k: int):
    """Sub-pixel position and curvature of a maximum from the parabola through three points."""
    if k <= 0 or k >= len(gain) - 1 or min(gain[k - 1], gain[k + 1]) < 0:
        return float(k), np.nan
    a, b, c = gain[k - 1], gain[k], gain[k + 1]
    den = a - 2 * b + c
    if den >= 0:
        return float(k), np.nan
    return k + 0.5 * (a - c) / den, float(np.sqrt(-2.0 / den))     # Delta chi^2 = 1


def weights(flux, ivar, loglam):
    """Inverse variances with a 1.5% calibration floor, and the 5577 A sky line cut out."""
    from scipy.ndimage import uniform_filter1d
    lam = 10.0**loglam
    level = uniform_filter1d(np.where(ivar > 0, flux, 0.0), 101) / np.maximum(
        uniform_filter1d((ivar > 0).astype(float), 101), 0.02)
    w = np.where(ivar > 0, 1.0 / (1.0 / np.where(ivar > 0, ivar, 1.0) + (SYS_ERR * level) ** 2), 0.0)
    w[(lam > 5565) & (lam < 5592)] = 0.0
    return w


def classify(flux, ivar, loglam, fit_gal: Fitter, fit_qso: Fitter, stars: Templates, keep: bool = False):
    """Best and second-best reading of one spectrum. Nothing about SDSS's answer enters."""
    flux, ivar = np.asarray(flux, float), np.asarray(ivar, float)
    w = weights(flux, ivar, loglam)
    n_pix = int((w > 0).sum())
    out = {"n_pix": n_pix}
    if n_pix < 1000:
        return {**out, "class": "NONE", "z": np.nan, "score": 0.0, "confidence": 0.0}
    P = fit_gal.P
    total = poly_chi2(P, flux, w)
    ln_n = np.log(n_pix)
    cands = []                                        # (score, class, z, lag index, amplitudes, err)
    curves = {}
    for name, ft in (("GALAXY", fit_gal), ("QSO", fit_qso)):
        gain, chi_poly, amp, npix = ft.run(flux, w)
        # pixels the templates do not reach get their own cubic: put both parts together
        lag = ft.lag
        curves[name] = (10.0 ** (lag * S.DLOG) - 1, gain)
        order = np.argsort(-gain)[:400]
        used = []
        for k in order:
            if gain[k] <= 0 or len(used) >= 6:
                break
            if any(abs(k - u) < (15 if name == "GALAXY" else 45) for u in used):
                continue
            used.append(k)
            s = ft.shift[k] + np.arange(ft.n)
            ok = (s >= 0) & (s < ft.t.T.shape[1])
            cov = np.zeros(ft.n, bool)
            cov[ok] = ft.t.cover[s[ok]] > 0
            rest = np.where(cov, 0.0, w)
            free = int((amp[k] > 0).sum()) + (N_POLY if (rest > 0).sum() > 50 else 0)
            chi2 = chi_poly[k] - gain[k] + poly_chi2(P, flux, rest)
            pos, err = refine_peak(gain, k)
            z = 10.0 ** ((lag[0] + pos) * S.DLOG) - 1
            cands.append((total - chi2 - free * ln_n, name, z, k, amp[k].copy(), err, chi2))
    gs, amps, lags = star_scan(flux, w, loglam, stars, P)
    for j in np.argsort(-gs.max(axis=0))[:3]:
        q = int(np.argmax(gs[:, j]))
        pos, err = refine_peak(gs[:, j], q)
        z = 10.0 ** ((lags[0] + pos) * S.DLOG) - 1
        cands.append((gs[q, j] - 2 * ln_n, "STAR", z, int(j), amps[q, j], err, total - gs[q, j]))
    cands.sort(key=lambda c: -c[0])
    best = cands[0]
    chi2_red = max(best[6] / max(n_pix - 10, 1), 1.0)

    def same(a, b):
        tol = 3000.0 if "QSO" in (a[1], b[1]) else 1000.0
        return abs(np.log((1 + a[2]) / (1 + b[2]))) * S.C_KMS < tol

    rivals = [c for c in cands[1:] if not same(best, c)]
    second = rivals[0] if rivals else (0.0, "NONE", np.nan)
    out.update({"class": best[1], "z": best[2], "z_err": best[5] * S.DLOG * np.log(10) * (1 + best[2]) * np.sqrt(chi2_red),
                "score": best[0] / chi2_red, "chi2_red": chi2_red,
                "confidence": (best[0] - max(second[0], 0.0)) / chi2_red,
                "class_2": second[1], "z_2": second[2], "index": best[3],
                "class_margin": min([(best[0] - c[0]) / chi2_red for c in cands[1:] if c[1] != best[1]] or [np.inf])})
    if keep:
        out.update({"amp": best[4], "curves": curves, "candidates": cands, "w": w})
    return out


def score_curve(flux, ivar, loglam, families, stars, q) -> np.ndarray:
    """The number our program decides by, at every redshift: the best of its three kinds of template.

    It is the score of ``classify`` (the gain in chi^2 over a plain cubic, less a price for every
    free number), worked out at all redshifts instead of at the best few.
    ``q``: an even grid of log10(1 + z).
    """
    w = weights(flux, ivar, loglam)
    P = families[0].P
    total, ln_n = poly_chi2(P, flux, w), np.log((w > 0).sum())
    score = np.zeros(len(q))

    def put(lz, s):
        k = np.round((lz - q[0]) / (q[1] - q[0])).astype(int)
        ok = (k >= 0) & (k < len(q))
        np.maximum.at(score, k[ok], s[ok])

    for ft in families:
        gain, chi_poly, amp, _ = ft.run(flux, w)
        s = np.zeros(len(gain))
        for k in np.flatnonzero(gain > 0):
            i = ft.shift[k] + np.arange(ft.n)
            ok = (i >= 0) & (i < ft.t.T.shape[1])
            seen = np.zeros(ft.n, bool)
            seen[ok] = ft.t.cover[i[ok]] > 0
            rest = np.where(seen, 0.0, w)
            many = (rest > 0).sum() > 50
            free = (amp[k] > 0).sum() + (N_POLY if many else 0)
            s[k] = total - (chi_poly[k] - gain[k] + poly_chi2(P, flux, rest)) - free * ln_n
        put(ft.lag * S.DLOG, s)
    gain, _, lags = star_scan(flux, w, loglam, stars, P)
    put(lags * S.DLOG, gain.max(axis=1) - 2 * ln_n)
    return score
