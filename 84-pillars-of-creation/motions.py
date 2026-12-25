"""What moved? Displacement of small patches of nebula between 1995 and a later epoch.

The 1995 pixels are never resampled: they are few, large (0.1") and noisy. Instead the later, sharper image
is blurred to 1995's sharpness and looked up at the place of every 1995 pixel. For each patch we then solve

    D95(r) = a T(r + m) + b + a tilted plane        (a, b: brightness scale and offset;  m: the motion)

by least squares, weighting each pixel by its noise.

The blur needs care. No telescope's star image is symmetric: in 1995 its centre of mass sat 10-16 mas from
its bright core. Star fits lock on to the core, but a nebula, being extended, follows the centre of mass.
Aligned on star cores and blurred with a round kernel, the gas then seems to move although nothing did: by 9 mas
in simulate.py, about 4 km/s. So the kernel that turns the later star image into the one of 1995 must know the
lopsidedness (round Gaussians for the blur, their slopes for the asymmetry). It is measured in two ways that can
be compared: on made-up stars drawn with both cameras' published star images (`library_kernel`, the main one),
and on the field's own Gaia stars, whose true motion between the two dates is known (`star_kernel_1995`).

Second trap: "the same filter" on two cameras is not the same filter. The later one is about twice as wide,
so it lets in twice as much starlight scattered by the dust. The 1995 night has an image of just that light
(F547M, no strong lines); the difference images (changes.py) fit a share of it and take it out.

An edge only shows motion across itself, never along itself (the "aperture problem"). So every patch comes
with a 2 x 2 covariance matrix, long in the direction it cannot see, and averages use the full matrices.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import ndimage as ndi

import align as A
import combine as M
import config as C
import epsf
import exposures as E
import gaia
import grid

SIGMAS = (0.45, 0.9, 1.5, 2.4, 4.0, 8.0)          # grid pixels: the round Gaussians of the matching kernel
S_EVEN, S_ODD = (0.7, 1.4, 2.6, 5.0), (1.4, 3.0)   # the kernel fitted on stars: blur, and slopes for lopsidedness
MAS = C.SCALE * 1e3


def kernel_basis(base: np.ndarray, even=S_EVEN, odd=S_ODD) -> list[np.ndarray]:
    """The later image seen through each building block of the kernel."""
    out = [ndi.gaussian_filter(base, s) for s in even]
    for s in odd:
        out += [ndi.gaussian_filter(base, s, order=(0, 1)), ndi.gaussian_filter(base, s, order=(1, 0))]
    return out


def kernel_shift(c: np.ndarray, even=S_EVEN) -> np.ndarray:
    """Centre of mass of a kernel, in grid pixels (right, up): how far it moves extended light."""
    k = len(even)
    return -np.array([c[k::2].sum(), c[k + 1::2].sum()]) / c[:k].sum()


def kernel_stars(year0: float, year1: float, g: gaia.GaiaStars, others: np.ndarray, bright: float = 15.3,
                 faint: float = 19.3, clear: float = 17.0, max_err: float = 4.0) -> dict:
    """Isolated Gaia stars with well-known motion between two dates: positions on the grid at both."""
    r0, r1 = A.star_positions(g, year0), A.star_positions(g, year1)
    X0, Y0 = grid.sky_to_grid(r0[0], r0[1])
    X1, Y1 = grid.sky_to_grid(r1[0], r1[1])
    ok = (g.g > bright) & (g.g < faint) & (np.hypot(r0[2], r1[2]) < max_err) & (g.ruwe < 1.4)
    ok &= (X1 > 25) & (X1 < C.NPIX - 26) & (Y1 > 25) & (Y1 < C.NPIX - 26)
    d = np.hypot(X1[:, None] - others[None, :, 0], Y1[:, None] - others[None, :, 1])
    ok &= ((d > 3.0) & (d < clear)).sum(1) == 0
    return dict(i=np.where(ok)[0], X0=X0[ok], Y0=Y0[ok], X1=X1[ok], Y1=Y1[ok], g=g.g[ok], err=np.hypot(r0[2], r1[2])[ok])


def fit_star_kernel(data, sig, good, X, Y, basis: list[np.ndarray], st: dict, radius: float = 14.0, rounds: int = 25,
                    n_even: int = len(S_EVEN), snr: float = 25.0) -> dict | None:
    """Kernel coefficients c such that every star of the early image is sum(c_k basis_k) of the later one,
    looked up at the star's own Gaia motion. Star by star a brightness and a tilted background are free."""
    coefs = [ndi.spline_filter(b, order=3) for b in basis]
    recs = []
    for j in range(len(st["i"])):
        sel = np.where((np.abs(X - st["X0"][j]) < radius) & (np.abs(Y - st["Y0"][j]) < radius))
        if len(sel[0]) == 0:
            continue
        rr = np.hypot(X[sel] - st["X0"][j], Y[sel] - st["Y0"][j])
        k = rr < radius
        sel = (sel[0][k], sel[1][k])
        g = good[sel]
        core = np.hypot(X[sel] - st["X0"][j], Y[sel] - st["Y0"][j]) < 0.35 * radius
        if g.mean() < 0.85 or not g[core].all():
            continue
        sel = (sel[0][g], sel[1][g])
        x, y = X[sel], Y[sel]
        pos = np.stack([y + st["Y1"][j] - st["Y0"][j], x + st["X1"][j] - st["X0"][j]])
        B = np.stack([ndi.map_coordinates(c, pos, order=3, prefilter=False, mode="nearest") for c in coefs], 1)
        P = np.stack([np.ones(len(x)), (x - st["X0"][j]) / radius, (y - st["Y0"][j]) / radius], 1)
        recs.append(dict(j=j, d=data[sel].astype(float), w=1 / np.hypot(sig[sel].astype(float), 0.02 * np.abs(data[sel])), B=B, P=P))
    if len(recs) < 4:
        return None
    nk = len(basis)
    c = np.zeros(nk)
    c[1] = 1.0
    use = np.ones(len(recs), bool)
    for it in range(rounds):
        chi = []
        for q in recs:                                   # brightness and background of each star
            t = q["B"] @ c
            u = np.concatenate([t[:, None], q["P"] * np.median(np.abs(q["d"]))], 1) * q["w"][:, None]
            p, *_ = np.linalg.lstsq(u, q["d"] * q["w"], rcond=None)
            q["amp"] = p[0]
            e = np.linalg.pinv(u.T @ u)[0, 0] ** 0.5
            q["snr"] = p[0] / e if e > 0 else 0
            chi.append(np.sqrt(np.mean((q["d"] * q["w"] - u @ p) ** 2)))
            # project the background out, so that the kernel fit sees only the star
            Q, _ = np.linalg.qr(q["P"] * q["w"][:, None])
            BB = q["B"] * p[0] * q["w"][:, None]
            dd = q["d"] * q["w"]
            q["rows"], q["rhs"] = BB - Q @ (Q.T @ BB), dd - Q @ (Q.T @ dd)
        chi = np.array(chi)
        amps = np.array([q["amp"] for q in recs])
        use = (np.array([q["snr"] for q in recs]) > snr) & (amps > 0.4 * np.median(amps)) & (amps < 2.5 * np.median(amps)) & (chi < 3.5 * np.median(chi))
        if use.sum() < 4:
            return None
        R = np.concatenate([q["rows"] / max(x, 1) for q, u, x in zip(recs, use, chi) if u])
        h = np.concatenate([q["rhs"] / max(x, 1) for q, u, x in zip(recs, use, chi) if u])
        nrm = np.sqrt((R**2).sum(0))
        H = (R / nrm).T @ (R / nrm) + 1e-5 * np.eye(nk)
        if not np.isfinite(H).all():
            return None
        new = np.linalg.solve(H, (R / nrm).T @ h) / nrm
        new = new / new[:n_even].sum()
        done = np.abs(new - c).max() < 1e-4
        c = new
        if done:
            break
    stars = np.array([q["j"] for q in recs])[use]
    # leave-one-out scatter of the kernel's centre of mass: its real uncertainty
    jk = []
    for drop in np.where(use)[0]:
        k = [q for n, q in enumerate(recs) if use[n] and n != drop]
        R = np.concatenate([q["rows"] for q in k])
        h = np.concatenate([q["rhs"] for q in k])
        nrm = np.sqrt((R**2).sum(0))
        jk.append(kernel_shift(np.linalg.solve((R / nrm).T @ (R / nrm) + 1e-5 * np.eye(nk), (R / nrm).T @ h) / nrm))
    jk = np.array(jk)
    n = len(jk)
    return dict(c=c, stars=stars, shift=kernel_shift(c), err=np.sqrt((n - 1) / n * ((jk - jk.mean(0)) ** 2).sum(0)),
                chi=float(np.median(chi[use])), amp=float(np.median(amps[use])))


@dataclass
class Chip:
    """One 1995 chip ready for matching: its pixels, their place on the grid, and the blurred later image."""
    data: np.ndarray
    sig: np.ndarray
    good: np.ndarray
    X: np.ndarray
    Y: np.ndarray
    coef: np.ndarray                  # spline coefficients of the blurred template
    amp: float
    zero: float
    kernel: np.ndarray                # weights of SIGMAS
    chi: float                        # rms residual / noise after matching
    name: str = ""
    share: float = 0.0                # k, the share of scattered starlight (already taken out of `data`)

    def lookup(self, X, Y, grad: bool = False):
        pos = np.stack([np.asarray(Y, float).ravel(), np.asarray(X, float).ravel()])
        f = lambda p: ndi.map_coordinates(self.coef, p, order=3, prefilter=False, mode="nearest").reshape(np.shape(X))  # noqa: E731
        t = f(pos)
        if not grad:
            return t
        h = 0.25
        ex, ey = np.array([[0.0], [h]]), np.array([[h], [0.0]])
        return t, (f(pos + ex) - f(pos - ex)) / (2 * h), (f(pos + ey) - f(pos - ey)) / (2 * h)


def pixel_box(img: np.ndarray, width: float) -> np.ndarray:
    """Average over a square of the given (fractional) width: the footprint of a big detector pixel."""
    n = int(np.ceil((width - 1) / 2))
    k = np.ones(2 * n + 1)
    k[0] = k[-1] = (width - (2 * n - 1)) / 2 if n else 1.0
    k /= k.sum()
    return ndi.convolve1d(ndi.convolve1d(img, k, axis=0, mode="nearest"), k, axis=1, mode="nearest")


def star_mask(year0: float, year1: float, g: gaia.GaiaStars, extra=None, radius: float = 9.0) -> np.ndarray:
    """Stars move by themselves, so keep them out: discs around every Gaia star at both dates."""
    m = np.zeros((C.NPIX, C.NPIX), bool)
    yy, xx = np.mgrid[-60:61, -60:61]
    rr = np.hypot(xx, yy)
    pts = []
    for y in (year0, year1):
        ra, dec, _ = A.star_positions(g, y)
        X, Y = grid.sky_to_grid(ra, dec)
        r = np.clip(radius + 5.5 * (19.0 - np.nan_to_num(g.g, nan=20)), radius, 58)
        pts += list(zip(X, Y, r))
    pts += [(x, y, radius) for x, y in (extra if extra is not None else [])]
    for x, y, r in pts:
        ix, iy = int(round(x)), int(round(y))
        if not (-60 < ix < C.NPIX + 60 and -60 < iy < C.NPIX + 60):
            continue
        y0, y1, x0, x1 = max(0, iy - 60), min(C.NPIX, iy + 61), max(0, ix - 60), min(C.NPIX, ix + 61)
        if y1 > y0 and x1 > x0:
            m[y0:y1, x0:x1] |= rr[y0 - iy + 60:y1 - iy + 60, x0 - ix + 60:x1 - ix + 60] < r
    return m


def find_stars(img: np.ndarray, err: np.ndarray, k: float = 9.0) -> np.ndarray:
    """Point sources on a mosaic (for masking only): sharp peaks over the local surroundings."""
    f = M.fill_gaps(img)
    f = np.where(np.isfinite(f), f, np.nanmedian(f))
    d = ndi.gaussian_filter(f, 1.0) - ndi.gaussian_filter(f, 2.5)
    s = 1.4826 * ndi.median_filter(np.abs(d[::2, ::2]), 25).repeat(2, 0).repeat(2, 1)[: f.shape[0], : f.shape[1]]
    s = np.maximum(s, 0.3 * np.where(np.isfinite(err), err, np.nanmedian(err)))
    y, x = np.where((d > k * s) & (d == ndi.maximum_filter(d, 9)) & np.isfinite(img))
    return np.stack([x, y], 1)


def prepare(f: E.Frame, al: A.Alignment, later: np.ndarray, mask: np.ndarray, motion=(0.0, 0.0), rounds: int = 3,
            star_kernel: dict | None = None, pm: np.ndarray | None = None, starlight: np.ndarray | None = None,
            share: float | None = None) -> Chip:
    """Blur the later mosaic to one 1995 chip's sharpness and put both on the same footing.

    With `star_kernel` (from `fit_star_kernel`) that blur is the one measured on stars; without it, round
    Gaussians are fitted to the nebula itself, which is only good for tests: it cannot see lopsidedness.
    """
    pm = M.pixmap(f, al) if pm is None else pm
    X, Y = pm[..., 0] + motion[0], pm[..., 1] + motion[1]
    hole = ~np.isfinite(later)
    fill = np.where(hole, np.nanmedian(later), later) if not hole.any() else np.nan_to_num(M.fill_gaps(later, 6), nan=float(np.nanmedian(later)))
    base = pixel_box(fill.astype(np.float64), f.pixscale / C.SCALE)
    avoid = ndi.binary_dilation(hole, iterations=6) | mask
    pos = [Y, X]
    inside = (X > 8) & (X < C.NPIX - 9) & (Y > 8) & (Y < C.NPIX - 9)
    clear = ndi.map_coordinates(avoid.astype(np.float32), pos, order=0, mode="constant", cval=1) < 0.5
    good = inside & clear & ~f.bad & np.isfinite(f.sig) & (f.sig > 0)
    if star_kernel is not None:
        basis = [sum(w * b for w, b in zip(star_kernel["c"], kernel_basis(base)))]
    else:
        basis = [ndi.gaussian_filter(base, s) for s in SIGMAS]
    data = f.data.astype(np.float64)
    if starlight is not None and share is not None:
        data, starlight = data - share * starlight, None
    cols = [ndi.map_coordinates(b, pos, order=3, mode="nearest")[good] for b in basis] + ([starlight[good]] if starlight is not None else [])
    cols = np.stack(cols + [np.full(good.sum(), np.median(fill))], 1)
    d, s = data[good], f.sig[good].astype(float)
    keep = np.ones(len(d), bool)
    s_eff = s.copy()
    for _ in range(rounds):
        W = cols[keep] / s_eff[keep, None]
        nrm = np.sqrt((W**2).sum(0))
        H = (W / nrm).T @ (W / nrm) + 1e-6 * np.eye(cols.shape[1])
        p = np.linalg.solve(H, (W / nrm).T @ (d[keep] / s_eff[keep])) / nrm
        r = d - cols @ p
        chi = 1.4826 * np.median(np.abs(r[keep] / s[keep]))
        # real brightness changes and filter differences scale with the light: a few per cent
        s_eff = np.hypot(s, 0.03 * np.abs(cols @ p))
        keep = np.abs(r) < 5 * s_eff * max(chi, 1)
    nb = len(basis)
    amp = p[:nb].sum()
    model = sum(w * b for w, b in zip(p[:nb], basis)) / amp
    coef = ndi.spline_filter(model, order=3).astype(np.float64)
    k = 0.0 if share is None else share
    if starlight is not None:
        k = float(p[nb])
        data = data - k * starlight
    return Chip(data, f.sig.astype(np.float64), good, pm[..., 0], pm[..., 1], coef, float(amp),
                float(p[-1] * np.median(fill)), p[:nb] / amp, float(chi), f"{f.name}_{f.chip}", k)


def starlight_1995(f: E.Frame, width: float = 1.2) -> np.ndarray:
    """Scattered starlight around one 1995 chip (F547M), smoothed a little and without the stars."""
    ok = ~f.bad & np.isfinite(f.data)
    img = np.where(ok, f.data, 0).astype(np.float64)
    med = ndi.median_filter(np.where(ok, f.data, np.nanmedian(f.data[ok])), 7)
    star = ok & (img - med > 6 * f.sig)
    ok &= ~ndi.binary_dilation(star, iterations=2)
    w = ndi.gaussian_filter(ok.astype(float), width)
    out = ndi.gaussian_filter(np.where(ok, img, 0), width) / np.maximum(w, 1e-3)
    return np.where(w > 0.05, out, med)


def star_kernel_1995(f: E.Frame, pm: np.ndarray, later: np.ndarray, st: dict) -> dict | None:
    """The matching kernel of one 1995 chip, measured on the Gaia stars that both images show."""
    base = pixel_box(np.nan_to_num(M.fill_gaps(later, 6), nan=float(np.nanmedian(later))).astype(np.float64), f.pixscale / C.SCALE)
    seen = ndi.map_coordinates(np.isfinite(later).astype(np.float32), [pm[..., 1], pm[..., 0]], order=1, cval=0) > 0.99
    good = ~f.bad & np.isfinite(f.sig) & (f.sig > 0) & seen
    return fit_star_kernel(f.data, f.sig, good, pm[..., 0], pm[..., 1], kernel_basis(base), st)


def axes(f: E.Frame) -> np.ndarray:
    """2 x 2 matrix: detector pixel offsets -> grid pixel offsets, at the middle of a frame."""
    ny, nx = f.data.shape
    x, y = np.array([0, 10, 0]) + nx / 2, np.array([0, 0, 10]) + ny / 2
    X, Y = grid.sky_to_grid(*f.wcs.all_pix2world(x, y, 0))
    return np.array([[X[1] - X[0], X[2] - X[0]], [Y[1] - Y[0], Y[2] - Y[0]]]) / 10


def library_kernel(f: E.Frame, pm: np.ndarray, late: E.Frame, n: int = 36, seed: int = 1) -> dict:
    """The same kernel from the measured PSF library instead of the few stars of this field.

    A made-up field of n stars is "observed" by both cameras with their library PSFs, without noise, and then
    fitted exactly like the real one. (WFPC2's library PSF comes from 1994-2009 data in general, so changes of
    focus are not in it; the real stars check that.)
    """
    rng = np.random.default_rng(seed)
    J = axes(late)
    ps = epsf.at(epsf.library_name(late.instrument, late.filter), late.data.shape[1] / 2, late.data.shape[0] / 2)
    half = 26
    gy, gx = np.mgrid[-half:half + 1, -half:half + 1].astype(float)
    Ji = np.linalg.inv(J)
    c14 = ndi.spline_filter(ps, order=3)
    ny, nx = f.data.shape
    ex, ey = pm[..., 0], pm[..., 1]
    inside = (ex > 60) & (ex < C.NPIX - 61) & (ey > 60) & (ey < C.NPIX - 61)
    inside[:20], inside[-20:], inside[:, :20], inside[:, -20:] = False, False, False, False
    gi, gj = np.where(inside)
    pick, X0, Y0 = [], [], []
    for _ in range(4000):
        q = rng.integers(len(gi))
        X, Y = ex[gi[q], gj[q]] + rng.uniform(-1, 1), ey[gi[q], gj[q]] + rng.uniform(-1, 1)
        if all(np.hypot(X - a, Y - b) > 60 for a, b in zip(X0, Y0)):
            pick.append(q)
            X0.append(X)
            Y0.append(Y)
        if len(X0) == n:
            break
    X0, Y0 = np.array(X0), np.array(Y0)
    sharp = np.zeros((C.NPIX, C.NPIX))
    data = np.zeros((ny, nx))
    Jf = np.linalg.inv(axes(f))
    lib = epsf.library_name(f.instrument, f.filter)
    for q, X, Y in zip(pick, X0, Y0):
        ix, iy = int(round(X)), int(round(Y))
        ux, uy = gx - (X - ix), gy - (Y - iy)
        pos = [epsf.HALF + epsf.OVER * (Ji[1, 0] * ux + Ji[1, 1] * uy), epsf.HALF + epsf.OVER * (Ji[0, 0] * ux + Ji[0, 1] * uy)]
        sharp[iy - half:iy + half + 1, ix - half:ix + half + 1] += ndi.map_coordinates(c14, pos, order=3, prefilter=False, cval=0)
        i, j = gi[q], gj[q]
        s = np.s_[max(0, i - 14):i + 15, max(0, j - 14):j + 15]
        dX, dY = ex[s] - X, ey[s] - Y
        dx, dy = Jf[0, 0] * dX + Jf[0, 1] * dY, Jf[1, 0] * dX + Jf[1, 1] * dY
        c95 = ndi.spline_filter(epsf.at(lib, *epsf.position_in_library(f.instrument, f.chip, j, i)), order=3)
        data[s] += ndi.map_coordinates(c95, [epsf.HALF + epsf.OVER * dy, epsf.HALF + epsf.OVER * dx], order=3, prefilter=False, cval=0)
    sharp = ndi.uniform_filter(sharp, 1)
    base = pixel_box(sharp, f.pixscale / C.SCALE)
    st = dict(i=np.arange(len(X0)), X0=X0, Y0=Y0, X1=X0, Y1=Y0)
    sig = np.sqrt(1e-7 + 1e-5 * np.abs(data))                 # weights like those of a bright star
    k = fit_star_kernel(data, sig, np.ones((ny, nx), bool), ex, ey, kernel_basis(base), st)
    return k | dict(library=True)


def solve_patch(c: Chip, sel: np.ndarray, m0=(0.0, 0.0), iters: int = 12, plane: bool = False, clip: float = 5.0) -> dict | None:
    """Motion of one patch (pixels `sel` of a chip), in grid pixels, with its covariance."""
    X, Y, d, s = c.X[sel], c.Y[sel], c.data[sel], c.sig[sel]
    if len(d) < 40:
        return None
    m = np.array(m0, float)
    a, scale = c.amp, np.median(np.abs(d)) + 1e-300
    w = 1 / s
    x0, y0 = X.mean(), Y.mean()
    extra = [np.full_like(d, scale)] + ([(X - x0) / 25 * scale, (Y - y0) / 25 * scale] if plane else [])
    for it in range(iters):
        t, gx, gy = c.lookup(X + m[0], Y + m[1], grad=True)
        J = np.stack([a * gx, a * gy, t] + extra, 1)
        H = (J * w[:, None]).T @ (J * w[:, None])
        D = np.sqrt(np.diag(H)) + 1e-300
        try:
            cov = np.linalg.inv(H / D[:, None] / D[None, :] + 1e-10 * np.eye(len(D))) / D[:, None] / D[None, :]
        except np.linalg.LinAlgError:
            return None
        p = cov @ ((J * w[:, None]).T @ (d * w))         # p[:2] = change of m; p[2] = a; p[3:] = background
        r = d - J @ p
        step = np.clip(p[:2], -1.0, 1.0)
        m, a = m + step, p[2]
        chi = np.sqrt(np.mean((r * w) ** 2))
        # robust weights: one missed cosmic ray must not steer a patch
        q = np.abs(r) / s / max(1.4826 * np.median(np.abs(r) / s), 1.0)
        w = 1 / s * np.where(q > clip, 0, np.where(q > 2.0, np.sqrt(2.0 / np.maximum(q, 2.0)), 1))
        if np.abs(step).max() < 2e-3 and it > 2:
            break
    if not np.isfinite(m).all() or np.abs(m).max() > 12:
        return None
    return dict(m=m, cov=cov[:2, :2] * max(chi, 1.0) ** 2, a=a, chi=chi, n=len(d), light=float(np.median(d)),
                contrast=float((np.percentile(c.lookup(X, Y), 95) - np.percentile(c.lookup(X, Y), 5)) * abs(a) / np.median(s)))


def motion_map(chips: list[Chip], size: float = 50.0, step: float = 25.0, min_fill: float = 0.75, m0=(0.0, 0.0),
               plane: bool = False) -> list[dict]:
    """solve_patch on a regular net of square patches (size and step in grid pixels: 50 = 2 arcsec)."""
    out = []
    for c in chips:
        pix = (c.X.max() - c.X.min()) / c.X.shape[1]             # grid pixels per detector pixel, roughly
        need = min_fill * (size / pix) ** 2
        y0 = np.arange(np.ceil(c.Y.min() / step) * step, c.Y.max(), step)
        x0 = np.arange(np.ceil(c.X.min() / step) * step, c.X.max(), step)
        gi, gj = np.where(c.good)
        if len(gi) < 100:                                        # this chip and the later image do not overlap
            continue
        ix = np.floor(c.X[gi, gj] / step).astype(int)
        iy = np.floor(c.Y[gi, gj] / step).astype(int)
        nb = int(np.ceil(size / 2 / step)) + 1
        cell: dict[tuple[int, int], list] = {}
        order = np.lexsort((ix, iy))
        keys = np.stack([iy[order], ix[order]], 1)
        cut = np.where(np.any(np.diff(keys, axis=0) != 0, axis=1))[0] + 1
        for grp in np.split(order, cut):
            cell[(iy[grp[0]], ix[grp[0]])] = grp
        for cy in y0:
            for cx in x0:
                jx, jy = int(np.floor(cx / step)), int(np.floor(cy / step))
                g = [cell[k] for k in ((jy + v, jx + u) for v in range(-nb, nb + 1) for u in range(-nb, nb + 1)) if k in cell]
                if not g:
                    continue
                g = np.concatenate(g)
                near = (np.abs(c.X[gi[g], gj[g]] - cx) < size / 2) & (np.abs(c.Y[gi[g], gj[g]] - cy) < size / 2)
                if near.sum() < need:
                    continue
                r = solve_patch(c, (gi[g][near], gj[g][near]), m0=m0, plane=plane)
                if r:
                    out.append(dict(r, X=cx, Y=cy, chip=c.name))
    return out


def table(patches: list[dict]) -> dict[str, np.ndarray]:
    g = lambda k: np.array([p[k] for p in patches])  # noqa: E731
    return dict(X=g("X"), Y=g("Y"), m=g("m") * MAS, cov=g("cov") * MAS**2, a=g("a"), chi=g("chi"), n=g("n"),
                contrast=g("contrast"), light=g("light"), chip=np.array([p["chip"] for p in patches]))


def patches_in(c: Chip, ok: np.ndarray, size: float, origin: tuple[float, float] = (0.0, 0.0), fill: float = 0.6) -> list[tuple]:
    """The pixels marked `ok`, sorted into square patches of `size` grid pixels, at least `fill` of each patch covered."""
    i, j = np.where(ok)
    key = np.floor((c.Y[i, j] - origin[1]) / size).astype(int) * 10000 + np.floor((c.X[i, j] - origin[0]) / size).astype(int)
    o = np.argsort(key, kind="stable")
    cut = np.where(np.diff(key[o]))[0] + 1
    pix = (c.X.max() - c.X.min()) / c.X.shape[1]
    return [(a, b) for a, b in zip(np.split(i[o], cut), np.split(j[o], cut)) if len(a) > fill * (size / pix) ** 2]


def _slopes(c: Chip, P: list[tuple], m: np.ndarray) -> np.ndarray:
    """Slope of every patch's chi-squared with respect to its shift m (patches x 2); brightness, zero and tilt are free."""
    I, J = np.concatenate([p[0] for p in P]), np.concatenate([p[1] for p in P])
    size = [len(p[0]) for p in P]
    n = np.cumsum([0] + size)
    X, Y, D, W = c.X[I, J], c.Y[I, J], c.data[I, J], 1 / c.sig[I, J]
    T, GX, GY = c.lookup(X + np.repeat(m[:, 0], size), Y + np.repeat(m[:, 1], size), grad=True)
    out = np.zeros((len(P), 2))
    for k in range(len(P)):
        s = slice(n[k], n[k + 1])
        x, y, w, q = X[s], Y[s], W[s], np.median(np.abs(D[s]))
        Q, _ = np.linalg.qr(np.stack([T[s], np.full_like(x, q), (x - x.mean()) / 25 * q, (y - y.mean()) / 25 * q], 1) * w[:, None])
        r = D[s] * w
        r = r - Q @ (Q.T @ r)
        G = c.amp * np.stack([GX[s], GY[s]], 1) * w[:, None]
        G = G - Q @ (Q.T @ G)
        z = np.abs(r) / max(1.4826 * np.median(np.abs(r)), 1)
        out[k] = (G * np.where(z > 4, 0, np.where(z > 2, 2 / np.maximum(z, 2), 1))[:, None]).T @ r / max(np.mean(r**2), 1)
    return out


def joint_fit(c: Chip, P: list[tuple], start, about: tuple[float, float] | None = None, unit: float = 50.0, h: float = 0.4,
              rounds: int = 15) -> tuple[np.ndarray, np.ndarray]:
    """One motion for many patches at once, for patches too weak to be fitted one by one.

    In a weak patch noise gives chi-squared many small dips, and `solve_patch` settles in the one nearest to its
    start, so the average of many such patches mostly returns the start. Here the slopes of all patches are added up
    first, and the sum is brought to zero. The numbers fitted (mas) are a common shift (right, up) and, if `about`
    names a centre, a growth: the outward motion at `unit` grid pixels from it. Returns them with their errors,
    from resampling the patches. The faintest gas needs still more care: see `joint_scan`.
    """
    n = len(P)
    G = np.tile(np.eye(2), (n, 1, 1))
    if about is not None:
        r = np.array([(c.X[p].mean() - about[0], c.Y[p].mean() - about[1]) for p in P]) / unit
        G = np.concatenate([G, r[:, :, None]], 2)
    p = np.array(start, float) / MAS
    for _ in range(rounds):
        m = G @ p
        g = _slopes(c, P, m)
        a, b, d, e = (_slopes(c, P, m + h * np.array(u)) for u in ((1, 0), (-1, 0), (0, 1), (0, -1)))
        J = np.einsum("nia,nij,njb->nab", G, np.stack([(a - b) / (2 * h), (d - e) / (2 * h)], -1), G)
        g = np.einsum("nia,ni->na", G, g)
        step = np.clip(-np.linalg.solve(J.sum(0), g.sum(0)), -1.0, 1.0)
        p = p + step
        if np.abs(step).max() < 0.02:
            break
    rng, boot = np.random.default_rng(1), []
    for _ in range(500):
        q = rng.integers(n, size=n)
        boot.append(-np.linalg.solve(J[q].sum(0), g[q].sum(0)))
    boot = np.array(boot)
    return p * MAS, 1.4826 * np.median(np.abs(boot - np.median(boot, 0)), 0) * MAS


def _misfits(c: Chip, P: list[tuple], m, unit: np.ndarray | None = None) -> np.ndarray:
    """How badly every patch fits at the common shift m (grid pixels), with brightness, zero and tilt free: squares of the
    residuals in units of `unit`, those beyond two units counting less. Without `unit`: the scatter of the residuals."""
    I, J = np.concatenate([p[0] for p in P]), np.concatenate([p[1] for p in P])
    n = np.cumsum([0] + [len(p[0]) for p in P])
    X, Y, D, W = c.X[I, J], c.Y[I, J], c.data[I, J], 1 / c.sig[I, J]
    T = c.lookup(X + m[0], Y + m[1])
    out = np.zeros(len(P))
    for k in range(len(P)):
        s = slice(n[k], n[k + 1])
        x, y, w, q = X[s], Y[s], W[s], np.median(np.abs(D[s]))
        Q, _ = np.linalg.qr(np.stack([T[s], np.full_like(x, q), (x - x.mean()) / 25 * q, (y - y.mean()) / 25 * q], 1) * w[:, None])
        r = D[s] * w
        r = np.abs(r - Q @ (Q.T @ r))
        if unit is None:
            out[k] = 1.4826 * np.median(r)
        else:
            z = r / unit[k]
            out[k] = np.where(z < 2, z**2, np.where(z < 4, 4 * z - 4, 12)).sum()
    return out


def joint_scan(c: Chip, P: list[tuple], reach: tuple[float, float] = (4.0, 5.0), step: float = 0.5, boot: int = 500) -> dict:
    """The common shift of many weak patches, looked for everywhere instead of from a start.

    Even the summed slopes of `joint_fit` can lead into a side dip, and then two starts that agree prove little. Here the
    misfit of all patches together is worked out for every common shift within `reach` (grid pixels, right and up), and the
    lowest point wins. Whether that is an answer at all, resampling the patches decides: a real dip stays where it is, an
    accidental one jumps about.

    All in mas: `best` (right, up) with `err`, `low` and `high` (the middle 95% of the resampled answers), and the misfit
    along "up", each time with the best shift to the right.
    """
    xs, ys = np.arange(-reach[0], reach[0] + step / 2, step), np.arange(-reach[1], reach[1] + step / 2, step)
    unit = np.maximum(np.min([_misfits(c, P, (x, y)) for x in xs[::2] for y in ys[::2]], 0), 1.0)
    cube = np.array([[_misfits(c, P, (x, y), unit) for x in xs] for y in ys])                  # up, right, patches

    def lowest(s: np.ndarray) -> np.ndarray:
        z = ndi.zoom(s, 10, order=3, mode="nearest")                                         # ten times finer, smoothly
        j, i = np.unravel_index(z.argmin(), z.shape)
        return np.array([xs[0] + (xs[-1] - xs[0]) * i / (z.shape[1] - 1), ys[0] + (ys[-1] - ys[0]) * j / (z.shape[0] - 1)]) * MAS

    rng, n, all_of_them = np.random.default_rng(1), len(P), cube.sum(2)
    again = np.array([lowest(cube[:, :, rng.integers(n, size=n)].sum(2)) for _ in range(boot)])
    curve = all_of_them.min(1)
    return dict(best=lowest(all_of_them), err=1.4826 * np.median(np.abs(again - np.median(again, 0)), 0), low=np.percentile(again, 2.5, 0),
                high=np.percentile(again, 97.5, 0), up=ys * MAS, misfit=curve - curve.min())


def prepare_mosaics(early: np.ndarray, err: np.ndarray, later: np.ndarray, mask: np.ndarray, smooth: float = 0.8,
                    box: tuple[slice, slice] | None = None, name: str = "mosaic", kernel: float | None = None) -> Chip:
    """The same matching between two mosaics on the grid (2014 against 2021: same camera, similar sharpness).

    The earlier image is smoothed very slightly so that the later one only ever has to be blurred, never
    sharpened. The noise is kept at its unsmoothed value: smoothing correlates pixels, it adds no information.
    """
    hole = ~np.isfinite(early) | ~np.isfinite(later) | ~np.isfinite(err)
    f1 = np.nan_to_num(M.fill_gaps(early, 6), nan=float(np.nanmedian(early))).astype(np.float64)
    f2 = np.nan_to_num(M.fill_gaps(later, 6), nan=float(np.nanmedian(later))).astype(np.float64)
    d_img = ndi.gaussian_filter(f1, smooth)
    good = ~(ndi.binary_dilation(hole, iterations=4) | mask)
    good[:8], good[-8:], good[:, :8], good[:, -8:] = False, False, False, False
    if box:
        b = np.zeros_like(good)
        b[box] = True
        good &= b
    widths = SIGMAS if kernel is None else (kernel,)
    basis = [ndi.gaussian_filter(f2, s) for s in widths]
    pick = np.flatnonzero(good.ravel())[::7]
    cols = np.stack([b.ravel()[pick] for b in basis] + [np.full(len(pick), np.median(f2))], 1)
    d, s = d_img.ravel()[pick], err.ravel()[pick].astype(float)
    keep, s_eff = np.ones(len(d), bool), s.copy()
    for _ in range(4):
        W = cols[keep] / s_eff[keep, None]
        nrm = np.sqrt((W**2).sum(0))
        p = np.linalg.solve((W / nrm).T @ (W / nrm) + 1e-6 * np.eye(cols.shape[1]), (W / nrm).T @ (d[keep] / s_eff[keep])) / nrm
        r = d - cols @ p
        chi = 1.4826 * np.median(np.abs(r[keep] / s[keep]))
        s_eff = np.hypot(s, 0.03 * np.abs(cols @ p))
        keep = np.abs(r) < 5 * s_eff * max(chi, 1)
    amp = p[:-1].sum()
    coef = ndi.spline_filter(sum(w * b for w, b in zip(p[:-1], basis)) / amp, order=3).astype(np.float64)
    Y, X = np.mgrid[0:C.NPIX, 0:C.NPIX].astype(np.float32)
    return Chip(d_img, np.where(hole, 1e3, err).astype(np.float64), good, X, Y, coef, float(amp), float(p[-1] * np.median(f2)),
                p[:-1] / amp, float(chi), name)
