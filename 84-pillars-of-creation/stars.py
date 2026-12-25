"""Star positions and brightnesses on single exposures, by fitting a small pixel-integrated PSF.

The point-spread function's core is modelled as a Gaussian integrated over each pixel (that matters: a
WFPC2 wide-field pixel is wider than the star image on it), on top of a tilted plane of nebular light.
"""

from __future__ import annotations

import numpy as np
from scipy.special import erf

SQ2 = np.sqrt(2.0)


def _gauss_int(edges: np.ndarray, s: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Integral of a unit Gaussian over each pixel, and its derivatives with respect to centre and width."""
    u = edges / (SQ2 * s)
    e = erf(u)
    g = np.exp(-(u**2)) / (np.sqrt(2 * np.pi) * s)
    f = 0.5 * (e[..., 1:] - e[..., :-1])
    dc = -(g[..., 1:] - g[..., :-1])
    ds = -(edges[..., 1:] * g[..., 1:] - edges[..., :-1] * g[..., :-1]) / s
    return f, dc, ds


def fit(img: np.ndarray, sig: np.ndarray, bad: np.ndarray, x0, y0, s0: float, half: int = 4,
        free_width: bool = False, iters: int = 25) -> dict[str, np.ndarray]:
    """Fit all stars at once. Positions are 0-based pixel coordinates (pixel centres at integers).

    Parameters per star: flux, x, y, [width], and a plane for the background. Damped Gauss-Newton.
    """
    x0, y0 = np.asarray(x0, float), np.asarray(y0, float)
    n = len(x0)
    ny, nx = img.shape
    o = np.arange(-half, half + 1)
    ix, iy = np.round(x0).astype(int), np.round(y0).astype(int)
    inside = (ix >= half) & (ix < nx - half) & (iy >= half) & (iy < ny - half)
    jx = np.clip(ix[:, None, None] + o[None, None, :], 0, nx - 1)
    jy = np.clip(iy[:, None, None] + o[None, :, None], 0, ny - 1)
    d = img[jy, jx].astype(float)
    w = 1.0 / sig[jy, jx].astype(float) ** 2
    m = bad[jy, jx] | ~np.isfinite(d) | ~np.isfinite(w)
    d = np.where(m, 0.0, d)
    w = np.where(m, 0.0, w)
    gx = np.broadcast_to(o[None, None, :], d.shape).astype(float)
    gy = np.broadcast_to(o[None, :, None], d.shape).astype(float)
    cx, cy = x0 - ix, y0 - iy
    s = np.full(n, float(s0))
    np_ = 7 if free_width else 6
    edges = np.arange(-half - 0.5, half + 1.0)
    lam = np.full(n, 1e-3)

    def design(cx, cy, s):
        fx, dxc, dxs = _gauss_int(edges[None, :] - cx[:, None], s[:, None])
        fy, dyc, dys = _gauss_int(edges[None, :] - cy[:, None], s[:, None])
        p = fy[:, :, None] * fx[:, None, :]
        px = fy[:, :, None] * dxc[:, None, :]
        py = dyc[:, :, None] * fx[:, None, :]
        ps = dys[:, :, None] * fx[:, None, :] + fy[:, :, None] * dxs[:, None, :]
        return p, px, py, ps

    def linear(p):
        """Best flux and background plane for a fixed PSF shape and position."""
        A = np.stack([p, np.ones_like(p), gx, gy], -1).reshape(n, -1, 4)
        W = w.reshape(n, -1)
        M = np.einsum("nki,nk,nkj->nij", A, W, A) + 1e-30 * np.eye(4)
        b = np.einsum("nki,nk,nk->ni", A, W, d.reshape(n, -1))
        scale = np.sqrt(np.einsum("nii->ni", M)) + 1e-300
        M2 = M / scale[:, :, None] / scale[:, None, :] + 1e-10 * np.eye(4)
        c = np.linalg.solve(M2, (b / scale)[..., None])[..., 0] / scale
        r = d - np.einsum("nki,ni->nk", A, c).reshape(d.shape)
        return c, (w * r * r).sum((1, 2)), r

    p, px, py, ps = design(cx, cy, s)
    c, chi2, r = linear(p)
    cov = np.full((n, np_, np_), np.nan)
    for _ in range(iters):
        cols = [p, c[:, 0, None, None] * px, c[:, 0, None, None] * py]
        if free_width:
            cols.append(c[:, 0, None, None] * ps)
        J = np.stack(cols + [np.ones_like(p), gx, gy], -1).reshape(n, -1, np_)
        W = w.reshape(n, -1)
        H = np.einsum("nki,nk,nkj->nij", J, W, J)
        g = np.einsum("nki,nk,nk->ni", J, W, r.reshape(n, -1))
        sc = np.sqrt(np.einsum("nii->ni", H)) + 1e-300
        Hn = H / sc[:, :, None] / sc[:, None, :]
        step = np.linalg.solve(Hn + (lam[:, None, None] + 1e-9) * np.eye(np_), (g / sc)[..., None])[..., 0] / sc
        nxc = np.clip(cx + np.clip(np.nan_to_num(step[:, 1]), -0.5, 0.5), -half + 1.0, half - 1.0)
        nyc = np.clip(cy + np.clip(np.nan_to_num(step[:, 2]), -0.5, 0.5), -half + 1.0, half - 1.0)
        ns = np.clip(s + np.clip(np.nan_to_num(step[:, 3]), -0.2, 0.2), 0.25, 3.0) if free_width else s
        p2, px2, py2, ps2 = design(nxc, nyc, ns)
        c2, chi2_2, r2 = linear(p2)
        good = chi2_2 <= chi2
        for a, b in ((cx, nxc), (cy, nyc), (chi2, chi2_2)):
            a[good] = b[good]
        s = np.where(good, ns, s)
        for a, b in ((p, p2), (px, px2), (py, py2), (ps, ps2), (r, r2), (c, c2)):
            a[good] = b[good]
        lam = np.where(good, lam * 0.3, np.minimum(lam * 8, 1e6))
    ok = inside & ((w > 0).sum((1, 2)) > 0.7 * d[0].size) & (w[:, half - 1:half + 2, half - 1:half + 2] > 0).all((1, 2))
    Hs = Hn + 1e-9 * np.eye(np_)
    try:
        cov = np.linalg.inv(Hs) / sc[:, :, None] / sc[:, None, :]
    except np.linalg.LinAlgError:
        cov = np.stack([np.linalg.pinv(q) for q in Hs]) / sc[:, :, None] / sc[:, None, :]
    dof = np.maximum((w > 0).sum((1, 2)) - np_, 1)
    err = np.sqrt(np.abs(np.einsum("nii->ni", cov)))
    return dict(x=cx + ix, y=cy + iy, flux=c[:, 0], width=s, bkg=c[:, 1], e_flux=err[:, 0], ex=err[:, 1], ey=err[:, 2],
                chi2=chi2 / dof, ok=ok & np.isfinite(err).all(1), peak=d[:, half - 1:half + 2, half - 1:half + 2].max((1, 2)))
