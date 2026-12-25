"""Fit a tilted, glowing ring to an image, blurred as the telescope blurred it.

The model on the sky: a flat circular ring seen at an angle, so an ellipse. Its brightness falls off as a Gaussian on
both sides of the radius `a` (measured in the ring's own plane), and may vary slowly around the ring (a Fourier
series up to three waves). Inside it sits the debris (a round Gaussian), and close by are Star 3 and a faint star. All of
it is convolved with the point-spread function, put on the camera's pixels and compared with the counts. Everything that
enters linearly (brightnesses, background) is solved exactly at each step; only shape and position are searched.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import least_squares

WAVES = 3


@dataclass
class Shot:
    """A cutout around the supernova, with the map from the sky (arcsec east, north) to its pixels."""
    data: np.ndarray
    sig: np.ndarray
    bad: np.ndarray
    p0: np.ndarray                          # pixel of the grid's centre (0-based, in this cutout)
    A: np.ndarray                           # pixels per arcsec: d(x, y)/d(east, north)
    psf: np.ndarray                         # star shape sampled `over` times per pixel, odd size, peak in the middle
    over: int = 1
    stars: list = field(default_factory=list)      # (east, north) of stars in or next to the cutout
    curve: int = 1                          # order of the background: 0 constant, 1 plane, 2 parabola

    def __post_init__(self):
        ny, nx = self.data.shape
        o = self.over
        half = self.psf.shape[0] // 2
        # an oversampled canvas, a little larger than the cutout, whose nodes include every pixel centre
        self.pad = int(np.ceil(half / o)) + 1
        self.cy, self.cx = (ny + 2 * self.pad) * o, (nx + 2 * self.pad) * o
        gy, gx = np.mgrid[:self.cy, :self.cx].astype(float) / o - self.pad
        Ai = np.linalg.inv(self.A)
        self.E = Ai[0, 0] * (gx - self.p0[0]) + Ai[0, 1] * (gy - self.p0[1])
        self.N = Ai[1, 0] * (gx - self.p0[0]) + Ai[1, 1] * (gy - self.p0[1])
        self.pick = np.s_[self.pad * o:(self.pad + ny) * o:o, self.pad * o:(self.pad + nx) * o:o]
        self.shape = [int(2 ** np.ceil(np.log2(n + self.psf.shape[0]))) for n in (self.cy, self.cx)]
        k = np.zeros(self.shape)
        k[:self.psf.shape[0], :self.psf.shape[1]] = self.psf / (self.psf.sum())
        self.K = np.fft.rfft2(np.roll(k, (-half, -half), (0, 1)))
        self.w = np.where(self.bad | ~np.isfinite(self.data), 0.0, 1 / self.sig)
        self.d = np.where(self.w > 0, self.data, 0.0)
        y, x = np.mgrid[:ny, :nx].astype(float)
        x, y = (x - self.p0[0]) / nx, (y - self.p0[1]) / ny
        terms = [np.ones_like(x)] + ([x, y] if self.curve > 0 else []) + ([x * x, x * y, y * y] if self.curve > 1 else [])
        self.back = terms
        spline = ndi.spline_filter(self.psf / self.psf.sum() * o * o, order=3)
        yy, xx = np.mgrid[:ny, :nx].astype(float)
        self.fixed = []
        for e, n in self.stars:
            sx, sy = self.p0 + self.A @ np.array([e, n])
            self.fixed.append(ndi.map_coordinates(spline, [half + o * (yy - sy), half + o * (xx - sx)], order=3, prefilter=False, cval=0.0))

    def blur(self, img: np.ndarray) -> np.ndarray:
        return np.fft.irfft2(np.fft.rfft2(img, self.shape) * self.K, self.shape)[:self.cy, :self.cx][self.pick]


def ring_parts(E, N, e0, n0, a, q, pa, s, waves: int = WAVES) -> list[np.ndarray]:
    """Images of unit-amplitude ring components: constant, cos, sin, cos 2, ... around the ring."""
    t = np.radians(pa)
    u = (E - e0) * np.sin(t) + (N - n0) * np.cos(t)                    # along the major axis
    v = ((E - e0) * np.cos(t) - (N - n0) * np.sin(t)) / q              # across it, stretched to the ring's own plane
    r = np.hypot(u, v)
    g = np.exp(-0.5 * ((r - a) / s) ** 2)
    g[np.abs(r - a) > 6 * s] = 0.0
    c, d = np.where(r > 0, u / np.maximum(r, 1e-9), 1.0), np.where(r > 0, v / np.maximum(r, 1e-9), 0.0)
    out = [g]
    ck, sk = c, d
    for _ in range(waves):
        out += [g * ck, g * sk]
        ck, sk = ck * c - sk * d, sk * c + ck * d
    return out


NAMES = ("e0", "n0", "a", "q", "pa", "s", "sd", "de", "dn")
START = dict(e0=0.0, n0=0.0, a=0.81, q=0.73, pa=84.0, s=0.06, sd=0.06, de=0.0, dn=0.0)
LOW = dict(e0=-0.3, n0=-0.3, a=0.6, q=0.5, pa=40.0, s=0.01, sd=0.01, de=-0.2, dn=-0.2)
HIGH = dict(e0=0.3, n0=0.3, a=1.1, q=0.95, pa=130.0, s=0.25, sd=0.35, de=0.2, dn=0.2)


def _parts(shot: Shot, p: dict, waves: int) -> list[np.ndarray]:
    out = [shot.blur(c) for c in ring_parts(shot.E, shot.N, p["e0"], p["n0"], p["a"], p["q"], p["pa"], p["s"], waves)]
    r2 = (shot.E - p["e0"] - p["de"]) ** 2 + (shot.N - p["n0"] - p["dn"]) ** 2
    out.append(shot.blur(np.exp(-0.5 * r2 / p["sd"] ** 2)))
    return out + shot.fixed + shot.back


def _solve(shot: Shot, parts: list[np.ndarray]):
    w = shot.w.ravel()
    M = np.stack([c.ravel() for c in parts], 1) * w[:, None]
    n = np.sqrt((M**2).sum(0)) + 1e-300
    c, *_ = np.linalg.lstsq(M / n, shot.d.ravel() * w, rcond=1e-10)
    return c / n, shot.d.ravel() * w - (M / n) @ c


def fit(shots: list[Shot], fixed: dict | None = None, waves: int = WAVES, start: dict | None = None) -> dict:
    """One ring for all shots of an epoch; brightness and background separate for each."""
    fixed = fixed or {}
    free = [k for k in NAMES if k not in fixed]
    p0 = START | (start or {}) | fixed

    def full(x):
        return p0 | dict(zip(free, x))

    def resid(x):
        p = full(x)
        return np.concatenate([_solve(s, _parts(s, p, waves))[1] for s in shots])

    x0 = np.array([p0[k] for k in free])
    xs = np.array([dict(e0=.01, n0=.01, a=.01, q=.01, pa=1.0, s=.01, sd=.02, de=.01, dn=.01)[k] for k in free])
    r = least_squares(resid, x0, bounds=([LOW[k] for k in free], [HIGH[k] for k in free]), x_scale=xs, diff_step=np.maximum(1e-3, 0), loss="soft_l1", f_scale=3.0)
    p = full(r.x)
    dof = sum(int((s.w > 0).sum()) for s in shots) - len(free) - sum(2 * waves + 2 + len(s.fixed) + len(s.back) for s in shots)
    res = resid(r.x)
    chi2 = float((res**2).sum() / dof)
    err = np.sqrt(np.diag(np.linalg.pinv(r.jac.T @ r.jac)) * max(chi2, 1.0))
    out = dict(p, chi2=chi2, err=dict(zip(free, err.tolist())), models=[], data=[], parts=[])
    for s in shots:
        parts = _parts(s, p, waves)
        c, _ = _solve(s, parts)
        k = 2 * waves + 1
        out["models"].append(sum(a * b for a, b in zip(c, parts)))
        out["data"].append(s.data)
        # integral of the ring component: 2 pi a q s sqrt(2 pi) per unit amplitude, in arcsec^2 -> pixels
        area = 2 * np.pi * p["a"] * p["q"] * p["s"] * np.sqrt(2 * np.pi) * abs(np.linalg.det(s.A))
        out["parts"].append(dict(ring=float(c[0] * area), fourier=(c[:k] / c[0]).tolist() if c[0] else None,
                                 debris=float(c[k] * 2 * np.pi * p["sd"] ** 2 * abs(np.linalg.det(s.A))),
                                 stars=[float(v) for v in c[k + 1:k + 1 + len(s.fixed)]], ringlight=sum(a * b for a, b in zip(c[:k], parts[:k])),
                                 rest=sum(a * b for a, b in zip(c[k:], parts[k:]))))
    return out
