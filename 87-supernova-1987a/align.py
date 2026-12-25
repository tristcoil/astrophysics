"""Put every exposure on one frame: the stars of Gaia, travelling with the Large Magellanic Cloud.

The archive's headers point most exposures to 10-20 mas. The ring grows by only 3 mas a year, so we do better: the Gaia
stars on each image are measured again with point-spread functions measured from real star fields (epsf.py), and a small
shift, rotation and scale is fitted on top of the header's own distortion-corrected map:

    r_true = r_header + shift + M (r_header - centre)

All positions are in pixels of the common grid (20 mas), right (west) and up (north); results are printed in mas.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

import config as C
import epsf
import exposures as E
import grid
import stars
from gaia import GaiaStars, comoving

MAS = C.SCALE * 1e3                             # mas per grid pixel
FLOOR = {"WFPC2": 2.5, "HRC": 1.0, "UVIS": 1.0}      # mas: what remains of the cameras' distortion maps
LEAST = 5                                          # stars: an exposure with fewer cannot be placed and is left out


@dataclass
class Alignment:
    """r_true = r + shift + M (r - centre), in grid pixels."""
    shift: np.ndarray = field(default_factory=lambda: np.zeros(2))
    M: np.ndarray = field(default_factory=lambda: np.zeros((2, 2)))
    centre: np.ndarray = field(default_factory=lambda: np.full(2, grid.MID))
    n: int = 0
    rms: float = np.nan                          # mas per axis: scatter of the stars used
    err: float = np.nan                          # mas per axis: uncertainty of the shift at the supernova

    def __call__(self, X, Y):
        dx, dy = X - self.centre[0], Y - self.centre[1]
        return (X + self.shift[0] + self.M[0, 0] * dx + self.M[0, 1] * dy,
                Y + self.shift[1] + self.M[1, 0] * dx + self.M[1, 1] * dy)

    def info(self) -> dict:
        return dict(shift_mas=[round(float(v) * MAS, 3) for v in self.shift],
                    scale_ppm=round(float(self.M[0, 0]) * 1e6, 1), rot_ppm=round(float(self.M[1, 0]) * 1e6, 1),
                    stars=self.n, rms_mas=round(float(self.rms), 2), err_mas=round(float(self.err), 2))


def from_info(d: dict) -> Alignment:
    a, b = d["scale_ppm"] * 1e-6, d["rot_ppm"] * 1e-6
    return Alignment(shift=np.array(d["shift_mas"]) / MAS, M=np.array([[a, -b], [b, a]]), n=d["stars"], rms=d["rms_mas"], err=d["err_mas"])


def to_grid(f: E.Frame, x, y):
    """Grid position of detector pixels, by the header alone. The grid moves with the Cloud."""
    X, Y = grid.sky_to_grid(*f.wcs.all_pix2world(x, y, 0))
    return X, Y


def star_grid(g: GaiaStars, year: float, motion) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    e, n, s = comoving(g, year, motion)
    return grid.MID - e / C.SCALE, grid.MID + n / C.SCALE, s / MAS


def measure(f: E.Frame, g: GaiaStars, motion, gmax: float = 21.0, half: int = 3, snr: float = 12.0, first=None) -> dict:
    """Fit every Gaia star on a frame -> its place by the header and its true place, both on the grid."""
    Xt, Yt, s = star_grid(g, f.year, motion)
    k = np.where((g.g < gmax) & (np.hypot(Xt - grid.MID, Yt - grid.MID) * C.SCALE > 1.2) & (np.hypot(Xt - grid.MID, Yt - grid.MID) * C.SCALE < 32) & (s * MAS < 12))[0]
    off = np.zeros(2) if first is None else np.asarray(first)
    ra, dec = grid.grid_to_sky(Xt[k] - off[0], Yt[k] - off[1])
    x, y = f.wcs.all_world2pix(ra, dec, 0, quiet=True)
    ny, nx = f.data.shape
    ok = np.isfinite(x) & (x > half + 2) & (x < nx - half - 3) & (y > half + 2) & (y < ny - half - 3)
    k, x, y = k[ok], x[ok], y[ok]
    sig = f.sigma()
    name = epsf.library_name(f.instrument, f.filter)
    if name:
        r = epsf.fit(f.data, sig, f.bad, x, y, f.instrument, name, f.chip, half=half, offset=f.origin)
    else:                                       # no measured star shape for this filter: a Gaussian of free width
        r = stars.fit(np.nan_to_num(f.data), sig, f.bad, x, y, 0.7, half=half, free_width=True)
        r["qfit"] = np.zeros(len(x))
        with np.errstate(all="ignore"):
            r["ok"] &= np.abs(r["width"] / np.median(r["width"][r["ok"]]) - 1) < 0.35
    with np.errstate(all="ignore"):
        ok = r["ok"] & (r["flux"] > snr * r["e_flux"]) & (np.hypot(r["x"] - x, r["y"] - y) < 1.4)
    k, xm, ym = k[ok], r["x"][ok], r["y"][ok]
    Xh, Yh = to_grid(f, xm, ym) if len(k) else (np.zeros(0), np.zeros(0))
    q = f.pixscale / C.SCALE
    return dict(i=k, x=xm, y=ym, Xh=Xh, Yh=Yh, dX=Xt[k] - Xh, dY=Yt[k] - Yh, e_fit=np.sqrt(0.5 * (r["ex"][ok] ** 2 + r["ey"][ok] ** 2)) * q,
                e_star=s[k], flux=r["flux"][ok], e_flux=r["e_flux"][ok], qfit=r["qfit"][ok], chi2=r["chi2"][ok])


def rough_offset(f: E.Frame, g: GaiaStars, motion, reach: float = 1.2) -> np.ndarray:
    """Offset of the header (grid pixels) when it is far off: slide the star chart over the image and take the best."""
    from scipy import ndimage as ndi
    Xt, Yt, s = star_grid(g, f.year, motion)
    k = np.where((g.g < 19.5) & (np.hypot(Xt - grid.MID, Yt - grid.MID) * C.SCALE > 1.2) & (np.hypot(Xt - grid.MID, Yt - grid.MID) * C.SCALE < 30))[0]
    img = np.where(f.bad, 0, f.data)
    img = np.clip(img - np.median(img), 0, None)
    img = np.sqrt(np.minimum(ndi.gaussian_filter(img, 0.8), np.percentile(img, 99.9)))
    best = (-1.0, np.zeros(2))
    step = f.pixscale / C.SCALE
    for ax in np.arange(-reach / C.SCALE, reach / C.SCALE + 1e-9, step):
        for ay in np.arange(-reach / C.SCALE, reach / C.SCALE + 1e-9, step):
            ra, dec = grid.grid_to_sky(Xt[k] - ax, Yt[k] - ay)
            x, y = f.wcs.wcs_world2pix(ra, dec, 0)
            v = ndi.map_coordinates(img, [y, x], order=1, cval=0).sum()
            if v > best[0]:
                best = (v, np.array([ax, ay]))
    return best[1]


def solve(m: dict, floor_mas: float, clip: float = 3.5, tie: float = 2e-3) -> tuple[Alignment, np.ndarray, np.ndarray, np.ndarray]:
    """Robust weighted fit of shift + rotation + scale -> (Alignment, stars used, residuals).

    `tie`: rotation and scale corrections are held near zero with this 1-sigma (2e-3 is 7 arcmin of roll), so that
    images with few stars do not invent them.
    """
    cx, cy, dX, dY = m["Xh"] - grid.MID, m["Yh"] - grid.MID, m["dX"], m["dY"]
    n = len(cx)
    al = Alignment()
    if n < 3:
        return al, np.zeros(n, bool), dX, dY
    o, z = np.ones(n), np.zeros(n)
    Ax, Ay = np.stack([o, z, cx, -cy], 1), np.stack([z, o, cy, cx], 1)
    s = np.sqrt(m["e_fit"] ** 2 + m["e_star"] ** 2 + (floor_mas / MAS) ** 2)
    med = np.array([np.median(dX), np.median(dY)])
    use = np.hypot(dX - med[0], dY - med[1]) < np.maximum(6 * s, 40 / MAS)
    prior = np.array([[0, 0, 1 / tie, 0], [0, 0, 0, 1 / tie]])
    for _ in range(40):
        A = np.concatenate([Ax[use] / s[use, None], Ay[use] / s[use, None], prior])
        b = np.concatenate([dX[use] / s[use], dY[use] / s[use], np.zeros(2)])
        p, *_ = np.linalg.lstsq(A, b, rcond=None)
        rx, ry = dX - Ax @ p, dY - Ay @ p
        chi = np.sqrt(((A @ p - b) ** 2).sum() / max(2 * use.sum() - 2, 1))
        new = np.hypot(rx, ry) / s < clip * max(chi, 1.0) * 1.2
        if (new == use).all() or new.sum() < 3:
            break
        use = new
    cov = np.linalg.inv(A.T @ A) * max(chi, 1.0) ** 2
    al.shift, al.M = p[:2], np.array([[p[2], -p[3]], [p[3], p[2]]])
    al.n = int(use.sum())
    al.rms = float(np.sqrt(0.5 * (np.mean(rx[use] ** 2) + np.mean(ry[use] ** 2))) * MAS)
    al.err = float(np.sqrt(0.5 * (cov[0, 0] + cov[1, 1])) * MAS)
    return al, use, rx, ry


def align(f: E.Frame, g: GaiaStars, motion) -> tuple[Alignment, dict, np.ndarray]:
    """Alignment of one frame, its star list, and which of the stars were used."""
    m = measure(f, g, motion)
    al, *_ = solve(m, FLOOR[f.instrument])
    for reach in (1.2, 2.5):                     # the header is off by more than a pixel: search, first nearby, then wider
        if al.n >= LEAST and al.rms <= 12:
            break
        m = measure(f, g, motion, first=rough_offset(f, g, motion, reach))
        a2, *_ = solve(m, FLOOR[f.instrument])
        if a2.n > al.n or a2.rms < al.rms:
            al = a2
    # second pass from the better position
    m = measure(f, g, motion, first=al.shift)
    al, use, rx, ry = solve(m, FLOOR[f.instrument])
    m["rx"], m["ry"] = rx * MAS, ry * MAS
    return al, m, use
