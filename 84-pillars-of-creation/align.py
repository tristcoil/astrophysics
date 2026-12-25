"""Put every exposure on the Gaia frame.

MAST's headers point most exposures to 10-20 mas, a few much worse. For motions over 27 years we want
better: 1 km/s at the pillars is 0.12 mas/yr, or 2.4 mas between 1995 and 2014. So we re-measure the Gaia
stars on every chip with measured point-spread functions, and fit a small correction on the sky plane to
the header's own (distortion-corrected) map:

    r_true = r_header + shift + M (r_header - centre)

M is a rotation + a scale. Each Gaia star is first moved along its proper motion to the date of the
exposure, and shifted by its parallax (the Earth is on another side of its orbit in April and September).

All positions here are in pixels of the common grid (40 mas), right and up; results are printed in mas.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

import config as C
import cosmics
import epsf
import exposures as E
import grid
import stars
from gaia import GaiaStars

iers.conf.auto_download = False
iers.conf.auto_max_age = None
MAS = C.SCALE * 1e3                             # mas per grid pixel


def parallax_shift(g: GaiaStars, year: float) -> tuple[np.ndarray, np.ndarray]:
    """Offset of each star (mas, east and north) caused by the Earth's place on its orbit."""
    e = get_body_barycentric("earth", Time(year, format="jyear")).xyz.to_value("au")
    a, d = np.radians(g.ra), np.radians(g.dec)
    p = np.nan_to_num(g.parallax)
    # poorly measured: assume the distance of the cluster
    p = np.where(p > 3 * np.nan_to_num(g.e_parallax, nan=9), p, 1e3 / C.DISTANCE_PC)
    return (p * (e[0] * np.sin(a) - e[1] * np.cos(a)),
            p * (e[0] * np.cos(a) * np.sin(d) + e[1] * np.sin(a) * np.sin(d) - e[2] * np.cos(d)))


def star_positions(g: GaiaStars, year: float):
    """RA, Dec (deg) where each star appeared at that date, and the 1-sigma error per axis (mas)."""
    ra, dec, ea, ed = g.at(year)
    px, py = parallax_shift(g, year)
    return ra + px / 3.6e6 / np.cos(np.radians(dec)), dec + py / 3.6e6, np.sqrt(0.5 * (ea**2 + ed**2))


@dataclass
class Alignment:
    """r_true = r + shift + M (r - centre), in grid pixels."""
    shift: np.ndarray = field(default_factory=lambda: np.zeros(2))
    M: np.ndarray = field(default_factory=lambda: np.zeros((2, 2)))
    centre: np.ndarray = field(default_factory=lambda: np.zeros(2))
    n: int = 0
    rms: float = np.nan                          # mas per axis: scatter of the stars used
    err: float = np.nan                          # mas per axis: uncertainty of the shift

    def __call__(self, X, Y):
        dx, dy = X - self.centre[0], Y - self.centre[1]
        return (X + self.shift[0] + self.M[0, 0] * dx + self.M[0, 1] * dy,
                Y + self.shift[1] + self.M[1, 0] * dx + self.M[1, 1] * dy)

    def info(self) -> dict:
        return dict(shift_mas=[round(float(v) * MAS, 2) for v in self.shift],
                    scale_ppm=round(float(self.M[0, 0]) * 1e6, 1), rot_ppm=round(float(self.M[1, 0]) * 1e6, 1),
                    stars=self.n, rms_mas=round(float(self.rms), 2), err_mas=round(float(self.err), 2))


def from_info(d: dict, centre: np.ndarray) -> Alignment:
    """The alignment written down by `Alignment.info` (data/work/align/*.json)."""
    a, b = d["scale_ppm"] * 1e-6, d["rot_ppm"] * 1e-6
    return Alignment(shift=np.array(d["shift_mas"]) / MAS, M=np.array([[a, -b], [b, a]]), centre=centre, n=d["stars"], rms=d["rms_mas"], err=d["err_mas"])


def frame_centre(f: E.Frame) -> np.ndarray:
    ny, nx = f.data.shape
    ra, dec = f.wcs.all_pix2world([nx / 2], [ny / 2], 0)
    return np.array([v[0] for v in grid.sky_to_grid(ra, dec)])


def detector(f: E.Frame) -> str:
    return f.name.rsplit("_", 1)[-1] if f.epoch == "2022" else ""


def measure(f: E.Frame, ra, dec, e_star, img=None, sig=None, bad=None, half: int = 3, snr: float = 10.0,
            sat: float = np.inf, first: np.ndarray | None = None, gauss: float | None = None) -> dict[str, np.ndarray]:
    """Fit all stars of a list on one frame. Returns header positions and true positions on the grid.

    `gauss`: fit a round Gaussian of this width (pixels) instead of a library PSF (WFC3/IR, MIRI).

    ra, dec: where the stars should be; e_star: their 1-sigma error (mas per axis); first: a rough offset
    of the header, in grid pixels, if it is far off.
    """
    img = f.data if img is None else img
    sig = f.sigma() if sig is None else sig
    bad = f.bad if bad is None else bad
    ny, nx = img.shape
    r1, d1 = ra, dec
    if first is not None:
        X, Y = grid.sky_to_grid(ra, dec)
        r1, d1 = grid.grid_to_sky(X - first[0], Y - first[1])
    x, y = f.wcs.all_world2pix(r1, d1, 0, quiet=True)
    i = np.where((x > half + 1) & (x < nx - half - 2) & (y > half + 1) & (y < ny - half - 2))[0]
    if gauss:
        r = stars.fit(np.nan_to_num(img), np.where(np.isfinite(sig), sig, 1e3), bad, x[i], y[i], gauss, half=half, free_width=True)
        r["qfit"] = np.zeros(len(i))
        r["ok"] &= np.abs(r["width"] / np.median(r["width"][r["ok"]]) - 1) < 0.35 if r["ok"].any() else False
    else:
        lib = epsf.library_name(f.instrument, f.filter, detector(f))
        r = epsf.fit(img, sig, bad, x[i], y[i], f.instrument, lib, f.chip, half=half)
    ok = r["ok"] & (r["flux"] > snr * r["e_flux"]) & (r["peak"] < sat)
    i = i[ok]
    xm, ym = r["x"][ok], r["y"][ok]
    Xh, Yh = grid.sky_to_grid(*f.wcs.all_pix2world(xm, ym, 0)) if len(i) else (np.zeros(0), np.zeros(0))
    Xt, Yt = grid.sky_to_grid(ra[i], dec[i])
    k = f.pixscale / C.SCALE
    return dict(i=i, x=xm, y=ym, Xh=Xh, Yh=Yh, dX=Xt - Xh, dY=Yt - Yh,
                e_fit=np.sqrt(0.5 * (r["ex"][ok] ** 2 + r["ey"][ok] ** 2)) * k, e_star=np.asarray(e_star)[i] / MAS,
                flux=r["flux"][ok], e_flux=r["e_flux"][ok], qfit=r["qfit"][ok], chi2=r["chi2"][ok], peak=r["peak"][ok])


def solve(m: dict, centre: np.ndarray, floor_mas: float = 0.8, clip: float = 4.0, shift_only: bool = False,
          M0: np.ndarray | None = None) -> tuple[Alignment, np.ndarray, np.ndarray, np.ndarray]:
    """Robust weighted fit of shift + rotation + scale. Returns (Alignment, used, residual X, residual Y)."""
    cx, cy, dX, dY = m["Xh"] - centre[0], m["Yh"] - centre[1], m["dX"].copy(), m["dY"].copy()
    if M0 is not None:
        dX, dY = dX - (M0[0, 0] * cx + M0[0, 1] * cy), dY - (M0[1, 0] * cx + M0[1, 1] * cy)
    n = len(cx)
    k = 2 if shift_only else 4
    al = Alignment(centre=np.asarray(centre, float))
    if n < (1 if shift_only else 3):
        return al, np.zeros(n, bool), dX, dY
    o, z = np.ones(n), np.zeros(n)
    Ax, Ay = np.stack([o, z, cx, -cy], 1)[:, :k], np.stack([z, o, cy, cx], 1)[:, :k]
    s = np.sqrt(m["e_fit"] ** 2 + m["e_star"] ** 2 + (floor_mas / MAS) ** 2)
    med = np.array([np.median(dX), np.median(dY)])
    use = np.hypot(dX - med[0], dY - med[1]) < np.maximum(6 * s, 60 / MAS)
    for _ in range(40):
        A = np.concatenate([Ax[use] / s[use, None], Ay[use] / s[use, None]])
        b = np.concatenate([dX[use] / s[use], dY[use] / s[use]])
        p, *_ = np.linalg.lstsq(A, b, rcond=None)
        rx, ry = dX - Ax @ p, dY - Ay @ p
        chi = np.sqrt(((A @ p - b) ** 2).sum() / max(2 * use.sum() - k, 1))
        new = np.hypot(rx, ry) / s < clip * max(chi, 1.0) * 1.2
        if (new == use).all() or new.sum() < max(k, 3):
            break
        use = new
    cov = np.linalg.pinv(A.T @ A) * max(chi, 1.0) ** 2
    al.shift = p[:2]
    if not shift_only:
        al.M = np.array([[p[2], -p[3]], [p[3], p[2]]])
    if M0 is not None:
        al.M = al.M + M0
    al.n = int(use.sum())
    al.rms = float(np.sqrt(0.5 * (np.mean(rx[use] ** 2) + np.mean(ry[use] ** 2))) * MAS)
    al.err = float(np.sqrt(0.5 * (cov[0, 0] + cov[1, 1])) * MAS)
    return al, use, rx, ry


# --- 1995: one joint solution for eight exposures -------------------------------------------------------
REF95 = "u2lx0503t"                               # the header with the best archive solution (33 stars, 11 mas)


def common_pointing(frames: dict[str, list[E.Frame]]) -> None:
    """All 1995 exposures were taken without moving the telescope, but the archive fitted a separate
    solution to each (and one of them went wrong). Give every exposure the header of the best one, keeping
    its own filter's distortion terms."""
    ref = {f.chip: f.wcs.wcs for f in frames[REF95]}
    for fs in frames.values():
        for f in fs:
            w = f.wcs.deepcopy()
            w.wcs.cd, w.wcs.crval = ref[f.chip].cd.copy(), ref[f.chip].crval.copy()
            w.wcs.set()
            f.wcs = w


def joint_1995(meas: dict[tuple[str, int], dict], centres: dict[int, np.ndarray], stars: int, ref: str = "F673N",
               floor_mas: float = 2.5, m_sigma: float = 7e-5, clip: float = 4.0):
    """One solution for all chips and filters of 1995, by linear least squares.

    Unknowns: per chip a shift and (rotation, scale); per filter a small offset and (rotation, scale)
    common to all chips; and for every star its true offset from Gaia's prediction, held near zero by
    Gaia's own error. That way four measurements of one star count as four measurements, but its Gaia
    error counts once. The rotations and scales of the four chips are held to their mean within `m_sigma`
    (they are cut into one block of glass and metal), which also carries them to the PC chip, where only
    two Gaia stars are visible.
    """
    chips, filts = sorted(centres), sorted({f for f, _ in meas})
    mid = np.array([grid.MID, grid.MID])
    nc, nf = len(chips), len(filts)
    # columns: 4 per chip, 2 for the mean (rot, scale), 4 per filter, 2 per star
    col_c = {c: 4 * i for i, c in enumerate(chips)}
    col_m = 4 * nc
    col_f = {f: col_m + 2 + 4 * i for i, f in enumerate(filts)}
    col_s = col_m + 2 + 4 * nf
    rec = []
    for (f, c), m in meas.items():
        for j in range(len(m["i"])):
            rec.append((f, c, int(m["i"][j]), m["Xh"][j], m["Yh"][j], m["dX"][j], m["dY"][j],
                        np.hypot(m["e_fit"][j], floor_mas / MAS), m["e_star"][j]))
    use = np.ones(len(rec), bool)
    med = np.array([[r[5], r[6]] for r in rec])
    use &= np.hypot(*(med - np.median(med, 0)).T) < 100 / MAS
    dead: set[int] = set()
    size = col_s + 2 * stars
    for _ in range(40):
        rows, rhs = [], []

        def add(cols, vals, y, s):
            r = np.zeros(size)
            r[cols] = np.array(vals) / s
            rows.append(r)
            rhs.append(y / s)

        seen = set()
        for k, (f, c, i, X, Y, dX, dY, s, es) in enumerate(rec):
            if not use[k] or i in dead:
                continue
            a, b = X - centres[c][0], Y - centres[c][1]
            u, v = X - mid[0], Y - mid[1]
            cc, cf, cs = col_c[c], col_f[f], col_s + 2 * i
            add([cc, cc + 2, cc + 3, cf, cf + 2, cf + 3, cs], [1, a, -b, 1, u, -v, 1], dX, s)
            add([cc + 1, cc + 2, cc + 3, cf + 1, cf + 2, cf + 3, cs + 1], [1, b, a, 1, v, u, 1], dY, s)
            seen.add((i, es))
        for i, es in seen:                                 # Gaia's own uncertainty
            for q in (0, 1):
                add([col_s + 2 * i + q], [1], 0.0, max(es, 0.3 / MAS))
        for c in chips:
            for q in (2, 3):
                add([col_c[c] + q, col_m + q - 2], [1, -1], 0.0, m_sigma)
        for f in filts:                                    # the reference filter defines the zero
            for q in range(4):
                add([col_f[f] + q], [1], 0.0, 1e-9 if f == ref else (20 / MAS if q < 2 else 2e-4))
        A, y = np.array(rows), np.array(rhs)
        N = A.T @ A
        D = np.sqrt(np.diag(N))
        live = D > 0
        S = N[np.ix_(live, live)] / D[live][:, None] / D[live][None, :]
        inv = np.linalg.inv(S) / D[live][:, None] / D[live][None, :]
        p = np.zeros(size)
        p[live] = inv @ (A.T @ y)[live]
        cov = np.zeros((size, size))
        cov[np.ix_(live, live)] = inv
        res = []
        for f, c, i, X, Y, dX, dY, s, es in rec:
            a, b = X - centres[c][0], Y - centres[c][1]
            u, v = X - mid[0], Y - mid[1]
            pc, pf, ps = p[col_c[c]:col_c[c] + 4], p[col_f[f]:col_f[f] + 4], p[col_s + 2 * i:col_s + 2 * i + 2]
            res.append((dX - (pc[0] + pc[2] * a - pc[3] * b + pf[0] + pf[2] * u - pf[3] * v + ps[0]),
                        dY - (pc[1] + pc[2] * b + pc[3] * a + pf[1] + pf[2] * v + pf[3] * u + ps[1])))
        res = np.array(res)
        s = np.array([r[7] for r in rec])
        z = np.hypot(res[:, 0], res[:, 1]) / s
        scale = max(1.0, np.sqrt(np.mean(z[use] ** 2) / 2))
        new = z < clip * 1.2 * scale
        gone = {i for i, es in seen if np.hypot(*p[col_s + 2 * i:col_s + 2 * i + 2]) / max(es, 0.3 / MAS) > 5.0}
        if (new == use).all() and gone <= dead:
            break
        use, dead = new, dead | gone
    out = {}
    for f in filts:
        for c in chips:
            pc, pf = p[col_c[c]:col_c[c] + 4], p[col_f[f]:col_f[f] + 4]
            d = centres[c] - mid
            al = Alignment(centre=centres[c].astype(float))
            al.M = np.array([[pc[2] + pf[2], -(pc[3] + pf[3])], [pc[3] + pf[3], pc[2] + pf[2]]])
            al.shift = np.array([pc[0] + pf[0] + pf[2] * d[0] - pf[3] * d[1], pc[1] + pf[1] + pf[2] * d[1] + pf[3] * d[0]])
            k = [q for q, r in enumerate(rec) if r[0] == f and r[1] == c and use[q] and r[2] not in dead]
            al.n = len(k)
            al.rms = float(np.sqrt(np.mean(res[k] ** 2)) * MAS) if k else np.nan
            al.err = float(np.sqrt(0.5 * (cov[col_c[c], col_c[c]] + cov[col_c[c] + 1, col_c[c] + 1])) * MAS)
            out[f, c] = al
    info = dict(stars=len({r[2] for q, r in enumerate(rec) if use[q]} - dead), rejected=len(dead), scale=scale, use=use, rec=rec,
                res=res * MAS, star_offsets={i: p[col_s + 2 * i:col_s + 2 * i + 2] * MAS for i, _ in seen}, cov=cov * MAS**2,
                chip_params={c: p[col_c[c]:col_c[c] + 4] for c in chips}, filter_params={f: p[col_f[f]:col_f[f] + 4] for f in filts},
                chip_err={c: np.sqrt(np.diag(cov))[col_c[c]:col_c[c] + 4] for c in chips})
    return out, info


def pair_1995(a: E.Frame, b: E.Frame) -> E.Frame:
    """The two exposures of one filter, averaged without cosmic rays and hot pixels, as one Frame."""
    img, sig, bad, crs = cosmics.clean_pair(a, b)
    hot = cosmics.sharp_pixels(img, sig, bad)
    f = E.Frame(**{**a.__dict__, "data": np.where(bad, 0, img), "bad": bad | hot, "exptime": a.exptime + b.exptime,
                   "var0": a.var0 / 2, "gain": a.gain / 2, "year": 0.5 * (a.year + b.year)})
    f.crs, f.hot, f.sig = crs, hot, sig           # kept for the figures and the statistics
    return f
