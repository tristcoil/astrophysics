"""The debris in the middle: does it fly apart freely, and what makes it shine?

Free flight means that every piece keeps the speed it got in the explosion: the picture simply grows, twice the age,
twice the size. Test: take two images and find the factor by which one has to be stretched to look like the other. Done
for all pairs of images, this gives the size at every date, without any assumption about the shape. Wind the growth
back and it should start from a point, on the day of the explosion.

Before the comparison the ring's scattered light is removed, and the sharper of the two images is blurred so that both
show the same detail relative to the size of the debris.
"""

from __future__ import annotations

import json
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import least_squares, minimize_scalar

import combine as M
import config as C
import lightcurves as L
import literature as T
import mosaics
import photometry as P
import scattered as S

OUT = C.WORK / "debris.json"
STAR = {"WFPC2": 0.0345, "HRC": 0.0267, "UVIS": 0.0345}          # arcsec: sigma of a star's image
HALF = 0.62                                                       # arcsec: half size of the cutouts


def clean(key: str) -> tuple[np.ndarray, dict]:
    """Cutout around the centre without sky and without the ring's scattered light."""
    v = mosaics.info()[key]
    img = M.load(key[:10], key[-1])
    model, (E, Nn), _ = S.ring_light(img, v["camera"], key[-1])
    half = int(round(HALF / C.SCALE))
    k = np.arange(-half, half + 1)
    c = S.cutout(img, 0.0, 0.0, half) - P.background(img)[0]
    # the model lives on every second pixel: interpolate
    y0, x0 = Nn[0, 0], E[0, 0]
    step = 2 * C.SCALE
    e, n = np.meshgrid(-k * C.SCALE, k * C.SCALE)
    m = ndi.map_coordinates(model, [(n - y0) / step, (x0 - e) / step], order=3)
    c = np.where(np.isfinite(c), c, np.nanmedian(c))
    return c - m, v


def stretch(a: np.ndarray, sa: float, ta: float, b: np.ndarray, sb: float, tb: float, speed: float = 3000.0) -> tuple[float, float, float]:
    """Factor f by which image a (younger, age ta) must be enlarged to look like b (age tb).

    sa, sb: blur of the two images (arcsec). Returns f, the correlation at the best f, and its curvature error."""
    if ta > tb:
        f, r, e = stretch(b, sb, tb, a, sa, ta, speed)
        return 1 / f, r, e / f**2
    a, b = a / np.abs(a).max(), b / np.abs(b).max()
    want = sa / ta                                                  # blur per unit of size: the younger image sets it
    extra = tb * np.sqrt(max(want**2 - (sb / tb) ** 2, 0.0))
    less = ta * np.sqrt(max((sb / tb) ** 2 - want**2, 0.0))
    b1 = ndi.gaussian_filter(b, extra / C.SCALE)
    a1 = ndi.gaussian_filter(a, less / C.SCALE)
    half = a.shape[0] // 2
    k = np.arange(-half, half + 1) * C.SCALE
    e, n = np.meshgrid(-k, k)
    t = np.radians(P.DEBRIS["pa"])
    u, v = e * np.sin(t) + n * np.cos(t), (e * np.cos(t) - n * np.sin(t)) / P.DEBRIS["q"]
    m = np.hypot(u, v) < P.semi_major(speed, tb)
    d = b1[m]
    spline = ndi.spline_filter(a1, order=3)

    def corr(lf):
        f = np.exp(lf)
        w = ndi.map_coordinates(spline, [half + n[m] / f / C.SCALE, half - e[m] / f / C.SCALE], order=3, prefilter=False)
        A = np.stack([w, np.ones_like(w)], 1)
        x, *_ = np.linalg.lstsq(A, d, rcond=None)
        return float(((A @ x - d) ** 2).sum() / ((d - d.mean()) ** 2).sum())

    x0 = np.log(tb / ta)
    grid = x0 + np.linspace(-0.35, 0.35, 15)
    c = [corr(g) for g in grid]
    i = int(np.argmin(c))
    r = minimize_scalar(corr, bounds=(grid[max(i - 1, 0)], grid[min(i + 1, 14)]), method="bounded", options=dict(xatol=1e-4))
    h = 0.03
    curve = (corr(r.x + h) + corr(r.x - h) - 2 * r.fun) / h**2
    patches = m.sum() / (2 * np.pi * (max(extra, sb) * 2.0 / C.SCALE) ** 2)                 # independent resolution elements
    err = np.sqrt(2 * max(r.fun, 1e-4) / max(curve, 1e-6) / max(patches, 1))
    edge = i in (0, 14)
    return float(np.exp(r.x)), float(np.sqrt(max(1 - r.fun, 0))) * (0 if edge else 1), float(np.exp(r.x) * err)


def network(keys: list[str], images: list[np.ndarray], infos: list[dict], least: float = 0.90) -> dict:
    """Sizes of the debris at all visits from all pairs: ln(size_j) - ln(size_i) = ln(f_ij), least squares."""
    n = len(keys)
    day = np.array([v["day"] for v in infos])
    star = np.array([STAR[v["camera"]] for v in infos])
    rows, rhs, w, pairs = [], [], [], []
    for i in range(n):
        for j in range(i + 1, n):
            f, r, e = stretch(images[i], star[i], day[i], images[j], star[j], day[j])
            pairs.append((i, j, f, r, e))
            if r < least:
                continue
            q = np.zeros(n)
            q[i], q[j] = -1, 1
            rows.append(q)
            rhs.append(np.log(f))
            w.append(1 / np.hypot(e / f, 0.01))
    A, b, w = np.array(rows), np.array(rhs), np.array(w)
    use = np.ones(len(b), bool)
    for _ in range(10):
        M_ = np.concatenate([A[use] * w[use, None], np.ones((1, n)) * 100])
        x, *_ = np.linalg.lstsq(M_, np.r_[b[use] * w[use], 0], rcond=None)
        z = (A @ x - b) * w
        sd = max(1.4826 * np.median(np.abs(z[use])), 0.3)
        new = np.abs(z) < 4 * sd
        if (new == use).all():
            break
        use = new
    return dict(day=day, size=np.exp(x), pairs=pairs, used=int(use.sum()), scatter=float(np.std((A @ x - b)[use])), linked=np.abs(A[use]).sum(0))


def wind_back(day: np.ndarray, size: np.ndarray, err: np.ndarray) -> dict:
    """size = k (t - t0): the day on which the debris had no size; and the exponent if the start is fixed at day 0."""
    f = lambda p: (np.log(np.clip(day - p[1], 1, None)) + p[0] - np.log(size)) / err  # noqa: E731
    s = least_squares(f, [float(np.mean(np.log(size / day))), 0.0], x_scale=[0.1, 300], loss="soft_l1", f_scale=2)
    c = np.linalg.inv(s.jac.T @ s.jac) * max(2 * s.cost / max(len(day) - 2, 1), 1)
    p, cov = np.polyfit(np.log(day), np.log(size), 1, w=1 / err, cov=True)
    return dict(start=float(s.x[1]), e_start=float(np.sqrt(c[1, 1])), exponent=float(p[0]), e_exponent=float(np.sqrt(cov[0, 0])))


def half_light(img: np.ndarray, day: float, band: str, camera: str, within: float = 3000.0) -> float:
    """Speed (km/s, along the long axis) of the ellipse that holds half of the debris' light; the blur is taken out as
    if the debris were a soft round blob."""
    half = img.shape[0] // 2
    k = np.arange(-half, half + 1) * C.SCALE
    e, n = np.meshgrid(-k, k)
    t = np.radians(P.DEBRIS["pa"])
    r = np.hypot(e * np.sin(t) + n * np.cos(t), (e * np.cos(t) - n * np.sin(t)) / P.DEBRIS["q"])
    v = r / P.semi_major(1.0, day)
    o = np.argsort(v.ravel())
    s, f = v.ravel()[o], np.cumsum(img.ravel()[o])
    total = f[np.searchsorted(s, within)]
    raw = float(np.interp(0.5, f[s < within] / total, s[s < within]))
    blur = STAR[camera] * 1.177 / P.semi_major(1.0, day)                    # half-light radius of a star's image, as a speed
    return float(np.sqrt(max(raw**2 - blur**2, 0)))


def sides(img: np.ndarray, day: float) -> float:
    """West over east: light on the two sides of the debris' long axis, within the 3,000 km/s ellipse."""
    half = img.shape[0] // 2
    k = np.arange(-half, half + 1) * C.SCALE
    e, n = np.meshgrid(-k, k)
    t = np.radians(P.DEBRIS["pa"])
    along, across = e * np.sin(t) + n * np.cos(t), e * np.cos(t) - n * np.sin(t)
    m = np.hypot(along, across / P.DEBRIS["q"]) < P.semi_major(P.DEBRIS["speed"], day)
    return float(img[m & (across < 0)].sum() / img[m & (across > 0)].sum())


def light(band: str, what: str = "debris") -> dict:
    """Light curve of the debris (or its centre) without the ring's scattered light, on one scale, without dust dimming.
    The camera factors are held near the ones Larsson et al. derived from spectra (3% either way)."""
    minus = {k: v[what] for k, v in json.loads(S.OUT.read_text()).items() if k.endswith(band)}
    known = {c: (-np.log(f), 0.03) for (c, b), f in T.LARSSON_TO_UVIS["debris"].items() if b == band}
    return L.series(band, what, minus, known)


TI_DAYS = T.TI44_LIFETIME_YR * 365.25
ABSORBED = 1.67                                                    # share of the ring's X-rays that the debris catch grows as age^1.67 (Larsson et al. 2011)


def heating(band: str, xray, upto: float = 8400.0) -> dict:
    """Radioactive glow + a share of the ring's X-rays, fixed on the data up to 2009, then compared with what came after.

    Glow: a quickly fading part of the early years plus a floor that fades only as titanium-44 decays. X-rays: their
    measured light curve times the growing share that the expanding debris intercept, times one constant."""
    s = light(band)
    day, y = s["day"], s["flux"] / s["flux"].max()
    x8 = xray(8000.0)[0]

    def parts(p, t, power):
        return p[0] * np.exp(-(t - 5000) / TI_DAYS), p[1] * np.exp(-(t - day[0]) / p[2]), p[3] * xray(np.maximum(t, 4700.0)) / x8 * (t / 8000) ** power

    def solve(m, power=None):
        x0 = [y.min() * 0.9, y[0] - y.min(), 900.0, 0.7] + ([] if power is not None else [1.0])
        f = lambda p: (np.log(np.maximum(sum(parts(p, day[m], power if power is not None else p[4])), 1e-6)) - np.log(y[m])) / 0.02  # noqa: E731
        return least_squares(f, x0, x_scale=np.abs(x0), loss="soft_l1").x

    early = day < upto
    p = solve(early, ABSORBED)
    model = sum(parts(p, day, ABSORBED))
    q = solve(np.ones(len(day), bool))
    late = day > 13000
    floor = y[(day > 4800) & (day < 5500)].mean()
    t = np.arange(day[0], day[-1], 50.0)
    return dict(day=day.tolist(), flux=y.tolist(), scale=float(s["flux"].max()), t=t.tolist(), curve=sum(parts(p, t, ABSORBED)).tolist(), glow=(parts(p, t, ABSORBED)[0] + parts(p, t, ABSORBED)[1]).tolist(),
                rms_early=float(np.std(np.log(model[early] / y[early]))), too_bright=float(np.exp(np.mean(np.log(model[late] / y[late])))), best_power=float(q[4]),
                rms_best=float(np.std(np.log(sum(parts(q, day, q[4])) / y))), minimum_day=float(day[np.argmin(y)]), rise=float(y[(day > 10500) & (day < 12500)].mean() / y.min()),
                now=float(y[late].mean()), radioactive_share=float(floor * np.exp(-(13600 - 5150) / TI_DAYS) / y[late].mean()))


def run(log=print) -> dict:
    out = {}
    for b in "RB":
        keys = [k for k in mosaics.info() if k.endswith("_" + b)]
        with ThreadPoolExecutor(3) as ex:
            images, infos = zip(*ex.map(clean, keys))
        net = network(keys, list(images), list(infos))
        day, size, linked = net["day"], net["size"], net["linked"]
        err = np.full(len(day), max(net["scatter"], 0.01))
        fits = {}
        for name, lo in (("all", 0.0), ("since 2001", 5000.0), ("since 2006", 7000.0)):
            m = (day > lo) & (linked >= 4)
            fits[name] = wind_back(day[m], size[m], err[m]) | dict(visits=int(m.sum()))
        hl = np.array([half_light(i, v["day"], b, v["camera"]) for i, v in zip(images, infos)])
        we = np.array([sides(i, v["day"]) for i, v in zip(images, infos)])
        u = np.array([v["camera"] == "UVIS" for v in infos])
        scale = float(np.median(hl[u] / (size[u] / day[u])))                 # turns the relative sizes into km/s
        out[b] = dict(keys=keys, day=day.tolist(), size=size.tolist(), linked=linked.tolist(), scatter=net["scatter"], pairs=len(net["pairs"]), used=net["used"],
                      fits=fits, half_light=hl.tolist(), speed=(size / day * scale).tolist(), west_east=we.tolist())
        for w in ("debris", "centre"):
            s = light(b, w)
            out[b][w] = dict(flux=s["flux"].tolist(), noise=s["noise"], offsets=s["offsets"])
        q = fits["since 2001"]
        log(f"debris {b}: {net['used']} of {len(net['pairs'])} pairs of images linked, scatter {net['scatter'] * 100:.1f}%; size grows as age^{q['exponent']:.3f}+-{q['e_exponent']:.3f}; wound back, it starts on day {q['start']:.0f}+-{q['e_start']:.0f}")
        log(f"   half of the light within {np.median(hl[u]):.0f} km/s; west/east {we[0]:.2f} (1994) -> {we[u][0]:.2f} (2009) -> {we[-1]:.2f} (2025)")
    import xray
    fx, _ = xray.smooth(json.loads(xray.OUT.read_text())["soft"])
    for b in "RB":
        h = out[b]["heating"] = heating(b, fx)
        log(f"debris {b}: darkest on day {h['minimum_day']:.0f}, then x{h['rise']:.1f}; radioactive glow can supply at most {h['radioactive_share'] * 100:.0f}% of today's light; the X-ray recipe fixed in 2009 gives {h['too_bright']:.2f} x today's light; best growth of the effective share age^{h['best_power']:.2f}")
    OUT.write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    run()
