"""Did the pillars move, and are they being eaten away? Every edge of the nebula, 1995 against 2014 and 2021.

Each 1.2-arcsec patch of nebula gives one displacement m. All patches together are fitted with

    m = V - r N

V is a common shift: the drift of the whole nebula, plus whatever our alignment gets wrong. r is how far the
surfaces retreated. N is what a retreat by one unit would do to that patch: for one clean edge the unit vector
from the pillar into the open, for a patch with several edges the shift the fit would report if each of them
moved back along its own normal. V and r separate cleanly because the pillars have edges facing every way: a drift
moves left and right edges the same way, erosion moves them towards each other. So r hardly cares about
alignment, the drift of the cluster or lopsided star images; V does, and carries a much larger systematic error.
simulate.py checks all of this on a made-up night.

    python drift.py                 # everything
    python drift.py --refit         # only the fits, from the saved patch motions
"""

from __future__ import annotations

import json
import multiprocessing as mp
import os
import sys
import time
import warnings

import numpy as np
from scipy import ndimage as ndi

import changes as H
import combine as M
import config as C
import dust
import exposures as E
import gaia
import grid
import mosaics
import motions as V

# name: early epoch, filter, late epoch, filter, share of the late [S II] image taken out (stand-in for [N II])
LINES = {
    "[S II] 1995-2014": ("1995", "F673N", "2014", "F673N", 0.0),
    "H-alpha 1995-2014": ("1995", "F656N", "2014", "F657N", 0.0),
    "H-alpha 1995-2014, half the [N II] removed": ("1995", "F656N", "2014", "F657N", 1.5),
    "H-alpha 1995-2014, all the [N II] removed": ("1995", "F656N", "2014", "F657N", 3.05),
    "[O III] 1995-2014": ("1995", "F502N", "2014", "F502N", 0.0),
    "H-alpha 1995-2021": ("1995", "F656N", "2021", "F656N", 0.0),
    "[O III] 1995-2021": ("1995", "F502N", "2021", "F502N", 0.0),
}
OUT = C.WORK / "drift"
SIZE = 30.0                          # patch size, grid pixels (1.2")
GOOD = 8.0                           # mas: patches used have their best-measured direction at least this good
CLEAR = 0.08                         # [N II]/H-alpha must differ this much across an edge to tell inside from outside
# Towards the brightest young star, HD 168076 (O4), as seen from the head of the middle pillar: position angle 300.7
# degrees, 17 degrees to the right of "up" on our grid
SUNWARD = (np.sin(np.radians(17.0)), np.cos(np.radians(17.0)))
_S: dict = {}


def kms(mas, years: float):
    return np.asarray(mas) / years * C.DISTANCE_PC / 1e3 * C.KMS_PER_MAS_YR_KPC


def limit(pair: dict, half_width: float = 10.0) -> dict:
    """What "no retreat seen" means: twice the error as the fastest pace still possible, and how long a pillar
    `half_width` arcsec thick on each side of its middle would last at that pace."""
    v = 2 * pair["r_err_kms"]
    return dict(kms=round(v, 2), pillar_lasts_at_least_yr=float(f"{half_width * C.DISTANCE_PC * 1.495978707e8 / v / 3.15576e7:.2g}"))


# --- the cluster ---------------------------------------------------------------------------------------------

def cluster(release: str = "dr4") -> dict:
    """Mean proper motion of NGC 6611 from stars within 4.5' of the pillars: a two-component fit (cluster +
    field) to proper motions, with each star's own errors."""
    g = gaia.load(release)
    k = (g.ruwe < 1.4) & (g.e_pmra < 0.25) & (g.e_pmdec < 0.25) & (g.g < 18.5)
    k &= np.abs(g.parallax - 1e3 / C.DISTANCE_PC) < 3 * np.hypot(g.e_parallax, 0.03)
    x, y, ex, ey = g.pmra[k], g.pmdec[k], g.e_pmra[k], g.e_pmdec[k]
    mu, s, mf, sf, w = np.array([0.23, -1.6]), 0.2, np.array([np.median(x), np.median(y)]), 2.5, 0.4
    for _ in range(300):
        def pdf(m, sd):
            vx, vy = sd**2 + ex**2, sd**2 + ey**2
            return np.exp(-0.5 * ((x - m[0]) ** 2 / vx + (y - m[1]) ** 2 / vy)) / np.sqrt(vx * vy)
        a, b = w * pdf(mu, s), (1 - w) * pdf(mf, sf)
        p = a / (a + b)
        w = p.mean()
        wx, wy = p / (s**2 + ex**2), p / (s**2 + ey**2)
        mu = np.array([(wx * x).sum() / wx.sum(), (wy * y).sum() / wy.sum()])
        s = np.sqrt(max((p * ((x - mu[0]) ** 2 - ex**2 + (y - mu[1]) ** 2 - ey**2)).sum() / (2 * p.sum()), 0.03**2))
        q = 1 - p
        mf = np.array([(q * x).sum(), (q * y).sum()]) / q.sum()
        sf = np.sqrt((q * ((x - mf[0]) ** 2 + (y - mf[1]) ** 2)).sum() / (2 * q.sum()))
    err = (1 / np.sqrt(wx.sum()), 1 / np.sqrt(wy.sum()))
    right, up = grid.rotate(mu[0], mu[1])
    return dict(pmra=float(mu[0]), pmdec=float(mu[1]), err=[float(e) for e in err], dispersion=float(s), members=round(float(p.sum()), 1),
                stars=int(k.sum()), right_up=[float(right), float(up)])


# --- edges ------------------------------------------------------------------------------------------------------

def surface_map() -> np.ndarray:
    """[N II]/H-alpha: about 0.05 in the open nebula, 0.15-0.6 on the pillars. Tells inside from outside."""
    r = dust.load("n2") / dust.load("ha")
    return np.where(np.isfinite(r) & (np.abs(r) < 2), r, 0.1).astype(np.float32)


def starless(img: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """The nebula with its stars painted over from their surroundings."""
    s = np.where(mask | ~np.isfinite(img), np.nan, img).astype(np.float64)
    for w in (3, 8, 20):
        ok = np.isfinite(s)
        n = ndi.gaussian_filter(ok.astype(float), w)
        f = ndi.gaussian_filter(np.where(ok, s, 0), w) / np.maximum(n, 1e-3)
        s = np.where(ok, s, np.where(n > 0.02, f, np.nan))
    return np.nan_to_num(s, nan=float(np.nanmedian(s)))


def normals(img: np.ndarray, ratio: np.ndarray, width: float = 9.0, reach: float = 30.0) -> np.ndarray:
    """Unit vector (right, up) across the dominant edge near every pixel, pointing from the pillar into the open."""
    q = ndi.gaussian_filter(img, 1.5) / float(np.median(img))
    gy, gx = np.gradient(q)
    a, b, c = (ndi.gaussian_filter(v, width) for v in (gx * gx, gy * gy, gx * gy))
    th = 0.5 * np.arctan2(2 * c, a - b)                          # direction of the strongest change of brightness
    nx, ny = np.cos(th), np.sin(th)
    yy, xx = np.mgrid[0:C.NPIX, 0:C.NPIX].astype(np.float32)
    at = lambda s: ndi.map_coordinates(ratio, [yy + s * reach * ny, xx + s * reach * nx], order=1, mode="nearest")  # noqa: E731
    sign = np.where(at(1) > at(-1), -1.0, 1.0)                    # the ratio is high inside the pillar
    return np.stack([nx * sign, ny * sign]).astype(np.float32)


def retreat_pattern(img: np.ndarray, nrm: np.ndarray, size: float = SIZE, blur: float = 2.0) -> np.ndarray:
    """N at every pixel: the shift a least-squares patch fit reports when all light retreats along `nrm`.

    Solves (sum g g') N = sum g (g . n) over the patch, with g the slope of the blurred light. The means are taken
    out because the fit leaves the background free."""
    gy, gx = np.gradient(ndi.gaussian_filter(img, blur))
    h = gx * nrm[0] + gy * nrm[1]
    box = lambda v: ndi.uniform_filter(v, int(size))  # noqa: E731
    mx, my, mh = box(gx), box(gy), box(h)
    A, B, D = box(gx * gx) - mx * mx, box(gy * gy) - my * my, box(gx * gy) - mx * my
    P, Q = box(gx * h) - mx * mh, box(gy * h) - my * mh
    e = 0.02 * (A + B) + 1e-300
    A, B = A + e, B + e
    return np.stack([(B * P - D * Q), (A * Q - D * P)]) / (A * B - D * D)


def outward(t: dict, ratio: np.ndarray, reach: float = 30.0):
    """For every patch: the direction in which it is best measured (across its edge), pointing from the pillar into
    the open; how clear that sign is; and the error along it."""
    w, v = np.linalg.eigh(t["cov"])
    n = v[:, :, 0]
    at = lambda s: ndi.map_coordinates(ratio, [t["Y"] + s * reach * n[:, 1], t["X"] + s * reach * n[:, 0]], order=1)  # noqa: E731
    d = at(1) - at(-1)
    return np.where((d > 0)[:, None], -n, n), np.abs(d), np.sqrt(w[:, 0])


def fit_edges(t: dict, N: np.ndarray, use: np.ndarray, clip: float = 6.0):
    """Least squares for (V_right, V_up, r) with full covariances and Huber weights. Returns values, errors, scatter.

    Patches differ by more than their formal errors (changing brightness, small-scale distortion), so an extra
    scatter `s` (mas per axis) is added to every patch: the value at which half of them lie within the distance
    that contains half of a normal distribution. Without it a few sharp edges that happen to agree would win."""
    m, cov, n = t["m"][use], t["cov"][use], N[use]
    G = np.zeros((len(n), 2, 3))
    G[:, 0, 0] = G[:, 1, 1] = 1
    G[:, :, 2] = -n
    s, q = 10.0, np.zeros(3)
    for _ in range(25):
        a, b, d = cov[:, 0, 0] + s**2, cov[:, 1, 1] + s**2, cov[:, 0, 1]
        W = np.stack([np.stack([b, -d], -1), np.stack([-d, a], -1)], 1) / (a * b - d * d)[:, None, None]
        wt = np.ones(len(n))
        for _ in range(60):
            S = np.einsum("n,nia,nij,njb->ab", wt, G, W, G)
            new = np.linalg.solve(S, np.einsum("n,nia,nij,nj->a", wt, G, W, m))
            r = m - np.einsum("nia,a->ni", G, new)
            z2 = np.einsum("ni,nij,nj->n", r, W, r)
            wt = np.where(z2 < clip**2, 1 / np.maximum(np.sqrt(z2) / 1.5, 1), 0.0)
            done = np.abs(new - q).max() < 1e-3
            q = new
            if done:
                break
        f = np.clip(np.sqrt(np.median(z2) / 1.386), 0.7, 1.4)
        s = max(s * f, 0.3)
        if abs(f - 1) < 0.01:
            break
    return q, np.sqrt(np.diag(np.linalg.inv(S))), s


def edges(tabs: dict, ratio: np.ndarray, pattern: np.ndarray, good: float = GOOD, clear_by: float = CLEAR) -> dict | None:
    """The fit for one pair: every chip gets its own V (its own alignment), all share one r.
    `pattern`: retreat_pattern() of the later image. The patches used are returned under "patches"."""
    t = {k: np.concatenate([q[k] for q in tabs.values()]) for k in ("X", "Y", "m", "cov", "a")}
    chip = np.concatenate([[c] * len(q["X"]) for c, q in tabs.items()])
    n, clear, err = outward(t, ratio)
    N = np.stack([ndi.map_coordinates(q, [t["Y"], t["X"]], order=1, mode="nearest") for q in pattern], 1)
    med = np.median(t["a"][err < good]) if (err < good).any() else 1.0
    use = (err < good) & (clear > clear_by) & (np.abs(t["m"]).max(1) < 200) & (np.abs(t["a"] / med - 1) < 0.6)
    if use.sum() < 30:
        return None
    q, e, s = fit_edges(t, N, use)
    m, by = t["m"].copy(), {}
    k2 = use.copy()
    for c in tabs:
        k = use & (chip == c)
        if k.sum() > 14:
            v, ev, _ = fit_edges(t, N, k)
            by[int(c)] = dict(V=v[:2].round(1).tolist(), err=ev[:2].round(1).tolist(), r=round(float(v[2]), 1), edges=int(k.sum()))
            m[chip == c] -= v[:2]
        else:
            k2 &= chip != c
    r, er, _ = fit_edges(t | dict(m=m), N, k2) if k2.sum() > 30 else (q, e, s)
    lit = n @ np.array(SUNWARD) > 0                        # edges that face the young stars: do they retreat, when the others may not?
    rl, el, _ = fit_edges(t | dict(m=m), N * lit[:, None], k2 if k2.sum() > 30 else use)
    return dict(V=q[:2].round(1).tolist(), V_err=e[:2].round(1).tolist(), r=round(float(r[2]), 2), r_err=round(float(er[2]), 2), scatter=round(float(s), 1),
                starlit=dict(r=round(float(rl[2]), 2), r_err=round(float(el[2]), 2), edges=int((use & lit).sum())),
                edges=int(use.sum()), chips=by, patches=dict(X=t["X"], Y=t["Y"], m=t["m"], cov=t["cov"], n=n, N=N, clear=clear, err=err, use=use, chip=chip))


# --- the pairs --------------------------------------------------------------------------------------------------------

def _chip_task(a):
    name, chip, kinds = a
    s = _S[name]
    f = next(q for q in s["pairs"][s["f95"]] if q.chip == chip)
    pm = M.pixmap(f, s["al"][s["f95"], chip])
    out = dict(chip=chip)
    for kind in kinds:
        k = V.library_kernel(f, pm, s["late_frame"]) if kind == "library" else V.star_kernel_1995(f, pm, s["img"], s["stars"])
        if k is None:
            continue
        c = V.prepare(f, s["al"][s["f95"], chip], s["template"], s["mask"], pm=pm, star_kernel=k)
        p = V.motion_map([c], size=SIZE, step=SIZE, plane=True)
        if p:
            out[kind] = dict(shift=(k["shift"] * V.MAS).round(1).tolist(), err=(k["err"] * V.MAS).round(1).tolist(), stars=len(k["stars"]),
                             table=V.table(p), chi=round(c.chi, 2))
    return out


def setup_1995(name: str, solved) -> dict:
    _, f95, late, flate, beta = LINES[name]
    H.PAIRS[name] = (f95, flate)
    s = H.setup(name, solved, late=late)
    s["late_frame"] = E.load(C.exposures(late, flate)[0])[0]
    s["template"] = s["img"] - beta * M.load("2014", "F673N") if beta else s["img"]
    return s


def same_camera(filt: str) -> tuple[dict, dict]:
    """[O III] 2014 against 2021 on the grid, both WFC3: kernel a plain small blur."""
    a, ea, b = M.load("2014", filt), M.load("2014", filt, "ERR"), M.load("2021", filt)
    y0, y1 = H._epoch("2014", filt), H._epoch("2021", filt)
    g = mosaics.gaia_stars("dr4", 21.5)
    mask = V.star_mask(y0, y1, g, V.find_stars(a, ea))
    c = V.prepare_mosaics(a, ea, b, mask, smooth=1.0, kernel=1.0)
    return {0: V.table(V.motion_map([c], size=SIZE, step=SIZE, plane=True))}, dict(template=b, mask=mask, y0=y0, y1=y1)


def _file(name: str, kind: str):
    return OUT / (f"{kind}_{name}".replace(" ", "_").replace("[", "").replace("]", "").replace(",", "") + ".npz")


def run(log=print, procs: int = 4, only: str = "", refit: bool = False) -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    clu = cluster()
    log(f"cluster drift: {clu['pmra']:.3f}, {clu['pmdec']:.3f} mas/yr from {clu['members']:.0f} members")
    solved = mosaics.solve_1995("dr4")
    ratio = surface_map()
    old = json.loads((C.WORK / "drift.json").read_text())["pairs"] if (C.WORK / "drift.json").exists() else {}
    res = {}

    def report(name, kind, tabs, s, kernels=None):
        years = s["y1"] - s["y0"]
        S = starless(s["template"], s["mask"])
        r = edges(tabs, ratio, retreat_pattern(S, normals(S, ratio)))
        np.savez(_file(name, kind), **{f"{c}|{k}": v for c, t in tabs.items() for k, v in t.items() if k != "chip"})
        if r is None:
            log(f"{name} ({kind}): too few well-measured edges")
            return
        np.savez(OUT / f"fit_{_file(name, kind).name}", **r.pop("patches"))
        cl = np.array(clu["right_up"]) * years
        ex = np.array(r["V"]) - cl
        r |= dict(years=round(years, 3), cluster=cl.round(1).tolist(), excess=ex.round(1).tolist(), excess_kms=kms(ex, years).round(1).tolist(),
                  r_kms=round(float(kms(r["r"], years)), 2), r_err_kms=round(float(kms(r["r_err"], years)), 2)) | (dict(kernels=kernels) if kernels else {})
        q = r["starlit"]
        q |= dict(r_kms=round(float(kms(q["r"], years)), 2), r_err_kms=round(float(kms(q["r_err"], years)), 2))
        res.setdefault(name, {})[kind] = r
        log(f"{name} ({kind}): {r['edges']} edges, retreat {r['r']:+.1f} +- {r['r_err']:.1f} mas = {r['r_kms']:+.2f} +- {r['r_err_kms']:.2f} km/s; "
            f"common shift {r['V']} vs cluster {r['cluster']}: {r['excess_kms']} km/s; by chip {[(c, v['V']) for c, v in r['chips'].items()]}  [{time.time() - t0:.0f} s]")
        log(f"        the {q['edges']} edges that face the stars, alone: {q['r_kms']:+.2f} +- {q['r_err_kms']:.2f} km/s")

    for name in LINES:
        if only and only not in name:
            continue
        s = _S[name] = setup_1995(name, solved)
        kinds = ("library", "stars") if name in ("[S II] 1995-2014", "H-alpha 1995-2014") else ("library",)
        if refit:
            for kind in kinds:
                report(name, kind, tables(name, kind), s, old.get(name, {}).get(kind, {}).get("kernels"))
        else:
            with mp.get_context("fork").Pool(procs) as pool:
                parts = pool.map(_chip_task, [(name, c, kinds) for c in (1, 2, 3, 4)], chunksize=1)
            for kind in kinds:
                report(name, kind, {p["chip"]: p[kind]["table"] for p in parts if kind in p}, s,
                       {p["chip"]: {k: v for k, v in p[kind].items() if k != "table"} for p in parts if kind in p})
        _S.pop(name)
    if not only or only in "[O III] 2014-2021":
        tabs, s = same_camera("F502N")
        report("[O III] 2014-2021", "plain", tabs, s)
    out = dict(cluster=clu, pairs=res)
    if not only:
        (C.WORK / "drift.json").write_text(json.dumps(out, indent=1))
    return out


def tables(name: str, kind: str = "library") -> dict:
    """The saved patch motions of one pair, chip by chip."""
    d = np.load(_file(name, kind))
    out: dict = {}
    for k in d.files:
        c, n = k.split("|", 1)
        out.setdefault(int(c), {})[n] = d[k]
    return out


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
    a = [x for x in sys.argv[1:] if x != "--refit"]
    run(lambda s: print(s, flush=True), only=a[0] if a else "", refit="--refit" in sys.argv)
