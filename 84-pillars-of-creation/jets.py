"""Fast gas: which knots moved by themselves between 1995 and 2014?

1. A blind search. Every 1.2-arcsec patch of the field is matched with many starting guesses (up to 0.5"), in
   two spectral lines that were photographed separately. A patch counts only if in both lines the match is much
   better with its own motion than with the motion of its surroundings, and if the two motions agree. How often
   that happens by accident is counted by pairing the [S II] result of one place with the H-alpha result of
   another: the thresholds are set where such wrong pairs (almost) never agree.
2. Careful measurements of the features found, in hand-drawn boxes, relative to the quiet edges around them.

The still nebula inside a box pulls on every measured motion. simulate.py finds how much, with made-up knots of
known motion: about SINGLE mas per axis, several times the formal error of the fit.

    python jets.py                  # everything
    python jets.py --quick          # the search from its saved patches, everything else anew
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

import align as A
import combine as M
import config as C
import drift
import gaia
import grid
import mosaics
import motions as V

KINDS = {"[S II]": "[S II] 1995-2014", "H-alpha": "H-alpha 1995-2014"}
# name: (x0, x1, y0, y1) on the grid; group
BOXES = {
    "jet, tip": ((1008, 1034, 2922, 2952), "E23"),
    "jet, far knot": ((908, 948, 3070, 3108), "E23"),
    "jet, counter-shock": ((1250, 1340, 2505, 2550), "E23"),
    "jet, base": ((1070, 1115, 2815, 2880), "E23"),
    "north knot": ((1095, 1130, 2362, 2392), "second"),
    "bar": ((1090, 1150, 2330, 2352), "second"),
    "south knot": ((1158, 1192, 2210, 2242), "second"),
    "ring, lower arc": ((2372, 2432, 2203, 2224), "ring"),
    "ring, right arc": ((2438, 2462, 2215, 2265), "ring"),
    "ring, left arc": ((2340, 2364, 2208, 2243), "ring"),
    "ring, upper arc": ((2378, 2422, 2290, 2310), "ring"),
    "ring, inner arc": ((2386, 2434, 2228, 2250), "ring"),
    "ring, bright knot": ((2344, 2386, 2243, 2272), "ring"),
    "ES-2, near knot": ((2536, 2554, 2512, 2532), "ES-2"),
    "ES-2, far knot": ((2562, 2586, 2510, 2534), "ES-2"),
}
ES2 = (2515.0, 2519.0)      # a glow at the tip of the middle pillar: dust beside the young star M16 ES-2 that reflects its light
ES2_STAR = (2520.7, 2505.5)  # the star itself, on Webb's images: hidden in visible light
JET_LINE = ((1052, 2896), (1000, 2968))      # along the jet's head, for its brightness profile
RING_CENTRE = (2400.0, 2256.0)
PATCHES = C.WORK / "jets_patches.json"
SINGLE = 25.0               # mas per axis: true scatter of one knot's motion beyond its formal error (simulate.py)
AGREE = 8.0                 # mas per axis: scatter of quiet edges, allowed for when the two lines are compared
LINE = 1.86                 # the 2014 [S II] filter is this much wider than the one of 1995 (117.7 / 63.3 angstroms)
GAIN, SIGMA, LEAST = 80.0, 6.0, 35.0     # thresholds of the search: chi-squared gained in each line, significance, mas
_S: dict = {}


def surroundings(chip: int | None = None) -> np.ndarray:
    """Common shift of the quiet edges (grid pixels): what "not moving by itself" looks like.

    From [S II] for both lines, because the H-alpha filters of the two cameras differ (see drift.py)."""
    d = json.loads((C.WORK / "drift.json").read_text())["pairs"][KINDS["[S II]"]]["library"]
    return np.array(d["chips"].get(str(chip), d)["V"]) / V.MAS


def _prepared(kind: str, chip: int):
    s = _S[kind]
    f = next(q for q in s["pairs"][s["f95"]] if q.chip == chip)
    pm = M.pixmap(f, s["al"][s["f95"], chip])
    k = V.library_kernel(f, pm, s["late_frame"])
    return f, V.prepare(f, s["al"][s["f95"], chip], s["img"], s["mask"], pm=pm, star_kernel=k)


def best(c: V.Chip, sel, m0: np.ndarray, starts) -> dict | None:
    out = None
    for a, b in starts:
        r = V.solve_patch(c, sel, m0=(m0[0] + a, m0[1] + b), plane=True)
        if r and 0.3 * c.amp < r["a"] < 2.5 * c.amp and np.abs(r["m"] - m0).max() < 13 and (out is None or r["chi"] < out["chi"]):
            out = r
    return out


def fixed(c: V.Chip, sel, m: np.ndarray) -> float:
    """rms residual / noise when the patch must move with its surroundings (brightness and background free)."""
    X, Y, d, w = c.X[sel], c.Y[sel], c.data[sel], 1 / c.sig[sel]
    t = c.lookup(X + m[0], Y + m[1])
    s = np.median(np.abs(d))
    J = np.stack([t, np.full_like(d, s), (X - X.mean()) / 25 * s, (Y - Y.mean()) / 25 * s], 1) * w[:, None]
    p, *_ = np.linalg.lstsq(J, d * w, rcond=None)
    r = np.abs(d * w - J @ p)
    return float(np.sqrt(np.mean(np.minimum(r, 5 * max(1.0, 1.4826 * np.median(r))) ** 2)))


# --- blind search ---------------------------------------------------------------------------------------------------

def _search_task(a) -> list[dict]:
    chip, step, size = a
    pr = {k: _prepared(k, chip) for k in KINDS}
    m0 = surroundings(chip)
    far = [(0, 0)] + [(5 * np.cos(q), 5 * np.sin(q)) for q in np.arange(8) * np.pi / 4]
    f0, c0 = pr["[S II]"]
    out = []
    xs = np.arange(np.ceil(c0.X.min() / step) * step, c0.X.max(), step)
    ys = np.arange(np.ceil(c0.Y.min() / step) * step, c0.Y.max(), step)
    sel = {}
    for k, (f, c) in pr.items():
        gi, gj = np.where(c.good)
        cell: dict = {}
        for i, j in zip(gi, gj):
            cell.setdefault((int(c.Y[i, j] // step), int(c.X[i, j] // step)), []).append((i, j))
        sel[k] = cell
    n = int(np.ceil(size / 2 / step))
    pix = f0.pixscale / C.SCALE
    for y in ys:
        for x in xs:
            rec = dict(x=float(x), y=float(y), chip=chip)
            for k, (f, c) in pr.items():
                q = [p for v in range(-n, n) for u in range(-n, n) for p in sel[k].get((int(y // step) + v, int(x // step) + u), ())]
                if len(q) < 0.75 * (size / pix) ** 2:
                    break
                s = tuple(np.array(q).T)
                still = fixed(c, s, m0)
                r = V.solve_patch(c, s, m0=tuple(m0), plane=True)
                if r is None:
                    break
                if still > 1.12:                       # something is left over: look further away
                    r = best(c, s, m0, far) or r
                e = np.sqrt(np.linalg.eigvalsh(r["cov"])) * V.MAS
                gain = len(s[0]) * (still**2 - min(r["chi"], still) ** 2) / max(r["chi"], 1) ** 2
                rec[k] = dict(m=((r["m"] - m0) * V.MAS).tolist(), cov=(r["cov"] * V.MAS**2).tolist(), gain=float(gain), a=float(r["a"] / c.amp), worst=float(e[1]))
            if all(k in rec for k in KINDS):
                out.append(rec)
    return out


def agree(rec: dict) -> dict | None:
    """Mean motion of the two lines (mas, relative to the surroundings) if they tell the same story."""
    a, b = (rec[k] for k in KINDS)
    if min(a["gain"], b["gain"]) < GAIN or max(a["worst"], b["worst"]) > 30 or not all(0.4 < q["a"] < 2.2 for q in (a, b)):
        return None
    S = AGREE**2 * np.eye(2)
    ma, mb = np.array(a["m"]), np.array(b["m"])
    Ca, Cb = np.array(a["cov"]) + S, np.array(b["cov"]) + S
    d = ma - mb
    if d @ np.linalg.solve(Ca + Cb, d) > 11.8:                      # 3 sigma in two dimensions
        return None
    W = np.linalg.inv(Ca) + np.linalg.inv(Cb)
    m = np.linalg.solve(W, np.linalg.solve(Ca, ma) + np.linalg.solve(Cb, mb))
    z = float(np.sqrt(m @ W @ m))
    if z < SIGMA or np.hypot(*m) < LEAST:
        return None
    return dict(m=m, err=np.sqrt(np.diag(np.linalg.inv(W))), z=z, x=rec["x"], y=rec["y"], gain=a["gain"] + b["gain"])


def clusters(hits: list[dict], reach: float = 40.0) -> list[dict]:
    """Neighbouring patches that move alike are one feature."""
    left, out = sorted(hits, key=lambda h: -h["z"]), []
    while left:
        grp, todo = [left.pop(0)], [0]
        while todo:
            h = grp[todo.pop()]
            near = [np.hypot(q["x"] - h["x"], q["y"] - h["y"]) < reach and np.hypot(*(q["m"] - h["m"])) < 60 for q in left]
            for q, yes in zip(left, near):
                if yes:
                    grp.append(q)
                    todo.append(len(grp) - 1)
            left = [q for q, yes in zip(left, near) if not yes]
        top = grp[0]
        out.append(dict(x=top["x"], y=top["y"], motion=top["m"].round(1).tolist(), err=top["err"].round(1).tolist(), z=round(top["z"], 1), patches=len(grp),
                        mean=np.mean([g["m"] for g in grp], 0).round(1).tolist(), members=[(g["x"], g["y"], *np.round(g["m"], 1)) for g in grp]))
    return out


def glare() -> list[tuple[float, float, float]]:
    """Bright stars and the radius (grid pixels) their spikes and ghosts reach: the spikes turned between the epochs."""
    g = gaia.load("dr4")
    X, Y = grid.sky_to_grid(*A.star_positions(g, 2014.67)[:2])
    k = (g.g < 15) & (np.abs(X - 2000) < 2300) & (np.abs(Y - 2000) < 2300)
    return [(float(x), float(y), float(np.clip(60 * 10 ** (0.2 * (14 - m)), 40, 450))) for x, y, m in zip(X[k], Y[k], g.g[k])]


def measure_patches(step: float, size: float, procs: int) -> list[dict]:
    """Every patch in both lines (slow, about 10 minutes); saved, so that the selection can be studied afterwards."""
    with mp.get_context("fork").Pool(procs) as pool:
        recs = [r for q in pool.map(_search_task, [(c, step, size) for c in (1, 2, 3, 4)], chunksize=1) for r in q]
    PATCHES.write_text(json.dumps(recs))
    return recs


def search(step: float = 15.0, size: float = 30.0, procs: int = 4, log=print, recs: list[dict] | None = None) -> dict:
    recs = recs or measure_patches(step, size, procs)
    spikes = glare()
    recs = [r for r in recs if all(np.hypot(r["x"] - x, r["y"] - y) > q for x, y, q in spikes)]
    hits = [h for r in recs if (h := agree(r))]
    groups = clusters(hits)
    # control: the two lines paired with the wrong place must not agree on anything
    at = {(r["x"], r["y"], r["chip"]): r for r in recs}
    fake = []
    for dx, dy in ((5, 0), (0, 5), (-20, 0), (0, 20), (30, 30)):
        fake.append(sum(1 for (x, y, c), r in at.items() if (o := at.get((x + dx * step, y + dy * step, c)))
                        and agree({"x": x, "y": y, "[S II]": r["[S II]"], "H-alpha": o["H-alpha"]})))
    log(f"searched {len(recs)} patches: {len(hits)} move by themselves in both lines, forming {len(groups)} features; wrong pairs that agree: {fake}")
    for g in groups:
        log(f"   ({g['x']:.0f}, {g['y']:.0f}): mean {g['mean']} mas, best {g['z']} sigma, {g['patches']} patches")
    return dict(patches=len(recs), hits=len(hits), control_hits=fake, features=groups)


# --- the features found --------------------------------------------------------------------------------------------------

def features(log=print) -> dict:
    """The named knots, line by line, relative to the quiet edges around them."""
    grid9 = [(a, b) for a in np.arange(-8, 8.1, 2) for b in np.arange(-8, 8.1, 2)]
    out: dict = {}
    for k in KINDS:
        chips = {c: _prepared(k, c) for c in (1, 2)}
        dt = _S[k]["years"]
        for name, ((x0, x1, y0, y1), group) in BOXES.items():
            chip = 1 if x0 > 2050 and y0 > 2050 else 2
            f, c = chips[chip]
            m0 = surroundings(chip)
            s = np.where((c.X > x0) & (c.X < x1) & (c.Y > y0) & (c.Y < y1) & ~f.bad)
            r = best(c, s, m0, grid9 if group != "ring" else [(0, 0), (-1, 0), (1, 0), (0, -1), (0, 1)])
            still = fixed(c, s, m0)
            if r is None:
                continue
            m = (r["m"] - m0) * V.MAS
            out.setdefault(name, dict(group=group, box=[x0, x1, y0, y1], chip=chip, lines={}))["lines"][k] = dict(
                motion=m.round(1).tolist(), cov=(r["cov"] * V.MAS**2).round(1).tolist(), chi=round(r["chi"], 2), chi_still=round(still, 2), pixels=len(s[0]),
                brightness=round(float(r["a"] / c.amp), 2))
    for name, q in out.items():
        W = [np.linalg.inv(np.array(v["cov"]) + AGREE**2 * np.eye(2)) for v in q["lines"].values()]
        cov = np.linalg.inv(sum(W))
        m = cov @ sum(w @ np.array(v["motion"]) for w, v in zip(W, q["lines"].values()))
        cov = cov + SINGLE**2 * np.eye(2)                            # the pull of the still background: common to both lines
        cx, cy = 0.5 * (q["box"][0] + q["box"][1]), 0.5 * (q["box"][2] + q["box"][3])
        if q["group"] == "ring":                                     # an arc shows motion only across itself: outward from the centre
            u = np.array([cx - RING_CENTRE[0], cy - RING_CENTRE[1]])
            u /= np.hypot(*u)
            across = float(m @ u)
            q |= dict(outward=round(across, 1), outward_kms=round(float(drift.kms(across, dt)), 1), radius=round(float(np.hypot(cx - RING_CENTRE[0], cy - RING_CENTRE[1]) * C.SCALE), 2))
        speed = float(np.hypot(*m))
        es = float(np.sqrt((m / max(speed, 1e-9)) @ cov @ (m / max(speed, 1e-9))))
        east, north = grid.unrotate(*m)
        ra, dec = grid.grid_to_sky(cx, cy)
        q |= dict(motion=m.round(1).tolist(), err=np.sqrt(np.diag(cov)).round(1).tolist(), mas=round(speed, 1), kms=round(float(drift.kms(speed, dt)), 1), kms_err=round(float(drift.kms(es, dt)), 1),
                  pa=round(float(np.degrees(np.arctan2(east, north)) % 360), 1), ra=round(float(ra), 5), dec=round(float(dec), 5))
        log(f"   {name:20s} {q['kms']:5.1f} +- {q['kms_err']:.1f} km/s toward ({m[0]:+.0f}, {m[1]:+.0f}) mas, PA {q['pa']:.0f}; "
            + "; ".join(f"{k}: {v['motion']} (misfit {v['chi_still']} -> {v['chi']})" for k, v in q["lines"].items())
            + (f"; outward {q['outward']:+.0f} mas = {q['outward_kms']:+.0f} km/s" if "outward" in q else ""))
    return out


def _place(kind: str, chip: int, cx: float, cy: float, starts=((0.0, 0.0),), size: float = 20.0, half: float = 70.0, most: float = np.inf) -> dict | None:
    """Drift and growth of everything within 2.8 arcsec of a point, relative to the quiet edges: all 0.8-arcsec patches
    fitted together. None if there is too little to see: an error above `most` mas."""
    c = _S["chips"][kind, chip]
    P = V.patches_in(c, c.good & (np.abs(c.X - cx) < half) & (np.abs(c.Y - cy) < half), size, (cx - half, cy - half))
    if len(P) < 36:
        return None
    still = np.append(surroundings(chip) * V.MAS, 0.0)
    try:
        if np.isfinite(most) and V.joint_fit(c, P, still, about=(cx, cy), rounds=1)[1].max() > 1.5 * most:
            return None                                              # one step is enough to see that nothing is there
        fits = [V.joint_fit(c, P, still + np.append(s, 0.0), about=(cx, cy)) for s in starts]
    except np.linalg.LinAlgError:
        return None
    p, e = fits[0][0] - still, fits[0][1]
    if e.max() > most:
        return None
    return dict(drift=p[:2].round(1).tolist(), growth=round(float(p[2]), 1), err=e.round(1).tolist(), patches=len(P),
                starts_differ=round(float(max(np.abs(f[0] - fits[0][0]).max() for f in fits)), 1))


def _places_task(a) -> list[dict]:
    """Points of one chip where nothing is known to move, and what the same fit finds there."""
    chip, step = a
    c = _S["chips"]["[S II]", chip]
    known = [RING_CENTRE, ES2] + [(0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3])) for b, g in BOXES.values()]
    x0, x1, y0, y1 = max(100, c.X.min() + 90), min(3900, c.X.max() - 90), max(100, c.Y.min() + 90), min(3900, c.Y.max() - 90)
    out = []
    for cy in np.arange(y0, y1, step):
        for cx in np.arange(x0, x1, step):
            if min(np.hypot(cx - a, cy - b) for a, b in known) > 150:
                q = {}
                for k in KINDS:
                    if (r := _place(k, chip, cx, cy, most=18.0)) is None:
                        break
                    q[k] = r
                else:
                    out.append(dict(x=int(cx), y=int(cy), chip=chip, lines=q) | _both(q))
    return out


def _both(q: dict) -> dict:
    """Weighted mean of the two lines."""
    v, e = np.array([[*r["drift"], r["growth"]] for r in q.values()]), np.array([r["err"] for r in q.values()])
    m, em = (v / e**2).sum(0) / (1 / e**2).sum(0), 1 / np.sqrt((1 / e**2).sum(0))
    return dict(drift=m[:2].round(1).tolist(), growth=round(float(m[2]), 1), err=em.round(1).tolist(), speed=round(float(np.hypot(*m[:2])), 1))


def ring(log=print, procs: int = 4) -> dict:
    """Does the ring drift as a whole, does it grow? One drift plus one growth for all its patches together,

        m = drift + growth (r - centre) / 2 arcsec,

    because its single patches are too weak (see motions.joint_fit). The errors from resampling the patches are too
    small: the same fit at places where nothing should move shows by how much, and they are enlarged accordingly."""
    _S["chips"] = {(k, c): _prepared(k, c)[1] for k in KINDS for c in (1, 2, 3, 4)}
    q = {k: _place(k, 1, *RING_CENTRE, starts=((0.0, 0.0), (0.0, -80.0))) for k in KINDS}
    for k in KINDS:                                                  # without the growth, every shift can be tried: is this the only dip?
        c = _S["chips"][k, 1]
        P = V.patches_in(c, c.good & (np.abs(c.X - RING_CENTRE[0]) < 70) & (np.abs(c.Y - RING_CENTRE[1]) < 70), 20.0, (RING_CENTRE[0] - 70, RING_CENTRE[1] - 70))
        r, still = V.joint_scan(c, P), surroundings(1) * V.MAS
        q[k]["any_start"] = {n: (r[n] - still).round(1).tolist() for n in ("best", "low", "high")}
    with mp.get_context("fork").Pool(procs) as pool:
        rest = [r for p in pool.map(_places_task, [(1, 70), (2, 180), (3, 180), (4, 180)], chunksize=1) for r in p]
    _S.pop("chips")
    z = np.array([np.array([*r["drift"], r["growth"]]) / r["err"] for p in rest for r in p["lines"].values()])
    f = max(1.0, float(np.sqrt(np.mean(z**2))))
    out = dict(lines=q) | _both(q)
    edge = json.loads((C.WORK / "drift.json").read_text())["pairs"][KINDS["[S II]"]]["library"]["chips"]["1"]["err"]
    d, e = np.array(out["drift"]), np.hypot(f * np.array(out["err"][:2]), edge)                     # the quiet edges have an error, too
    years = _S["[S II]"]["years"]
    speed, ge = float(np.hypot(*d)), f * out["err"][2]
    es = float(np.hypot(*(d / speed * e)))
    east, north = grid.unrotate(*d)
    kms = lambda v: round(float(drift.kms(v, years)), 1)  # noqa: E731
    out |= dict(err=[*e.round(1).tolist(), round(ge, 1)], errors_enlarged=round(f, 2), speed_err=round(es, 1), speed_kms=kms(speed), speed_err_kms=kms(es),
                growth_kms=kms(out["growth"]), growth_err_kms=kms(ge), pa=round(float(np.degrees(np.arctan2(east, north)) % 360), 1), elsewhere=rest)
    log(f"ring as a whole: drift {out['drift']} mas = {out['speed_kms']} +- {out['speed_err_kms']} km/s toward PA {out['pa']:.0f}, growth {out['growth']} +- {ge:.1f} mas per 2 arcsec "
        f"= {out['growth_kms']} +- {out['growth_err_kms']} km/s; " + "; ".join(f"{k}: {v['drift']}, {v['growth']} +- {v['err']}, two starts differ by {v['starts_differ']}; any start: {v['any_start']['best']}, 95% of the resampled answers {v['any_start']['low']} to {v['any_start']['high']}" for k, v in q.items()))
    log(f"   the same at {len(rest)} other places: speeds up to {max(p['speed'] for p in rest)} mas, growth up to {max(abs(p['growth']) for p in rest)} mas; errors enlarged {f:.2f} times")
    return out


def _circle(img: np.ndarray, x: float, y: float, r: float, ring: tuple[float, float]) -> tuple[float, float, float]:
    """Light in a circle above the median of a ring, its noise, and that median (sums in units of the image)."""
    ix, iy, R = int(round(x)), int(round(y)), int(np.ceil(ring[1])) + 1
    c = img[iy - R:iy + R + 1, ix - R:ix + R + 1]
    if c.shape != (2 * R + 1, 2 * R + 1):
        return np.nan, np.nan, np.nan
    g = np.arange(-R, R + 1)
    d = np.hypot(g[None, :] - (x - ix), g[:, None] - (y - iy))
    out = c[(d >= ring[0]) & (d < ring[1]) & np.isfinite(c)]
    k = d < r
    if len(out) < 20 or not np.isfinite(c[k]).all():
        return np.nan, np.nan, np.nan
    b = float(np.median(out))
    return float((c[k] - b).sum()), float(2 * 1.4826 * np.median(np.abs(out - b)) * np.sqrt(k.sum())), b


def nature(log=print) -> dict:
    """Glowing gas or starlight? The brightness per angstrom of a spectral line shrinks when a wider filter dilutes
    it; that of starlight does not. From 1995 to 2014 the [S II] filter became LINE times wider."""
    I = {}
    for e, f, blur in (("1995", "F673N", 0), ("2014", "F673N", 1.3), ("1995", "F547M", 0)):
        img = M.load(e, f)
        I[e, f] = ndi.gaussian_filter(np.nan_to_num(img), blur) if blur else np.nan_to_num(img)
    out = {}
    for name, (x, y) in ({"the glow beside ES-2": ES2} | {n: (0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3])) for n, (b, _) in BOXES.items()}).items():
        v = []
        for img in I.values():                          # the knots move: find the peak in each picture
            ix, iy = int(x), int(y)
            w = ndi.gaussian_filter(img[iy - 9:iy + 10, ix - 9:ix + 10], 1.5)
            j, i = np.unravel_index(w.argmax(), w.shape)
            v.append(np.array(_circle(img, ix - 9 + i, iy - 9 + j, 8, (13, 20))[:2]) * C.SCALE**2)
        (a, ea), (b, eb), (g, eg) = v
        out[name] = dict(ratio=round(a / b, 2), err=round(abs(a / b) * float(np.hypot(ea / a, eb / b)), 2), starlight_1995=round(g * 1e18, 2), starlight_err=round(eg * 1e18, 2))
    log(f"brightness per angstrom in [S II], 1995 / 2014 (gas: {LINE}, starlight: 1): " + ", ".join(f"{n} {q['ratio']}+-{q['err']}" for n, q in out.items()))
    return out


def jet_profile(half: float = 4.0, beside: tuple[float, float] = (9.0, 16.0)) -> dict:
    """Brightness along the jet's head in both years, above that of two strips beside it: 2014 blurred to 1995's
    sharpness and moved with the gas around it, both in units of the brightest point of 2014."""
    (xa, ya), (xb, yb) = JET_LINE
    n = float(np.hypot(xb - xa, yb - ya))
    u = np.array([xb - xa, yb - ya]) / n
    v = np.array([-u[1], u[0]])
    t = np.arange(0, n, 1.0)
    out = dict(along=(t * C.SCALE).tolist(), direction=u.tolist())
    for kind in KINDS:
        f, c = _prepared(kind, 2)
        m0 = surroundings(2)
        ok = ~f.bad & (np.abs(c.X - (xa + xb) / 2) < 80) & (np.abs(c.Y - (ya + yb) / 2) < 80)
        X, Y = c.X[ok], c.Y[ok]
        s = (X - xa) * u[0] + (Y - ya) * u[1]
        q = np.abs((X - xa) * v[0] + (Y - ya) * v[1])
        pair = dict(early=c.data[ok], late=c.amp * c.lookup(X + m0[0], Y + m0[1]) + c.zero)       # both on the pixels of 1995
        for name, d in pair.items():
            on, off = q < half, (q > beside[0]) & (q < beside[1])
            pair[name] = np.array([np.average(d[on], weights=np.exp(-0.5 * ((s[on] - a) / 1.2) ** 2) + 1e-12)
                                   - np.average(d[off], weights=np.exp(-0.5 * ((s[off] - a) / 6.0) ** 2) + 1e-12) for a in t])
        out[kind] = {name: (d / pair["late"].max()).round(4).tolist() for name, d in pair.items()}
    return out


def run(log=print, quick: bool = False, procs: int = 4) -> dict:
    t0 = time.time()
    solved = mosaics.solve_1995("dr4")
    for k, name in KINDS.items():
        _S[k] = drift.setup_1995(name, solved)
        _S[k]["years"] = _S[k]["y1"] - _S[k]["y0"]
    log("named features, relative to the quiet edges around them:")
    out = dict(features=features(log), ring=ring(log, procs), nature=nature(log), profile=jet_profile())
    out["search"] = search(log=log, procs=procs, recs=json.loads(PATCHES.read_text()) if quick and PATCHES.exists() else None)
    (C.WORK / "jets.json").write_text(json.dumps(out, indent=1, default=float))
    log(f"done in {time.time() - t0:.0f} s")
    _S.clear()
    return out


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
    run(lambda s: print(s, flush=True), quick="--quick" in sys.argv)
