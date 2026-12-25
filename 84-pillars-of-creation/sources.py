"""Two hidden sources that only Webb sees, and only beyond 4 micrometres: what drives the moving gas?

* "jet": at the foot of the jet in the left pillar, on the tip of the dark globule E23. McCaughrean & Andersen (2002)
  saw no star there at 2 micrometres and suspected a very deeply embedded protostar.
* "middle pillar": at the head of a curved chain of hot hydrogen that leads to the ring in the middle pillar. Healy et al.
  (2004) found a water maser there, a sign of a very young star, and predicted a hidden protostar.

For each: its place, its brightness in eight filters, and its width, compared with stars of the same brightness added to the
image around it. For the jet: does the source sit in the globule that was suspected, is it on the line between the outer
knots, and do they fly away from it? For the other: how far is it from the maser and from the two lobes of gas that
McLeod et al. (2015) saw moving? Both sources are very red. How many others there are nearby tells how easily one would
sit there by accident.

    python sources.py       # needs the mosaics, drift.json and jets.json
"""

from __future__ import annotations

import json

import numpy as np
from scipy import ndimage as ndi
from scipy import optimize as opt

import align as A
import combine as M
import config as C
import exposures as E
import grid
import jets
import literature as L

PLACES = {"jet": (1064.1, 2872.1), "middle pillar": (2454.4, 2441.7)}      # on the grid, from F444W
# Globule number 23 on the map of Hester et al. (1996, their Figure 8): where its pointer ends, on our grid. Read off
# the printed plate, which 17 stars place on our grid to 0.04".
E23_IN_1996 = (1060.5, 2876.3)
NEAR, HIT = 20.0, 0.5            # arcsec: count the red sources out to NEAR; "sits there" means within HIT
HALF = {"F090W": 4, "F200W": 4, "F335M": 4, "F444W": 5, "F470N": 5, "F770W": 8, "F1130W": 11, "F1500W": 14}    # half width of the fitted box, pixels
WIDER = 1.35                     # pixels: extra blur of the star image that fits both sources best; 1.0 or 1.7 would change their light by 15%
R = 30                           # half size of the star images
RED = (30.0, 40.0, 2.5)          # "very red": above 30 uJy at 4.4 um, 40 times fainter at 2.0 um, 2.5 times fainter at 3.35 um
OUTPUT = C.WORK / "sources.json"

_y, _x = np.mgrid[-R:R + 1, -R:R + 1].astype(float)
_r = np.hypot(_x, _y)


def microjansky(filt: str) -> float:
    """Surface brightness (erg/s/cm2/A/arcsec2) in one grid pixel -> microjansky."""
    return (C.FILTER_INFO[filt]["wave"] * 1e4) ** 2 / E.C_ANGSTROM / 1e-23 * 1e6 * C.SCALE**2


def stamp(img: np.ndarray, x: float, y: float) -> np.ndarray | None:
    """The image around (x, y), shifted so that this point lies in the middle of a pixel."""
    ix, iy = int(round(x)), int(round(y))
    c = img[max(iy - R - 2, 0):iy + R + 3, max(ix - R - 2, 0):ix + R + 3]
    if c.shape != (2 * R + 5, 2 * R + 5) or not np.isfinite(c).all():
        return None
    return ndi.shift(c.astype(float), (iy - y, ix - x), order=3, mode="nearest")[2:-2, 2:-2]


def star_image(img: np.ndarray, r: int, want: int = 24) -> np.ndarray:
    """What a star of brightness 1 looks like on this mosaic: the median of its cleanest stars."""
    s = np.load(C.WORK / "align" / "f187n_stars.npz")
    top = np.argsort(-s["flux"])[:8000]
    sm = ndi.gaussian_filter(np.nan_to_num(img), r / 4)
    peak = ndi.maximum_filter(sm == ndi.maximum_filter(sm, 2 * r + 1), 5)
    found = []
    for x, y in zip(s["X"][top], s["Y"][top]):
        if 60 < x < C.NPIX - 60 and 60 < y < C.NPIX - 60 and peak[int(round(y)), int(round(x))]:
            big, rough = jets._circle(img, x, y, 28, (32, 42))[:2]
            if np.isfinite(big) and big > 0 and rough > 0:
                found.append((big / rough, x, y))
    out = []
    for _, x, y in sorted(found, reverse=True):
        if (q := stamp(img, x, y)) is None:
            continue
        d = np.clip(q - np.median(q[(_r > 10) & (_r < 16)]), 0, None) * (_r < 3.5)
        cx, cy = (d * _x).sum() / d.sum(), (d * _y).sum() / d.sum()
        if np.hypot(cx, cy) > 1.5 or (q := stamp(img, x + cx, y + cy)) is None:
            continue
        q = q - np.median(q[_r > 28])
        if (f := q[_r < 28].sum()) > 0:
            out.append(q / f)
        if len(out) == want:
            break
    q = np.median(out, 0)
    return q / q[_r < 28].sum()


def star_fit(img: np.ndarray, star: np.ndarray, x: float, y: float, half: int) -> float:
    """Light of a source at a known place: star image + tilted plane, least squares in a small box (sum in units of the image)."""
    q = stamp(img, x, y)
    if q is None:
        return np.nan
    k = (np.abs(_x) <= half) & (np.abs(_y) <= half)
    A = np.stack([star[k], np.ones(k.sum()), _x[k], _y[k]], 1)
    return float(np.linalg.lstsq(A, q[k], rcond=None)[0][0])


def with_error(img: np.ndarray, star: np.ndarray, x: float, y: float, h: int) -> tuple[float, float]:
    """star_fit() and its error: the scatter of the same fit at 24 places around, where there is no source."""
    around = [star_fit(img, star, x + d * h * np.cos(a), y + d * h * np.sin(a), h) for a in np.arange(12) * np.pi / 6 for d in (1.5, 2.4)]
    return star_fit(img, star, x, y, h), 1.4826 * float(np.nanmedian(np.abs(around - np.nanmedian(around))))


def brightness(log=print) -> dict:
    """Both sources in every filter."""
    out: dict = {n: {} for n in PLACES}
    for f, h in HALF.items():
        img, u = M.load("2022", f), microjansky(f)
        star = ndi.gaussian_filter(star_image(img, max(3, h - 1)), WIDER)
        for n, (x, y) in PLACES.items():
            v, e = with_error(img, star, x, y, h)
            out[n][f] = dict(flux=round(v * u, 2), err=round(e * u, 2))
    return out


def one_by_one(half: float = 7.5, blur: float = 2.3) -> dict:
    """Both sources on every single exposure, before any stacking: height of a round spot on a tilted plane, by least squares.
    A flaw of one exposure would show up in that one only."""
    out: dict = {n: {} for n in PLACES}
    for filt in ("F444W", "F470N"):
        info, found = json.loads((C.WORK / "align" / f"2022_{filt}.json").read_text())["frames"], {n: [] for n in PLACES}
        for f in (f for e in C.exposures("2022", filt) for f in E.load(e) if f.id in info):
            pm = M.pixmap(f, A.from_info(info[f.id], A.frame_centre(f)))
            for n, (x, y) in PLACES.items():
                d = np.hypot(pm[..., 0] - x, pm[..., 1] - y)
                j, i = np.unravel_index(np.argmin(d), d.shape)
                if d[j, i] > 2 or min(j, i) < 12 or j > d.shape[0] - 13 or i > d.shape[1] - 13:
                    continue
                s = np.s_[j - 10:j + 11, i - 10:i + 11]
                X, Y, v = pm[s][..., 0] - x, pm[s][..., 1] - y, f.data[s]
                k = ~f.bad[s] & np.isfinite(v) & (np.maximum(np.abs(X), np.abs(Y)) < half)
                T = np.stack([np.exp(-0.5 * (X[k] ** 2 + Y[k] ** 2) / blur**2), np.ones(k.sum()), X[k], Y[k]], 1)
                found[n].append(float(np.linalg.lstsq(T, v[k], rcond=None)[0][0]))
        for n, v in found.items():
            out[n][filt] = dict(exposures=len(v), lowest=round(min(v) / float(np.median(v)), 2), highest=round(max(v) / float(np.median(v)), 2))
    return out


def position_angle(right: float, up: float) -> float:
    """Direction on the grid -> degrees from north towards east."""
    east, north = grid.unrotate(right, up)
    return float(np.degrees(np.arctan2(east, north)) % 360)


def width(q: np.ndarray, half: int = 6) -> tuple[float, float, float]:
    """What sits in the middle of a stamp, as an ellipse on a tilted plane: full widths at half maximum (narrow, wide axis;
    arcsec) and the position angle of the wide axis (0-180 degrees). The best of three starts."""
    k = (np.abs(_x) <= half) & (np.abs(_y) <= half)
    X, Y, D = _x[k], _y[k], q[k]
    unit = np.median(np.abs(D - np.median(D))) + 1e-30

    def miss(p):
        u, v = (X - p[0]) * np.cos(p[4]) + (Y - p[1]) * np.sin(p[4]), (Y - p[1]) * np.cos(p[4]) - (X - p[0]) * np.sin(p[4])
        A = np.stack([np.exp(-0.5 * ((u / p[2]) ** 2 + (v / p[3]) ** 2)), np.ones_like(X), X, Y], 1)
        return (D - A @ np.linalg.lstsq(A, D, rcond=None)[0]) / unit

    fits = [opt.least_squares(miss, [0, 0, *s], bounds=([-3, -3, 0.5, 0.5, -4], [3, 3, 8, 8, 4])) for s in ((1.6, 1.6, 0.3), (1.6, 2.6, 0.8), (2.6, 1.6, 0.8))]
    p = min(fits, key=lambda r: r.cost).x
    turn = p[4] + (np.pi / 2 if p[2] < p[3] else 0)
    a, b = sorted(p[2:4] * 2.3548 * C.SCALE)
    return round(float(a), 3), round(float(b), 3), round(position_angle(np.cos(turn), np.sin(turn)) % 180, 1)


def widths(want: int = 150, log=print) -> dict:
    """Are the two sources as narrow as a star? The nebula around them is uneven and could widen a star, too. So stars of the
    same brightness are added at quiet places within 2.4 arcsec of each source and measured in the same way."""
    rng, out = np.random.default_rng(1), {n: {} for n in PLACES}
    for f in ("F444W", "F470N"):
        img = M.load("2022", f)
        star = star_image(img, HALF[f] - 1)
        for n, (x, y) in PLACES.items():
            light, around = star_fit(img, ndi.gaussian_filter(star, WIDER), x, y, HALF[f]), []
            k = (np.abs(_x) <= 6) & (np.abs(_y) <= 6)
            T = np.stack([np.ones(k.sum()), _x[k], _y[k]], 1)
            for _ in range(5000):
                a, r = rng.uniform(0, 2 * np.pi), rng.uniform(12, 60)
                q = stamp(img, x + r * np.cos(a), y + r * np.sin(a))
                if q is None or (q[k] - T @ np.linalg.lstsq(T, q[k], rcond=None)[0]).std() > 0.15 * light * star.max():       # quiet places only
                    continue
                around.append(width(q + light * star)[:2])
                if len(around) == want:
                    break
            m, w = np.median(around, 0), width(stamp(img, x, y))
            size = [round(float(np.sqrt(max(v**2 - s**2, 0))), 2) for v, s in zip(w, m)]                 # what the star image adds, taken out
            out[n][f] = dict(narrow=w[0], wide=w[1], pa=w[2], added_stars=len(around), stars_narrow=round(float(m[0]), 3), stars_wide=round(float(m[1]), 3),
                             stars_wide_95=round(float(np.percentile(np.array(around)[:, 1], 95)), 3), stars_widest=round(float(np.max(around)), 3),
                             size_arcsec=size, size_au=[round(v * C.DISTANCE_PC, -1) for v in size])
            log(f"{n}, {f}: {w[0]}\" x {w[1]}\" wide, long axis along PA {w[2]:.0f}; {len(around)} stars as bright, added nearby: {m[0]:.3f}\" x {m[1]:.3f}\", "
                f"95% of them narrower than {out[n][f]['stars_wide_95']}\", the widest {out[n][f]['stars_widest']}\"; its own size about {size[1]}\" x {size[0]}\"")
    return out


def red_ones() -> list[tuple[int, int]]:
    """Every source of the field as red as these two (see RED)."""
    img = {f: M.load("2022", f) for f in ("F200W", "F335M", "F444W")}
    sm = ndi.gaussian_filter(np.nan_to_num(img["F444W"]), 1.2)
    low = ndi.zoom(ndi.median_filter(sm[::2, ::2], 15), 2, order=0)
    hp = sm - low
    y, x = np.where((hp == ndi.maximum_filter(hp, 9)) & np.isfinite(img["F444W"]) & np.isfinite(img["F200W"]))
    out = []
    for a, b in zip(x, y):
        v, noise, _ = jets._circle(img["F444W"], a, b, 4, (6.4, 9.6))
        if not np.isfinite(v) or v * microjansky("F444W") / 0.67 < RED[0] or v < 5 * noise:
            continue
        v *= microjansky("F444W") / 0.67                                       # 0.67 of a star's light falls into the small circle
        short = jets._circle(img["F200W"], a, b, 3, (4.8, 7.2))[0] * microjansky("F200W") / 0.68
        mid = jets._circle(img["F335M"], a, b, 4, (6.4, 9.6))[0] * microjansky("F335M") / 0.71
        if short < v / RED[1] and mid < v / RED[2]:
            out.append((int(a), int(b)))
    return out


def by_accident(others: int) -> float:
    """Chance that one of the red sources lies within HIT of a spot chosen beforehand, when `others` lie within NEAR."""
    return float(1 - np.exp(-others * (HIT / NEAR) ** 2))


def narrow_over_wide(box=(2340, 2460, 2190, 2460), least: float = 25.0) -> dict:
    """Is it shocked gas? F470N catches a line of hot hydrogen molecules (4.69 micrometres) that the broad F444W dilutes. The
    same ratio for the knots that do glow in this line, in the ring and the chain of the middle pillar, and for stars."""
    img = {f: M.load("2022", f) for f in ("F444W", "F470N")}
    star = {f: ndi.gaussian_filter(star_image(v, max(3, HALF[f] - 1)), WIDER) for f, v in img.items()}
    ratio = lambda x, y: [star_fit(img[f], star[f], x, y, 5) * microjansky(f) for f in ("F470N", "F444W")]  # noqa: E731
    x0, x1, y0, y1 = box
    n = ndi.gaussian_filter(img["F470N"][y0 - 20:y1 + 20, x0 - 20:x1 + 20].astype(float), 1.0)
    d = n - ndi.median_filter(n, 25)
    knots = []
    for y, x in zip(*np.where(d == ndi.maximum_filter(d, 9))):
        x, y = x + x0 - 20, y + y0 - 20
        if x0 <= x < x1 and y0 <= y < y1 and min(np.hypot(x - a, y - b) for a, b in PLACES.values()) > 5:
            a, b = ratio(x, y)
            if a > least:
                knots.append(a / b)
    s = np.load(C.WORK / "align" / "f187n_stars.npz")
    pick = [(x, y) for x, y in zip(*(s[k][np.argsort(-s["flux"])[200:900]] for k in "XY")) if 1700 < x < 2300 and 700 < y < 1700]
    stars = [a / b for a, b in (ratio(x, y) for x, y in pick)]
    return dict(knots=len(knots), lowest=round(min(knots), 1), median=round(float(np.median(knots)), 1), highest=round(max(knots), 1), stars=round(float(np.nanmedian(stars)), 2), stars_measured=len(stars))


def geometry(red: list) -> dict:
    """The source in the left pillar: does it sit where the globule was marked and on the jet's axis, do the knots fly away from it?"""
    k = json.loads((C.WORK / "jets.json").read_text())["features"]
    s = np.array(PLACES["jet"])
    at = {n: np.array([0.5 * (k[n]["box"][0] + k[n]["box"][1]), 0.5 * (k[n]["box"][2] + k[n]["box"][3])]) for n in ("jet, tip", "jet, far knot", "jet, counter-shock")}
    a, b = at["jet, far knot"], at["jet, counter-shock"]
    u = (b - a) / np.hypot(*(b - a))
    off = abs(float(u[0] * (s - a)[1] - u[1] * (s - a)[0]))
    knots = {}
    for n, p in at.items():
        way, m = p - s, np.array(k[n]["motion"])
        turn = np.degrees(np.arccos(way @ m / np.hypot(*way) / np.hypot(*m)))
        dist = float(np.hypot(*way)) * C.SCALE
        knots[n] = dict(distance_arcsec=round(dist, 1), direction_off_deg=round(float(turn), 1), direction_err_deg=round(float(np.degrees(np.mean(k[n]["err"]) / k[n]["mas"])), 1),
                        years=round(dist * 1e3 / (k[n]["mas"] / 19.425), -1))
    return dict(from_e23_arcsec=round(float(np.hypot(*(s - E23_IN_1996))) * C.SCALE, 2), others_nearby=neighbours(s, red), chance=round(by_accident(neighbours(s, red)), 4),
                axis_offset_arcsec=round(off * C.SCALE, 2), axis_pa=round(position_angle(*u) % 180, 1), knots=knots)


def neighbours(place: np.ndarray, red: list) -> int:
    """How many other sources as red lie within NEAR of a place."""
    far = np.hypot(*(np.array(red, float) - place).T) * C.SCALE
    return int(((far > HIT) & (far < NEAR)).sum())


def _degrees(ra: str, dec: str) -> tuple[float, float]:
    """18 18 48.89, -13 49 50.1 -> degrees."""
    (h, m, s), (d, n, q) = (map(float, v.split()) for v in (ra, dec))
    return 15 * (h + m / 60 + s / 3600), (-1 if dec.startswith("-") else 1) * (abs(d) + n / 60 + q / 3600)


def maser_and_outflow(red: list) -> dict:
    """The source in the middle pillar: how far is it from the water maser of 2000-2002, from the line between the two lobes
    of the outflow HH 1176, and does the ring, which is the approaching lobe, fly away from it?"""
    s, ring, features = np.array(PLACES["middle pillar"]), np.array(jets.RING_CENTRE), json.loads((C.WORK / "jets.json").read_text())
    at = {n: np.array(grid.sky_to_grid(*_degrees(*v))) for n, v in L.HEALY2004["nights"].items()}
    off = {n: round(float(np.hypot(*(p - s))) * C.SCALE, 2) for n, p in at.items()}
    a, b = (np.array([L.MCLEOD2015_FLOWS[k][c] for c in "xy"]) for k in ("approaching", "receding"))
    u = (b - a) / np.hypot(*(b - a))
    beside = lambda p: round(abs(float(u[0] * (p - a)[1] - u[1] * (p - a)[0])) * C.SCALE, 1)  # noqa: E731
    way, m = ring - s, np.array(features["ring"]["drift"])
    dist = float(np.hypot(*way)) * C.SCALE
    n, far = neighbours(s, red), features["features"]["ES-2, far knot"]
    knot = np.array([0.5 * (far["box"][0] + far["box"][1]), 0.5 * (far["box"][2] + far["box"][3])])
    return dict(maser_arcsec=off, maser_sharpest_arcsec=off[L.HEALY2004["sharpest"]], maser_mean_arcsec=round(float(np.hypot(*(np.mean(list(at.values()), 0) - s))) * C.SCALE, 2),
                maser_mean_place=np.mean(list(at.values()), 0).round(1).tolist(), others_nearby=n, chance=round(by_accident(n), 4),
                from_lobe_line_arcsec=beside(s), star_es2_from_lobe_line_arcsec=beside(np.array(jets.ES2_STAR)),
                ring_from_approaching_lobe_arcsec=round(float(np.hypot(*(ring - a))) * C.SCALE, 1), far_knot_from_receding_lobe_arcsec=round(float(np.hypot(*(knot - b))) * C.SCALE, 1),
                ring_arcsec=round(dist, 1), ring_direction_off_deg=round(float(np.degrees(np.arccos(way @ m / np.hypot(*way) / np.hypot(*m)))), 1),
                ring_direction_err_deg=round(float(np.degrees(np.mean(features["ring"]["err"][:2]) / np.hypot(*m))), 1), ring_years=round(dist * 1e3 / (float(np.hypot(*m)) / 19.425), -1))


def run(log=print) -> dict:
    flux, w, red, single = brightness(), widths(log=log), red_ones(), one_by_one()
    seen = float(np.mean(np.isfinite(M.load("2022", "F444W")[::4, ::4]) & np.isfinite(M.load("2022", "F200W")[::4, ::4]))) * (C.NPIX * C.SCALE) ** 2
    out = dict(sources={}, red=len(red), red_places=red, area_arcsec2=round(seen), hydrogen=narrow_over_wide())
    h = out["hydrogen"]
    log(f"4.7 against 4.4 micrometres: {h['knots']} knots of hot hydrogen {h['lowest']}-{h['highest']} times brighter (median {h['median']}); {h['stars_measured']} stars {h['stars']} times")
    for n, p in PLACES.items():
        ra, dec = grid.grid_to_sky(*p)
        q = flux[n]
        lam = {f: C.FILTER_INFO[f]["wave"] for f in q}
        seen15 = q["F1500W"]["flux"] > 3 * q["F1500W"]["err"]
        slope = round(float(np.log((q["F1500W"]["flux"] / lam["F1500W"]) / (q["F444W"]["flux"] / lam["F444W"])) / np.log(lam["F1500W"] / lam["F444W"])), 2) if seen15 else None
        out["sources"][n] = dict(ra=round(float(ra), 5), dec=round(float(dec), 5), width=w[n], flux=q, index=slope, narrow_over_wide=round(q["F470N"]["flux"] / q["F444W"]["flux"], 2), single_exposures=single[n])
        log(f"{n}: {ra:.5f} {dec:.5f}; " + ", ".join(f"{f} {v['flux']} +- {v['err']}" for f, v in q.items()) + f" uJy; F470N/F444W {out['sources'][n]['narrow_over_wide']}; index {slope}; on single exposures: " + ", ".join(f"{f} {v['exposures']} of them, {v['lowest']}-{v['highest']} of the median" for f, v in single[n].items()))
    g = out["jet"] = geometry(red)
    log(f"{len(red)} sources this red in {seen:.0f} square arcsec, {g['others_nearby']} others within {NEAR:.0f}\" of the jet's foot. That one lies {g['from_e23_arcsec']}\" from the mark of globule 23 on the map of 1996 "
        f"(within {HIT}\" by accident: {g['chance']:.1%}) and {g['axis_offset_arcsec']}\" off the line between the outer knots")
    for n, v in g["knots"].items():
        log(f"   {n}: {v['distance_arcsec']}\" away, flies {v['direction_off_deg']} +- {v['direction_err_deg']} deg off the line from the source; {v['years']:.0f} years on the way")
    q = out["middle pillar"] = maser_and_outflow(red)
    log(f"the other lies {q['maser_mean_arcsec']}\" from the mean place of the water maser of 2000-2002 (night by night {q['maser_arcsec']}; {q['others_nearby']} other sources this red within {NEAR:.0f}\", "
        f"so within {HIT}\" by accident: {q['chance']:.1%}) and {q['from_lobe_line_arcsec']}\" beside the line between the lobes of HH 1176 (the star ES-2: {q['star_es2_from_lobe_line_arcsec']}\"); "
        f"the ring is {q['ring_arcsec']}\" away and flies {q['ring_direction_off_deg']} +- {q['ring_direction_err_deg']} deg off the line from it; {q['ring_years']:.0f} years on the way")
    OUTPUT.write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    run()
