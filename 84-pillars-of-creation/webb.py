"""The referee: are the knots, in Webb's image of 2022, where their motion of 1995-2014 should have taken them?

The motions of jets.py rest on two dates. Webb photographed the same gas eight years later in another line of
hydrogen: Paschen-alpha instead of H-alpha. Both glow from the same atoms, so the 2014 image, blurred a little, can be
compared with Webb's knot by knot, with the same fit as before. Dust spoils it in places: it dims the red line much
more than the infrared one, so the two can differ although nothing moved. The error is therefore not computed but
measured, with the same fit at quiet places of the nebula that fit equally well.

    python webb.py          # needs the mosaics, drift.json and jets.json
"""

from __future__ import annotations

import json

import numpy as np
from astropy.io import fits
from scipy import ndimage as ndi

import combine as M
import config as C
import drift
import jets
import motions as V

EARLY, LATE = ("2014", "F657N"), ("2022", "F187N")
SMOOTH, KERNEL = 0.8, 1.1        # grid pixels: blur of 2014 and of 2022 that makes stars equally wide (FWHM 0.110" and 0.084")
FIRST = 19.425                   # years between the first two dates
STEP = 30                        # size and spacing of the quiet places, grid pixels
SHARP, MISFIT = 2.5, 1.3         # what counts as a good comparison: formal error (mas, worse axis), rms residual / noise
STARTS = [(a, b) for a in np.arange(-6, 6.1, 1.5) for b in np.arange(-6, 6.1, 1.5)]
OUTPUT = C.WORK / "webb.json"


def pair(box) -> tuple[V.Chip, float]:
    """The two images inside `box` (x0, x1, y0, y1 on the grid), ready for solve_patch, and the years between them."""
    x0, x1, y0, y1 = box

    def cut(which, ext=0):
        with fits.open(C.WORK / "mosaics" / "{}_{}.fits".format(*which), memmap=True) as h:
            return np.array(h[ext].section[y0:y1, x0:x1], np.float32), float(h[0].header["EPOCH"])

    (a, t0), (ea, _), (b, t1) = cut(EARLY), cut(EARLY, "ERR"), cut(LATE)
    hole = ~np.isfinite(a) | ~np.isfinite(b) | ~np.isfinite(ea)
    full = lambda v: np.nan_to_num(M.fill_gaps(v, 6), nan=float(np.nanmedian(v))).astype(float)  # noqa: E731
    data, later = ndi.gaussian_filter(full(a), SMOOTH), ndi.gaussian_filter(full(b), KERNEL)
    amp, zero = np.polyfit(later[~hole][::7], data[~hole][::7], 1)
    Y, X = np.mgrid[y0:y1, x0:x1].astype(np.float32)
    c = V.Chip(data, np.where(hole, 1e3, ea).astype(float), ~ndi.binary_dilation(hole, iterations=4), X - x0, Y - y0, ndi.spline_filter(later, order=3).astype(float),
               float(amp), float(zero), np.ones(1), 1.0, "Webb")
    return c, t1 - t0


def shift(c: V.Chip, box, centre, starts=STARTS) -> dict | None:
    """Motion (mas) of the light inside `box`: the best fit from many starts, all within 0.35 arcsec of `centre` (mas)."""
    x0, x1, y0, y1 = box
    sel = np.where((c.X >= x0) & (c.X < x1) & (c.Y >= y0) & (c.Y < y1) & c.good)
    best = None
    for a, b in starts:
        r = V.solve_patch(c, sel, m0=(centre[0] / V.MAS + a, centre[1] / V.MAS + b), plane=True)
        if r and r["a"] > 0 and (best is None or r["chi"] < best["chi"]):
            best = r
    if best is None:
        return None
    return dict(m=best["m"] * V.MAS, formal=float(np.sqrt(np.linalg.eigvalsh(best["cov"]).max()) * V.MAS), misfit=float(best["chi"]))


def quiet(area=(300, 3300, 1000, 3500)) -> dict:
    """The same fit at places where nothing is known to move: how large is the false motion?"""
    c, years = pair(area)
    still = jets.surroundings() * V.MAS * years / FIRST
    s = np.load(C.WORK / "align" / "f187n_stars.npz")
    known = [jets.RING_CENTRE, jets.ES2] + [(0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3])) for b, _ in jets.BOXES.values()]
    found = []
    for x in range(area[0] + 25, area[1] - 25 - STEP, STEP):
        for y in range(area[2] + 25, area[3] - 25 - STEP, STEP):
            mx, my = x + STEP / 2, y + STEP / 2
            if (np.hypot(s["X"] - mx, s["Y"] - my) < 24).any() or min(np.hypot(mx - a, my - b) for a, b in known) < 100:
                continue
            box = (x - area[0], x + STEP - area[0], y - area[2], y + STEP - area[2])
            if not c.good[box[2]:box[3], box[0]:box[1]].all():
                continue
            r = shift(c, box, still, [(0, 0)])                       # cheap first look: is the place sharp enough at all?
            if r and r["formal"] < 1.5 * SHARP and (r := shift(c, box, still)) and r["formal"] < SHARP and r["misfit"] < MISFIT:
                found.append([mx, my, *(r["m"] - still)])
    d = np.array(found)[:, 2:]
    per_axis = float(1.4826 * np.median(np.abs(d - np.median(d, 0))))
    return dict(places=len(d), error_mas=round(per_axis, 1), rms_mas=round(float(np.sqrt(np.mean(d**2))), 1), each=np.round(found, 1).tolist())


def run(log=print) -> dict:
    q = quiet()
    log(f"Hubble 2014 to Webb 2022 at {q['places']} quiet places: false motions of {q['error_mas']} mas per axis")
    out = dict(quiet={k: v for k, v in q.items() if k != "each"}, knots={})
    features = json.loads((C.WORK / "jets.json").read_text())["features"]
    for name, k in features.items():
        if k["group"] == "ring":
            continue
        drift0 = jets.surroundings() * V.MAS
        now = (np.array(k["motion"]) + drift0) / V.MAS               # from 1995 to 2014, grid pixels
        x0, x1, y0, y1 = k["box"]
        area = (int(x0) - 90, int(x1) + 90, int(y0) - 90, int(y1) + 90)
        c, years = pair(area)
        still = drift0 * years / FIRST
        r = shift(c, (x0 + now[0] - area[0], x1 + now[0] - area[0], y0 + now[1] - area[2], y1 + now[1] - area[2]), still)
        if r is None:
            continue
        m, wait = r["m"] - still, np.array(k["motion"]) * years / FIRST
        kms = lambda v: round(float(drift.kms(v, years)), 1)  # noqa: E731
        out["knots"][name] = dict(expected=wait.round(1).tolist(), found=m.round(1).tolist(), formal=round(r["formal"], 1), misfit=round(r["misfit"], 2), good=bool(r["formal"] < SHARP and r["misfit"] < MISFIT),
                                  kms=kms(np.hypot(*m)), kms_err=kms(q["error_mas"]), along_kms=kms(m @ wait / np.hypot(*wait)))
        out["years"] = round(years, 3)
        log(f"   {name:20s} expected {wait.round(0)}, found {m.round(0)} mas = {out['knots'][name]['kms']} +- {out['knots'][name]['kms_err']} km/s; formal error {r['formal']:.1f} mas, misfit {r['misfit']:.2f}")
    good = [v for v in out["knots"].values() if v["good"]]
    e, f = np.array([v["expected"] for v in good]), np.array([v["found"] for v in good])
    out |= dict(good=len(good), off_mas=round(float(np.sqrt(np.mean((f - e) ** 2))), 1), off_if_still_mas=round(float(np.sqrt(np.mean(f**2))), 1))
    log(f"   {len(good)} knots compare well: they lie {out['off_mas']} mas (rms per axis) from where 1995-2014 put them; had they stood still it would be {out['off_if_still_mas']}")
    OUTPUT.write_text(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    run()
