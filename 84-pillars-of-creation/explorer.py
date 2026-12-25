"""The offline explorer: figures/pillars_explorer.html.

One page, everything inside it: our own mosaics on one grid as layers that can be swiped or blinked against each
other, four places enlarged, and the measured motions as arrows. explorer_template.html holds the page, this file
fills in pictures and numbers.

    python explorer.py
"""

from __future__ import annotations

import base64
import io
import json
import warnings

import numpy as np
from matplotlib import colormaps
from PIL import Image
from scipy import ndimage as ndi

import changes as H
import colour as K
import combine as M
import config as C
import drift
import grid
import jets
import sources

OUT = C.FIGURES / "pillars_explorer.html"
TEMPLATE = C.HERE / "explorer_template.html"
YEARS = 500.0                                   # arrows: the path of the next 500 years
PLACES = {                                      # name: grid box (x0, x1, y0, y1)
    "field": (0, 4000, 0, 4000),
    "head": (2010, 3010, 1790, 2790),
    "jet": (740, 1190, 2795, 3245),
    "flows": (990, 1450, 2130, 2590),
    "ring": (2260, 2580, 2155, 2475),
    "tip": (2420, 2660, 2420, 2660),
}
FIELD = [("h95", "Hubble 1995", "1995"), ("h14", "Hubble 2014", "2014"), ("h14i", "Hubble 2014, infrared", "2014 infrared"),
         ("near", "Webb 2022, near infrared", "2022 NIRCam"), ("mid", "Webb 2022, mid infrared", "2022 MIRI")]


def _uri(rgb: np.ndarray, quality: int) -> str:
    """Picture (0-1, row 0 at the bottom) -> JPEG as a data URI."""
    a = (np.clip(np.nan_to_num(rgb, nan=0.14), 0, 1)[::-1] * 255).round().astype(np.uint8)
    b = io.BytesIO()
    Image.fromarray(a).save(b, format="JPEG", quality=quality, optimize=True, progressive=True)
    return "data:image/jpeg;base64," + base64.b64encode(b.getvalue()).decode()


def _cut(img: np.ndarray, box) -> np.ndarray:
    return img[box[2]:box[3], box[0]:box[1]]


def colour_crops(name: str, places: dict) -> dict[str, np.ndarray]:
    """Full-resolution cut-outs of one of the colour pictures, with the stretch of the whole field."""
    layers: dict[str, list] = {p: [] for p in places}
    for key, col in K.RELEASES[name]:
        img = K.picture(*key)
        p0, p1, soft, w = K.LEVELS[key]
        lo, hi = K.bounds(img, (p0, p1))
        for p, b in places.items():
            layers[p].append((w * K.level(_cut(img, b), lo, hi, soft), col))
    return {p: K.compose(v) for p, v in layers.items()}


def pictures() -> dict:
    zoom = {p: b for p, b in PLACES.items() if p not in ("field", "head")}
    out: dict[str, dict] = {p: {} for p in PLACES}
    for key, _, release in FIELD:
        out["field"][key] = _uri(K.release(release, 3), 80)
        out["head"][key] = _uri(colour_crops(release, {"head": PLACES["head"]})["head"], 82)
    for key, release in (("h14c", "2014"), ("nearc", "2022 NIRCam")):
        for p, v in colour_crops(release, zoom).items():
            out[p][key] = _uri(v, 86)
    diff, model = H.load("F673N"), H.load("F673N", "MODEL")
    sharp, pa, h2 = M.load("2014", "F673N"), M.load("2022", "F187N"), M.load("2022", "F470N")
    for p, b in zoom.items():
        d, m = _cut(diff, b), _cut(model, b)
        lim = np.nanpercentile(m, [2, 99.7])
        gray = lambda v, lims, soft: K.level(M.fill_gaps(v, 6), float(lims[0]), float(lims[1]), soft)  # noqa: E731
        out[p]["s95"] = _uri(gray(d + m, lim, 0.4), 86)
        out[p]["s14b"] = _uri(gray(m, lim, 0.4), 86)
        out[p]["s14"] = _uri(gray(_cut(sharp, b), np.nanpercentile(_cut(sharp, b), [2, 99.8]), 0.4), 86)
        top = 0.25 * float(lim[1] - lim[0])
        slow = ndi.gaussian_filter(np.nan_to_num(d), 14)
        out[p]["diff"] = _uri(colormaps["RdBu_r"](np.clip(0.5 + ndi.gaussian_filter(np.nan_to_num(d) - slow, 1.0) / top / 2, 0, 1))[..., :3], 86)
        out[p]["pa"] = _uri(gray(_cut(pa, b), np.nanpercentile(_cut(pa, b), [2, 99.7]), 0.35), 86)
        out[p]["h2"] = _uri(gray(_cut(h2, b), np.nanpercentile(_cut(h2, b), [2, 99.7]), 0.3), 86)
    return out


def _compass(pa: float) -> str:
    names = ("north", "north-north-east", "north-east", "east-north-east", "east", "east-south-east", "south-east", "south-south-east",
             "south", "south-south-west", "south-west", "west-south-west", "west", "west-north-west", "north-west", "north-north-west")
    return names[int((pa + 11.25) % 360 // 22.5)]


def numbers() -> dict:
    d = json.loads((C.WORK / "jets.json").read_text())
    r = json.loads((C.WORK / "drift.json").read_text())["pairs"]["[S II] 1995-2014"]["library"]
    k = YEARS / r["years"] / 1e3 / C.SCALE
    names = {"jet, tip": ("Jet, tip", "jet"), "jet, far knot": ("Jet, far knot", "jet"), "jet, base": ("Jet, base", "jet"), "jet, counter-shock": ("Counter-shock", "flows"),
             "north knot": ("Second flow, north knot", "flows"), "bar": ("Second flow, bar", "flows"), "south knot": ("Second flow, south knot", "flows"),
             "ES-2, far knot": ("Beside ES-2, far knot", "tip"), "ES-2, near knot": ("Beside ES-2, near knot", "tip")}
    knots = []
    for key, (label, place) in names.items():
        f = d["features"][key]
        b = f["box"]
        moved = f["mas"] > 12
        knots.append(dict(name=label, place=place, x=(b[0] + b[1]) / 2, y=(b[2] + b[3]) / 2, dx=round(f["motion"][0] * k, 1) if moved else 0, dy=round(f["motion"][1] * k, 1) if moved else 0,
                          kms=round(f["kms"]), err=round(f["kms_err"]), mas=round(f["mas"]), way=_compass(f["pa"]) if moved else "at rest"))
    q = d["ring"]                               # its arcs are measured too poorly one by one: a single arrow for all of it
    knots.insert(-2, dict(name="Ring as a whole", place="ring", x=jets.RING_CENTRE[0] + 8, y=2200.0, dx=round(q["drift"][0] * k, 1), dy=round(q["drift"][1] * k, 1), kms=round(q["speed_kms"]),
                          err=round(q["speed_err_kms"]), mas=round(q["speed"]), way=_compass(q["pa"])))
    x, y = grid.grid_to_sky(np.array([0.0, 4000.0, 0.0, 2000.0]), np.array([0.0, 0.0, 4000.0, 2000.0]))
    # the sky position under the pointer: a linear map in (RA cos Dec, Dec) is good to 0.01" over this field
    A = np.stack([[1, 0, 0], [1, 4000, 0], [1, 0, 4000]]).astype(float)
    sky = dict(ra=np.linalg.solve(A, x[:3]).tolist(), dec=np.linalg.solve(A, y[:3]).tolist())
    n, e = grid.rotate(0, 1), grid.rotate(1, 0)
    return dict(places=PLACES, knots=knots, sky=sky, scale=C.SCALE, pc=C.DISTANCE_PC, north=[float(v) for v in n], east=[float(v) for v in e], hidden=dict(jet=list(sources.PLACES["jet"]), ring=list(sources.PLACES["middle pillar"])),
                years=YEARS, retreat=[r["r_kms"], r["r_err_kms"]], edges=r["edges"], limit=drift.limit(r))


def build(log=print) -> None:
    page = TEMPLATE.read_text()
    page = page.replace("/*NUMBERS*/null", json.dumps(numbers(), ensure_ascii=False, separators=(",", ":")))
    page = page.replace("/*PICTURES*/null", json.dumps(pictures(), separators=(",", ":")))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(page)
    log(f"explorer: {OUT.name}, {OUT.stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    build(lambda s: print(s, flush=True))
