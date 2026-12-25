"""The offline explorer: figures/sn1987a_explorer.html.

One page with everything inside it. Part one: every Hubble visit from 1994 to 2025 on one brightness scale, with a time
slider, the light curves and the 26 hot spots to choose from. Part two: a dial for speed, which steps through the light
of argon (Webb, 2025) and oxygen (MUSE, 2023) one speed at a time. explorer_template.html holds the page, this file
fills in pictures and numbers.

    python explorer.py
"""

from __future__ import annotations

import base64
import io
import json
import warnings

import numpy as np
from PIL import Image
from scipy import ndimage as ndi

import arrival as A
import beads
import config as C
import debris
import figures as F
import lightcurves as L
import necklace as N
import pictures
import webb as W

OUT = C.FIGURES / "sn1987a_explorer.html"
TEMPLATE = C.HERE / "explorer_template.html"
ZOOM = 2                                         # the pictures are sent with half-size pixels (spline), which look smooth on a big screen
TOPS = dict(pictures.TOP, O=5.5e-15)
ARGON = 6.985274


def sheet(tiles: list[np.ndarray], quality: int, columns: int = 8) -> dict:
    """Grey tiles (0..1, row 0 at the bottom) -> one WebP picture as a data URI."""
    h, w = tiles[0].shape
    rows = -(-len(tiles) // columns)
    big = np.zeros((rows * h, columns * w), np.uint8)
    for i, t in enumerate(tiles):
        y, x = divmod(i, columns)
        big[y * h:(y + 1) * h, x * w:(x + 1) * w] = (np.clip(np.nan_to_num(t), 0, 1)[::-1] * 255).round()
    b = io.BytesIO()
    Image.fromarray(big).save(b, format="WEBP", quality=quality, method=6)
    return dict(src="data:image/webp;base64," + base64.b64encode(b.getvalue()).decode(), size=w, columns=columns, count=len(tiles))


def visits() -> dict:
    out = {}
    for band in "RBO":
        keys = [k for k in pictures.keys(band) if k in pictures.factors(band)]
        tiles = [np.clip(ndi.zoom(pictures.level(pictures.frame(k), TOPS[band]), ZOOM, order=3), 0, 1) for k in keys]
        out[band] = dict(day=[round(pictures.mosaics.info()[k]["day"]) for k in keys], date=[k[:10] for k in keys], sheet=sheet(tiles, 82))
    return out


def curves() -> dict:
    V = F.ring_curves()
    pack = lambda v, step: dict(t=[round(x) for x in v["t"][::step]], y=[round(100 * x, 1) for x in v["curve"][::step]], day=[round(x) for x in v["day"]], v=[round(100 * x, 1) for x in v["y"]], peak=round(v["peak"]))  # noqa: E731
    out = {k: pack(V[k], 8) for k in ("red", "oxygen", "soft")}
    s = debris.light("R")
    t = np.arange(s["day"][0], s["day"][-1] + 1, 80.0)
    y = np.exp(s["predict"](t)[0])
    out["debris"] = dict(t=[round(x) for x in t], y=[round(100 * x / y.max(), 1) for x in y], day=[round(x) for x in s["day"]], v=[round(100 * f / (y.max() * s["red"]), 1) for f in s["flux"]], peak=round(float(t[np.argmax(y)])))
    return out


def spots() -> dict:
    b = json.loads(beads.OUT.read_text())
    f = np.array(b["R"]["flux"])                                             # (visit, bead)
    rows = []
    for j, (phi, q) in enumerate(zip(b["spots"]["phi"], b["R"]["beads"])):
        e, n = N.to_sky(phi, 0.80)
        rows.append(dict(e=round(float(e), 3), n=round(float(n), 3), y=[round(100 * x / q["peak"], 1) for x in f[:, j]], half=round(q["half_day"]), peak=round(q["peak_day"]), last=round(100 * q["last_share"])))
    return dict(day=[round(d) for d in b["R"]["day"]], rows=rows)


def dial() -> dict:
    """The two cubes cut into slices of speed, and the ring behind them."""
    half, step = pictures.HALF, 0.025
    g = np.arange(-half, half + 1e-6, step)
    E, Nn = np.meshgrid(-g, g)
    on = lambda c, img, s=(0.0, 0.0), order=3: ndi.map_coordinates(np.nan_to_num(img), [(Nn - (c.n[0] + s[1])) / c.scale, (E - (c.e[0] + s[0])) / (c.e[1] - c.e[0])], order=order)  # noqa: E731
    X = json.loads(A.OUT.read_text())
    red, blue = A.muse("red"), A.muse("blue")
    h = W.line_map(red, A.H_ALPHA, -700, 700, ((-6500, -5500), (9000, 10500)))
    s = W.register(red, h, "2023-09-23", "R", (1.78, 0.33), 2)
    ring = on(red, h, (s["e"], s["n"]))
    out = dict(ring=sheet([pictures.level(ring, np.nanpercentile(ring, 99.8)) * 0.9], 85, 1))
    # argon, Webb, October 2025: from debris flying towards us to debris flying away
    c = A.scan("ch1long", "2025")
    v = c.velocity(ARGON)
    m = (v > -4000) & (v < 4000)
    free = ((v > -6200) & (v < -4300)) | ((v > 4600) & (v < 6200))
    with warnings.catch_warnings():                                # the corners of the cube are empty
        warnings.simplefilter("ignore", RuntimeWarning)
        base = np.nanmedian(c.data[free], 0)
    cube = c.data[m] - base
    cube = ndi.uniform_filter1d(np.nan_to_num(cube), 3, axis=0)[::2]           # about 70 km/s a step
    speed = v[m][::2]
    Ec, Nc = np.meshgrid(c.e, c.n)
    seen = np.hypot(Ec, Nc) < 1.25
    soft = lambda x, top, k: np.clip(np.arcsinh(np.clip(x, 0, None) / top / k) / np.arcsinh(1 / k), 0, 1)  # noqa: E731
    noise = 1.4826 * np.median(np.abs(cube[:, seen] - np.median(cube[:, seen], 1, keepdims=True)))
    tiles = [soft(on(c, q) - 1.0 * noise, 420.0, 0.03) for q in cube]
    light = cube[:, seen].sum(1)
    out["argon"] = dict(speed=[round(x) for x in speed], light=[round(float(x), 3) for x in light / light.max()], sheet=sheet(tiles, 80, 10), day=round(c.day))
    # oxygen, MUSE, spring 2023
    d, v = A.flat(blue, A.O3, ((700, 1000), (2700, 3000), (4200, 6500)))
    m = (v > 1000) & (v < 4000)
    Eb, Nb = np.meshgrid(blue.e + X["muse"]["shift"][0], blue.n + X["muse"]["shift"][1])
    star = np.hypot(Eb - 1.475, Nb + 0.784) < 0.45                            # the bright star in the corner
    cube = np.where(star, 0, d[m])
    tiles = [soft(on(blue, ndi.gaussian_filter(q, 1.0), X["muse"]["shift"], 1) - 6.0, 75.0, 0.25) for q in cube]
    place = np.zeros_like(star)
    for q in X["muse"]["knots"].values():
        place |= np.hypot(Eb - q["e"], Nb - q["n"]) < 0.16
    light = cube[:, place].sum(1)
    out["oxygen"] = dict(speed=[round(x) for x in v[m]], light=[round(float(x), 3) for x in light / light.max()], sheet=sheet(tiles, 80, 10), day=round(X["muse"]["day"]))
    return out


def numbers() -> dict:
    X, webb, out = json.loads(A.OUT.read_text()), json.loads(W.OUT.read_text()), json.loads((C.WORK / "outside.json").read_text())
    k = C.kms_per_mas_day()
    d = webb["cubes"]["nirspec_2025"]["day"]
    star = dict(e=round(webb["across"]["east"] * d / k / 1e3, 3), n=round(webb["across"]["north"] * d / k / 1e3, 3))
    seen = list(X["muse"]["knots"].values()) + [X["knot3"]]
    info = pictures.mosaics.info()
    ring, deb = L.series("R", "ring"), debris.light("R")
    rows = []
    for a, b in zip(ring["day"], ring["flux"]):
        key = next(q for q in info if q.endswith("_R") and abs(info[q]["day"] - a) < 0.01)
        i = int(np.argmin(np.abs(np.array(deb["day"]) - a)))
        rows.append([key[:10], round(a), info[key]["camera"].replace("UVIS", "WFC3").replace("HRC", "ACS"), round(float(b) * 1e14, 2), round(float(deb["flux"][i]) * 1e15, 2)])
    return dict(half=pictures.HALF, lightyears=F.LY, star=star, kick=[round(webb["kick"]), round(webb["e_kick"])], knots=[dict(e=round(q["e"], 3), n=round(q["n"], 3), v=int(round(q["v"], -1)), day=t) for q, t in zip(seen, (12600, 13180, 13360))],
                outside=[dict(e=round(q["e"], 3), n=round(q["n"], 3), day=round(q["on"])) for q in out["spots"]], table=rows)


def build(log=print) -> None:
    page = TEMPLATE.read_text()
    data = dict(numbers(), visits=visits(), curves=curves(), spots=spots(), dial=dial())
    page = page.replace("/*DATA*/null", json.dumps(data, ensure_ascii=False, separators=(",", ":")))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(page)
    log(f"explorer: {OUT.name}, {OUT.stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    build(lambda s: print(s, flush=True))
