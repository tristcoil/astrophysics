"""Write the interactive page "Galaxies grow up" (one offline HTML file).

1. A time machine: every galaxy with a trusted size, as a dot or as its own portrait, in a
   chart of size against mass that the reader moves through cosmic time.
2. Galaxies at z = 1-1.5 sent to z = 2, 3, 4.5 and 6 (the control of shapes.py): what gets lost.
3. The same galaxies seen by Hubble and by JWST, under a movable line.
4. Bar or not? The reader against the Galaxy Zoo volunteers and against the computer.

    python explorer.py          # writes figures/galaxies_explorer.html

The portraits of 5,500 galaxies take about ten minutes; they are kept in data/scratch/.
"""

from __future__ import annotations

import base64
import io
import json
import sys
import warnings
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402  (one BLAS thread per process, before numpy)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from PIL import Image  # noqa: E402
from scipy import ndimage as ndi  # noqa: E402

import catalogs as K  # noqa: E402
import familytree as T  # noqa: E402
import mosaics as M  # noqa: E402
import restframe as F  # noqa: E402
import sizemass as Z  # noqa: E402

TEMPLATE = C.PROJECT_DIR / "explorer_template.html"
OUT = C.FIGURE_DIR / "galaxies_explorer.html"
KPC, TILE = 30.0, 64                       # width of a portrait: kiloparsecs, pixels
SHEET = 32                                 # portraits per row and per column of a sheet
LARGE, LARGE_SHEET, LARGE_LOGM = 112, 28, 10.0   # sharper ones for the massive galaxies
TARGETS = np.log([0.72, 0.55, 0.42])       # red, green, blue in the galaxy's own frame (micron)


# --- 1: portraits and the chart ---------------------------------------------------------------------------------------

def population() -> pd.DataFrame:
    """Galaxies above 10^9 suns with a trusted size at 0.5 micron, sorted by redshift."""
    s = K.sample(9.0)
    r = F.rest_sizes(s)
    s = s.assign(re=10 ** r.lre.to_numpy() * Z.kpc_per_arcsec(s.z.to_numpy()), n=r.n.to_numpy(), q=r.q.to_numpy(), band=r.band.to_numpy(),
                 shape=r.good_band.to_numpy(bool), how=r.how.to_numpy())
    s["theta"] = np.nan
    for b in F.BANDS:
        k = (s.band == b).to_numpy()
        s.loc[k, "theta"] = pd.read_csv(C.DERIVED_DIR / f"fits_{b}.csv", usecols=["id", "theta"]).set_index("id").theta.reindex(s.id[k]).to_numpy()
    s = s[(s.how > 0) & np.isfinite(s.re)]
    return s.sort_values(["z", "id"]).reset_index(drop=True)


def _coverage(row, band: str, kpc: float, npix: int) -> np.ndarray:
    """Which pixels of a portrait have data in this filter."""
    step = kpc / npix / float(Z.kpc_per_arcsec(row.z)) / M.PIXEL
    u = np.rint((np.arange(npix) - (npix - 1) / 2) * step).astype(int)
    d = M.mosaic(band).data
    y, x = int(round(row.y)) + u, int(round(row.x)) + u
    ok = (y >= 0) & (y < d.shape[0])
    ox = (x >= 0) & (x < d.shape[1])
    out = np.zeros((npix, npix), bool)
    sub = np.asarray(d[np.ix_(y[ok], x[ox])])
    out[np.ix_(ok, ox)] = np.isfinite(sub) & (sub != 0)
    return out


def filters(row, cover: dict) -> tuple[list[str], np.ndarray]:
    """Red, green and blue filter and their weights: the three neighbouring filters nearest to
    0.72, 0.55 and 0.42 micron in the galaxy's frame. Weights make equal energy per octave white,
    with the same slight push to blue as in the family tree. Where one of the three has no data the
    portrait is grey, because other filters would give a colour that means something else."""
    n = next(iter(cover.values())).shape[0]
    mid = slice(n // 2 - n // 8, n // 2 + n // 8)
    have = [b for b in F.BANDS if cover[b][mid, mid].mean() > 0.98]
    lam = dict(zip(F.BANDS, F.LAM))
    off = lambda b, t: abs(np.log(lam[b] / (1 + row.z)) - t)                                          # noqa: E731
    best = min(zip(F.BANDS, F.BANDS[1:], F.BANDS[2:]), key=lambda c: sum(off(b, t) for b, t in zip(c[::-1], TARGETS)))[::-1]
    if all(b in have for b in best):
        return list(best), np.array([1.0, lam[best[0]] / lam[best[1]], 1.1 * lam[best[0]] / lam[best[2]]])
    return [min(have or [row.band], key=lambda b: off(b, TARGETS[1]))] * 3, np.ones(3)


def portrait(row, kpc: float = KPC, npix: int = TILE) -> np.ndarray:
    """(npix, npix, 3) bytes, oriented like the mosaic, first row = top."""
    cover = {b: _coverage(row, b, kpc, npix) for b in F.BANDS}
    bands, w = filters(row, cover)
    rgb = T.colour([T.frame(row, bands, kpc, npix)], weights=w)[0]
    seen = np.all([cover[b] for b in set(bands)], axis=0)
    if not seen.all():
        rgb = rgb * ndi.binary_erosion(seen, iterations=1, border_value=1)[..., None]
    return (rgb[::-1] * 255).round().astype(np.uint8)


class _Row:
    def __init__(self, t):
        self.id, self.x, self.y, self.z, self.band, self.npix = t


def _portrait(t):
    warnings.filterwarnings("ignore")
    row = _Row(t)
    return portrait(row, npix=row.npix)


def portraits(p: pd.DataFrame, npix: int = TILE, workers: int = 6) -> np.ndarray:
    path = C.DATA_DIR / "scratch" / f"portraits_{npix}.npz"
    if path.exists():
        z = np.load(path)
        if np.array_equal(z["id"], p.id.to_numpy()):
            return z["tiles"]
    rows = list(p[["id", "x", "y", "z", "band"]].assign(npix=npix).itertuples(index=False, name=None))
    with Pool(workers) as pool:
        out = []
        for i, t in enumerate(pool.imap(_portrait, rows, chunksize=20)):
            out.append(t)
            if (i + 1) % 1000 == 0:
                print(f"    {i + 1} of {len(rows)} portraits", flush=True)
    tiles = np.stack(out)
    np.savez_compressed(path, id=p.id.to_numpy(), tiles=tiles)
    return tiles


def encode(im: np.ndarray, quality: int) -> str:
    b = io.BytesIO()
    Image.fromarray(im).save(b, "WEBP", quality=quality, method=6)
    return "data:image/webp;base64," + base64.b64encode(b.getvalue()).decode()


def sheets(tiles: np.ndarray, across: int = SHEET, quality: int = 55) -> list[str]:
    """Portraits side by side, ``across`` per row and at most as many rows per sheet."""
    out, w = [], tiles.shape[1]
    for a in range(0, len(tiles), across ** 2):
        t = tiles[a:a + across ** 2]
        rows = -(-len(t) // across)
        im = np.zeros((rows * w, across * w, 3), np.uint8)
        for k, v in enumerate(t):
            i, j = divmod(k, across)
            im[i * w:(i + 1) * w, j * w:(j + 1) * w] = v
        out.append(encode(im, quality))
    return out


def chart(p: pd.DataFrame) -> dict:
    """The numbers behind the dots, as whole numbers to keep the page small, and the curves."""
    import growth as G
    import progenitors as P
    t = G.main()
    law = {c: G.exponent(t, c) for c in ("SF", "Q")}
    k = t.n_SF >= 80
    slope = {"SF": float(np.average(t.alpha_SF[k], weights=1 / t.alpha_SF_err[k] ** 2)), "Q": Z.FIDUCIAL_SLOPE["Q"]}
    zz = np.round(np.geomspace(1.5, 9.0, 60) - 1, 4)
    whole = lambda v, f: [None if not np.isfinite(x) else int(round(x * f)) for x in np.asarray(v, float)]        # noqa: E731
    trusted = p["shape"].to_numpy(bool)
    return {"z": whole(p.z, 1000), "m": whole(p.logm, 100), "r": whole(np.log10(p.re), 1000), "n": whole(np.where(trusted, p.n, np.nan), 10),
            "q": whole(np.where(trusted, p.q, np.nan), 100), "t": whole(np.degrees(np.where(trusted, p.theta, np.nan)) % 180, 1),
            "c": [int(a) + 2 * int(b != "phot") + 4 * int(c) for a, b, c in zip(p.quiescent, p.z_type, p.logm >= LARGE_LOGM)],
            "law": {c: [round(v["B"], 3), round(v["beta"], 3), round(slope[c], 3)] for c, v in law.items()},
            "sky": {"z": zz.tolist(), "age": np.round(Z.COSMO.age(zz).value, 3).tolist(), "back": np.round(Z.COSMO.lookback_time(zz).value, 3).tolist(),
                    "milky": np.round(P.mass_at(zz), 3).tolist()}}


# --- 2: sent away -----------------------------------------------------------------------------------------------------

SENT = {31467: "Spiral with blue knots", 29772: "Spiral with a patchy disc", 81019: "Many-armed spiral", 72174: "Wound spiral",
        18028: "Bar and ring", 46580: "Dusty disc", 6568: "Disturbed galaxy", 23890: "Collision"}


def _shades(im: np.ndarray, sigma: float, quality: int = 60) -> np.ndarray:
    """Grey picture from sky level to the bright centre, asinh stretch."""
    n = im.shape[0]
    mid = slice(n // 2 - n // 8, n // 2 + n // 8)
    top = max(float(np.percentile(im[mid, mid], 99.5)), 12 * sigma)
    v = np.arcsinh(np.maximum(im, 0) / (2 * sigma)) / np.arcsinh(top / (2 * sigma))
    return (np.clip(v, 0, 1) * 255).round().astype(np.uint8)


def _window(im: np.ndarray, x: float, y: float, z: float, kpc: float, npix: int) -> np.ndarray:
    """``kpc`` wide window around (x, y), resampled; first row = top."""
    step = kpc / npix / float(Z.kpc_per_arcsec(z)) / M.PIXEL
    u = (np.arange(npix) - (npix - 1) / 2) * step
    yy, xx = np.meshgrid(y + u, x + u, indexing="ij")
    v = ndi.map_coordinates(np.nan_to_num(im), [yy, xx], order=1 if step < 1 else 3, mode="constant")
    return v[::-1]


def sent(npix: int = 150) -> list[dict]:
    """The very images that were measured for shapes_moved.csv: same galaxies, same random
    numbers, hence the same spot of sky and the same noise."""
    import faraway as W
    import shapes as H
    H._init()
    s = K.sample(H.LOGM_MIN)
    bright = {z: H.brightening(s, 1.25, z) for z in H.Z_TARGETS}
    d = pd.read_csv(C.DERIVED_DIR / "shapes_moved.csv", float_precision="round_trip")
    s = s.set_index("id")
    out = []
    for i, name in SENT.items():
        g = s.loc[i]
        rng = np.random.default_rng([C.RANDOM_SEED, 5, i])
        b1 = W.band_for(g.z)
        fit = H.everything(b1, g.x, g.y, H._G["cat"], keep=True)["_fit"]
        look = lambda im, x, y, z: _shades(_window(im, x, y, z, KPC, npix), M.robust_sigma(im[im < np.nanpercentile(im, 70)]))      # noqa: E731
        im, (x, y) = M.mosaic(b1).cut(g.x, g.y, W.BIG)
        row = [look(im - np.nanmedian(im), x, y, g.z)]
        a = d[d.id == i]
        home = a[a.z2 == a.z1].iloc[0]
        num = [{"z": round(float(g.z), 2), "b": b1, "a": round(float(home.asymmetry), 2)}]
        for z2 in H.Z_TARGETS:
            for k, shrink in enumerate((1.0, ((1 + z2) / (1 + g.z)) ** H.GROWTH)):
                band2, xx, yy, im, _ = W.send(fit, g.z, z2, rng, H._G["cat"], brighten=bright[z2], shrink=shrink)
                r = a[(a.z2 == z2) & (np.abs(a["shrink"] - shrink) < 1e-6)].iloc[0]
                row.append(look(im, W.BIG, W.BIG, z2))
                num.append({"z": z2, "b": band2, "s": k, "a": round(float(r.asymmetry), 2)})
        out.append({"id": i, "name": name, "tiles": num, "img": encode(np.hstack(row), 60)})
        print(f"    sent away: {name}", flush=True)
    return out


# --- 3: Hubble and JWST -----------------------------------------------------------------------------------------------

def pairs(npix: int = 300, kpc: float = 32.0) -> list[dict]:
    import figures as G
    s = K.sample(8.5).set_index("id")
    s["id"] = s.index
    out = []
    for i in sorted(G.PAIRS, key=lambda k: s.z[k]):
        g = s.loc[i]
        half = int(np.ceil(0.5 * kpc / float(Z.kpc_per_arcsec(g.z)) / M.PIXEL)) + 3
        im, (x, y) = M.mosaic("F150W").cut(g.x, g.y, half)
        w = _window(im - np.nanmedian(im), x, y, g.z, kpc, npix)
        grey = lambda v: (np.clip(G._grey(v), 0, 1) * 255).round().astype(np.uint8)                          # noqa: E731
        col = T.colour([T.frame(g, ("F444W", "F277W", "F150W"), kpc, npix)], weights=np.array([1.0, 1.15, 1.5]))[0]
        out.append({"id": int(i), "z": round(float(g.z), 2), "m": round(float(g.logm), 2),
                    "hubble": encode(grey(G._hubble_frame(g, "f160w_stamps", kpc, npix))[::-1], 65), "webb": encode(grey(w), 65),
                    "colour": encode((col[::-1] * 255).round().astype(np.uint8), 65)})
    return out


# --- 4: bar or not? ---------------------------------------------------------------------------------------------------

QUIZ = {"Strong": 6, "Weak": 6, "No": 12}


def quiz(npix: int = 220, kpc: float = 24.0) -> list[dict]:
    """A random draw from the galaxies that the volunteers judged, half of them barred."""
    import calibrate_bars as Cb
    t = Cb.answer_key(Cb.table("F200W"))
    rng = np.random.default_rng([C.RANDOM_SEED, 77])
    pick = np.concatenate([rng.choice(np.flatnonzero(t.gz == k), n, replace=False) for k, n in QUIZ.items()])
    t = t.iloc[rng.permutation(pick)]
    s = K.sample(8.5).set_index("id")
    out = []
    for r in t.itertuples():
        g = s.loc[r.id].copy()
        g["id"] = r.id
        im = T.image(g, "F200W", 0.08, kpc, npix)
        sig = 1.4826 * np.median(np.abs(im - np.median(im)))
        a = r.a_bar * M.PIXEL * float(Z.kpc_per_arcsec(g.z)) / kpc if r.bar else None
        out.append({"z": round(float(g.z), 2), "gz": r.gz, "bar": bool(r.bar), "a": a and round(a, 4), "pa": r.pa_bar and round(float(r.pa_bar), 1) if r.bar else None,
                    "img": encode(_shades(im[::-1], max(sig, 1e-9)), 65)})
    return out


# --- the page ---------------------------------------------------------------------------------------------------------

def page() -> dict:
    p = population()
    res = json.loads(C.RESULTS_PATH.read_text())
    q = res["smoothness"]
    pick = lambda rows, **kw: [[round(r["z"], 2), round(r["asymmetry"], 3)] for r in rows if all(r.get(k) == v for k, v in kw.items())]        # noqa: E731
    cal = res["bars"]["calibration"]["F200W"]
    big = p[p.logm >= LARGE_LOGM]
    return {"chart": chart(p), "tile": TILE, "row": SHEET, "sheets": sheets(portraits(p)),
            "large": {"tile": LARGE, "row": LARGE_SHEET, "sheets": sheets(portraits(big, LARGE), LARGE_SHEET)}, "sent": sent(), "pairs": pairs(), "quiz": quiz(),
            "smooth": {"real": pick(q["real"], cls="SF"), "same": pick(q["control"], cls="SF", size="same"),
                       "shrunk": pick(q["control"], cls="SF", size="shrunk"), "home": pick(q["control"], cls="SF", size="home")},
            "rates": cal, "sample": res["sample"]}


def main() -> Path:
    warnings.filterwarnings("ignore")
    d = page()
    html = TEMPLATE.read_text()
    data = json.dumps(d, separators=(",", ":"), ensure_ascii=False).replace("</", "<\\/")
    if html.count("/*DATA*/null") != 1:
        raise RuntimeError("the template must contain /*DATA*/null once")
    OUT.write_text(html.replace("/*DATA*/null", data))
    size = {k: round(len(json.dumps(v)) / 1e6, 2) for k, v in d.items()}
    print(f"    {OUT.name}: {OUT.stat().st_size / 1e6:.1f} MB {size}")
    return OUT


if __name__ == "__main__":
    main()
