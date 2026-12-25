"""Write the interactive page "A nebula's temperature" (one offline HTML file, no libraries).

Five things to do on it, all with the project's own data:

1. move over the Orion Nebula, switch between its maps and read the spectrum under the pointer;
2. find the temperature and density that give the line ratios of the nebula, and of a proplyd;
3. take the light of recombining nitrogen out of NGC 7009 and see its hot core vanish;
4. try the two explanations of NGC 7009's quarrelling thermometers, with the same sums as mixture.py;
5. peel the Ring Nebula layer by layer, and compare two looks at its finest structure.

    python explorer.py             # writes figures/nebula_explorer.html

Sentences that quote a number get it from the arrays built here or from results.json.
"""

from __future__ import annotations

import base64
import io
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402
import atoms as A  # noqa: E402
import gas as G  # noqa: E402
import literature as Lit  # noqa: E402
import mixture as X  # noqa: E402
import plotstyle as P  # noqa: E402

TEMPLATE = C.PROJECT_DIR / "explorer_template.html"
OUT = C.FIGURE_DIR / "nebula_explorer.html"


def packed(q, lo: float, hi: float, log: bool = False) -> dict:
    """An array as one byte per value: 0 = no value, 1..255 = lo..hi (in the log if wanted)."""
    f = np.log if log else (lambda v: v)
    with np.errstate(invalid="ignore", divide="ignore"):
        v = (f(np.asarray(q, float)) - f(lo)) / (f(hi) - f(lo))
    code = np.where(np.isfinite(v), 1 + np.round(254 * np.clip(np.nan_to_num(v), 0, 1)), 0)
    return {"lo": lo, "hi": hi, "log": log,
            "b": base64.b64encode(code.astype(np.uint8).tobytes()).decode()}


def picture(rgb, quality: int = 82, size: tuple | None = None) -> str:
    """An image [row, column, 3] with values 0-1, first row on top, as a data address (JPEG)."""
    from PIL import Image
    im = Image.fromarray(np.round(255 * np.clip(np.nan_to_num(rgb), 0, 1)).astype(np.uint8))
    if size:
        im = im.resize(size, Image.LANCZOS)
    out = io.BytesIO()
    im.save(out, "JPEG", quality=quality, optimize=True, progressive=True)
    return "data:image/jpeg;base64," + base64.b64encode(out.getvalue()).decode()


def r(x, digits: int = 4):
    """Numbers rounded to ``digits`` figures for JSON; None where there is none."""
    if isinstance(x, (list, tuple, np.ndarray)):
        return [r(v, digits) for v in x]
    return float(f"{float(x):.{digits}g}") if np.isfinite(x) else None


# --- 1. Orion ------------------------------------------------------------------------------------------

#: Pieces of spectrum shown under the pointer: from which survey, first and last wavelength, and on
#: which side the light between the lines can be seen (the others have a hydrogen line's wing there).
PIECES = {"4363": ("fibres", 4354.0, 4376.0, "right"), "5007": ("muse", 4993.0, 5021.0, "both"),
          "5755": ("muse", 5743.0, 5768.0, "both"), "6584": ("muse", 6571.0, 6597.0, "right"),
          "sii": ("muse", 6702.0, 6745.0, "both")}
CELL = 9.0                                #: arcsec: one spectrum per square of this size
BLOCK = 3                                 #: the maps on the page average 3 x 3 pixels of 0.4"


def _blocks(q) -> np.ndarray:
    """Medians over BLOCK x BLOCK pixels."""
    ny, nx = (k // BLOCK for k in q.shape)
    q = q[:ny * BLOCK, :nx * BLOCK].reshape(ny, BLOCK, nx, BLOCK).transpose(0, 2, 1, 3)
    return np.nanmedian(q.reshape(ny, nx, -1), axis=2)


def _pieces(east, north) -> tuple:
    """Spectra averaged around each cell, each piece above its continuum and divided by its peak:
    {piece: [cell, channel]} and {piece: (first wavelength, channels, step)}."""
    import orion as O
    import ppak as K
    cube, bad = O.Mosaic(), O.stars().ravel()
    e, n = (q.ravel() for q in cube.offsets())
    column = np.floor((east[0, 0] + CELL / 2 - e) / CELL).astype(int)
    row = np.floor((n - north[0, 0] + CELL / 2) / CELL).astype(int)
    ny, nx = east.shape
    ok = ~bad & (column >= 0) & (column < nx) & (row >= 0) & (row < ny)
    data, m = K.spectra()[0], K._measured()
    rows, axes = {}, {}
    for name, (survey, lo, hi, side) in PIECES.items():
        if survey == "fibres":
            k = np.flatnonzero((K.WAVE >= lo) & (K.WAVE <= hi))
            wave, spectra = K.WAVE[k], np.full((nx * ny, len(k)), np.nan)
            for c, (a, b) in enumerate(zip(east.ravel(), north.ravel())):
                near = ~m["star"] & (np.hypot(m["east"] - a, m["north"] - b) < 0.72 * CELL)
                if near.any():
                    spectra[c] = data[near][:, k].mean(0)
        else:
            wave, values, _ = cube.window(lo, hi)
            good = ok & np.isfinite(values).all(1)
            cell = (row * nx + column)[good]
            with np.errstate(invalid="ignore", divide="ignore"):
                count = np.bincount(cell, minlength=nx * ny).astype(float)
                spectra = np.stack([np.bincount(cell, q, nx * ny) for q in values[good].T], 1)
                spectra = np.where(count[:, None] > 40, spectra / count[:, None], np.nan)
        base = spectra[:, -3:] if side == "right" else np.concatenate(
            [spectra[:, :2], spectra[:, -2:]], 1)
        q = spectra - np.median(base, 1)[:, None]
        middle = q[:, 4:-3] if name in ("4363", "5755", "6584") else q
        rows[name] = q / np.sort(middle, 1)[:, -3:].mean(1)[:, None]
        axes[name] = [r(wave[0], 6), len(wave), r(wave[1] - wave[0], 5)]
    return rows, axes


def orion() -> dict:
    import orion as O
    import ppak as K
    g, bad = O.gas(), O.stars()
    clean = lambda key: _blocks(np.where(bad, np.nan, g[key]))                  # noqa: E731
    east, north = _blocks(g["east"]), _blocks(g["north"])
    pixel = float(east[0, 0] - east[0, 1])
    edge = [float(east[0, 0] + pixel / 2), float(east[0, -1] - pixel / 2),
            float(north[0, 0] - pixel / 2), float(north[-1, 0] + pixel / 2)]
    layers = {
        "T2": packed(clean("T[N II]"), 7000, 14000),
        "T3": packed(K.maps(2.0, at=(east, north))["T[O III]"], 7000, 14000),
        "n": packed(clean("n[S II]"), 300, 20000, True), "c": packed(clean("c"), 0, 1.8),
        "ion": packed(clean("[O III]/Hb"), 0.3, 5.0)}
    ny, nx = (k * BLOCK for k in east.shape)
    rgb = P.srgb(O.colour()[:, :ny, :nx], *O.EXPOSURE)[::-1]
    ce, cn = np.meshgrid(np.arange(edge[0] - CELL / 2, edge[1], -CELL),
                         np.arange(edge[2] + CELL / 2, edge[3], CELL))
    rows, axes = _pieces(ce, cn)
    return {"nx": east.shape[1], "ny": east.shape[0], "pixel": r(pixel, 5), "field": r(edge, 6),
            "layers": layers, "image": picture(rgb, 84),
            "cell": CELL, "cx": ce.shape[1], "cy": ce.shape[0],
            "count": np.isfinite(rows["5755"][:, 0]).astype(int).tolist(), "pieces": axes,
            "spectra": packed(np.concatenate([rows[k] for k in PIECES], 1), -0.1, 1.15)["b"],
            "discs": {k: r(v, 4) for k, v in Lit.IONIZED_DISCS.items()}}


# --- 2. Hot or dense? -------------------------------------------------------------------------------------

def tables() -> dict:
    """The line ratios on a grid of temperature and density (natural logs)."""
    t, n = np.linspace(5000, 20000, 61), np.logspace(2, 6.5, 73)
    out = {"t": r(t, 5), "logn": r(np.log10(n), 5)}
    for key, name, factor in (("nii", "T[N II]", 1 + G.NII_PAIR), ("oiii", "T[O III]", 1 + G.OIII_PAIR),
                              ("sii", "n[S II]", 1.0), ("cliii", "n[Cl III]", 1.0)):
        out[key] = r(np.log(factor * np.array(A.diagnostic(name).ratio(t[:, None], n[None, :]))), 4)
    return out


def dense() -> dict:
    import orion as O
    import proplyd as Q
    p, m, g = Q.light(), Q.maps(), O.gas()
    r_ = np.hypot(g["east"] - p["east"], g["north"] - p["north"])
    ring = (r_ > 4) & (r_ < 8) & ~O.stars()
    t, n = (float(np.nanmedian(g[k][ring])) for k in ("T[N II]", "n[S II]"))
    image = m["[N II] 6584"]
    lo, hi = np.nanpercentile(image, 1.5), np.nanpercentile(image, 99.9)
    grey = np.arcsinh(12 * np.clip((image - lo) / (hi - lo), 0, 1)) / np.arcsinh(12)
    grey = np.where(np.isfinite(grey), grey, 0)[::-1]
    width, height = (abs(float(m[k].max() - m[k].min())) for k in ("east", "north"))
    return {"nebula": {"nii": r((1 + G.NII_PAIR) * float(A.diagnostic("T[N II]").ratio(t, n))),
                       "sii": r(float(A.diagnostic("n[S II]").ratio(t, n))), "T": r(t, 3), "n": r(n, 2)},
            "proplyd": {"nii": r(p["ratio without dust"]), "cliii": r(p["[Cl III] 5538/5518"], 2),
                        "n9": r(p["density for 8,000, 9,000, 10,000 K"][1], 2)},
            "image": picture(np.repeat(grey[..., None], 3, 2), 84, (507, round(507 * height / width))),
            "width": r(width, 3), "height": r(height, 3), "blur": 0.8,
            "at": r([(m["east"].max() - p["east"]) / width, (m["north"].max() - p["north"]) / height], 3)}


# --- 3. and 4. NGC 7009 --------------------------------------------------------------------------------------

def saturn(results: dict) -> dict:
    import ngc7009 as N
    m = N.physics()
    use = np.ix_((m["north"][:, 0] > -17.5) & (m["north"][:, 0] < 18.5), np.abs(m["east"][0]) < 29)
    e, n = m["east"][use], m["north"][use]
    q = results["ngc7009"]
    return {"nx": e.shape[1], "ny": e.shape[0],
            "extent": r([e[0, 0] + 0.2, e[0, -1] - 0.2, n[0, 0] - 0.2, n[-1, 0] + 0.2]),
            "raw": packed(m["T[N II] raw"][use], 7000, 25000, True),
            "clean": packed(m["T[N II]"][use], 7000, 25000, True),
            "oxygen": q["published"]["Tsamis et al. (2008)"]["T[O III]"],
            "slope": q["nitrogen: how much of 5755 is recombination"]["b"],
            "slope_err": q["nitrogen: how much of 5755 is recombination"]["b_err"],
            "theory": q["nitrogen: how much of 5755 is recombination"]["theory"]}


def mixing(results: dict) -> dict:
    """What the page needs to repeat mixture.read(): emissivities on the temperature grid."""
    q = results["ngc7009"]["two explanations"]
    dens = float(q["dens"])
    tab = X.table(dens)
    grid = {k: r(v, 7) for k, v in tab.items() if k in (
        "Hb", "P11", "O II V1", "7281", "6678", "jump", "jump all", "[O III] 4363", "[S III] 6312",
        "[S III] 9069")}
    grid["[O III]"] = r(np.logaddexp(tab["[O III] 4959"], tab["[O III] 5007"]), 7)
    grid["jump helium"] = r(np.log(tab["jump helium"]), 7)
    best = {k: q["two gases"]["30.0"]["2000.0"][k] for k in ("T_hot", "T_cold", "share", "metals",
                                                             "helium", "chi2")}
    return {"t": r(X.T_GRID, 7), "helium": X.HELIUM, "tab": grid, "dens": dens,
            "target": q["target"], "o3": q["T[O III]"], "err": X.READING_ERROR,
            "flat": {k: q["fluctuations"][k] for k in ("T0", "t2", "chi2")}, "two": best,
            "seen": results["ngc7009"]["uneven temperature: asked for and seen (rms)"][1]}


# --- 5. The Ring --------------------------------------------------------------------------------------------

def ring(results: dict) -> dict:
    import ring as R
    layers = R.layers()
    images = {}
    for key in R.LAYERS:
        im = layers["maps"][key]
        lo, hi = np.nanpercentile(im, [4, 99.7])
        im = np.clip((im - lo) / (hi - lo), 0, 1) ** 0.6
        keep = slice(13, -13)                                         # 44 arcsec from the star
        images[key] = picture(np.repeat(np.nan_to_num(im)[keep, keep][:, :, None], 3, 2), 72)
    n = layers["maps"]["F212N"].shape[0] - 26
    q, side = R.small_scales(), 128                                     # 128 fine pixels: 10.24"
    x = (np.arange(q["strong"].shape[0]) + 0.5) * R.FINE - R.HALF_FIELD
    i, j = (np.flatnonzero(x > edge)[:side] for edge in (-24.0, 4.0))
    patch = lambda k: q[k][np.ix_(j, i)][::-1, ::-1]                    # noqa: E731  north up, east left
    fine = results["ring"]["fine structure, O++"]
    spectra = results["ring"]["JWST spectra"]
    return {"images": images, "half": n * 0.3 / 2, "r": r(layers["r"]),
            "profile": {k: r(layers[k], 3) for k in R.LAYERS}, "wedge": R.WEDGE,
            "peak": results["ring"]["layers peak at (arcsec)"],
            "spots": {k: {"at": v["east, north"], "gas": v["T[S III]"][0], "h2": v["H2 warm (K)"][0]}
                      for k, v in spectra.items()},
            "looks": [packed(100 * patch(k), -45, 45) for k in ("first look", "second look")],
            "light": packed(patch("strong"), 0, float(np.nanmax(patch("strong")))),
            "n": side, "fine": R.FINE,
            "agree": results["ring"]["two looks at the same sky agree by"],
            "t2": {"ours": fine["other pixels rise"],
                   "published": results["ring"]["fine structure, published"]}}


def words(q: dict) -> dict:
    """The numbers in the page's fixed text, from results.json."""
    k = lambda v, to=10: f"{round(v / to) * to:,.0f}"                           # noqa: E731
    o, n, g = q["orion"], q["ngc7009"], q["ring"]
    core, discs = n["inner 4 arcsec, 2016 and 2014"], o["their own light"]
    this, slit = discs["177-341W"], o["slit of Esteban et al. (2004)"]
    asked, seen = n["uneven temperature: asked for and seen (rms)"]
    ends = sorted((v for v in discs.values() if v["measured"]), key=lambda v: v["distance"])
    ends = [float(np.exp(np.mean([np.log(v["density"]) for v in q]))) for q in (ends[:3], ends[-3:])]
    return {
        "spectra": k(o["spectra"]["MUSE"], 10000), "slit_o3": k(slit["fibres"]["T[O III]"]),
        "slit_n2": k(slit["MUSE"]["T[N II]"]), "own": k(this["density"], 10000),
        "discs": o["their density"]["discs"], "near": f"{ends[0] / 1e6:.0f} million",
        "far": k(ends[1], 10000),
        "core_raw": k(core["T[N II] raw"][0], 100),
        "sulphur": k(n["two explanations"]["target"]["T[S III]"], 100),
        "jump": k(n["two explanations"]["target"]["T(Paschen jump)"], 100),
        "helium": k(n["two explanations"]["target"]["T(He I)"], 100),
        "adf": f"{n['two explanations']['target']['ADF']:.1f}",
        "asked": f"{100 * asked:.0f}%", "seen": f"{100 * seen:.0f}%",
        "h2": k(g["JWST spectra"]["1"]["H2 warm (K)"][0], 10),
        "beside": k(g["JWST spectra"]["2"]["T[S III]"][0], 1000),
        "beside2": k(g["JWST spectra"]["1"]["T[S III]"][0], 1000),
        "rise_ours": f"{1e3 * g['fine structure, O++']['other pixels rise'][0]:.1f}",
        "rise_published": f"{g['fine structure, published'][0][1] - g['fine structure, published'][3][1]:.1f}"}


def data(results: dict) -> dict:
    ramps = {k: P.RAMPS[k][::-1] for k in ("temperature", "density", "dust", "ionization")}
    return {"ramps": ramps, "gas": tables(), "orion": orion(), "dense": dense(),
            "saturn": saturn(results), "mix": mixing(results), "ring": ring(results)}


def write() -> Path:
    results = json.loads(C.RESULTS_PATH.read_text())
    page = TEMPLATE.read_text()
    for key, value in words(results).items():
        assert f"[[{key}]]" in page, f"{key} is not used in the page"
        page = page.replace(f"[[{key}]]", str(value))
    assert "[[" not in page.split("<script>")[0], "a number is missing in the page"
    text = json.dumps(data(results), separators=(",", ":"), ensure_ascii=False).replace("</", "<\\/")
    page = page.replace("/*DATA*/", text)
    OUT.write_text(page)
    print(f"  {OUT.name}: {len(page.encode()) / 1e6:.2f} MB")
    return OUT


if __name__ == "__main__":
    write()
