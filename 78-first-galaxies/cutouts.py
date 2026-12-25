"""Image cutouts straight out of the JADES DR5 mosaics, a few kilobytes at a time.

Each DR5 mosaic is one uncompressed FITS file, ~46,700 x 46,000 float32 pixels of
0.03" (38 GB). Uncompressed means pixel (x, y) of the science image sits at byte

    data_start + 4 (y NAXIS1 + x)

so a stamp of h rows is h byte ranges, and the UCSC server returns up to ~150 of
them in one ``multipart/byteranges`` answer (``remote.get_multirange``). The
science header (WCS) is read once per mosaic and kept.

* ``fetch_stamps``: 3" stamps in seven bands of every named galaxy and every
  selected F150W / F200W dropout (plus the brightest F115W dropouts and the
  brown dwarfs in the JADES fields), for the "filmstrip" figures.
* ``fetch_deep_field``: a 2' x 2' region around JADES-GS-z14-0 in seven bands,
  read at full resolution and stored binned 2 x 2 (0.06" pixels, 2000 x 2000),
  for the colour composite (``composite``: Lupton et al. 2004 arcsinh, as in G1).

Everything lands in ``data/raw/mosaics/`` as .npy with a JSON index; the
manifest records the mosaic URL, its ETag and the pixel box of each piece.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402
import remote as R  # noqa: E402

OUT_DIR = C.RAW_DIR / "mosaics"
PIXEL_ARCSEC = 0.03
DEEP_FIELD = {"name": "gs-z14-0", "field": "goods-s", "ra": 53.082937, "dec": -27.855632,
              "size_arcsec": 120.0, "bin": 2}


def layout(field: str, band: str) -> dict:
    """Byte layout and header of a mosaic's SCI extension (cached)."""
    path = OUT_DIR / field / "layout" / f"{band.lower()}_drz.json"
    if path.exists():
        return json.loads(path.read_text())
    url = C.dr5_mosaic_url(field, band)
    info = R.head(url)
    hdus = R.map_fits(url, info["etag"], max_hdus=2)
    sci = next(h for h in hdus if h["extname"] == "SCI")
    if sci["bitpix"] != -32 or len(sci["naxis"]) != 2:
        raise ValueError(f"{url}: unexpected SCI layout {sci['bitpix']} {sci['naxis']}")
    out = {"url": url, "etag": info["etag"], "size": info["size"],
           "last_modified": info["last_modified"], "data_start": sci["data_start"],
           "naxis": sci["naxis"], "header": "".join(c.ljust(80) for c in sci["header_cards"])}
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out))
    return out


def wcs_of(lay: dict):
    from astropy.io import fits
    from astropy.wcs import WCS
    hdr = fits.Header.fromstring(lay["header"])
    return WCS(hdr), hdr


def read_blocks(lay: dict, boxes: list[tuple[int, int, int, int, int]]) -> list[np.ndarray]:
    """Pixel boxes (x0, x1, y0, y1, row_step), inclusive, out of one mosaic."""
    nx, ny = lay["naxis"]
    ranges, shapes = [], []
    for x0, x1, y0, y1, step in boxes:
        x0c, x1c = max(x0, 0), min(x1, nx - 1)
        rows = list(range(max(y0, 0), min(y1, ny - 1) + 1, step))
        if x1c < x0c or not rows:
            shapes.append((0, 0, x0, x1, y0, y1, step, x0c, x1c, rows))
            continue
        for y in rows:
            a = lay["data_start"] + 4 * (y * nx + x0c)
            ranges.append((a, a + 4 * (x1c - x0c + 1)))
        shapes.append((len(rows), x1c - x0c + 1, x0, x1, y0, y1, step, x0c, x1c, rows))
    pieces = R.get_multirange(lay["url"], ranges, lay["etag"]) if ranges else []
    out, k = [], 0
    for nrow, ncol, x0, x1, y0, y1, step, x0c, x1c, rows in shapes:
        full = np.full((len(range(y0, y1 + 1, step)), x1 - x0 + 1), np.nan, np.float32)
        for j, y in enumerate(rows):
            arr = np.frombuffer(pieces[k], dtype=">f4").astype(np.float32)
            k += 1
            full[(y - y0) // step, x0c - x0: x1c - x0 + 1] = arr
        full[full == 0] = np.nan            # zero = no data in the drizzled mosaics
        out.append(full)
    return out


def _box(wcs, ra, dec, size_arcsec, step=1):
    x, y = wcs.all_world2pix([[ra, dec]], 0)[0]
    half = int(round(size_arcsec / PIXEL_ARCSEC / 2))
    xc, yc = int(round(x)), int(round(y))
    return (xc - half, xc + half, yc - half, yc + half, step), (float(x), float(y))


def stamp_targets() -> list[dict]:
    """Named galaxies, selected dropouts and brown dwarfs that lie in the JADES fields."""
    import targets as T
    out = []
    for t in T.load_targets():
        field = ("goods-s" if 52.8 < t["ra"] < 53.4 and -28.1 < t["dec"] < -27.5 else
                 "goods-n" if 188.8 < t["ra"] < 189.7 and 62.0 < t["dec"] < 62.5 else None)
        if field:
            out.append({"key": t["key"], "name": t["name"], "field": field, "ra": t["ra"],
                        "dec": t["dec"], "kind": t["kind"]})
    sel = json.loads((C.DERIVED_DIR / "selection.json").read_text())
    for field, fr in sel["fields"].items():
        f115 = sorted(fr["objects"]["F115W"], key=lambda o: -o["flux_njy"]["F277W"][0])[:12]
        for kind, objs in (("F200W", fr["objects"]["F200W"]), ("F150W", fr["objects"]["F150W"]),
                           ("F115W", f115)):
            for o in objs:
                out.append({"key": f"{field}_{o['id']}", "name": f"{field} {o['id']}",
                            "field": field, "ra": o["ra"], "dec": o["dec"],
                            "kind": f"{kind} dropout"})
    seen, uniq = set(), []
    for t in out:
        if t["key"] not in seen:
            seen.add(t["key"])
            uniq.append(t)
    return uniq


def fetch_stamps(size_arcsec: float = C.STAMP_SIZE_ARCSEC) -> Path:
    targets = stamp_targets()
    index_path = OUT_DIR / "stamps_index.json"
    index = json.loads(index_path.read_text()) if index_path.exists() else {}
    for field in C.FIELDS:
        ts = [t for t in targets if t["field"] == field]
        for band in C.STAMP_BANDS:
            todo = [t for t in ts if f"{t['key']}|{band}" not in index]
            if not todo:
                continue
            lay = layout(field, band)
            wcs, _ = wcs_of(lay)
            boxes, centres = [], []
            for t in todo:
                b, c = _box(wcs, t["ra"], t["dec"], size_arcsec)
                boxes.append(b)
                centres.append(c)
            arrays = read_blocks(lay, boxes)
            for t, b, c, a in zip(todo, boxes, centres, arrays):
                dest = OUT_DIR / field / "stamps" / f"{t['key']}_{band.lower()}.npy"
                dest.parent.mkdir(parents=True, exist_ok=True)
                np.save(dest, a)
                index[f"{t['key']}|{band}"] = {"file": str(dest.relative_to(C.DATA_DIR)),
                                              "box": b[:4], "centre_pix": c, **t}
                R.record(dest, lay["url"], etag=lay["etag"], pixel_box=b[:4], band=band,
                         target=t["name"])
            index_path.write_text(json.dumps(index, indent=0))
            print(f"  {field} {band}: {len(todo)} stamps", flush=True)
    return index_path


def _bin2d(a: np.ndarray, k: int) -> np.ndarray:
    ny, nx = (a.shape[0] // k) * k, (a.shape[1] // k) * k
    blocks = a[:ny, :nx].reshape(ny // k, k, nx // k, k)
    with np.errstate(invalid="ignore"):
        return np.nanmean(blocks, axis=(1, 3)).astype(np.float32)


def fetch_deep_field(spec: dict = DEEP_FIELD, strip_rows: int = 600) -> Path:
    out = OUT_DIR / spec["field"] / "deep" / spec["name"]
    out.mkdir(parents=True, exist_ok=True)
    bands = sorted({b for v in C.COLOUR_BANDS.values() for b in v})
    k = spec["bin"]
    for band in bands:
        dest = out / f"{band.lower()}_bin{k}.npy"
        if dest.exists():
            continue
        lay = layout(spec["field"], band)
        wcs, _ = wcs_of(lay)
        (x0, x1, y0, y1, _), centre = _box(wcs, spec["ra"], spec["dec"], spec["size_arcsec"])
        y1 = y0 + ((y1 - y0 + 1) // k) * k - 1          # whole bins only
        x1 = x0 + ((x1 - x0 + 1) // k) * k - 1
        strips = []
        for ys in range(y0, y1 + 1, strip_rows):
            (a,) = read_blocks(lay, [(x0, x1, ys, min(ys + strip_rows - 1, y1), 1)])
            strips.append(_bin2d(a, k))
        img = np.vstack(strips)
        np.save(dest, img)
        meta = {"band": band, "box": [x0, x1, y0, y1], "bin": k, "centre_pix": centre,
                "url": lay["url"], "etag": lay["etag"], "header": lay["header"],
                "unit": "MJy/sr (mean of each k x k block)"}
        (out / f"{band.lower()}_bin{k}.json").write_text(json.dumps(meta))
        R.record(dest, lay["url"], etag=lay["etag"], pixel_box=[x0, x1, y0, y1], binned=k,
                 band=band)
        print(f"  deep field {band}: {img.shape}, {np.isfinite(img).mean():.3f} covered",
              flush=True)
    return out


def load_deep_field(spec: dict = DEEP_FIELD) -> tuple[dict[str, np.ndarray], dict]:
    out = OUT_DIR / spec["field"] / "deep" / spec["name"]
    k = spec["bin"]
    imgs, meta = {}, {}
    for f in sorted(out.glob(f"*_bin{k}.npy")):
        band = f.name.split("_")[0].upper()
        imgs[band] = np.load(f)
        meta[band] = json.loads(f.with_suffix(".json").read_text())
    return imgs, meta


def deep_field_wcs(meta: dict):
    """WCS of the binned deep-field image: the mosaic WCS shifted and rescaled."""
    wcs, _ = wcs_of({"header": meta["header"]})
    k = meta["bin"]
    x0, _, y0, _ = meta["box"]
    w = wcs.deepcopy()
    # pixel i of the binned image covers mosaic pixels x0 + k i ... x0 + k i + k - 1,
    # centred at x0 + k i + (k - 1) / 2 (0-based), so crpix' = (crpix - 1 - x0 - (k-1)/2) / k + 1
    w.wcs.crpix = [(w.wcs.crpix[0] - 1 - x0 - (k - 1) / 2) / k + 1,
                   (w.wcs.crpix[1] - 1 - y0 - (k - 1) / 2) / k + 1]
    if w.wcs.has_cd():
        w.wcs.cd = w.wcs.cd * k
    else:
        w.wcs.cdelt = w.wcs.cdelt * k
    return w


# --- colour ------------------------------------------------------------------------------

def softening_for(Q: float, saturation: float) -> float:
    """Knee of the arcsinh curve (G1): Q fixes I_sat / s = sinh(Q)."""
    return saturation / np.sinh(Q)


def lupton_rgb(red, green, blue, *, softening: float, saturation: float) -> np.ndarray:
    """Lupton et al. (2004) colour-preserving arcsinh composite (same code as G1):
    every channel is scaled by f(I)/I with I the mean of the three, and a pixel that
    would exceed 1 is dimmed as a whole, so it saturates to its own colour."""
    rgb = np.stack([red, green, blue], axis=-1).astype(float)
    intensity = rgb.mean(axis=-1)
    f = np.arcsinh(intensity / softening) / np.arcsinh(saturation / softening)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(intensity > 0, f / intensity, 0.0)
    rgb = np.clip(rgb * ratio[..., None], 0.0, None)
    peak = rgb.max(axis=-1)
    with np.errstate(divide="ignore", invalid="ignore"):
        rgb = np.where((peak > 1.0)[..., None], rgb / peak[..., None], rgb)
    return np.nan_to_num(rgb, nan=0.0)


def channels(images: dict[str, np.ndarray]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Red, green, blue = means of the COLOUR_BANDS groups in f_nu (MJy/sr): a source
    with a flat f_nu spectrum (all AB colours 0) comes out white."""
    def mean_of(bands):
        stack = np.stack([images[b] for b in bands if b in images])
        with np.errstate(invalid="ignore"):
            return np.nanmean(stack, axis=0)
    return mean_of(C.COLOUR_BANDS["red"]), mean_of(C.COLOUR_BANDS["green"]), \
        mean_of(C.COLOUR_BANDS["blue"])


def robust_sigma(img: np.ndarray) -> float:
    v = img[np.isfinite(img)]
    med = np.median(v)
    lo = v[v < med]                          # sky noise from the lower half (sources skew up)
    return float(1.4826 * np.median(np.abs(lo - med)) * 1.0) if lo.size else float(np.std(v))


def composite(images: dict[str, np.ndarray], *, noise_mult: float = 1.5,
              sat_percentile: float = 99.95, Q: float | None = None) -> np.ndarray:
    """Colour picture of a set of band images: arcsinh knee at ``noise_mult`` x the
    sky noise of the mean image, full brightness at a high percentile."""
    r, g, b = channels(images)
    inten = (r + g + b) / 3
    sig = robust_sigma(inten)
    sat = float(np.nanpercentile(inten, sat_percentile))
    soft = softening_for(Q, sat) if Q else noise_mult * sig
    return lupton_rgb(r, g, b, softening=soft, saturation=sat)


def load_stamp(key: str, band: str) -> np.ndarray | None:
    index_path = OUT_DIR / "stamps_index.json"
    if not index_path.exists():
        return None
    rec = json.loads(index_path.read_text()).get(f"{key}|{band}")
    return np.load(C.DATA_DIR / rec["file"]) if rec else None
