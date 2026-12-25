"""Where the survey could have found a galaxy, and how faint: area and depth maps.

The luminosity function needs the volume searched, which needs the sky area
covered by every band a selection uses and, cell by cell, how deep each band
goes. J8 builds both from the catalogue itself, not from the 38 GB mosaics:

* the sky is cut into square cells (``CELL_ARCSEC`` on a side, on a tangent
  plane at the field centre);
* a cell belongs to a selection's footprint if most of its catalogued sources
  were observed in all of that selection's bands (exposure time > 0). Sources
  are ~1000 per square arcminute, so a 6" cell holds ~10: enough to vote, small
  enough to follow the mosaic edges;
* a cell's noise in a band is the median empty-aperture error (``_e``, CIRC1) of
  the faint sources in it (S/N < 5), which is sky noise, not source noise;
* the chance that a source in the cell has a ten-times-brighter neighbour
  (FLAG_BN = 2, which vetoes most dropouts) is the fraction of its faint sources
  that have one.

Cells without any catalogued source (behind bright stars, off the mosaic) are
not in any footprint. The areas are checked against Johnson et al. (2026):
245 + 224 arcmin^2 with at least one NIRCam band, 151 + 89 with all eight core
bands.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import catalog as K  # noqa: E402
import config as C  # noqa: E402

CELL_ARCSEC = 6.0
SURVEY_NPZ = C.DERIVED_DIR / "survey_cells_{field}.npz"
SURVEY_JSON = C.DERIVED_DIR / "survey.json"
#: Bands whose depth is mapped (all bands any selection uses).
DEPTH_BANDS = ("F070W", "F090W", "F115W", "F150W", "F162M", "F182M", "F200W", "F210M", "F277W",
               "F335M", "F356W", "F410M", "F444W")
CORE_BANDS = ("F090W", "F115W", "F150W", "F200W", "F277W", "F356W", "F410M", "F444W")
FAINT_SNR = 5.0
MIN_SOURCES = 3


def _tangent(ra, dec, ra0, dec0):
    """Gnomonic projection, arcsec."""
    ra, dec, ra0, dec0 = map(np.radians, (ra, dec, ra0, dec0))
    cosc = np.sin(dec0) * np.sin(dec) + np.cos(dec0) * np.cos(dec) * np.cos(ra - ra0)
    x = np.cos(dec) * np.sin(ra - ra0) / cosc
    y = (np.cos(dec0) * np.sin(dec) - np.sin(dec0) * np.cos(dec) * np.cos(ra - ra0)) / cosc
    return np.degrees(x) * 3600, np.degrees(y) * 3600


def build_cells(field: str, cell: float = CELL_ARCSEC) -> dict:
    cat = K.catalog(field)
    ra, dec = np.asarray(cat.col("RA")), np.asarray(cat.col("DEC"))
    ra0, dec0 = float(np.median(ra)), float(np.median(dec))
    x, y = _tangent(ra, dec, ra0, dec0)
    ix = np.floor((x - x.min()) / cell).astype(int)
    iy = np.floor((y - y.min()) / cell).astype(int)
    nx, ny = ix.max() + 1, iy.max() + 1
    cid = iy * nx + ix
    ncell = nx * ny
    n_src = np.bincount(cid, minlength=ncell)
    out = {"field": field, "ra0": ra0, "dec0": dec0, "x0": float(x.min()), "y0": float(y.min()),
           "cell_arcsec": cell, "nx": int(nx), "ny": int(ny), "n_src": n_src}
    order = np.argsort(cid, kind="stable")
    starts = np.searchsorted(cid[order], np.arange(ncell))
    ends = np.searchsorted(cid[order], np.arange(ncell), side="right")
    for b in DEPTH_BANDS:
        cov = cat.covered(b)
        out[f"cov_{b}"] = np.bincount(cid, weights=cov.astype(float), minlength=ncell)
        if not cat.has(b):
            out[f"err_{b}"] = np.full(ncell, np.nan)
            continue
        e = cat.err(b)
        faint = cov & (np.nan_to_num(cat.snr(b), nan=0.0) < FAINT_SNR)
        # Median faint-source error per cell (vectorised by sorting within cells).
        ev = np.where(faint, e, np.nan)[order]
        med = np.full(ncell, np.nan)
        for c in np.flatnonzero(ends - starts >= 1):
            v = ev[starts[c]:ends[c]]
            v = v[np.isfinite(v)]
            if v.size:
                med[c] = np.median(v)
        out[f"err_{b}"] = med
    faint_any = np.nan_to_num(cat.snr("F277W"), nan=0.0) < FAINT_SNR
    bn2 = (np.asarray(cat.col("FLAG_BN")) == 2) & faint_any
    out["n_faint"] = np.bincount(cid, weights=faint_any.astype(float), minlength=ncell)
    out["n_bn2"] = np.bincount(cid, weights=bn2.astype(float), minlength=ncell)
    out["source_cell"] = cid
    return out


def footprint(cells: dict, bands, frac: float = 0.5) -> np.ndarray:
    """Cells where at least ``frac`` of the sources are covered in all ``bands``."""
    n = cells["n_src"].astype(float)
    ok = n >= MIN_SOURCES
    for b in bands:
        with np.errstate(divide="ignore", invalid="ignore"):
            ok &= (cells[f"cov_{b}"] / n) > frac
    return ok


def cell_area_arcmin2(cells: dict) -> float:
    return (cells["cell_arcsec"] / 60.0) ** 2


def depth_5sigma(err_njy):
    with np.errstate(divide="ignore", invalid="ignore"):
        return K.AB_ZP_NJY - 2.5 * np.log10(5 * np.asarray(err_njy, float))


def run(force: bool = False) -> dict:
    import selection as S
    if SURVEY_JSON.exists() and not force:
        return json.loads(SURVEY_JSON.read_text())
    summary = {"cell_arcsec": CELL_ARCSEC, "fields": {}}
    for field in C.FIELDS:
        cells = build_cells(field)
        np.savez_compressed(str(SURVEY_NPZ).format(field=field), **cells)
        a = cell_area_arcmin2(cells)
        cat = K.catalog(field)
        nircam_any = np.zeros_like(cells["n_src"], bool)
        for b in C.NIRCAM_BANDS:
            if b in DEPTH_BANDS or cat.has(b):
                key = f"cov_{b}"
                if key in cells:
                    with np.errstate(divide="ignore", invalid="ignore"):
                        nircam_any |= (cells[key] / cells["n_src"]) > 0.5
        nircam_any &= cells["n_src"] >= MIN_SOURCES
        fs = {"area_any_nircam_listed_bands": float(nircam_any.sum() * a),
              "area_core8": float(footprint(cells, CORE_BANDS).sum() * a),
              "n_cells_with_sources": int((cells["n_src"] > 0).sum())}
        for kind, d in S.DROPOUTS.items():
            need = d["blue"] + (d["drop"],) + d["all2"]
            fp = footprint(cells, need)
            fs[f"area_{kind}"] = float(fp.sum() * a)
            dep = {}
            for b in need + tuple(x for x in d["det"] if x not in need):
                v = depth_5sigma(cells[f"err_{b}"][fp])
                v = v[np.isfinite(v)]
                if v.size:
                    dep[b] = {"median": float(np.median(v)), "p10": float(np.percentile(v, 10)),
                              "p90": float(np.percentile(v, 90))}
            fs[f"depth_{kind}"] = dep
        allfp = cells["n_src"] >= MIN_SOURCES
        fs["median_depth_all_cells"] = {
            b: float(np.nanmedian(depth_5sigma(cells[f"err_{b}"][allfp])))
            for b in DEPTH_BANDS if np.isfinite(cells[f"err_{b}"][allfp]).any()}
        with np.errstate(divide="ignore", invalid="ignore"):
            fs["bn2_fraction_faint"] = float(cells["n_bn2"].sum() / cells["n_faint"].sum())
        summary["fields"][field] = fs
    SURVEY_JSON.write_text(json.dumps(summary, indent=1))
    return summary


def load_cells(field: str) -> dict:
    with np.load(str(SURVEY_NPZ).format(field=field)) as z:
        return {k: z[k] for k in z.files}


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    print(json.dumps(run(a.force), indent=1))
