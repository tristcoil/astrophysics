"""The JADES DR5 photometric catalogues, cut down to the columns J8 uses.

The released catalogue is one 6.2 GB (GOODS-S) or 3.1 GB (GOODS-N) FITS file of
twelve extensions. ``fetch_data.py catalog`` copies six of them; ``build()``
here checks that their rows line up (same IDs, same order) and writes each
column J8 uses as its own ``.npy`` file under ``data/derived/catalog/<field>/``,
so analyses memory-map only the columns they touch.

Units and conventions (DR5 headers; Robertson et al. 2026):

* fluxes are nJy (AB zero point 31.4: m = 31.4 - 2.5 log10 f);
* ``_CIRC1`` is the flux inside a circle of radius 0.10", ``_CIRC2`` 0.15", both
  measured on images convolved to the F444W point-spread function, so the ratio
  of two bands is a colour of the same stars whatever the band's own PSF, and
  corrected to the total flux of a point source (F444W's encircled energy);
* ``_e`` errors come from apertures dropped on empty sky (they include the
  correlated noise of resampled mosaics); ``_ei`` errors are propagated from the
  pipeline's error image. For the long-wavelength bands ``_e`` is about twice
  ``_ei`` (measured below), so J8 uses ``_e`` throughout;
* ``_KRON`` is the flux inside a Kron ellipse with k = 2.5, ``_KRON_S`` with
  k = 1.4 (both background-subtracted and PSF-corrected to total);
* ``{band}_TEXP`` is the exposure time at the source (0 = not observed);
* ``z_a`` is JADES's EAZY best-fit redshift (fitted to CIRC1 fluxes of the
  unconvolved mosaics); ``chisq_z_lt_7`` the best chi-square if the fit is forced
  below z = 7 (a large difference means low-z is ruled out); ``Prob_z_bins`` the
  redshift probability in 22 unit bins centred on ``z_bins`` (0.35, 1, 2, ..., 21);
* ``FLAG_BN`` = 1 (2) if a neighbour at least 2x (10x) brighter lies within the
  source's bounding box plus 0.3"; ``{band}_FLAG`` counts bad or empty pixels
  in that box. (Facts with their sources: ``literature/jades_dr5_facts.csv``.)
"""

from __future__ import annotations

import json
import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402

CAT_DIR = C.DERIVED_DIR / "catalog"
BANDS = C.NIRCAM_BANDS + C.HST_BANDS
APERTURES = ("CIRC1", "CIRC2")
AB_ZP_NJY = 31.4

#: Columns copied per extension; "{b}" is expanded over the bands the field has
#: (GOODS-N has no F250M or F480M).
EXT_COLUMNS = {
    "FLAG": ["ID", "RA", "DEC", "FLAG_BN", "PARENT_ID", "{b}_FLAG", "{b}_TEXP"],
    "SIZE": ["ID", "X", "Y", "NPIX_DET", "A", "B", "THETA", "R_KRON_U", "FWHM", "GINI"],
    "CIRC_CONV": ["ID"] + [f"{{b}}_{a}{s}" for a in APERTURES for s in ("", "_e", "_ei")],
    "KRON_CONV": ["ID", "A_KRON", "B_KRON", "THETA_KRON", "A_KRON_S", "B_KRON_S",
                  "{b}_KRON", "{b}_KRON_e", "{b}_KRON_S", "{b}_KRON_S_e"],
    "PHOTOZ": ["ID", "z_spec", "z_a", "z_ml", "chi_a", "l68", "u68", "l95", "u95", "nfilt",
               "z_peak", "chi_peak", "z025", "z160", "z500", "z840", "z975",
               "Prob_gt_5", "Prob_gt_6", "Prob_gt_7", "Prob_gt_8", "Prob_gt_9",
               "chisq_z_lt_7", "chisq_z_lt_6", "chisq_z_lt_5", "chisq_z_lt_4",
               "z_chisq_z_lt_7", "z_chisq_z_lt_6", "z_chisq_z_lt_5", "z_chisq_z_lt_4",
               "Prob_z_bins"],
}


def field_bands(field: str) -> list[str]:
    """J8's bands (NIRCam + HST) that the field's catalogue has, bluest NIRCam first."""
    have = filters_table(field)
    return [b for b in BANDS if b in have]


def _ext_path(field: str, ext: str) -> Path:
    return C.RAW_DIR / "dr5" / field / f"catalog_{ext}.fits"


def _as_native(a: np.ndarray) -> np.ndarray:
    """Native byte order; floats as float32 (7 digits: plenty for fluxes and z)."""
    a = np.asarray(a)
    if a.dtype.kind == "f":
        a = a.astype(np.float32)
    elif a.dtype.kind in "iu":
        a = a.astype(a.dtype.newbyteorder("="))
    return np.ascontiguousarray(a)


def build(field: str, *, force: bool = False) -> Path:
    """Write the per-column arrays of one field. Returns the output directory."""
    from astropy.io import fits
    out = CAT_DIR / field
    meta_path = out / "meta.json"
    if meta_path.exists() and not force:
        return out
    out.mkdir(parents=True, exist_ok=True)
    ids = None
    written: dict[str, str] = {}
    sources = {}
    bands = field_bands(field)
    for ext, templ in EXT_COLUMNS.items():
        cols = [c.format(b=b) for c in templ for b in (bands if "{b}" in c else [None])]
        path = _ext_path(field, ext)
        if not path.exists():
            raise FileNotFoundError(f"{path} missing: run fetch_data.py catalog")
        with fits.open(path, memmap=True) as f:
            hdu = f[1]
            if hdu.header.get("EXTNAME") != ext:
                raise ValueError(f"{path}: EXTNAME {hdu.header.get('EXTNAME')} != {ext}")
            names = hdu.columns.names
            t = hdu.data
            these = np.asarray(t["ID"]).astype(np.int64)
            if ids is None:
                ids = these
            elif not np.array_equal(ids, these):
                raise ValueError(f"{field} {ext}: IDs differ from FLAG's (row order changed?)")
            for col in cols:
                if col == "ID" and "ID" in written:
                    continue
                if col not in names:
                    raise KeyError(f"{field} {ext}: no column {col}")
                a = np.asarray(t[col])
                if col == "Prob_z_bins":
                    # 22 probabilities per object; the bin centres are the same for all.
                    np.save(out / "z_bins.npy", np.asarray(t["z_bins"][0], float))
                    written["z_bins"] = ext
                if col == "ID":
                    a = these
                elif col in ("RA", "DEC"):
                    a = a.astype(np.float64)
                elif col.endswith("_FLAG"):
                    a = a.astype(np.int16)
                else:
                    a = _as_native(a)
                np.save(out / f"{col}.npy", a)
                written[col] = ext
            sources[ext] = {"file": path.name, "rows": int(these.size),
                            "units": {c: hdu.columns[c].unit for c in cols[:8]}}
    meta = {"field": field, "n_rows": int(ids.size), "bands": bands, "columns": written,
            "sources": sources}
    meta_path.write_text(json.dumps(meta, indent=1))
    return out


class Catalog:
    """Column access to one field's cut-down catalogue (memory-mapped)."""

    def __init__(self, field: str):
        self.field = field
        self.dir = CAT_DIR / field
        meta = json.loads((self.dir / "meta.json").read_text())
        self.n = meta["n_rows"]
        self.bands = meta["bands"]
        self.columns = meta["columns"]

    @lru_cache(maxsize=None)
    def col(self, name: str) -> np.ndarray:
        return np.load(self.dir / f"{name}.npy", mmap_mode="r")

    def __getitem__(self, name: str) -> np.ndarray:
        return np.asarray(self.col(name))

    def flux(self, band: str, aper: str = C.COLOUR_APERTURE) -> np.ndarray:
        return np.asarray(self.col(f"{band}_{aper}"), float)

    def err(self, band: str, aper: str = C.COLOUR_APERTURE) -> np.ndarray:
        return np.asarray(self.col(f"{band}_{aper}_e"), float)

    def has(self, band: str) -> bool:
        return band in self.bands

    def covered(self, band: str, aper: str = C.COLOUR_APERTURE) -> np.ndarray:
        """Observed in this band, with a usable error."""
        if band not in self.bands:
            return np.zeros(self.n, bool)
        e = self.err(band, aper)
        return (np.asarray(self.col(f"{band}_TEXP")) > 0) & np.isfinite(e) & (e > 0)

    def snr(self, band: str, aper: str = C.COLOUR_APERTURE) -> np.ndarray:
        if band not in self.bands:
            return np.full(self.n, np.nan)
        e = self.err(band, aper)
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(self.covered(band, aper), self.flux(band, aper) / e, np.nan)

    def mag(self, band: str, aper: str = C.COLOUR_APERTURE, *, nsig_limit: float = 2.0):
        """AB magnitude; for fluxes below nsig_limit x error, the limit instead.

        Returns (mag, is_limit)."""
        f, e = self.flux(band, aper), self.err(band, aper)
        lim = f < nsig_limit * e
        val = np.where(lim, nsig_limit * e, f)
        with np.errstate(divide="ignore", invalid="ignore"):
            return AB_ZP_NJY - 2.5 * np.log10(val), lim


@lru_cache(maxsize=2)
def catalog(field: str) -> Catalog:
    return Catalog(field)


def filters_table(field: str = "goods-s") -> dict[str, dict]:
    """The FILTERS extension: pivot wavelength, width, aperture corrections."""
    from astropy.io import fits
    with fits.open(_ext_path(field, "FILTERS")) as f:
        t = f[1].data
        out = {}
        for r in t:
            out[r["BAND"].strip()] = {n: (float(r[n]) if n != "BAND" else r[n].strip())
                                      for n in t.columns.names}
        return out


def error_ratio_summary(field: str) -> dict[str, float]:
    """Median _e / _ei per band (CIRC1): how much the empty-aperture errors exceed
    the pipeline's, i.e. the correlated noise the pipeline error misses."""
    cat = catalog(field)
    out = {}
    for b in cat.bands:
        e = np.asarray(cat.col(f"{b}_CIRC1_e"), float)
        ei = np.asarray(cat.col(f"{b}_CIRC1_ei"), float)
        ok = np.isfinite(e) & np.isfinite(ei) & (e > 0) & (ei > 0)
        if ok.sum() > 100:
            out[b] = float(np.median(e[ok] / ei[ok]))
    return out


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("fields", nargs="*", default=list(C.FIELDS))
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    for fld in a.fields:
        print(fld, "->", build(fld, force=a.force))
