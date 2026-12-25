"""Download and cache every input of J8. Nothing cached is fetched twice.

Groups (run all with no arguments, or name some):

  catalog   JADES DR5 NIRCam catalogues, GOODS-S and GOODS-N: six extensions each,
            copied byte for byte out of the 6.2 GB and 3.1 GB files (~2.7 GB).
  dr4       JADES DR4 NIRSpec redshift + line-flux catalogues from MAST (~96 MB).
  filters   NIRCam, ACS and WFC3/IR filter curves (SVO Filter Profile Service).
  igm       Inoue et al. (2014) IGM absorption coefficients.
  instrument  NIRSpec dispersion / resolving-power tables (JDox).
  spectra   NIRSpec spectra of the record holders and other named objects: JADES
            DR4 x1d files from MAST and DJA msaexp extractions (needs ``targets.py``).
  stamps    Cutouts of the DR5 mosaics around the named galaxies and the selected
            dropouts (needs the selection, ``data/derived/selection.json``: run.py
            fetches them right after ``selection.py``).
  deepfield 2' x 2' of the deep field around GS-z14-0 in seven bands (colour composite).

    python fetch_data.py             # everything available
    python fetch_data.py catalog dr4 # just those
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import numpy as np  # noqa: E402

import config as C  # noqa: E402
import remote as R  # noqa: E402

DR5_DIR = C.RAW_DIR / "dr5"


# --- JADES DR5 catalogues ---------------------------------------------------------------

def hdu_map(field: str) -> tuple[list[dict], dict]:
    """The byte layout of a DR5 catalogue (cached), and the remote file's identity."""
    url = C.dr5_catalog_url(field)
    path = DR5_DIR / field / "catalog_hdu_map.json"
    if path.exists():
        saved = json.loads(path.read_text())
        return saved["hdus"], saved["remote"]
    info = R.head(url)
    hdus = R.map_fits(url, info["etag"])
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"url": url, "remote": info, "mapped_utc": R.now_utc(),
                                "hdus": hdus}, indent=1))
    return hdus, info


def fetch_catalog() -> None:
    for field in C.FIELDS:
        url = C.dr5_catalog_url(field)
        hdus, info = hdu_map(field)
        print(f"DR5 {field}: {info['size'] / 1e9:.2f} GB remote, Last-Modified "
              f"{info['last_modified']}", flush=True)
        live = R.head(url)
        if live["etag"] != info["etag"]:
            raise SystemExit(f"{url} changed since it was mapped (ETag {info['etag']} -> "
                             f"{live['etag']}); delete {DR5_DIR / field} and refetch.")
        by_name = {h["extname"]: h for h in hdus}
        for ext in C.DR5_EXTENSIONS:
            h = by_name[ext]
            dest = DR5_DIR / field / f"catalog_{ext}.fits"
            if dest.exists():
                continue
            print(f"  {field} {ext}: {h['data_bytes'] / 1e6:.1f} MB, rows "
                  f"{h['naxis'][1] if len(h['naxis']) > 1 else '-'}", flush=True)
            R.fetch_extension(url, h, dest, info["etag"])
            _check_extension(dest, h)
            R.record(dest, url, byte_range=[h["header_start"],
                                            h["data_start"] + h["data_padded"]],
                     remote_last_modified=info["last_modified"], remote_etag=info["etag"],
                     remote_bytes=info["size"], extname=ext)


def _check_extension(path: Path, h: dict) -> None:
    from astropy.io import fits
    with fits.open(path, memmap=True) as f:
        ext = f[1]
        if ext.header.get("EXTNAME", "").strip() != h["extname"]:
            raise RuntimeError(f"{path}: EXTNAME {ext.header.get('EXTNAME')} != {h['extname']}")
        if [ext.header[f"NAXIS{i}"] for i in (1, 2)] != h["naxis"]:
            raise RuntimeError(f"{path}: shape mismatch")


# --- JADES DR4 catalogues -----------------------------------------------------------------

def fetch_dr4() -> None:
    for field in C.FIELDS:
        url = C.dr4_catalog_url(field)
        dest = C.RAW_DIR / "dr4" / Path(url).name
        if dest.exists():
            continue
        info = R.head(url)
        body = R.http_get(url)
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_suffix(".part")
        tmp.write_bytes(body)
        tmp.replace(dest)
        R.record(dest, url, remote_last_modified=info["last_modified"], remote_etag=info["etag"])
        print(f"  fetched {dest.name} ({len(body) / 1e6:.1f} MB)", flush=True)


# --- Filter curves and IGM coefficients ------------------------------------------------

SVO_IDS = {**{b: f"JWST/NIRCam.{b}" for b in C.NIRCAM_BANDS},
           "F435W": "HST/ACS_WFC.F435W", "F606W": "HST/ACS_WFC.F606W",
           "F775W": "HST/ACS_WFC.F775W", "F814W": "HST/ACS_WFC.F814W",
           "F850LP": "HST/ACS_WFC.F850LP", "F105W": "HST/WFC3_IR.F105W",
           "F125W": "HST/WFC3_IR.F125W", "F140W": "HST/WFC3_IR.F140W",
           "F160W": "HST/WFC3_IR.F160W"}


def fetch_filters() -> None:
    for band, sid in SVO_IDS.items():
        dest = C.RAW_DIR / "filters" / f"{sid.replace('/', '_')}.xml"
        if dest.exists():
            continue
        url = C.SVO_FPS.format(id=sid)
        body = R.http_get(url)
        if b"<TABLEDATA>" not in body and b"<BINARY" not in body:
            raise RuntimeError(f"SVO returned no table for {sid}")
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(body)
        R.record(dest, url, band=band)
        print(f"  fetched filter {sid}", flush=True)
        time.sleep(0.5)


def fetch_igm() -> None:
    for name, url in C.INOUE_COEFF_URLS.items():
        dest = C.RAW_DIR / "igm" / name
        if dest.exists():
            continue
        body = R.http_get(url)
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(body)
        R.record(dest, url)
        print(f"  fetched {name}", flush=True)


def fetch_instrument() -> None:
    for name, url in C.NIRSPEC_DISP_URLS.items():
        dest = C.RAW_DIR / "nirspec" / Path(url).name
        if dest.exists():
            continue
        body = R.http_get(url)
        if not body.startswith(b"SIMPLE"):
            raise RuntimeError(f"{url} did not return a FITS file")
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(body)
        R.record(dest, url)
        print(f"  fetched {dest.name}", flush=True)


# --- Spectra, stamps, deep fields (filled in by later stages) -----------------------------

def fetch_spectra() -> None:
    import targets
    targets.fetch_all_spectra()


def fetch_stamps() -> None:
    import cutouts
    cutouts.fetch_stamps()


def fetch_deepfield() -> None:
    import cutouts
    cutouts.fetch_deep_field()


GROUPS = {"catalog": fetch_catalog, "dr4": fetch_dr4, "filters": fetch_filters,
          "igm": fetch_igm, "instrument": fetch_instrument, "spectra": fetch_spectra, "stamps": fetch_stamps,
          "deepfield": fetch_deepfield}


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("groups", nargs="*", help=f"groups to fetch: {', '.join(GROUPS)} "
                                              "(default: all)")
    args = ap.parse_args(argv)
    unknown = [g for g in args.groups if g not in GROUPS]
    if unknown:
        ap.error(f"unknown group(s) {unknown}; choose from {list(GROUPS)}")
    for g in args.groups or list(GROUPS):
        print(f"== {g}", flush=True)
        GROUPS[g]()


if __name__ == "__main__":
    main()
