"""Download and cache every input of the project, recording provenance.

    python fetch_data.py                 # everything not yet cached (~1.4 GB)
    python fetch_data.py --group core    # the catalogues only
    python fetch_data.py --group images  # the central HST image cut-outs only

Each file lands in ``data/raw/<path>`` and gets an entry in
``data/manifest.json``: URL, size, SHA-256 and the UTC retrieval time. Zenodo
files are also checked against the MD5 that Zenodo publishes. Files already
present are not downloaded again, so once the cache is warm the whole project
runs offline. Downloads resume after an interruption (HTTP ranges).

The stacked HST images are 1.6 GB each; we read only the rows of the central
+-10" by HTTP range (``config.STACK_HALF``) and store them as small FITS files
with a WCS for the cut-out.

arXiv source tarballs are unpacked into ``data/extracted/arxiv/<id>/``
(member names are checked so that nothing lands outside that folder).
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import re
import sys
import tarfile
import time
from pathlib import Path

import numpy as np
import requests

import config as cfg


# --- manifest -----------------------------------------------------------------------

def load_manifest() -> dict:
    if cfg.MANIFEST_PATH.exists():
        return json.loads(cfg.MANIFEST_PATH.read_text())
    return {"files": {}}


def save_manifest(m: dict) -> None:
    tmp = cfg.MANIFEST_PATH.with_suffix(".tmp")
    tmp.write_text(json.dumps(m, indent=1, sort_keys=True))
    tmp.replace(cfg.MANIFEST_PATH)


def file_hash(path: Path, algo: str = "sha256") -> str:
    h = hashlib.new(algo)
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def now_utc() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


# --- downloading --------------------------------------------------------------------

SESSION = requests.Session()
SESSION.headers["User-Agent"] = cfg.USER_AGENT
# Range requests and checksums need the plain bytes, never an on-the-fly gzip.
SESSION.headers["Accept-Encoding"] = "identity"


def _get(url: str, *, headers=None, stream=False, timeout=120.0):
    """GET with patience for Zenodo's rate limit (133 requests/min per IP)."""
    for attempt in range(1, 9):
        try:
            r = SESSION.get(url, headers=headers or {}, stream=stream, timeout=timeout,
                            allow_redirects=True)
        except requests.RequestException as e:
            wait = min(10 * attempt, 90)
            print(f"    {type(e).__name__}: {e}; retry in {wait} s", flush=True)
            time.sleep(wait)
            continue
        if r.status_code == 429:
            wait = float(r.headers.get("Retry-After", 60))
            print(f"    rate-limited; waiting {wait:.0f} s", flush=True)
            r.close()
            time.sleep(wait + 1)
            continue
        if r.status_code >= 500:
            wait = min(10 * attempt, 90)
            print(f"    HTTP {r.status_code}; retry in {wait} s", flush=True)
            r.close()
            time.sleep(wait)
            continue
        return r
    raise RuntimeError(f"could not get {url}")


def download(url: str, dest: Path, *, tries: int = 8) -> None:
    """Stream ``url`` to ``dest``, resuming a partial ``.part`` file if present."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    for attempt in range(1, tries + 1):
        have = part.stat().st_size if part.exists() else 0
        headers = {"Range": f"bytes={have}-"} if have else {}
        try:
            r = _get(url, headers=headers, stream=True)
            with r:
                if r.status_code == 416 and have:       # already complete
                    part.replace(dest)
                    return
                if have and r.status_code == 200:       # server ignored the range
                    have = 0
                    part.unlink(missing_ok=True)
                r.raise_for_status()
                total = r.headers.get("Content-Length")
                total = int(total) + have if total else None
                t0, done = time.time(), have
                with open(part, "ab" if have else "wb") as f:
                    for chunk in r.raw.stream(1 << 20, decode_content=False):
                        f.write(chunk)
                        done += len(chunk)
                        if total and time.time() - t0 > 30:
                            print(f"    {done / 1e6:8.1f} / {total / 1e6:.1f} MB", flush=True)
                            t0 = time.time()
            if total is not None and part.stat().st_size != total:
                raise IOError(f"incomplete: {part.stat().st_size} of {total} bytes")
            part.replace(dest)
            return
        except (requests.RequestException, IOError) as e:
            wait = min(10 * attempt, 90)
            print(f"    attempt {attempt} failed ({type(e).__name__}: {e}); retry in {wait} s",
                  flush=True)
            time.sleep(wait)
    raise RuntimeError(f"could not download {url}")


_ZENODO: dict[int, dict] = {}


def zenodo_meta(url: str) -> dict | None:
    m = re.match(r"https://zenodo.org/records/(\d+)/files/([^?]+)", url)
    if not m:
        return None
    rec, name = int(m.group(1)), requests.utils.unquote(m.group(2))
    if rec not in _ZENODO:
        r = _get(f"https://zenodo.org/api/records/{rec}", timeout=60)
        r.raise_for_status()
        _ZENODO[rec] = {f["key"]: f for f in r.json()["files"]}
    f = _ZENODO[rec][name]
    return dict(bytes=int(f["size"]), md5=f["checksum"].split(":", 1)[1])


def looks_like_html(path: Path) -> bool:
    """CDS/Anubis and other bot walls answer with an HTML page and HTTP 200."""
    if path.suffix in (".html", ".xml"):
        return False
    head = path.read_bytes()[:200].lower()
    return b"<!doctype html" in head or b"<html" in head


def fetch_file(entry: dict, manifest: dict, refresh_volatile: bool = False) -> None:
    dest = cfg.RAW_DIR / entry["path"]
    key = entry["path"]
    rec = manifest["files"].get(key)
    if dest.exists() and rec and not (refresh_volatile and entry.get("volatile")):
        return
    meta = zenodo_meta(entry["url"])
    print(f"  {key}" + (f"  ({meta['bytes'] / 1e6:.1f} MB)" if meta else ""), flush=True)
    if dest.exists() and refresh_volatile and entry.get("volatile"):
        dest.unlink()
    if not dest.exists():
        download(entry["url"], dest)
    if looks_like_html(dest):
        dest.unlink()
        raise RuntimeError(f"{entry['url']} returned an HTML page instead of data")
    if meta:
        if dest.stat().st_size != meta["bytes"]:
            raise RuntimeError(f"{key}: size {dest.stat().st_size} != Zenodo's {meta['bytes']}")
        md5 = file_hash(dest, "md5")
        if md5 != meta["md5"]:
            dest.unlink()
            raise RuntimeError(f"{key}: MD5 mismatch ({md5} vs Zenodo {meta['md5']})")
    manifest["files"][key] = dict(url=entry["url"], bytes=dest.stat().st_size,
                                  sha256=file_hash(dest), retrieved=now_utc(),
                                  note=entry["note"])
    if meta:
        manifest["files"][key]["md5_zenodo_verified"] = meta["md5"]
    save_manifest(manifest)


# --- arXiv sources -------------------------------------------------------------------

def extract_arxiv(tar_path: Path) -> Path:
    """Unpack an arXiv e-print (tar.gz, or a single gzipped TeX file)."""
    ident = tar_path.name.replace(".tar.gz", "")
    out = cfg.EXTRACT_DIR / "arxiv" / ident
    stamp = out / ".extracted"
    if stamp.exists():
        return out
    out.mkdir(parents=True, exist_ok=True)
    root = out.resolve()
    try:
        with tarfile.open(tar_path, "r:gz") as tf:
            for m in tf.getmembers():
                target = (out / m.name).resolve()
                if root not in target.parents and target != root:
                    raise RuntimeError(f"unsafe member {m.name!r} in {tar_path}")
                if not (m.isfile() or m.isdir()):
                    continue
                tf.extract(m, out, filter="data")
    except tarfile.ReadError:
        import gzip
        (out / "main.tex").write_bytes(gzip.decompress(tar_path.read_bytes()))
    stamp.write_text(now_utc())
    return out


# --- stacked-image cut-outs -----------------------------------------------------------

def fetch_stack_cutout(filt: str, manifest: dict) -> None:
    """Rows 10000 +- HALF of the 20000x20000 stacked image, by one HTTP range."""
    from astropy.io import fits

    key = f"omegacat2/stack_cutouts/{filt}_center_{cfg.STACK_HALF}.fits"
    dest = cfg.RAW_DIR / key
    if dest.exists() and key in manifest["files"]:
        return
    name = f"{filt}_stacked_image.fits"
    url = cfg.zenodo(cfg.OMEGACAT2, name)
    meta = zenodo_meta(url)
    n = cfg.STACK_NAXIS
    half = cfg.STACK_HALF
    expect = cfg.STACK_DATA_OFFSET + n * n * 4
    if meta["bytes"] < expect:
        raise RuntimeError(f"{name}: {meta['bytes']} bytes, expected at least {expect}")
    print(f"  {key}  (rows {n // 2 - half}-{n // 2 + half} of {name})", flush=True)

    # header first: check the layout we assume
    r = _get(url, headers={"Range": f"bytes=0-{cfg.STACK_DATA_OFFSET - 1}"})
    r.raise_for_status()
    hdr = fits.Header.fromstring(r.content.decode("ascii"))
    assert hdr["BITPIX"] == -32 and hdr["NAXIS1"] == n and hdr["NAXIS2"] == n, hdr
    assert hdr["CRPIX1"] == 10000.0 and hdr["CRPIX2"] == 10000.0, hdr

    # FITS pixel (1-based) 10000 is index 9999; rows j0..j1 inclusive, 0-based
    jc = int(hdr["CRPIX2"]) - 1
    ic = int(hdr["CRPIX1"]) - 1
    j0, j1 = jc - half, jc + half
    row = n * 4
    start = cfg.STACK_DATA_OFFSET + j0 * row
    stop = cfg.STACK_DATA_OFFSET + (j1 + 1) * row - 1
    part = dest.with_name(dest.name + ".rows")
    part.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(1, 6):
        r = _get(url, headers={"Range": f"bytes={start}-{stop}"}, timeout=600)
        if r.status_code != 206:
            raise RuntimeError(f"{name}: range request answered HTTP {r.status_code}")
        blob = r.content
        if len(blob) == stop - start + 1:
            break
        print(f"    short read ({len(blob)} bytes); retry", flush=True)
    else:
        raise RuntimeError(f"{name}: could not read the rows")
    rows = np.frombuffer(blob, dtype=">f4").reshape(j1 - j0 + 1, n)
    cut = np.ascontiguousarray(rows[:, ic - half: ic + half + 1]).astype(np.float32)
    out = hdr.copy()
    out["NAXIS1"] = cut.shape[1]
    out["NAXIS2"] = cut.shape[0]
    out["CRPIX1"] = hdr["CRPIX1"] - (ic - half)
    out["CRPIX2"] = hdr["CRPIX2"] - j0
    out["COMMENT"] = (f"Central cut-out of {name} (Zenodo {cfg.OMEGACAT2}), "
                      f"rows {j0}-{j1}, columns {ic - half}-{ic + half} (0-based)")
    fits.PrimaryHDU(cut, header=out).writeto(dest, overwrite=True)
    manifest["files"][key] = dict(url=url, byte_range=[start, stop], bytes=dest.stat().st_size,
                                  sha256=file_hash(dest), retrieved=now_utc(),
                                  note=f"central {2 * half + 1}x{2 * half + 1} px of the "
                                       f"oMEGACat II {filt} stacked image (0.04\"/px)")
    save_manifest(manifest)


# --- main ------------------------------------------------------------------------------

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--group", choices=["core", "literature", "images"], action="append",
                    help="fetch only these groups (default: all)")
    ap.add_argument("--refresh-volatile", action="store_true",
                    help="re-download pages that change over time (Baumgardt's database)")
    args = ap.parse_args(argv)
    groups = set(args.group or ["core", "literature", "images"])
    manifest = load_manifest()
    t0 = time.time()
    for entry in cfg.DOWNLOADS:
        if entry["group"] in groups:
            fetch_file(entry, manifest, args.refresh_volatile)
            if entry["path"].startswith("arxiv/"):
                extract_arxiv(cfg.RAW_DIR / entry["path"])
    if "images" in groups:
        for filt in cfg.STACK_FILTERS:
            fetch_stack_cutout(filt, manifest)
    tot = sum(v["bytes"] for v in manifest["files"].values())
    print(f"done in {time.time() - t0:.0f} s; {len(manifest['files'])} files, "
          f"{tot / 1e9:.2f} GB in data/raw", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
