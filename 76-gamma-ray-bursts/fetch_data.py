"""Download and cache everything the analysis needs.

Seven sources, all free and public:

1. **The Fermi GBM Burst Catalog** (HEASARC table `fermigbrst`): position,
   duration, fluence, peak flux and spectral fits for every burst GBM has
   triggered on since July 2008. Queried through HEASARC's TAP service.
2. **The Fermi GBM Trigger Catalog** (HEASARC `fermigtrig`, GRB triggers):
   which instrument supplied each position, the triggering timescale, and
   where Fermi was at the time.
3. **The Swift GRB Table** (HEASARC `swiftgrbba`): Swift's bursts with BAT
   durations and GCN redshifts.
4. **The final BATSE catalogue** and the **4B sky-exposure table** from the
   BATSE team's pages at NASA/MSFC, plus HEASARC's copy of the 4B catalogue
   as published (`batse4b`).
5. **Jochen Greiner's GRB table** (MPE), a curated list of localized bursts
   with quality-flagged redshifts.
6. **Fermi's position history**: a sample of days, one row a minute, read
   from the daily FITS files with HTTP byte ranges. This is what the GBM
   exposure (how much time each part of the sky was visible) is built from.
7. **GBM's South Atlantic Anomaly polygons** from GBM Data Tools, pinned to
   one commit.

Every file is recorded in ``data/manifest.json`` with its source, retrieval
time, size and SHA-256. Nothing already on disk is fetched again unless
``--refresh`` is given, and once the cache is warm the analysis runs offline.

    python fetch_data.py               # everything (~10 MB; the position history takes longest)
    python fetch_data.py --skip-poshist
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import date, datetime, timedelta, timezone
from pathlib import Path

import numpy as np
import requests

from config import (
    BATSE_4B_TABLE,
    GBM_TRIGGER_COLUMNS,
    GBM_TRIGGER_TABLE,
    BATSE_FILES,
    CUTOFF_MJD,
    GBM_COLUMNS,
    GBM_TABLE,
    GDT_SAA_PATH,
    GDT_SAA_URL,
    GREINER_PATH,
    GREINER_URL,
    HEASARC_TAP_URL,
    MANIFEST_PATH,
    POSHIST_COLUMNS,
    POSHIST_DAY_URL,
    POSHIST_DIR,
    POSHIST_FIRST_DAY,
    POSHIST_LAST_DAY,
    POSHIST_MAX_RANGES,
    POSHIST_ROW_STEP,
    POSHIST_STEP_DAYS,
    RAW_DIR,
    SWIFT_TABLE,
    USER_AGENT,
)

GBM_VOT_PATH = RAW_DIR / "fermigbrst.vot.gz"
SWIFT_VOT_PATH = RAW_DIR / "swiftgrbba.vot.gz"
BATSE4B_VOT_PATH = RAW_DIR / "batse4b.vot.gz"
GBM_TRIGGER_VOT_PATH = RAW_DIR / "fermigtrig_grb.vot.gz"
FITS_BLOCK = 2880


# ---------------------------------------------------------------------------
# Plumbing
# ---------------------------------------------------------------------------


def _sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _session() -> requests.Session:
    s = requests.Session()
    s.headers["User-Agent"] = USER_AGENT
    return s


def _request(session: requests.Session, method: str, url: str, *, attempts: int = 4,
             timeout: float = 180.0, ok=(200,), **kw) -> requests.Response:
    """One HTTP request with retries and back-off on network errors and 5xx."""
    last: Exception | None = None
    for attempt in range(1, attempts + 1):
        try:
            r = session.request(method, url, timeout=timeout, **kw)
            if r.status_code in ok:
                return r
            if r.status_code < 500 and r.status_code != 429:
                raise RuntimeError(f"HTTP {r.status_code} for {url}")
            last = RuntimeError(f"HTTP {r.status_code} for {url}")
        except requests.RequestException as exc:
            last = exc
        if attempt < attempts:
            time.sleep(4 * attempt)
    raise RuntimeError(f"request failed after {attempts} attempts: {url}") from last


def load_manifest() -> dict:
    if MANIFEST_PATH.exists():
        return json.loads(MANIFEST_PATH.read_text())
    return {"files": {}}


def save_manifest(manifest: dict) -> None:
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2, sort_keys=True))


def _record(manifest: dict, path: Path, source: str, **extra) -> None:
    manifest["files"][str(path.relative_to(MANIFEST_PATH.parent))] = {
        "source": source,
        "retrieved_utc": _now(),
        "bytes_on_disk": path.stat().st_size,
        "sha256_on_disk": _sha256_file(path),
        **extra,
    }
    save_manifest(manifest)


def _write_atomic(path: Path, data: bytes) -> None:
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_bytes(data)
    tmp.replace(path)


# ---------------------------------------------------------------------------
# 1-2. HEASARC tables through TAP
# ---------------------------------------------------------------------------


def _tap_query(session: requests.Session, adql: str) -> bytes:
    """Run a synchronous ADQL query; return the raw VOTable bytes."""
    r = _request(session, "POST", f"{HEASARC_TAP_URL}/sync", timeout=600.0, data={
        "REQUEST": "doQuery", "LANG": "ADQL", "QUERY": adql,
    })
    body = r.content
    head = body[:4000].decode("utf-8", "replace")
    if 'name="QUERY_STATUS" value="ERROR"' in head:
        raise RuntimeError(f"TAP query failed: {head[:600]}")
    return body


def fetch_tap_table(manifest: dict, session, path: Path, adql: str, *, refresh: bool,
                    quiet: bool) -> None:
    if path.exists() and not refresh:
        if not quiet:
            print(f"  cached  {path.name}")
        return
    if not quiet:
        print(f"  query   {adql[:70]}...")
    raw = _tap_query(session, adql)
    _write_atomic(path, gzip.compress(raw, mtime=0))
    _record(manifest, path, f"{HEASARC_TAP_URL}/sync", adql=adql,
            server_bytes=len(raw), server_sha256=_sha256_bytes(raw),
            note="raw VOTable from the server, gzip-compressed on disk")


# ---------------------------------------------------------------------------
# 3-4, 6. Plain files
# ---------------------------------------------------------------------------


def fetch_file(manifest: dict, session, url: str, path: Path, *, refresh: bool, quiet: bool,
               **extra) -> None:
    if path.exists() and not refresh:
        if not quiet:
            print(f"  cached  {path.name}")
        return
    if not quiet:
        print(f"  fetch   {url}")
    r = _request(session, "GET", url)
    _write_atomic(path, r.content)
    _record(manifest, path, url, **extra)


# ---------------------------------------------------------------------------
# 5. Fermi position history by HTTP byte ranges
# ---------------------------------------------------------------------------

_TFORM = {"D": ">f8", "E": ">f4", "I": ">i2", "J": ">i4", "K": ">i8", "B": "u1"}


def poshist_days() -> list[date]:
    days, d = [], POSHIST_FIRST_DAY
    while d <= POSHIST_LAST_DAY:
        days.append(d)
        d += timedelta(days=POSHIST_STEP_DAYS)
    return days


def _poshist_filename(session, day: date) -> str | None:
    """The daily directory holds one poshist file; its version suffix varies."""
    url = POSHIST_DAY_URL.format(y=day.year, m=day.month, d=day.day)
    r = _request(session, "GET", url, ok=(200, 404))
    if r.status_code == 404:
        return None
    names = sorted(set(re.findall(r'href="(glg_poshist_all_\d{6}_v\d\d\.fit)"', r.text)))
    return names[-1] if names else None


def _parse_headers(blob: bytes) -> tuple[int, dict]:
    """Walk the FITS headers; return (offset of the table data, table header dict)."""
    from astropy.io import fits

    offset = 0
    hdrs = []
    while len(hdrs) < 2:
        end = blob.find(b"END" + b" " * 77, offset)
        while end >= 0 and (end - offset) % 80 != 0:
            end = blob.find(b"END" + b" " * 77, end + 1)
        if end < 0:
            raise ValueError("FITS header longer than the bytes fetched")
        n_blocks = (end - offset + 80 + FITS_BLOCK - 1) // FITS_BLOCK
        hdrs.append(fits.Header.fromstring(blob[offset:end + 80].decode("ascii")))
        offset += n_blocks * FITS_BLOCK
        if len(hdrs) == 1:
            nax = hdrs[0].get("NAXIS", 0)
            if nax:  # a primary array would sit between the headers; not expected here
                raise ValueError("unexpected primary data array")
    return offset, dict(hdrs[1])


def _row_dtype(hdr: dict) -> np.dtype:
    fields = []
    for i in range(1, int(hdr["TFIELDS"]) + 1):
        form = hdr[f"TFORM{i}"].strip()
        m = re.fullmatch(r"(\d*)([A-Z])", form)
        rep, code = int(m.group(1) or 1), m.group(2)
        if rep != 1 or code not in _TFORM:
            raise ValueError(f"unsupported TFORM {form}")
        fields.append((hdr[f"TTYPE{i}"].strip(), _TFORM[code]))
    dt = np.dtype(fields)
    if dt.itemsize != int(hdr["NAXIS1"]):
        raise ValueError("row size mismatch")
    return dt


def _multirange(session, url: str, ranges: list[tuple[int, int]]) -> dict[int, bytes]:
    """GET several byte ranges at once; return {start: bytes}."""
    spec = ",".join(f"{a}-{b}" for a, b in ranges)
    r = _request(session, "GET", url, headers={"Range": f"bytes={spec}"}, ok=(206,), timeout=120.0)
    ctype = r.headers.get("Content-Type", "")
    out: dict[int, bytes] = {}
    if "multipart/byteranges" not in ctype:  # a single range comes back bare
        cr = re.match(r"bytes (\d+)-(\d+)/", r.headers.get("Content-Range", ""))
        out[int(cr.group(1))] = r.content
        return out
    body = r.content
    # Walk the parts in order, resuming after each part's payload, so binary
    # payload bytes can never be mistaken for the next part's header.
    part_header = re.compile(rb"Content-range: bytes (\d+)-(\d+)/\d+\r\n\r\n", flags=re.I)
    pos = 0
    while True:
        m = part_header.search(body, pos)
        if m is None:
            break
        a, b = int(m.group(1)), int(m.group(2))
        out[a] = body[m.end():m.end() + (b - a + 1)]
        pos = m.end() + (b - a + 1)
    return out


def fetch_poshist_day(session, day: date) -> dict | None:
    """Sample one day's position history: every POSHIST_ROW_STEP-th row."""
    name = _poshist_filename(session, day)
    if name is None:
        return None
    url = POSHIST_DAY_URL.format(y=day.year, m=day.month, d=day.day) + name
    head = _request(session, "GET", url, headers={"Range": f"bytes=0-{8 * FITS_BLOCK - 1}"},
                    ok=(206,)).content
    data_start, hdr = _parse_headers(head)
    dtype = _row_dtype(hdr)
    n_rows, width = int(hdr["NAXIS2"]), dtype.itemsize
    rows = np.arange(0, n_rows, POSHIST_ROW_STEP)
    ranges = [(data_start + k * width, data_start + (k + 1) * width - 1) for k in rows]
    chunks: dict[int, bytes] = {}
    for i in range(0, len(ranges), POSHIST_MAX_RANGES):
        chunks.update(_multirange(session, url, ranges[i:i + POSHIST_MAX_RANGES]))
    raw = b"".join(chunks[a] for a, _ in ranges)
    if len(raw) != len(rows) * width:
        raise RuntimeError(f"{name}: got {len(raw)} bytes for {len(rows)} rows")
    rec = np.frombuffer(raw, dtype=dtype)
    if "FLAGS" not in dtype.names:
        raise RuntimeError(f"{name}: no FLAGS column")
    flags = rec["FLAGS"].astype(np.int64)
    tzero_key = "TZERO" + str(list(dtype.names).index("FLAGS") + 1)
    if tzero_key in hdr:
        flags = flags + int(hdr[tzero_key])
    # Files from 2008-09 have no SC_LAT/SC_LON columns; those are derived from
    # the inertial position when the samples are loaded (exposure.load_poshist).
    arrays = {c: rec[c].astype(np.float64) for c in POSHIST_COLUMNS
              if c != "FLAGS" and c in dtype.names}
    arrays["FLAGS"] = flags.astype(np.int32)
    arrays["row_index"] = rows.astype(np.int32)
    return {
        "url": url, "rows_in_file": n_rows, "row_bytes": width, "data_offset": data_start,
        "raw_sha256": _sha256_bytes(raw), "arrays": arrays,
        "mjdref": float(hdr["MJDREFI"]) + float(hdr["MJDREFF"]),
    }


def fetch_poshist(manifest: dict, *, refresh: bool, quiet: bool, workers: int = 3) -> None:
    days = poshist_days()
    todo = []
    for d in days:
        path = POSHIST_DIR / f"poshist_{d:%Y%m%d}.npz"
        key = str(path.relative_to(MANIFEST_PATH.parent))
        missing_marker = manifest.get("poshist_missing_days", [])
        if (path.exists() or d.isoformat() in missing_marker) and not refresh:
            continue
        todo.append((d, path, key))
    if not quiet:
        print(f"  poshist {len(days) - len(todo)}/{len(days)} days cached, fetching {len(todo)}")
    if not todo:
        return

    def work(item):
        d, path, key = item
        sess = _session()
        try:
            return item, fetch_poshist_day(sess, d), None
        except Exception as exc:  # noqa: BLE001 - reported below, retried next run
            return item, None, exc

    with ThreadPoolExecutor(max_workers=workers) as pool:
        for (d, path, key), res, err in pool.map(work, todo):
            if err is not None:
                print(f"  poshist {d}: FAILED ({err}); rerun to retry", file=sys.stderr)
                continue
            if res is None:
                manifest.setdefault("poshist_missing_days", []).append(d.isoformat())
                save_manifest(manifest)
                print(f"  poshist {d}: no file in the archive")
                continue
            tmp = path.with_suffix(".part.npz")
            np.savez_compressed(tmp, mjdref=res["mjdref"], **res["arrays"])
            tmp.replace(path)
            _record(manifest, path, res["url"], rows_in_file=res["rows_in_file"],
                    row_step=POSHIST_ROW_STEP, row_bytes=res["row_bytes"],
                    data_offset=res["data_offset"], sampled_rows_sha256=res["raw_sha256"],
                    note="every row_step-th row of the daily FITS table, read by HTTP byte ranges")
            if not quiet:
                print(f"  poshist {d}: {len(res['arrays']['row_index'])} rows")


# ---------------------------------------------------------------------------


def fetch_all(*, refresh: bool = False, quiet: bool = False, skip_poshist: bool = False) -> None:
    manifest = load_manifest()
    session = _session()
    print("Fetching data (cached files are skipped)")

    cols = ", ".join(GBM_COLUMNS)
    fetch_tap_table(manifest, session, GBM_VOT_PATH,
                    f"SELECT {cols} FROM {GBM_TABLE} ORDER BY trigger_time",
                    refresh=refresh, quiet=quiet)
    tcols = ", ".join(GBM_TRIGGER_COLUMNS)
    fetch_tap_table(manifest, session, GBM_TRIGGER_VOT_PATH,
                    f"SELECT {tcols} FROM {GBM_TRIGGER_TABLE} WHERE trigger_type = 'GRB' "
                    "ORDER BY trigger_time", refresh=refresh, quiet=quiet)
    fetch_tap_table(manifest, session, SWIFT_VOT_PATH,
                    f"SELECT * FROM {SWIFT_TABLE} ORDER BY time", refresh=refresh, quiet=quiet)
    fetch_tap_table(manifest, session, BATSE4B_VOT_PATH,
                    f"SELECT * FROM {BATSE_4B_TABLE} ORDER BY trigger_num", refresh=refresh,
                    quiet=quiet)
    for fname, url in BATSE_FILES.items():
        fetch_file(manifest, session, url, RAW_DIR / fname, refresh=refresh, quiet=quiet)
    fetch_file(manifest, session, GREINER_URL, GREINER_PATH, refresh=refresh, quiet=quiet)
    fetch_file(manifest, session, GDT_SAA_URL, GDT_SAA_PATH, refresh=refresh, quiet=quiet,
               note="GBM Data Tools saa.py at a pinned commit; read as data with ast, never executed")
    if not skip_poshist:
        fetch_poshist(manifest, refresh=refresh, quiet=quiet)
    manifest["cutoff_mjd"] = CUTOFF_MJD
    save_manifest(manifest)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--refresh", action="store_true", help="re-download everything")
    p.add_argument("--skip-poshist", action="store_true", help="skip Fermi's position history")
    p.add_argument("--quiet", action="store_true")
    args = p.parse_args(argv)
    fetch_all(refresh=args.refresh, quiet=args.quiet, skip_poshist=args.skip_poshist)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
