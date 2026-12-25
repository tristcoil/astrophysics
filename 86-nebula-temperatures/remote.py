"""HTTP plumbing: retries, resumable range downloads, ESO cutouts, checksums, the manifest.

Large files are fetched as fixed-size pieces over a handful of connections; finished pieces
are kept on disk, so an interrupted download resumes where it stopped. ESO's cutout service
has no byte ranges, so its answers are asked for in windows of about 100 MB and checked
against the length the server announced.
"""

from __future__ import annotations

import concurrent.futures as cf
import fcntl
import hashlib
import json
import random
import shutil
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402

PIECE_BYTES = 16 * 1024 * 1024


def now_utc() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def file_hash(path: Path, algorithm: str = "sha256") -> str:
    h = hashlib.new(algorithm)
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


# --- Manifest --------------------------------------------------------------------------

def load_manifest() -> dict:
    return json.loads(C.MANIFEST_PATH.read_text()) if C.MANIFEST_PATH.exists() else {}


def _edit_manifest(change) -> None:
    """Read, change and write data/manifest.json; several fetches may run at once."""
    with open(C.MANIFEST_PATH.with_suffix(".lock"), "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        merged = load_manifest()
        change(merged)
        tmp = C.MANIFEST_PATH.with_suffix(".json.part")
        tmp.write_text(json.dumps(merged, indent=1, sort_keys=True))
        tmp.replace(C.MANIFEST_PATH)


def _key(dest: Path) -> str:
    return str(dest.relative_to(C.DATA_DIR))


def record(dest: Path, url: str, **extra) -> dict:
    """Add one file to data/manifest.json: where it came from, when, and its SHA-256."""
    entry = {"url": url, "bytes": dest.stat().st_size, "sha256": file_hash(dest),
             "retrieved_utc": extra.pop("retrieved_utc", now_utc()), **extra}
    _edit_manifest(lambda m: m.update({_key(dest): entry}))
    return entry


def discard(dest: Path) -> None:
    """Delete a file that is not needed any more, and its line in the manifest."""
    dest.unlink()
    _edit_manifest(lambda m: m.pop(_key(dest), None))


# --- HTTP -------------------------------------------------------------------------------

def _request(url: str, headers: dict | None = None, method: str = "GET"):
    return urllib.request.Request(url, headers={"User-Agent": C.USER_AGENT, **(headers or {})},
                                  method=method)


def http_get(url: str, *, headers: dict | None = None, retries: int = 7,
             timeout: float = 120.0, cap: int | None = None, want_status: bool = False):
    """GET with retries on transient failures (DNS, resets, timeouts, 5xx).

    ``cap`` guards range requests: a server that ignores the range would answer 200
    with the whole file, so more than ``cap`` bytes is an error, not a download.
    """
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(_request(url, headers), timeout=timeout) as r:
                body = r.read() if cap is None else r.read(cap + 1)
                if cap is not None and len(body) > cap:
                    raise RuntimeError(f"{url}: more than {cap} bytes (status {r.status}); "
                                       "range request not honoured")
                return (body, r.status) if want_status else body
        except (urllib.error.URLError, TimeoutError, ConnectionError) as err:
            if isinstance(err, urllib.error.HTTPError) and err.code in (400, 401, 403, 404, 416):
                raise
            if attempt == retries - 1:
                raise
            time.sleep(1 + 4 * attempt + random.random())
    raise RuntimeError("unreachable")


def head(url: str) -> dict:
    for attempt in range(6):
        try:
            with urllib.request.urlopen(_request(url, method="HEAD"), timeout=60) as r:
                h = r.headers
                return {"size": int(h.get("Content-Length", -1)),
                        "last_modified": h.get("Last-Modified", ""),
                        "etag": h.get("ETag", "").strip('"')}
        except (urllib.error.URLError, TimeoutError, ConnectionError) as err:
            if isinstance(err, urllib.error.HTTPError) and err.code in (403, 404):
                raise
            if attempt == 5:
                raise
            time.sleep(2 + 4 * attempt)
    raise RuntimeError("unreachable")


def _piece(url: str, start: int, stop: int, path: Path, etag: str) -> int:
    if path.exists() and path.stat().st_size == stop - start:
        return 0
    body, status = http_get(url, headers={"Range": f"bytes={start}-{stop - 1}",
                                          "If-Range": f'"{etag}"'},
                            cap=stop - start, want_status=True)
    if status != 206 or len(body) != stop - start:
        raise RuntimeError(f"{url}: bad range answer ({status}, {len(body)} bytes)")
    tmp = path.with_suffix(".tmp")
    tmp.write_bytes(body)
    tmp.replace(path)
    return len(body)


def download(url: str, dest: Path, *, sha256: str | None = None, connections: int = 6,
             quiet: bool = False, **extra) -> Path:
    """Fetch ``url`` to ``dest`` (skipped if it is already there), in parallel pieces."""
    if dest.exists():
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    info = head(url)
    size = info["size"]
    parts = dest.parent / (dest.name + ".parts")
    parts.mkdir(exist_ok=True)
    edges = list(range(0, size, PIECE_BYTES)) + [size]
    t0, done = time.time(), 0
    with cf.ThreadPoolExecutor(max_workers=connections) as pool:
        jobs = [pool.submit(_piece, url, a, b, parts / f"{k:05d}", info["etag"])
                for k, (a, b) in enumerate(zip(edges[:-1], edges[1:]))]
        for j in cf.as_completed(jobs):
            done += j.result()
            if not quiet and done:
                dt = time.time() - t0
                print(f"    {dest.name}: {done / 1e6:7.0f} MB fetched, "
                      f"{done / 1e6 / max(dt, 1e-3):.2f} MB/s", flush=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    with open(tmp, "wb") as out:
        for k in range(len(edges) - 1):
            with open(parts / f"{k:05d}", "rb") as f:
                shutil.copyfileobj(f, out, 1 << 22)
    if sha256 is not None:
        got = file_hash(tmp)
        if got != sha256:
            tmp.unlink()
            shutil.rmtree(parts)
            raise RuntimeError(f"{dest.name}: SHA-256 {got} is not the expected {sha256}")
    tmp.replace(dest)
    shutil.rmtree(parts)
    record(dest, url, remote_last_modified=info["last_modified"], **extra)
    return dest


def stream(url: str, dest: Path, size: int, retries: int = 12) -> Path:
    """One file from a slow server over one connection, carrying on where a break left it."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(retries):
        have = part.stat().st_size if part.exists() else 0
        if have == size:
            break
        try:
            headers = {"Range": f"bytes={have}-"} if have else {}
            with urllib.request.urlopen(_request(url, headers), timeout=120) as r:
                resumed = r.status == 206
                with open(part, "ab" if resumed else "wb") as out:
                    shutil.copyfileobj(r, out, 1 << 18)
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as err:
            if isinstance(err, urllib.error.HTTPError) and err.code in (400, 401, 403, 404):
                raise
        time.sleep(2 + 3 * attempt)
    if part.stat().st_size != size:
        raise RuntimeError(f"{dest.name}: {part.stat().st_size} bytes instead of {size}")
    part.replace(dest)
    record(dest, url)
    return dest


def eso_cutout(cube: str, circle: tuple, band: tuple, dest: Path, retries: int = 8) -> Path:
    """One wavelength window (Angstrom) of one ESO cube inside a circle (RA, Dec, radius; deg)."""
    if dest.exists():
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    query = {"ID": cube, "CIRCLE": " ".join(f"{v:.5f}" for v in circle),
             "BAND": f"{band[0] * 1e-10:.6e} {band[1] * 1e-10:.6e}"}
    url = f"{C.ESO_SODA}?{urllib.parse.urlencode(query)}"
    tmp = dest.with_name(dest.name + ".part")
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(_request(url), timeout=300) as r, open(tmp, "wb") as out:
                shutil.copyfileobj(r, out, 1 << 20)
                expected = r.headers.get("Content-Length")
            if expected is not None and tmp.stat().st_size != int(expected):
                raise ConnectionError(f"got {tmp.stat().st_size} of {expected} bytes")
            with open(tmp, "rb") as f:
                if f.read(6) != b"SIMPLE":
                    raise ConnectionError("the answer is not a FITS file")
            break
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as err:
            if attempt == retries - 1:
                raise
            print(f"    {dest.name}: {err}; trying again", flush=True)
            time.sleep(10 + 20 * attempt)
    tmp.replace(dest)
    record(dest, url)
    return dest


# --- The first extensions of a large FITS file ----------------------------------------------------

def _range(url: str, start: int, stop: int) -> bytes:
    body, status = http_get(url, headers={"Range": f"bytes={start}-{stop - 1}"},
                            cap=stop - start, want_status=True, timeout=300)
    if status != 206:
        raise RuntimeError(f"{url}: byte ranges not honoured (status {status})")
    return body


def _end_of_hdu(head: bytes, start: int) -> int | None:
    """Byte where the HDU starting at ``start`` ends; None if its header is not all in ``head``."""
    cards, pos = {}, start
    while True:
        block = head[pos:pos + 2880]
        if len(block) < 2880:
            return None
        pos += 2880
        lines = [block[i:i + 80].decode("ascii", "replace") for i in range(0, 2880, 80)]
        for line in lines:
            if line[8:10] == "= ":
                cards[line[:8].strip()] = line[10:].split("/")[0].strip()
        if any(line.rstrip() == "END" for line in lines):
            break
    n_axis, size = int(cards["NAXIS"]), 0
    if n_axis:
        size = 1
        for k in range(1, n_axis + 1):
            size *= int(cards[f"NAXIS{k}"])
        size = (size + int(cards.get("PCOUNT", 0))) * int(cards.get("GCOUNT", 1))
        size *= abs(int(cards["BITPIX"])) // 8
    return pos + (size + 2879) // 2880 * 2880


def fits_head(url: str, dest: Path, extensions: int, connections: int = 2) -> Path:
    """The primary HDU and the first ``extensions`` extensions of a remote FITS file.

    A FITS file is a chain of units, each with its own header, so it can be cut after any of
    them. JWST and Hubble images keep the picture in the first extension; the rest (weights,
    variances, bookkeeping) is several times larger and not needed here.
    """
    if dest.exists():
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    window, end = 1 << 20, 0
    head = _range(url, 0, window)
    for _ in range(extensions + 1):
        nxt = _end_of_hdu(head, end) if end < len(head) else None
        if nxt is None:                               # the next header lies beyond what we have
            chunk = _range(url, end, end + window)
            nxt = end + _end_of_hdu(chunk, 0)
        end = nxt
    parts = dest.parent / (dest.name + ".parts")
    parts.mkdir(exist_ok=True)
    edges = list(range(0, end, PIECE_BYTES)) + [end]

    def piece(k):
        path = parts / f"{k:05d}"
        if not (path.exists() and path.stat().st_size == edges[k + 1] - edges[k]):
            body = _range(url, edges[k], edges[k + 1])
            if len(body) != edges[k + 1] - edges[k]:
                raise RuntimeError(f"{url}: short answer")
            path.write_bytes(body)

    with cf.ThreadPoolExecutor(max_workers=connections) as pool:
        list(pool.map(piece, range(len(edges) - 1)))
    tmp = dest.with_name(dest.name + ".part")
    with open(tmp, "wb") as out:
        for k in range(len(edges) - 1):
            out.write((parts / f"{k:05d}").read_bytes())
    tmp.replace(dest)
    shutil.rmtree(parts)
    record(dest, url, note=f"cut after extension {extensions}")
    return dest


def fits_pick(url: str, dest: Path, wanted: set, connections: int = 2) -> Path:
    """The primary header and only the wanted extensions, given as (EXTNAME, EXTVER) pairs.

    The file is walked header by header (each says how long its data are), so nothing else is
    transferred. Used for single Hubble exposures: one chip of two, without its error image.
    """
    if dest.exists():
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    spans, start, left = [], 0, set(wanted)
    while left:
        head = _range(url, start, start + (1 << 17))
        end = start + _end_of_hdu(head, 0)
        cards = {}
        for i in range(0, len(head), 80):
            card = head[i:i + 80].decode("latin-1")
            if card.rstrip() == "END":
                break
            if card[8:10] == "= ":
                cards[card[:8].strip()] = card[10:].split("/")[0].strip().strip("'").strip()
        name = (cards.get("EXTNAME", "PRIMARY"), int(cards.get("EXTVER", 1)))
        if start == 0 or name in left:
            spans.append((start, end))
            left.discard(name)
        start = end
    tmp = dest.with_name(dest.name + ".part")
    with open(tmp, "wb") as out:
        for a, b in spans:
            edges = [*range(a, b, PIECE_BYTES), b]
            with cf.ThreadPoolExecutor(max_workers=connections) as pool:
                for body, lo, hi in zip(pool.map(lambda k: _range(url, edges[k], edges[k + 1]),
                                                 range(len(edges) - 1)), edges, edges[1:]):
                    if len(body) != hi - lo:
                        raise RuntimeError(f"{url}: short answer")
                    out.write(body)
    tmp.replace(dest)
    record(dest, url, note=f"only {sorted(wanted)}")
    return dest
