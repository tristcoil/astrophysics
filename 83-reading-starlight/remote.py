"""HTTP plumbing: retries, resumable parallel range downloads, checksums, the manifest.

SDSS's Science Archive Server gives one connection a few hundred kB/s. Large files
are therefore fetched as fixed-size pieces over a handful of connections; finished
pieces are kept on disk, so an interrupted download resumes where it stopped, and
the assembled file is checked against SDSS's own SHA-1 sum.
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


def download(url: str, dest: Path, *, sha1: str | None = None, connections: int = 6,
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
    if sha1 is not None:
        got = file_hash(tmp, "sha1")
        if got != sha1:
            tmp.unlink()
            shutil.rmtree(parts)
            raise RuntimeError(f"{dest.name}: SHA-1 {got} does not match SDSS's {sha1}")
        extra["sdss_sha1"] = sha1
    tmp.replace(dest)
    shutil.rmtree(parts)
    record(dest, url, remote_last_modified=info["last_modified"], **extra)
    return dest
