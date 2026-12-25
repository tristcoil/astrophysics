"""HTTP plumbing: resumable downloads, byte ranges, remote FITS maps, the manifest.

Adapted from J8 (78-first-galaxies/remote.py). Large files are fetched in chunks with
``Range`` requests into ``<name>.part`` and continue where they stopped. For plain
(uncompressed) FITS mosaics only the image rows that hold a galaxy are read, many at a
time, with multi-range requests.
"""

from __future__ import annotations

import bisect
import fcntl
import hashlib
import http.client
import json
import re
import sys
import threading
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # works under python -I too

import config as C  # noqa: E402

BLOCK = 2880


# --- Manifest --------------------------------------------------------------------------

def now_utc() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def load_manifest() -> dict:
    return json.loads(C.MANIFEST_PATH.read_text()) if C.MANIFEST_PATH.exists() else {}


def save_manifest(entries: dict) -> None:
    """Merge entries into data/manifest.json. A lock keeps two fetchers from losing
    each other's entries."""
    lock = C.MANIFEST_PATH.with_suffix(".lock")
    with open(lock, "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        merged = load_manifest()
        merged.update(entries)
        tmp = C.MANIFEST_PATH.with_suffix(".json.part")
        tmp.write_text(json.dumps(merged, indent=1, sort_keys=True))
        tmp.replace(C.MANIFEST_PATH)


def record(dest: Path, url: str, **extra) -> dict:
    key = str(dest.relative_to(C.DATA_DIR))
    entry = {"url": url, "bytes": dest.stat().st_size, "sha256": sha256(dest),
             "retrieved_utc": extra.pop("retrieved_utc", now_utc()), **extra}
    save_manifest({key: entry})
    return entry


# --- HTTP -------------------------------------------------------------------------------

def _request(url: str, headers: dict | None = None, method: str = "GET"):
    return urllib.request.Request(url, headers={"User-Agent": C.USER_AGENT, **(headers or {})},
                                  method=method)


def http_get(url: str, *, headers: dict | None = None, retries: int = 8,
             timeout: float = 120.0, want_headers: bool = False, max_bytes: int | None = None):
    """GET with retries on transient failures (DNS, resets, timeouts, 5xx, 429).

    ``max_bytes`` guards range requests: a server that ignores the range answers 200
    with the whole (tens of GB) file, so the size is checked before and while reading.
    """
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(_request(url, headers), timeout=timeout) as r:
                if max_bytes is not None:
                    n = r.headers.get("Content-Length")
                    if n is not None and int(n) > max_bytes:
                        raise RuntimeError(f"{url}: server offered {int(n)} bytes, cap {max_bytes} "
                                           f"(status {r.status}): range request not honoured")
                    body = r.read(max_bytes + 1)
                    if len(body) > max_bytes:
                        raise RuntimeError(f"{url}: body exceeds the {max_bytes}-byte cap")
                else:
                    body = r.read()
                return (body, dict(r.headers), r.status) if want_headers else body
        except (urllib.error.URLError, TimeoutError, ConnectionError,
                http.client.HTTPException) as err:
            if isinstance(err, urllib.error.HTTPError) and err.code in (400, 401, 403, 404, 416):
                raise
            if attempt == retries - 1:
                raise
            print(f"    retry {attempt + 1}: {err!r}", flush=True)
            time.sleep(min(60, 3 + 6 * attempt))
    raise RuntimeError("unreachable")


def head(url: str) -> dict:
    """Size, Last-Modified and ETag of a remote file."""
    for attempt in range(6):
        try:
            with urllib.request.urlopen(_request(url, method="HEAD"), timeout=60) as r:
                h = {k.lower(): v for k, v in r.headers.items()}
                return {"size": int(h.get("content-length", -1)),
                        "last_modified": h.get("last-modified", ""),
                        "etag": h.get("etag", "").strip('"'),
                        "accept_ranges": h.get("accept-ranges", "")}
        except (urllib.error.URLError, TimeoutError, ConnectionError) as err:
            if isinstance(err, urllib.error.HTTPError) and err.code in (403, 404):
                raise
            if attempt == 5:
                raise
            time.sleep(3 + 6 * attempt)
    raise RuntimeError("unreachable")


def download(url: str, dest: Path, *, streams: int = 1, chunk: int = 4 << 20,
             force: bool = False, **extra) -> Path:
    """Fetch a whole file in chunks, on ``streams`` connections, resuming a partial one.

    Finished chunks are listed in ``<name>.part.json``, so a stopped download loses at
    most the chunks in flight. ``If-Range`` ties every chunk to the same remote version.
    Servers without range support get a single plain request.
    """
    if dest.exists() and not force:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    try:
        info = head(url)
    except (urllib.error.URLError, TimeoutError):
        info = {"size": -1, "accept_ranges": "", "etag": "", "last_modified": ""}
    part = dest.with_name(dest.name + ".part")
    state_path = dest.with_name(dest.name + ".part.json")
    size = info["size"]
    if size <= 0 or "bytes" not in info["accept_ranges"]:
        part.write_bytes(http_get(url, timeout=600))
    else:
        state = json.loads(state_path.read_text()) if state_path.exists() else {}
        if not part.exists() or (state.get("size"), state.get("etag"), state.get("chunk")) != (
                size, info["etag"], chunk):
            state = {"size": size, "etag": info["etag"], "chunk": chunk, "done": []}
            with open(part, "wb") as f:
                f.truncate(size)
        n_chunks = (size + chunk - 1) // chunk
        todo = [i for i in range(n_chunks) if i not in set(state["done"])]
        lock, t0, seen = threading.Lock(), time.time(), {"bytes": 0, "last": time.time()}

        def fetch_chunk(i: int) -> None:
            a, b = i * chunk, min((i + 1) * chunk, size)
            body = get_range(url, a, b, info["etag"] or None)
            with lock:
                with open(part, "r+b") as f:
                    f.seek(a)
                    f.write(body)
                state["done"].append(i)
                state_path.write_text(json.dumps(state))
                seen["bytes"] += b - a
                if time.time() - seen["last"] > 60 or len(state["done"]) == n_chunks:
                    seen["last"] = time.time()
                    print(f"    {dest.name}: {len(state['done']) * chunk / 1e6:7.0f}/"
                          f"{size / 1e6:.0f} MB "
                          f"({seen['bytes'] / (time.time() - t0) / 1e6:.2f} MB/s)", flush=True)

        with ThreadPoolExecutor(max_workers=streams) as pool:
            jobs = [pool.submit(fetch_chunk, i) for i in todo]
            try:
                for job in as_completed(jobs):
                    job.result()
            except BaseException:
                pool.shutdown(wait=False, cancel_futures=True)
                raise
        if part.stat().st_size != size:
            raise RuntimeError(f"{part} has the wrong size")
    part.replace(dest)
    state_path.unlink(missing_ok=True)
    record(dest, url, last_modified=info["last_modified"], etag=info["etag"], **extra)
    return dest


def get_range(url: str, start: int, stop: int, etag: str | None = None) -> bytes:
    """Bytes [start, stop) of a remote file; raises if the server ignores the range."""
    hdr = {"Range": f"bytes={start}-{stop - 1}"}
    if etag:
        hdr["If-Range"] = f'"{etag}"'
    body, _, status = http_get(url, headers=hdr, want_headers=True,
                               max_bytes=(stop - start) + 65536)
    if status != 206 or len(body) != stop - start:
        raise RuntimeError(f"bad range answer {status}, {len(body)} bytes: {url}")
    return body


def get_multirange(url: str, ranges: list[tuple[int, int]], etag: str | None = None,
                   max_per_request: int = 150) -> list[bytes]:
    """Many [start, stop) pieces of a remote file, in the order asked.

    Apache answers a request with more than ~20 overlapping or unsorted ranges with the
    *whole file*, so the pieces are sorted and touching ones merged before asking, and
    each requested piece is cut back out of the returned parts.
    """
    want = [(int(a), int(b)) for a, b in ranges]
    merged: list[list[int]] = []
    for a, b in sorted(set(want)):
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    got: list[tuple[int, bytes]] = []
    for i in range(0, len(merged), max_per_request):
        chunk = [tuple(m) for m in merged[i:i + max_per_request]]
        hdr = {"Range": "bytes=" + ",".join(f"{a}-{b - 1}" for a, b in chunk)}
        if etag:
            hdr["If-Range"] = f'"{etag}"'
        cap = sum(b - a for a, b in chunk) + 512 * len(chunk) + 65536
        body, h, status = http_get(url, headers=hdr, want_headers=True, max_bytes=cap)
        if status != 206:
            raise RuntimeError(f"server answered {status} to a multi-range request")
        h = {k.lower(): v for k, v in h.items()}
        ctype = h.get("content-type", "")
        if ctype.startswith("multipart/byteranges"):
            boundary = re.search(r"boundary=([^;]+)", ctype).group(1).strip('"').encode()
            pos = 0
            while True:                      # walk part by part (data may contain anything)
                pos = body.find(b"--" + boundary, pos)
                if pos < 0:
                    break
                pos += 2 + len(boundary)
                if body[pos:pos + 2] == b"--":
                    break
                head_end = body.find(b"\r\n\r\n", pos)
                m = re.search(rb"(?i)content-range:\s*bytes\s+(\d+)-(\d+)/", body[pos:head_end])
                a, b = int(m.group(1)), int(m.group(2)) + 1
                data = body[head_end + 4: head_end + 4 + (b - a)]
                if len(data) != b - a:
                    raise RuntimeError("truncated multipart piece")
                got.append((a, data))
                pos = head_end + 4 + (b - a)
        else:
            m = re.search(r"bytes\s+(\d+)-(\d+)/", h.get("content-range", ""))
            got.append((int(m.group(1)), body))
    got.sort(key=lambda p: p[0])
    starts = [p[0] for p in got]
    out: list[bytes] = []
    for a, b in want:
        k = bisect.bisect_right(starts, a) - 1
        while k >= 0:
            pa, pdata = got[k]
            if a - pa + (b - a) <= len(pdata):
                out.append(pdata[a - pa: a - pa + (b - a)])
                break
            k -= 1
        else:
            raise RuntimeError(f"range {a}-{b} missing from the multipart answer")
    return out


# --- Remote FITS structure -----------------------------------------------------------------

def _parse_cards(raw: bytes) -> tuple[dict, list[str], int]:
    cards = [raw[i:i + 80].decode("ascii", "replace") for i in range(0, len(raw), 80)]
    end = next((i for i, c in enumerate(cards) if c.startswith("END") and c[3:].strip() == ""),
               None)
    if end is None:
        return {}, cards, -1
    kv = {}
    for c in cards[:end]:
        if c[8:10] == "= ":
            val = c[10:]
            if val.lstrip().startswith("'"):
                m = re.match(r"\s*'((?:[^']|'')*)'", val)
                kv[c[:8].strip()] = m.group(1).replace("''", "'").rstrip() if m else val.strip()
            else:
                kv[c[:8].strip()] = val.split("/")[0].strip()
    return kv, cards[:end], end


def map_fits(url: str, etag: str | None = None, max_hdus: int = 16) -> list[dict]:
    """Walk a remote FITS file header by header; return each HDU's byte layout."""
    info = head(url)
    size, hdus, pos = info["size"], [], 0
    while pos < size and len(hdus) < max_hdus:
        raw = b""
        while True:
            raw += get_range(url, pos + len(raw), min(pos + len(raw) + 10 * BLOCK, size),
                             etag or info["etag"] or None)
            kv, cards, end = _parse_cards(raw)
            if end >= 0:
                break
        hlen = ((end + 1) * 80 + BLOCK - 1) // BLOCK * BLOCK
        naxis = int(kv.get("NAXIS", 0))
        nelem = 1 if naxis else 0
        for i in range(1, naxis + 1):
            nelem *= int(kv[f"NAXIS{i}"])
        nbytes = abs(int(kv.get("BITPIX", 8))) // 8 * nelem + int(kv.get("PCOUNT", 0) or 0)
        hdus.append({"index": len(hdus), "extname": kv.get("EXTNAME", "PRIMARY").strip(),
                     "data_start": pos + hlen, "data_bytes": nbytes,
                     "naxis": [int(kv[f"NAXIS{i}"]) for i in range(1, naxis + 1)],
                     "bitpix": int(kv.get("BITPIX", 8)), "header_cards": cards})
        pos += hlen + (nbytes + BLOCK - 1) // BLOCK * BLOCK
    return hdus
