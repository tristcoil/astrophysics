"""HTTP plumbing: retries, byte ranges, multi-range reads, remote FITS maps, the manifest.

The JADES DR5 files are large (catalogues 3-6 GB, mosaics 38 GB each) but plain,
uncompressed FITS. FITS is a sequence of 2880-byte blocks, so a header can be read
by range, the byte offset of every extension computed, and only the extensions or
image rows we need fetched. A multi-range request (``Range: bytes=a-b,c-d,...``)
returns many small pieces in one ``multipart/byteranges`` response, which makes a
cutout of a few hundred image rows a single request.
"""

from __future__ import annotations

import hashlib
import json
import bisect
import re
import sys
import time
import urllib.error
import urllib.request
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
    """Merge entries into data/manifest.json (atomic replace)."""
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
    hdr = {"User-Agent": C.USER_AGENT, **(headers or {})}
    return urllib.request.Request(url, headers=hdr, method=method)


def http_get(url: str, *, headers: dict | None = None, retries: int = 6,
             timeout: float = 300.0, want_headers: bool = False, max_bytes: int | None = None):
    """GET with retries on the transient failures this machine sees (DNS, resets, 5xx).

    ``max_bytes`` guards range requests: a server that ignores (or refuses) the ranges
    answers 200 with the whole file - 38 GB for a DR5 mosaic - so the body is checked
    against the cap before, and while, it is read.
    """
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(_request(url, headers), timeout=timeout) as r:
                if max_bytes is not None:
                    n = r.headers.get("Content-Length")
                    if n is not None and int(n) > max_bytes:
                        raise RuntimeError(f"{url}: server offered {int(n)} bytes, cap {max_bytes} "
                                           f"(status {r.status}) - range request not honoured")
                    body = r.read(max_bytes + 1)
                    if len(body) > max_bytes:
                        raise RuntimeError(f"{url}: body exceeds the {max_bytes}-byte cap")
                else:
                    body = r.read()
                return (body, dict(r.headers), r.status) if want_headers else body
        except (urllib.error.URLError, TimeoutError, ConnectionError) as err:
            if isinstance(err, urllib.error.HTTPError) and err.code in (400, 401, 403, 404, 416):
                raise
            if attempt == retries - 1:
                raise
            print(f"    retrying ({attempt + 1}) after {err!r}", flush=True)
            time.sleep(2 + 5 * attempt)
    raise RuntimeError("unreachable")


def head(url: str) -> dict:
    """Size, Last-Modified and ETag of a remote file."""
    for attempt in range(6):
        try:
            with urllib.request.urlopen(_request(url, method="HEAD"), timeout=120) as r:
                h = dict(r.headers)
                return {"size": int(h.get("Content-Length", -1)),
                        "last_modified": h.get("Last-Modified", ""),
                        "etag": h.get("ETag", "").strip('"'),
                        "accept_ranges": h.get("Accept-Ranges", "")}
        except (urllib.error.URLError, TimeoutError, ConnectionError) as err:
            if isinstance(err, urllib.error.HTTPError) and err.code in (403, 404):
                raise
            if attempt == 5:
                raise
            time.sleep(2 + 5 * attempt)
    raise RuntimeError("unreachable")


def get_range(url: str, start: int, stop: int, etag: str | None = None) -> bytes:
    """Bytes [start, stop) of a remote file. Raises if the server ignores the range or
    the file changed (ETag mismatch turns If-Range into a full 200 response)."""
    hdr = {"Range": f"bytes={start}-{stop - 1}"}
    if etag:
        hdr["If-Range"] = f'"{etag}"'
    body, h, status = http_get(url, headers=hdr, want_headers=True,
                               max_bytes=(stop - start) + 65536)
    if status != 206:
        raise RuntimeError(f"server answered {status} to a range request for {url} "
                           "(file changed or ranges unsupported)")
    if len(body) != stop - start:
        raise RuntimeError(f"short range read: {len(body)} of {stop - start} bytes")
    return body


def get_multirange(url: str, ranges: list[tuple[int, int]], etag: str | None = None,
                   max_per_request: int = 150) -> list[bytes]:
    """Many [start, stop) pieces of a remote file, in the order asked, via multipart/byteranges.

    Apache answers a request with more than 20 overlapping or out-of-order ranges
    (MaxRangeOverlaps / MaxRangeReversals) with the *whole file*, so the pieces are
    sorted and overlapping or touching ones merged before asking; each requested piece
    is then cut back out of the returned parts. The server may also merge parts itself
    or answer a single range with a plain 206; the cutting-out handles both.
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
        spec = ",".join(f"{a}-{b - 1}" for a, b in chunk)
        hdr = {"Range": f"bytes={spec}"}
        if etag:
            hdr["If-Range"] = f'"{etag}"'
        cap = sum(b - a for a, b in chunk) + 512 * len(chunk) + 65536
        body, h, status = http_get(url, headers=hdr, want_headers=True, max_bytes=cap)
        if status != 206:
            raise RuntimeError(f"server answered {status} to a multi-range request")
        ctype = h.get("Content-Type", "")
        parts: list[tuple[int, bytes]] = []
        if ctype.startswith("multipart/byteranges"):
            boundary = re.search(r"boundary=([^;]+)", ctype).group(1).strip('"').encode()
            for seg in body.split(b"--" + boundary):
                if not seg.strip() or seg.strip() == b"--":
                    continue
                head_end = seg.find(b"\r\n\r\n")
                if head_end < 0:
                    continue
                heads = seg[:head_end].decode("latin-1")
                m = re.search(r"(?i)content-range:\s*bytes\s+(\d+)-(\d+)/", heads)
                if not m:
                    continue
                a, b = int(m.group(1)), int(m.group(2)) + 1
                data = seg[head_end + 4: head_end + 4 + (b - a)]
                if len(data) != b - a:
                    raise RuntimeError("truncated multipart piece")
                parts.append((a, data))
        else:
            m = re.search(r"bytes\s+(\d+)-(\d+)/", h.get("Content-Range", ""))
            if not m:
                raise RuntimeError("no Content-Range in a 206 answer")
            parts.append((int(m.group(1)), body))
        got.extend(parts)
    got.sort(key=lambda p: p[0])
    starts = [p[0] for p in got]
    out: list[bytes] = []
    for a, b in want:
        k = bisect.bisect_right(starts, a) - 1
        while k >= 0:
            pa, pdata = got[k]
            if pa <= a and a - pa + (b - a) <= len(pdata):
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
            key = c[:8].strip()
            val = c[10:]
            if val.lstrip().startswith("'"):
                m = re.match(r"\s*'((?:[^']|'')*)'", val)
                kv[key] = m.group(1).replace("''", "'").rstrip() if m else val.strip()
            else:
                kv[key] = val.split("/")[0].strip()
    return kv, cards[:end], end


def map_fits(url: str, etag: str | None = None, max_hdus: int = 64) -> list[dict]:
    """Walk a remote FITS file header by header; return each HDU's byte layout."""
    info = head(url)
    size = info["size"]
    hdus, pos = [], 0
    while pos < size and len(hdus) < max_hdus:
        raw = b""
        while True:
            raw += get_range(url, pos + len(raw), min(pos + len(raw) + 10 * BLOCK, size),
                             etag or info["etag"])
            kv, cards, end = _parse_cards(raw)
            if end >= 0:
                break
        hlen = ((end + 1) * 80 + BLOCK - 1) // BLOCK * BLOCK
        naxis = int(kv.get("NAXIS", 0))
        nelem = 0
        if naxis:
            nelem = 1
            for i in range(1, naxis + 1):
                nelem *= int(kv[f"NAXIS{i}"])
        nbytes = abs(int(kv.get("BITPIX", 8))) // 8 * nelem + int(kv.get("PCOUNT", 0) or 0)
        dlen = (nbytes + BLOCK - 1) // BLOCK * BLOCK
        hdus.append({"index": len(hdus), "extname": kv.get("EXTNAME", "PRIMARY").strip(),
                     "header_start": pos, "header_bytes": hlen, "data_start": pos + hlen,
                     "data_bytes": nbytes, "data_padded": dlen,
                     "naxis": [int(kv[f"NAXIS{i}"]) for i in range(1, naxis + 1)],
                     "bitpix": int(kv.get("BITPIX", 8)),
                     "header_cards": cards})
        pos += hlen + dlen
    return hdus


def minimal_primary() -> bytes:
    cards = ["SIMPLE  =                    T / conforms to FITS standard",
             "BITPIX  =                    8 / array data type",
             "NAXIS   =                    0 / number of array dimensions",
             "EXTEND  =                    T",
             "COMMENT   Extension copied byte for byte from a larger remote file;",
             "COMMENT   see data/manifest.json for its URL and byte range.",
             "END"]
    raw = "".join(c.ljust(80) for c in cards).encode("ascii")
    return raw + b" " * (BLOCK - len(raw))


def fetch_extension(url: str, hdu: dict, dest: Path, etag: str,
                    chunk: int = 32 << 20) -> Path:
    """Copy one FITS extension (header + data) into a standalone FITS file.

    Resumable: a partial ``dest.part`` is continued from where it stopped.
    """
    start = hdu["header_start"]
    stop = hdu["data_start"] + hdu["data_padded"]
    total = stop - start
    part = dest.with_suffix(dest.suffix + ".part")
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not part.exists():
        part.write_bytes(minimal_primary())
    have = part.stat().st_size - BLOCK
    t0, got0 = time.time(), have
    with open(part, "ab") as f:
        while have < total:
            n = min(chunk, total - have)
            f.write(get_range(url, start + have, start + have + n, etag))
            f.flush()
            have += n
            rate = (have - got0) / max(time.time() - t0, 1e-3) / 1e6
            print(f"    {dest.name}: {have / 1e6:8.1f} / {total / 1e6:.1f} MB "
                  f"({rate:.1f} MB/s)", flush=True)
    part.replace(dest)
    return dest
