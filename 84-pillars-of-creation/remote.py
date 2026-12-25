"""Fetch only the parts of big archive files that we need.

A calibrated JWST exposure is 118 MB, but the image and its quality flags are 34 MB of that; a WFC3
exposure is 169 MB and we need 101 MB. FITS files are a chain of header + data blocks, so the wanted
blocks can be read one by one with HTTP byte ranges and written out as a smaller, still valid FITS file.

The files come from the Space Telescope Science Institute's public bucket on Amazon S3 (no account
needed); MAST's own download service answers the same byte-range requests and is used as a fallback.
"""

from __future__ import annotations

import fcntl
import hashlib
import json
import threading
import time
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
from astropy.io import fits

S3 = "https://stpubdata.s3.us-east-1.amazonaws.com/"
MAST = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:"
BLOCK = 2880
AGENT = "python-urllib (atlas project; byte-range reader)"
_lock = threading.Lock()


def mirrors(key: str) -> list[str]:
    """The S3 address of a file, then MAST's own service (or a full address, used as it is)."""
    if key.startswith("http"):
        return [key, key]
    mission = "HST" if key.startswith("hst/") else "JWST"
    return [S3 + key, f"{MAST}{mission}/product/{key.rsplit('/', 1)[-1]}"]


def get(url: str, start: int | None = None, stop: int | None = None, timeout: float = 90.0) -> bytes:
    """Bytes start..stop-1 of a URL (the whole file without a range)."""
    head = {"User-Agent": AGENT}
    if start is not None:
        head["Range"] = f"bytes={start}-{stop - 1}"
    with urllib.request.urlopen(urllib.request.Request(url, headers=head), timeout=timeout) as r:
        if start is not None and r.status != 206:
            raise OSError(f"no partial content from {url} (status {r.status})")
        return r.read()


def read_range(key: str, start: int, stop: int, tries: int = 8, chunk: int = 8_388_608) -> bytes:
    """A byte range in chunks, retrying each chunk and alternating between the two mirrors."""
    out = bytearray()
    for a in range(start, stop, chunk):
        b = min(a + chunk, stop)
        for i in range(tries):
            url = mirrors(key)[1 if i % 3 == 2 else 0]
            try:
                part = get(url, a, b)
                if len(part) != b - a:
                    raise OSError(f"short read: {len(part)} of {b - a} bytes")
                out += part
                break
            except (OSError, urllib.error.URLError, TimeoutError) as e:
                if i == tries - 1:
                    raise OSError(f"{key} bytes {a}-{b}: {e}") from e
                time.sleep(min(30.0, 1.5 * 2**i))
    return bytes(out)


def size_of(key: str) -> int:
    for i in range(6):
        try:
            req = urllib.request.Request(mirrors(key)[0], method="HEAD", headers={"User-Agent": AGENT})
            with urllib.request.urlopen(req, timeout=60) as r:
                return int(r.headers["Content-Length"])
        except (OSError, urllib.error.URLError) as e:
            err = e
            time.sleep(1.5 * 2**i)
    raise OSError(f"{key}: {err}")


def _header_end(raw: bytes) -> int | None:
    """Length of the FITS header at the start of `raw`, or None if its END card is not there yet."""
    for j in range(len(raw) // BLOCK):
        block = raw[j * BLOCK:(j + 1) * BLOCK]
        if any(block[i:i + 80] == b"END" + b" " * 77 for i in range(0, BLOCK, 80)):
            return (j + 1) * BLOCK
    return None


def data_bytes(h: fits.Header) -> int:
    """Size of the data that follow a header, padded to whole FITS blocks."""
    if h["NAXIS"] == 0:
        return 0
    n = abs(h["BITPIX"]) // 8
    for i in range(h["NAXIS"]):
        n *= h[f"NAXIS{i + 1}"]
    n = n * h.get("GCOUNT", 1) + h.get("PCOUNT", 0)
    return (n + BLOCK - 1) // BLOCK * BLOCK


def hdu_map(key: str, size: int | None = None, stop_after: tuple[str, int] | None = None) -> list[dict]:
    """Name, version and byte positions of every HDU, found by reading headers only."""
    size = size or size_of(key)
    pos, out = 0, []
    while pos < size:
        raw, end = b"", None
        while end is None:
            a = pos + len(raw)
            raw += read_range(key, a, min(a + 16 * BLOCK, size))
            end = _header_end(raw)
        h = fits.Header.fromstring(raw[:end].decode("latin1"))
        n = data_bytes(h)
        out.append(dict(name=h.get("EXTNAME", "PRIMARY").strip().upper(), ver=int(h.get("EXTVER", 1)),
                        start=pos, data=pos + end, stop=pos + end + n, header=raw[:end]))
        pos += end + n
        if stop_after == (out[-1]["name"], out[-1]["ver"]):
            break
    return out


def fetch_hdus(key: str, dest: Path, keep) -> dict:
    """Write the HDUs for which keep(name, ver) is true to `dest`, as one valid FITS file."""
    size = size_of(key)
    blocks = [b for b in hdu_map(key, size) if keep(b["name"], b["ver"])]
    part = dest.with_suffix(".part")
    with open(part, "wb") as f:
        for b in blocks:
            f.write(b["header"])
            if b["stop"] > b["data"]:
                f.write(read_range(key, b["data"], b["stop"]))
    with fits.open(part, checksum=False) as h:         # it must open, with every HDU present
        assert len(h) == len(blocks), (key, len(h), len(blocks))
    part.rename(dest)
    return dict(url=mirrors(key)[0], archive_bytes=size, hdus=[f"{b['name']},{b['ver']}" for b in blocks])


def fetch_rows(key: str, dest: Path, name: str, row0: int, row1: int) -> dict:
    """Rows row0..row1-1 of one big image, as a FITS file whose header still points at the right sky."""
    size = size_of(key)
    b = next(b for b in hdu_map(key, size, stop_after=(name, 1)) if b["name"] == name)
    h = fits.Header.fromstring(b["header"].decode("latin1"))
    row = abs(h["BITPIX"]) // 8 * h["NAXIS1"]
    row0, row1 = max(0, row0), min(h["NAXIS2"], row1)
    raw = read_range(key, b["data"] + row0 * row, b["data"] + row1 * row)
    a = np.frombuffer(raw, dtype={-32: ">f4", -64: ">f8"}[h["BITPIX"]]).reshape(row1 - row0, h["NAXIS1"])
    h["CRPIX2"] -= row0
    for k in ("XTENSION", "PCOUNT", "GCOUNT"):
        h.remove(k, ignore_missing=True)
    h["ROW0"] = (row0, "first row of the archive image kept here")
    part = dest.with_suffix(".part")
    fits.PrimaryHDU(a, h).writeto(part, overwrite=True, output_verify="silentfix")
    part.rename(dest)
    return dict(url=mirrors(key)[0], archive_bytes=size, hdus=f"{name} rows {row0}-{row1 - 1}")


def fetch_whole(key: str, dest: Path) -> dict:
    size = size_of(key)
    part = dest.with_suffix(".part")
    part.write_bytes(read_range(key, 0, size))
    part.rename(dest)
    return dict(url=mirrors(key)[0], archive_bytes=size, hdus="all")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while b := f.read(1 << 22):
            h.update(b)
    return h.hexdigest()


class Manifest:
    """data/manifest.json: where every file came from, when, and its SHA-256.

    Every update re-reads the file under a lock, so several downloads can run side by side.
    """

    def __init__(self, path: Path):
        self.path = path

    def read(self) -> dict:
        return json.loads(self.path.read_text()) if self.path.exists() else {}

    def add(self, dest: Path, root: Path, **info) -> None:
        entry = dict(info, bytes=dest.stat().st_size, sha256=sha256(dest),
                     fetched=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(dest.stat().st_mtime)))
        with _lock, open(self.path.with_suffix(".lock"), "w") as lk:
            fcntl.flock(lk, fcntl.LOCK_EX)
            d = self.read()
            d[str(dest.relative_to(root))] = entry
            tmp = self.path.with_suffix(".tmp")
            tmp.write_text(json.dumps(d, indent=1, sort_keys=True))
            tmp.rename(self.path)
