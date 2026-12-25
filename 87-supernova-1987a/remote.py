"""Fetch only the parts of big archive files that we need.

A calibrated WFPC2 exposure is 26 MB, but the one chip that holds the supernova, with its quality flags, is
4 MB of that; of a 150 MB Webb data cube we need the few MB around one spectral line. FITS files are a chain
of header + data blocks, so the wanted blocks can be read one by one with HTTP byte ranges and written out as
a smaller, still valid FITS file.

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


def listing(prefix: str) -> list[tuple[str, int]]:
    """Every file of the public bucket whose name starts with `prefix`, with its size in bytes."""
    import re
    import urllib.parse
    out, token = [], None
    while True:
        q = {"list-type": 2, "prefix": prefix} | ({"continuation-token": token} if token else {})
        for i in range(6):
            try:
                t = get(S3 + "?" + urllib.parse.urlencode(q)).decode()
                break
            except (OSError, urllib.error.URLError) as e:
                if i == 5:
                    raise OSError(f"listing {prefix}: {e}") from e
                time.sleep(1.5 * 2**i)
        out += [(k, int(s)) for k, s in re.findall(r"<Key>(.*?)</Key>.*?<Size>(\d+)</Size>", t)]
        m = re.search(r"<NextContinuationToken>(.*?)</NextContinuationToken>", t)
        if not m:
            return out
        token = m.group(1)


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


def fetch_cut(key: str, dest: Path, ver: int, xs: tuple[int, int], ys: tuple[int, int], tables=("D2IMARR", "WCSDVARR")) -> dict:
    """A rectangle of one chip (image + quality flags) of a full-frame exposure, with the header untouched.

    The full rows ys[0]..ys[1]-1 are read (FITS stores images row by row) and cut to the columns xs. The header
    keeps describing the whole chip, because its distortion tables do; X0 and Y0 say where the cut begins.
    """
    size = size_of(key)
    out = []
    for b in hdu_map(key, size):
        h = fits.Header.fromstring(b["header"].decode("latin1"))
        if b["name"] == "PRIMARY":
            out.append((b["header"], b""))
        elif b["name"] in tables:
            out.append((b["header"], read_range(key, b["data"], b["stop"])))
        elif b["name"] in ("SCI", "DQ") and b["ver"] == ver:
            n = abs(h["BITPIX"]) // 8
            nx = h["NAXIS1"]
            raw = read_range(key, b["data"] + ys[0] * nx * n, b["data"] + ys[1] * nx * n)
            a = np.frombuffer(raw, dtype=f">{'f' if h['BITPIX'] < 0 else 'i'}{n}").reshape(ys[1] - ys[0], nx)[:, xs[0]:xs[1]]
            h["NAXIS1"], h["NAXIS2"] = a.shape[1], a.shape[0]
            h["X0"], h["Y0"] = (xs[0], "first column of the chip kept here"), (ys[0], "first row of the chip kept here")
            body = a.tobytes()
            out.append((h.tostring(padding=True).encode("latin1"), body + b"\0" * (-len(body) % BLOCK)))
    part = dest.with_suffix(".part")
    with open(part, "wb") as f:
        for head, body in out:
            f.write(head)
            f.write(body)
    with fits.open(part, checksum=False) as h:
        assert len(h) == len(out) and h["SCI", ver].data.shape == (ys[1] - ys[0], xs[1] - xs[0]), key
    part.rename(dest)
    return dict(url=mirrors(key)[0], archive_bytes=size, hdus=f"SCI,{ver} and DQ,{ver} rows {ys[0]}-{ys[1] - 1}, columns {xs[0]}-{xs[1] - 1}")


def fetch_planes(key: str, dest: Path, windows: list[tuple[float, float]], names=("SCI", "ERR", "DQ", "WMAP")) -> dict:
    """Wavelength windows (micron) of a spectral image cube, one small cube per window and extension.

    In a cube file one image follows the other in order of wavelength, so a window is one block of bytes. The
    kept headers still map planes to wavelengths (CRPIX3 is shifted) and pixels to the sky.
    """
    size = size_of(key)
    out, taken = [], []
    for b in hdu_map(key, size):
        h = fits.Header.fromstring(b["header"].decode("latin1"))
        if b["name"] == "PRIMARY":
            out.append((b["header"], b""))
        elif b["name"] in names:
            if b["name"] == "SCI":
                first = h
            n = abs(h["BITPIX"]) // 8
            plane = h["NAXIS1"] * h["NAXIS2"] * n
            for k, (lo, hi) in enumerate(windows):
                p = [(v - first["CRVAL3"]) / first["CDELT3"] + first["CRPIX3"] - 1 for v in (lo, hi)]
                a, z = max(0, int(p[0])), min(h["NAXIS3"], int(p[1]) + 2)
                if z <= a:
                    raise ValueError(f"{key}: window {lo}-{hi} micron is outside the cube")
                g = h.copy()
                g["NAXIS3"], g["EXTVER"] = z - a, k + 1
                if "CRPIX3" in g:
                    g["CRPIX3"] -= a
                body = read_range(key, b["data"] + a * plane, b["data"] + z * plane)
                out.append((g.tostring(padding=True).encode("latin1"), body + b"\0" * (-len(body) % BLOCK)))
                if b["name"] == "SCI":
                    taken.append(f"planes {a}-{z - 1} ({lo}-{hi} micron)")
    part = dest.with_suffix(".part")
    with open(part, "wb") as f:
        for head, body in out:
            f.write(head)
            f.write(body)
    with fits.open(part, checksum=False) as h:
        assert len(h) == len(out) and h["SCI", 1].data.ndim == 3, key
    part.rename(dest)
    return dict(url=mirrors(key)[0], archive_bytes=size, hdus="; ".join(taken))


def fetch_column(key: str, dest: Path, half: float, names=("SCI", "ERR")) -> dict:
    """A square of the sky (`half` arcsec to each side of the cube's reference point) at all wavelengths of a cube."""
    size = size_of(key)
    out, box = [], None
    for b in hdu_map(key, size, stop_after=(names[-1], 1)):
        h = fits.Header.fromstring(b["header"].decode("latin1"))
        if b["name"] == "PRIMARY":
            out.append((b["header"], b""))
        elif b["name"] in names:
            nz, ny, nx = h["NAXIS3"], h["NAXIS2"], h["NAXIS1"]
            if box is None:
                n = half / (h["CDELT2"] * 3600)
                x, y = h["CRPIX1"] - 1, h["CRPIX2"] - 1
                box = (max(0, int(x - n)), min(nx, int(x + n) + 2), max(0, int(y - n)), min(ny, int(y + n) + 2))
            x0, x1, y0, y1 = box
            a = np.frombuffer(read_range(key, b["data"], b["data"] + 4 * nx * ny * nz), dtype=">f4").reshape(nz, ny, nx)[:, y0:y1, x0:x1]
            h["NAXIS1"], h["NAXIS2"] = x1 - x0, y1 - y0
            if "CRPIX1" in h:
                h["CRPIX1"] -= x0
                h["CRPIX2"] -= y0
            body = a.tobytes()
            out.append((h.tostring(padding=True).encode("latin1"), body + b"\0" * (-len(body) % BLOCK)))
    part = dest.with_suffix(".part")
    with open(part, "wb") as f:
        for head, body in out:
            f.write(head)
            f.write(body)
    with fits.open(part, checksum=False) as h:
        assert len(h) == len(out) and h["SCI", 1].data.ndim == 3, key
    part.rename(dest)
    return dict(url=mirrors(key)[0], archive_bytes=size, hdus=f"{', '.join(names)}: columns {box[0]}-{box[1] - 1}, rows {box[2]}-{box[3] - 1}, all wavelengths")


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

    def prune(self, root: Path) -> None:
        """Forget files that are no longer there."""
        with _lock, open(self.path.with_suffix(".lock"), "w") as lk:
            fcntl.flock(lk, fcntl.LOCK_EX)
            d = self.read()
            if any(not (root / k).exists() for k in d):
                self.path.write_text(json.dumps({k: v for k, v in d.items() if (root / k).exists()}, indent=1, sort_keys=True))
