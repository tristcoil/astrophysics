"""HTTP plumbing: rate-limited GETs, byte ranges, a file object for h5py, and
resumable parallel downloads.

Zenodo serves every file with HTTP byte ranges and allows about 133 requests
a minute per client (its X-RateLimit headers say so). Three tools here:

* ``get(url, byte_range)``: one GET, rate-limited, retried with back-off
  (honouring HTTP 429 Retry-After).
* ``RemoteFile``: a read-only, block-cached file object over byte ranges.
  h5py opens it like a local file, so we can walk a remote HDF5 file's
  metadata and learn where a dataset's bytes sit without downloading the file.
* ``download(url, dest, size, md5)``: a big file assembled in place from
  parallel ranges, resumable after any interruption, verified by MD5.
"""

from __future__ import annotations

import hashlib
import io
import os
import threading
import time
import urllib.error
import urllib.request
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import config as cfg


class RateLimiter:
    """At most ``per_min`` requests in any sliding 60-second window (thread-safe)."""

    def __init__(self, per_min: int):
        self.per_min = per_min
        self.times: deque[float] = deque()
        self.lock = threading.Lock()

    def wait(self) -> None:
        while True:
            with self.lock:
                now = time.monotonic()
                while self.times and now - self.times[0] > 60.0:
                    self.times.popleft()
                if len(self.times) < self.per_min:
                    self.times.append(now)
                    return
                delay = 60.0 - (now - self.times[0]) + 0.05
            time.sleep(max(delay, 0.05))


ZENODO_LIMIT = RateLimiter(cfg.ZENODO_MAX_PER_MIN)
STATS = {"requests": 0, "bytes": 0}
_stats_lock = threading.Lock()


def get(url: str, byte_range: tuple[int, int] | None = None, *, timeout: int = 300,
        retries: int = 8) -> bytes:
    """GET a URL (optionally bytes a..b inclusive) with retries."""
    headers = {"User-Agent": cfg.USER_AGENT}
    if byte_range is not None:
        headers["Range"] = f"bytes={byte_range[0]}-{byte_range[1]}"
    want = None if byte_range is None else byte_range[1] - byte_range[0] + 1
    for attempt in range(retries):
        if "zenodo.org" in url:
            ZENODO_LIMIT.wait()
        try:
            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                if byte_range is not None and r.status != 206:
                    raise ConnectionError(f"server ignored the byte range (HTTP {r.status})")
                data = r.read()
            if want is not None and len(data) != want:
                raise ConnectionError(f"short read: {len(data)} of {want} bytes")
            with _stats_lock:
                STATS["requests"] += 1
                STATS["bytes"] += len(data)
            return data
        except urllib.error.HTTPError as err:
            if err.code == 429:
                wait = float(err.headers.get("Retry-After", 30) or 30)
                print(f"    rate limited; waiting {wait:.0f} s", flush=True)
                time.sleep(wait + 1)
                continue
            if err.code in (404, 403, 410) or attempt == retries - 1:
                raise
            print(f"    HTTP {err.code} for {url.rsplit('/', 2)[-2][:60]}; retrying", flush=True)
        except (urllib.error.URLError, TimeoutError, ConnectionError, OSError) as err:
            if attempt == retries - 1:
                raise
            print(f"    retrying {url.rsplit('/', 2)[-2][:60]} after {err!r}"[:160], flush=True)
        time.sleep(min(5 * 2 ** attempt, 120))
    raise RuntimeError("unreachable")


class RemoteFile(io.RawIOBase):
    """Seekable, read-only view of a remote file through cached byte-range blocks.

    Small blocks suit HDF5 metadata (scattered reads of a few hundred bytes);
    consecutive missing blocks are fetched in one request.
    """

    def __init__(self, url: str, size: int, block: int = 1 << 18):
        super().__init__()
        self.url, self.size, self.block = url, size, block
        self.pos = 0
        self.cache: dict[int, bytes] = {}

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def tell(self) -> int:
        return self.pos

    def seek(self, off: int, whence: int = 0) -> int:
        self.pos = off if whence == 0 else self.pos + off if whence == 1 else self.size + off
        return self.pos

    def preload(self, start: int, stop: int, threads: int = 3) -> None:
        """Fetch bytes [start, stop) into the block cache with parallel ranges."""
        a0 = (start // self.block) * self.block
        a1 = min(-(-stop // self.block) * self.block, self.size)
        data = get_range_parallel(self.url, a0, a1 - a0, threads=threads)
        for i in range((a1 - a0 + self.block - 1) // self.block):
            self.cache[a0 // self.block + i] = data[i * self.block:(i + 1) * self.block]

    def _fetch(self, b0: int, b1: int) -> None:
        start, end = b0 * self.block, min((b1 + 1) * self.block, self.size) - 1
        data = get(self.url, (start, end))
        for b in range(b0, b1 + 1):
            self.cache[b] = data[(b - b0) * self.block:(b - b0 + 1) * self.block]

    def readinto(self, buf) -> int:
        if self.pos >= self.size:
            return 0
        n = min(len(buf), self.size - self.pos)
        b0, b1 = self.pos // self.block, (self.pos + n - 1) // self.block
        missing = [b for b in range(b0, b1 + 1) if b not in self.cache]
        while missing:
            run = [missing.pop(0)]
            while missing and missing[0] == run[-1] + 1:
                run.append(missing.pop(0))
            self._fetch(run[0], run[-1])
        blob = b"".join(self.cache[b] for b in range(b0, b1 + 1))
        off = self.pos - b0 * self.block
        chunk = blob[off:off + n]
        buf[:len(chunk)] = chunk
        self.pos += len(chunk)
        return len(chunk)


def get_range_parallel(url: str, start: int, length: int, piece: int = 8 << 20,
                       threads: int = 3) -> bytes:
    """Bytes [start, start+length) fetched as parallel pieces."""
    if length <= piece:
        return get(url, (start, start + length - 1))
    edges = list(range(start, start + length, piece)) + [start + length]
    spans = [(a, b - 1) for a, b in zip(edges[:-1], edges[1:])]
    with ThreadPoolExecutor(threads) as pool:
        parts = list(pool.map(lambda s: get(url, s), spans))
    return b"".join(parts)


def md5sum(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 24), b""):
            h.update(block)
    return h.hexdigest()


def download(url: str, dest: Path, size: int, md5: str | None = None,
             threads: int = cfg.DOWNLOAD_THREADS, label: str = "") -> Path:
    """Assemble ``dest`` from parallel byte ranges; resumable; MD5-verified."""
    if dest.exists() and dest.stat().st_size == size:
        return dest
    part = dest.with_name(dest.name + ".part")
    done_path = dest.with_name(dest.name + ".chunks")
    n_chunks = -(-size // cfg.CHUNK_BYTES)
    done: set[int] = set()
    if part.exists() and done_path.exists():
        done = {int(x) for x in done_path.read_text().split()}
    else:
        done_path.unlink(missing_ok=True)
        with open(part, "wb") as f:
            f.truncate(size)
    lock = threading.Lock()
    fd = os.open(part, os.O_RDWR)
    t0, got = time.time(), [0]

    def work(i: int) -> None:
        a = i * cfg.CHUNK_BYTES
        b = min(a + cfg.CHUNK_BYTES, size) - 1
        data = get(url, (a, b))
        os.pwrite(fd, data, a)
        with lock:
            done.add(i)
            got[0] += len(data)
            with open(done_path, "a") as f:
                f.write(f"{i}\n")
            rate = got[0] / max(time.time() - t0, 1e-3) / 1e6
            print(f"    {label or dest.name}: {len(done)}/{n_chunks} pieces "
                  f"({rate:.1f} MB/s)", flush=True)

    todo = [i for i in range(n_chunks) if i not in done]
    try:
        with ThreadPoolExecutor(threads) as pool:
            for _ in pool.map(work, todo):
                pass
    finally:
        os.fsync(fd)
        os.close(fd)
    if md5 is not None:
        got_md5 = md5sum(part)
        if got_md5 != md5:
            part.unlink()
            done_path.unlink(missing_ok=True)
            raise IOError(f"MD5 mismatch for {dest.name}: {got_md5} != {md5}; deleted, rerun")
    part.replace(dest)
    done_path.unlink(missing_ok=True)
    return dest
