"""Download and cache every input of the project, recording provenance.

    python fetch_data.py                    # everything not yet cached (~50 MB)
    python fetch_data.py --group papers     # one group only (core, answer_key, papers)
    python fetch_data.py --refresh-volatile # re-ask CDS Sesame for the galaxy positions

Each file lands in ``data/raw/<path>`` and gets an entry in ``data/manifest.json``: URL,
size, SHA-256 and the UTC retrieval time. Files already present are not downloaded again,
so once the cache is warm the whole project runs offline. Downloads resume after an
interruption (HTTP ranges). Where config.py states the SHA-256 a file must have (Sawala et
al.'s notebook and outputs), a file with any other content is refused.

The arXiv sources are unpacked into ``data/extracted/papers/<key>/`` (text files only) so
that literature.py can find every input number in the text of the paper it comes from.
The Gaia DR4 rows are fetched separately by gaia_dr4.py.
"""

from __future__ import annotations

import argparse
import datetime as dt
import fcntl
import gzip
import hashlib
import io
import json
import re
import sys
import tarfile
import time
from pathlib import Path, PurePosixPath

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


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def now_utc() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


# --- downloading --------------------------------------------------------------------

SESSION = requests.Session()
SESSION.headers["User-Agent"] = cfg.USER_AGENT
# Ask for the bytes as stored: checksums and Range requests need them unmodified.
SESSION.headers["Accept-Encoding"] = "identity"

#: arXiv asks automated clients for no more than one request every 3 seconds.
ARXIV_PAUSE_S = 3.0
_last_arxiv = 0.0


def _polite(url: str) -> None:
    global _last_arxiv
    if "arxiv.org" in url:
        wait = _last_arxiv + ARXIV_PAUSE_S - time.time()
        if wait > 0:
            time.sleep(wait)
        _last_arxiv = time.time()


def download(url: str, dest: Path, *, tries: int = 6, timeout: float = 120.0) -> None:
    """Stream ``url`` to ``dest``, resuming a partial ``.part`` file if present."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    for attempt in range(1, tries + 1):
        have = part.stat().st_size if part.exists() else 0
        headers = {"Range": f"bytes={have}-"} if have else {}
        _polite(url)
        try:
            with SESSION.get(url, headers=headers, stream=True, timeout=timeout,
                             allow_redirects=True) as r:
                if r.status_code == 429 or r.status_code == 503:
                    wait = float(r.headers.get("Retry-After", 30))
                    print(f"    server busy ({r.status_code}); waiting {wait:.0f} s", flush=True)
                    time.sleep(wait + 1)
                    continue
                if r.status_code == 416 and have:  # already complete
                    part.replace(dest)
                    return
                if r.status_code == 404:
                    raise SystemExit(f"404 for {url}: fix the URL (or arXiv version) in config.py")
                if have and r.status_code == 200:  # server ignored the range
                    have = 0
                    part.unlink(missing_ok=True)
                r.raise_for_status()
                total = r.headers.get("Content-Length")
                total = int(total) + have if total else None
                with open(part, "ab" if have else "wb") as f:
                    # raw bytes: never let the client undo a Content-Encoding
                    for chunk in r.raw.stream(1 << 20, decode_content=False):
                        f.write(chunk)
            if total is not None and part.stat().st_size != total:
                raise IOError(f"incomplete: {part.stat().st_size} of {total} bytes")
            part.replace(dest)
            return
        except (requests.RequestException, IOError) as e:
            wait = min(10 * attempt, 60)
            print(f"    attempt {attempt} failed ({type(e).__name__}: {e}); retry in {wait} s",
                  flush=True)
            time.sleep(wait)
    raise RuntimeError(f"could not download {url}")


def fetch_one(entry: dict, manifest: dict) -> Path:
    dest = cfg.RAW_DIR / entry["path"]
    rec = manifest["files"].get(entry["path"])
    want = entry.get("sha256")
    if dest.exists() and rec and rec.get("sha256") == sha256(dest) and \
            (want is None or want == rec["sha256"]):
        return dest
    if not (dest.exists() and want and sha256(dest) == want):
        print(f"  fetching {entry['path']}", flush=True)
        dest.unlink(missing_ok=True)
        download(entry["url"], dest)
    digest = sha256(dest)
    if want and digest != want:
        bad = dest.with_name(dest.name + ".unexpected")
        dest.replace(bad)
        raise SystemExit(f"{entry['path']}: SHA-256 {digest} differs from the pinned {want}; "
                         f"kept as {bad.name} for inspection")
    manifest["files"][entry["path"]] = dict(
        url=entry["url"], bytes=dest.stat().st_size, sha256=digest,
        sha256_pinned=bool(want), group=entry["group"],
        retrieved_utc=(rec or {}).get("retrieved_utc") or now_utc(), note=entry.get("note", ""))
    save_manifest(manifest)
    return dest


# --- CDS Sesame positions -------------------------------------------------------------

def fetch_sesame(manifest: dict, *, refresh: bool = False) -> None:
    """The positions astropy's SkyCoord.from_name would give (Sawala et al. used it)."""
    for name in cfg.SESAME_NAMES:
        rel = f"sesame/{name}.txt"
        dest = cfg.RAW_DIR / rel
        if dest.exists() and rel in manifest["files"] and not refresh:
            continue
        url = cfg.SESAME_URL.format(name=name)
        r = SESSION.get(url, timeout=60, allow_redirects=True)  # CDS redirects to a mirror
        r.raise_for_status()
        if "%J " not in r.text:
            raise RuntimeError(f"Sesame gave no position for {name}:\n{r.text[:500]}")
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(r.content)
        manifest["files"][rel] = dict(url=url, final_url=r.url, bytes=len(r.content),
                                      sha256=hashlib.sha256(r.content).hexdigest(),
                                      group="core", volatile=True, retrieved_utc=now_utc(),
                                      note=f"CDS Sesame resolution of '{name}' (SIMBAD first)")
        save_manifest(manifest)
        print(f"  resolved {name}", flush=True)


# --- unpacking ----------------------------------------------------------------------

#: Text files worth keeping from an arXiv source (tables are sometimes separate files).
TEXT_SUFFIXES = {".tex", ".bbl", ".bib", ".txt", ".dat", ".csv", ".ltx"}
MAX_UNPACKED = 200 * 1024 * 1024


def _safe_relpath(name: str) -> PurePosixPath | None:
    p = PurePosixPath(name)
    if p.is_absolute() or any(part in ("..", "") for part in p.parts):
        return None
    return p


def unpack_paper(src: Path, out_dir: Path) -> list[str]:
    """Keep the text files of one arXiv e-print (gzipped tar, gzipped .tex or PDF)."""
    data = src.read_bytes()
    out_dir.mkdir(parents=True, exist_ok=True)
    if data[:4] == b"%PDF":
        (out_dir / "paper.pdf").write_bytes(data)
        return ["paper.pdf"]
    if data[:2] == b"\x1f\x8b":
        with gzip.GzipFile(fileobj=io.BytesIO(data)) as g:
            data = g.read(MAX_UNPACKED + 1)
        if len(data) > MAX_UNPACKED:
            raise RuntimeError(f"{src.name}: source larger than {MAX_UNPACKED} bytes")
    kept = []
    try:
        tf = tarfile.open(fileobj=io.BytesIO(data))
    except tarfile.ReadError:
        (out_dir / "main.tex").write_bytes(data)   # a single gzipped TeX file
        return ["main.tex"]
    with tf:
        for m in tf.getmembers():
            rel = _safe_relpath(m.name)
            if not m.isfile() or rel is None or rel.suffix.lower() not in TEXT_SUFFIXES:
                continue
            dest = out_dir.joinpath(*rel.parts)
            dest.parent.mkdir(parents=True, exist_ok=True)
            with tf.extractfile(m) as f:
                dest.write_bytes(f.read())
            kept.append(str(rel))
    if not kept:
        raise RuntimeError(f"{src.name}: no text files in the arXiv source")
    return sorted(kept)


def unpack_papers() -> None:
    for key in cfg.PAPERS:
        src = cfg.RAW_DIR / "papers" / f"{key}.src"
        out = cfg.EXTRACT_DIR / "papers" / key
        stamp = out / ".unpacked"
        if not src.exists() or (stamp.exists() and stamp.read_text() == sha256(src)):
            continue
        kept = unpack_paper(src, out)
        stamp.write_text(sha256(src))
        print(f"  unpacked {key}: {', '.join(kept[:4])}{' ...' if len(kept) > 4 else ''}",
              flush=True)


def unpack_sawala_stats() -> Path:
    """Sawala et al.'s per-sample observables and outcomes: .npz files only."""
    src = cfg.RAW_DIR / "sawala2025" / "stats_data.tar.gz"
    out = cfg.EXTRACT_DIR / "sawala2025_stats"
    stamp = out / ".unpacked"
    if stamp.exists() and stamp.read_text() == sha256(src):
        return out
    out.mkdir(parents=True, exist_ok=True)
    n = 0
    with tarfile.open(src) as tf:
        for m in tf.getmembers():
            base = PurePosixPath(m.name).name
            if not m.isfile() or not re.fullmatch(r"[\w.+-]+\.npz", base):
                continue
            with tf.extractfile(m) as f:
                (out / base).write_bytes(f.read())
            n += 1
    stamp.write_text(sha256(src))
    print(f"  unpacked {n} Sawala et al. outcome files", flush=True)
    return out


# --- entry point -----------------------------------------------------------------------

def fetch_all(groups=("core", "answer_key", "papers"), *, refresh_volatile=False) -> dict:
    lock = open(cfg.DATA_DIR / ".fetch.lock", "w")
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        raise SystemExit("another fetch_data.py is already running in this folder")
    manifest = load_manifest()
    print("Downloading inputs (cached files are skipped)")
    for entry in cfg.DOWNLOADS:
        if entry["group"] in groups:
            fetch_one(entry, manifest)
    if "core" in groups:
        fetch_sesame(manifest, refresh=refresh_volatile)
    if "answer_key" in groups:
        unpack_sawala_stats()
    if "papers" in groups:
        unpack_papers()
    total = sum(v["bytes"] for v in manifest["files"].values())
    print(f"  {len(manifest['files'])} files, {total / 1e6:.1f} MB in data/raw")
    return manifest


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--group", action="append", choices=("core", "answer_key", "papers"),
                    help="fetch only this group (repeatable); default all")
    ap.add_argument("--refresh-volatile", action="store_true",
                    help="query CDS Sesame again for the galaxy positions")
    args = ap.parse_args(argv)
    fetch_all(tuple(args.group) if args.group else ("core", "answer_key", "papers"),
              refresh_volatile=args.refresh_volatile)
    return 0


if __name__ == "__main__":
    sys.exit(main())
